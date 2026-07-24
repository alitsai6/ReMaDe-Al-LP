# Optimize quantity of domestic aluminum scrap used in aluminum alloy sheet products

import numpy as np
import gurobipy as gp
from gurobipy import GRB
import pandas as pd
import json
from copy import copy
import sys
import re
import itertools
import os
import time
from openpyxl import Workbook, load_workbook

# Global cache for TCPython files (loaded once per session)
_tcpython_cache = {}

def optimize(objective, year, scenario, emissions_scenario='moderate'):
    """Optimize aluminum scrap usage
    
    Args:
        objective: 'primary' to minimize primary material, 'emissions' to minimize emissions
        year: Year for analysis
        scenario: Scenario name
        emissions_scenario: 'frozen', 'moderate', or 'aggressive' (only used when objective='emissions')
    """
    try:
        t_opt_start = time.perf_counter()

        # Create a new model
        m = gp.Model("Al-opt")

        # Generate values for input variables into model
        inputs = input_values(year, scenario)
        # Reuse precomputed inputs in post-processing to avoid rebuilding all inputs twice.
        m._inputs = inputs
        num_products = inputs["num_products"]
        num_elements = inputs["num_elements"]
        scrap_source = inputs["scrap_source"]
        num_scrap = inputs["num_scrap"]
        scrapsep_index = inputs["scrapsep_index"]
        num_sep = inputs["num_sep"]
        supply = inputs["supply"]
        nonsep_index = inputs["nonsep_index"]
        furnace_yield = inputs["furnace_yield"]
        demand = inputs["demand"]
        fractions = inputs["fractions"]
        sep_metadata = inputs["sep_metadata"]
        prim_comp = inputs["prim_comp"]
        comp_lower = inputs["comp_lower"]
        comp_upper = inputs["comp_upper"]
        scrap_comp = inputs["scrap_comp"]
        alpha_furnace = inputs["alpha_furnace"]

        # print("num_products:", num_products)
        # print("num_elements:", num_elements)
        # print("scrap_source:", scrap_source)
        # print("supply:", supply)
        # print("scrap_comp:", scrap_comp)
        # print("demand:", demand)
        # print("prim_comp:", prim_comp)
        # print("len(prim_comp):", len(prim_comp))
        # print("prim_comp[0][0]:", prim_comp[0][0])
        # quit()

        #########################################################################################################################################################################################
        """Set up decision variables for optimization"""
        #########################################################################################################################################################################################

        # Quantity of primary material to be used for each product
        primary = m.addVars(num_products, len(prim_comp), lb=0, vtype=GRB.CONTINUOUS, name="Primary Material")
        # (:,0) = Si; (:,1) = Fe; (:,2) = Cu; (:,3) = Mn; (:,4) = Mg; (:,5) = Cr; (:,6) = Ni; (:,7) = Zn; (:,8) = Ti

        scrap = m.addVars(num_products, scrap_source, lb=0, vtype=GRB.CONTINUOUS, name="Scrap Material")
        # scrap = m.addVars(num_products, scrap_source, lb=, vtype=GRB.CONTINUOUS, name="Scrap Material")
        # (0,0) = scrap source 1 used for product 1; (0,1) = scrap source 2 used for product 1; etc.

        unsep = m.addVars(num_scrap, lb=0, vtype=GRB.CONTINUOUS, name="Scrap Supply TOTAL")
        # total quantity of each unseparated scrap source

        if scrapsep_index.size > 0:
            sep = m.addVars(num_sep//2, 2, lb=0, vtype=GRB.CONTINUOUS, name="Separated Supply TOTAL")
            # total quantity of each separated scrap source

        secondary_virgin = m.addVars(num_products, len(prim_comp), lb=0, vtype=GRB.CONTINUOUS, name="Virgin Material for Secondary Production")

        secondary = m.addVars(num_products, lb=0, vtype=GRB.CONTINUOUS, name="Secondary Material Total")

        #########################################################################################################################################################################################
        """Constraints"""
        #########################################################################################################################################################################################

        # Supply constraint
        # Ensures scrap to be used can't exceed the total amount of scrap available
        m.addConstr(scrap.sum() <= np.sum(supply), "Total supply constraint")

        # Additional supply constraints for separation
        # For scrap streams that are NOT eligible for FC separation, force all available supply to remain unseparated:
        #   unsep[i] = supply[i]
        m.addConstrs((unsep[i] == supply[i] for i in nonsep_index), "Secondary supply constraint (not separated)")

        # Helper maps used to build FC constraints from sep_metadata:
        # source_to_pairs:
        #   key   = global EOL stream index in the original scrap list
        #   value = set of separation pair indices (one pair per temperature)
        #           where pair p corresponds to sep[p,0]=solid and sep[p,1]=liquid
        # pair_info:
        #   key   = separation pair index
        #   value = {"source": eol_idx, "frac_s": solid fraction, "frac_l": liquid fraction}
        source_to_pairs = {}
        pair_info = {}
        if scrapsep_index.size > 0:
            # Build separation index structure:
            # - one sep pair per (source, temperature), where phase 0=solid and 1=liquid
            for metadata in sep_metadata:
                source_eol_idx = int(metadata["source_eol_idx"])
                sep_idx = int(metadata["separated_idx"])
            # By construction in fc_generate_separated_streams():
            #   even sep_idx -> solid at a given temperature
            #   odd  sep_idx -> liquid at the same temperature
            # Therefore integer division by 2 recovers the temperature-level pair index
                pair_idx = sep_idx // 2
                phase = metadata["phase"]
                frac_phase = float(metadata["frac_phase"])

                if source_eol_idx not in source_to_pairs:
                    source_to_pairs[source_eol_idx] = set()
                source_to_pairs[source_eol_idx].add(pair_idx)

                if pair_idx not in pair_info:
                    pair_info[pair_idx] = {"source": source_eol_idx, "frac_s": None, "frac_l": None}
                if phase == "solid":
                    pair_info[pair_idx]["frac_s"] = frac_phase
                elif phase == "liquid":
                    pair_info[pair_idx]["frac_l"] = frac_phase

            # Source-level mass balance across ALL separation temperatures for that source
            # For each separable EOL stream e:
            #   unsep[e] + sum_over_all_temp_pairs( solid_at_temp + liquid_at_temp ) <= supply[e]
            # This is the key constraint that allows splitting separation across many temperatures while still preserving the original total scrap availability for that source
            for eol_idx in scrapsep_index:
                eol_idx = int(eol_idx)
                pair_indices = sorted(list(source_to_pairs.get(eol_idx, [])))
                m.addConstr(
                    unsep[eol_idx] + gp.quicksum(sep[p, 0] + sep[p, 1] for p in pair_indices) <= supply[eol_idx],
                    f"Mass balance for EOL stream {eol_idx}"
                )

            # Per-temperature phase mass-balance from TCPython fractions
            # If separation happens at a temperature pair p, generated solid/liquid amounts must match FC fraction ratios for that same temperature:
            #   sep[p,0] : sep[p,1] = frac_s : frac_l
            # Implemented as linear equality:
            #   frac_l * sep[p,0] = frac_s * sep[p,1]
            for pair_idx, info in pair_info.items():
                frac_s = info["frac_s"]
                frac_l = info["frac_l"]
                if frac_s is None or frac_l is None:
                    continue

                if frac_s <= 1e-12 and frac_l <= 1e-12:
                    m.addConstr(sep[pair_idx, 0] == 0, f"Zero solid phase pair {pair_idx}")
                    m.addConstr(sep[pair_idx, 1] == 0, f"Zero liquid phase pair {pair_idx}")
                elif frac_s <= 1e-12:
                    m.addConstr(sep[pair_idx, 0] == 0, f"Zero solid phase pair {pair_idx}")
                elif frac_l <= 1e-12:
                    m.addConstr(sep[pair_idx, 1] == 0, f"Zero liquid phase pair {pair_idx}")
                else:
                    m.addConstr(
                        frac_l * sep[pair_idx, 0] == frac_s * sep[pair_idx, 1],
                        f"Phase ratio balance pair {pair_idx}"
                    )

        # Quantity of each scrap used for all products <= available amount of each scrap stream
        # - Unseparated original streams are bounded by unsep[i]
        # - Separated variants are bounded by their generated separated quantities sep[p,phase]
        #   multiplied by furnace_yield so the optimizer cannot consume more recovered material
        #   than physically available after melt/furnace losses
        m.addConstrs((scrap.sum("*",i) <= unsep[i] for i in range(num_scrap)), "Used scrap supply constraint (not separated)")                # Unseparated scrap sources are the first num_scrap scrap sources
        m.addConstrs((scrap.sum("*",i) <= furnace_yield * sep[((i - num_scrap)//2),((i - num_scrap)%2)] for i in range(num_scrap, scrap_source)), "Used scrap supply constraint (separated)")         # Separated scrap sources are the remaining scrap sources
        # m.addConstrs((scrap.sum("*",i) <= sep[((i - num_scrap)//2),((i - num_scrap)%2)] for i in range(num_scrap, scrap_source)), "Used scrap supply constraint (separated)")         # Separated scrap sources are the remaining scrap sources

        # Demand constraint
        m.addConstrs(((primary.sum(i,"*") + secondary[i]) * furnace_yield >= demand[i] for i in range(num_products)), "Demand constraint")

        # Secondary production of each product is the sum of all scrap in each product and virgin material in each product
        m.addConstrs((scrap.sum(i,"*") + secondary_virgin.sum(i, "*") == secondary[i] for i in range(num_products)), "Secondary production quantity sum")

        # Aggregate source-level usage cap (post-yield usage side)
        # This is a second safety cap on USE (not generation):
        #   used_unseparated_from_source + used_all_variants_from_same_source <= source supply
        # It prevents accidental over-use when multiple separated variants from one source are active.
        if scrapsep_index.size > 0:
            source_to_variant_indices = {}
            for metadata in sep_metadata:
                source_eol_idx = int(metadata["source_eol_idx"])
                sep_idx = int(metadata["separated_idx"])
                if source_eol_idx not in source_to_variant_indices:
                    source_to_variant_indices[source_eol_idx] = []
                source_to_variant_indices[source_eol_idx].append(num_scrap + sep_idx)

            for eol_idx in scrapsep_index:
                eol_idx = int(eol_idx)
                source_variant_indices = source_to_variant_indices.get(eol_idx, [])
                m.addConstr(
                    scrap.sum("*", eol_idx)
                    + gp.quicksum(scrap.sum("*", j) for j in source_variant_indices)
                    <= supply[eol_idx],
                    f"EOL source usage cap {eol_idx}"
                )

        # Constraint to prevent use of primary materials for unconstrained elements
        m.addConstrs(
            (
                primary[i,l] == 0
                for i in range(num_products) for l in range(len(prim_comp))
                for k in range(num_elements)
                if prim_comp[l][k] > 0.5 and np.isnan(comp_lower[i][k]) and np.isnan(comp_upper[i][k])
            ),
            "Prevent primary materials for unconstrained elements"
        )

        # Lower composition constraint for primary production
        m.addConstrs(
            (
                sum(prim_comp[l][k] * primary[i,l] for l in range(len(prim_comp))) >= (comp_lower[i][k] * primary.sum(i,"*")) 
                for i in range(num_products) for k in range(num_elements) 
                if not np.isnan(comp_lower[i][k])
            ), 
            "Lower composition constraint for primary material"
        )
            # Concentration (100% element k) * quantity of element k primary used for product i >= lower comp limit of element k used for product i * all primary material used for product i

        # Upper composition constraint for primary production
        m.addConstrs(
            (
                sum(prim_comp[l][k] * primary[i,l] for l in range(len(prim_comp))) <= (comp_upper[i][k] * primary.sum(i,"*")) 
                for i in range(num_products) for k in range(num_elements) 
                if not np.isnan(comp_upper[i][k])
            ), 
            "Upper composition constraint for primary material"
        )

        # Constraint to prevent use of secondary virgin materials for unconstrained elements
        m.addConstrs(
            (
                secondary_virgin[i,l] == 0
                for i in range(num_products) for l in range(len(prim_comp))
                for k in range(num_elements)
                if prim_comp[l][k] > 0.5 and np.isnan(comp_lower[i][k]) and np.isnan(comp_upper[i][k])
            ),
            "Prevent secondary virgin materials for unconstrained elements"
        )
            # 100 * sec_virg[prod1, Al] + (scrap_comp[source1][Al] * scrap[prod1, source1] scrap_comp[source2][Al])


        # Lower composition constraint for secondary production
        m.addConstrs(
            (
                sum(prim_comp[l][k] * secondary_virgin[i,l] for l in range(len(prim_comp))) + sum(scrap_comp[j][k] * scrap[i,j] for j in range(scrap_source)) >= (comp_lower[i][k] * secondary[i]) 
                for i in range(num_products) for k in range(num_elements)
                if not np.isnan(comp_lower[i][k])
            ), 
            "Lower composition constraint for secondary material"
        )

        # Upper composition constraint for secondary production
        m.addConstrs(
            (
                sum(prim_comp[l][k] * secondary_virgin[i,l] for l in range(len(prim_comp))) + sum(scrap_comp[j][k] * scrap[i,j] for j in range(scrap_source)) <= (comp_upper[i][k] * secondary[i]) 
                for i in range(num_products) for k in range(num_elements)
                if not np.isnan(comp_upper[i][k])
            ), 
            "Upper composition constraint for secondary material"
        )

        # Furnace constraint for secondary production
        m.addConstrs((alpha_furnace[i] * secondary[i] <= scrap.sum(i,"*") for i in range(num_products)), "Furnace charge constraint")

        m.ModelSense = GRB.MINIMIZE
        m.params.NonConvex = 2

        # Set objective
        if objective == "primary":
            m.setObjective(primary.sum() + secondary_virgin.sum(), GRB.MINIMIZE)
        elif objective == "emissions":
            # Select which emissions dataset to use based on emissions_scenario parameter
            if emissions_scenario == 'frozen':
                emissions_data_selected = inputs["emissions_data_frozen"]
            elif emissions_scenario == 'aggressive':
                emissions_data_selected = inputs["emissions_data_aggressive"]
            else:  # default to 'moderate'
                emissions_data_selected = inputs["emissions_data_moderate"]
            
            # Use flexible emissions calculation
            model_vars = {
                'primary': primary,
                'secondary_virgin': secondary_virgin,
                'scrap': scrap,
                'secondary': secondary,
                'num_scrap': num_scrap,
                'scrap_source': scrap_source,
                'prim_comp': prim_comp,
                'prim_comp_df': inputs.get("prim_comp_df", None)
            }
            emissions_objective = calculate_emissions(
                emissions_data_selected, 
                model_vars=model_vars, 
                year=year
            )
            m.setObjective(emissions_objective, GRB.MINIMIZE)

        t_solve_start = time.perf_counter()
        print(f"[TIMER] Optimize setup ({scenario}, {year}): {t_solve_start - t_opt_start:.2f}s")
        
        m.optimize()

        t_solve_end = time.perf_counter()
        print(f"[TIMER] Optimize solve ({scenario}, {year}): {t_solve_end - t_solve_start:.2f}s")
        print(f"[TIMER] Optimize total ({scenario}, {year}): {t_solve_end - t_opt_start:.2f}s")

        # # Print raw model outputs for debugging (with decoded labels)
        # print("\n" + "="*80)
        # print("RAW MODEL OUTPUTS - Decision Variable Values")
        # print("="*80)
        # print(f"\nObjective Value: {m.ObjVal}")
        # print(f"Status: {m.status}\n")

        # product_list = inputs["product_list"]
        # prim_comp_df = inputs["prim_comp_df"]
        # primary_virgin_labels = prim_comp_df.index.tolist()
        # secondary_virgin_labels = [label.replace("Primary", "Secondary Virgin") for label in primary_virgin_labels]
        # forming_labels = inputs["forming_scrap_comps"].index.tolist()
        # fabrication_labels = inputs["fabrication_scrap_comps"].index.tolist()
        # eol_labels = inputs["eol_scrap_comps"].index.tolist()
        # sep_metadata = inputs["sep_metadata"]
        # separated_labels = [mdata.get("separated_stream_name", f"Separated_Scrap_{i}") for i, mdata in enumerate(sep_metadata)]
        # all_scrap_labels = forming_labels + fabrication_labels + eol_labels + separated_labels

        # def decode_var_name(var_name):
        #     # Two-index variables
        #     m2 = re.search(r"\[(\d+),(\d+)\]$", var_name)
        #     if m2:
        #         i = int(m2.group(1))
        #         j = int(m2.group(2))
        #         if var_name.startswith("Primary Material") and i < len(product_list) and j < len(primary_virgin_labels):
        #             return f"{primary_virgin_labels[j]} in {product_list[i]}"
        #         if var_name.startswith("Virgin Material for Secondary Production") and i < len(product_list) and j < len(secondary_virgin_labels):
        #             return f"{secondary_virgin_labels[j]} in {product_list[i]}"
        #         if var_name.startswith("Scrap Material") and i < len(product_list) and j < len(all_scrap_labels):
        #             return f"{all_scrap_labels[j]} in {product_list[i]}"
        #         if var_name.startswith("Separated Supply TOTAL"):
        #             sep_pair_idx = i
        #             phase_idx = j
        #             sep_variant_idx = 2 * sep_pair_idx + phase_idx
        #             if sep_variant_idx < len(separated_labels):
        #                 return f"Generated {separated_labels[sep_variant_idx]}"

        #     # One-index variables
        #     m1 = re.search(r"\[(\d+)\]$", var_name)
        #     if m1:
        #         i = int(m1.group(1))
        #         if var_name.startswith("Secondary Material Total") and i < len(product_list):
        #             return f"Secondary Material Total in {product_list[i]}"
        #         if var_name.startswith("Scrap Supply TOTAL") and i < len(forming_labels + fabrication_labels + eol_labels):
        #             base_scrap_labels = forming_labels + fabrication_labels + eol_labels
        #             return f"Available unseparated supply for {base_scrap_labels[i]}"

        #     return var_name

        # print("Decision Variables (nonzero):")
        # print("-" * 80)
        # for v in m.getVars():
        #     if v.X > 1e-6:
        #         print(f"  {v.VarName}: {v.X:.6f}    [{decode_var_name(v.VarName)}]")
        # print("-" * 80)

        # # Separated stream generation summary
        # if scrapsep_index.size > 0 and num_sep > 0:
        #     print("\nSeparated stream generation summary (before furnace yield):")
        #     print("-" * 80)
        #     printed_pair = False
        #     for sep_pair_idx in range(num_sep // 2):
        #         solid_idx = 2 * sep_pair_idx
        #         liquid_idx = 2 * sep_pair_idx + 1
        #         solid_name = separated_labels[solid_idx] if solid_idx < len(separated_labels) else f"Separated_Scrap_{solid_idx}"
        #         liquid_name = separated_labels[liquid_idx] if liquid_idx < len(separated_labels) else f"Separated_Scrap_{liquid_idx}"
        #         solid_val = sep[sep_pair_idx, 0].X
        #         liquid_val = sep[sep_pair_idx, 1].X

        #         # Print both streams in the pair whenever either one is nonzero,
        #         # so the companion stream is always visible for debugging.
        #         if solid_val > 1e-6 or liquid_val > 1e-6:
        #             printed_pair = True
        #             print(f"  Pair {sep_pair_idx}: {solid_name} = {solid_val:.6f} | companion {liquid_name} = {liquid_val:.6f}")
        #     if not printed_pair:
        #         print("  No separated streams selected by the optimizer (all generated separated quantities are zero).")
        #     print("-" * 80 + "\n")

        #     # FC constraint audit
        #     print("FC constraint audit:")
        #     print("-" * 80)
        #     tol = 1e-6

        #     # 1) Source-level mass balance audit
        #     for eol_idx in scrapsep_index:
        #         eol_idx = int(eol_idx)
        #         pair_indices = sorted(list(source_to_pairs.get(eol_idx, [])))
        #         total_sep_val = sum(sep[p, 0].X + sep[p, 1].X for p in pair_indices)
        #         lhs = unsep[eol_idx].X + total_sep_val
        #         rhs = float(supply[eol_idx])
        #         residual = rhs - lhs
        #         print(f"  Source {eol_idx}: unsep={unsep[eol_idx].X:.6f}, total_sep={total_sep_val:.6f}, supply={rhs:.6f}, slack={residual:.6e}")

        #     # 2) Per-temperature phase ratio audit
        #     for pair_idx, info in pair_info.items():
        #         frac_s = info.get("frac_s")
        #         frac_l = info.get("frac_l")
        #         if frac_s is None or frac_l is None:
        #             continue
        #         s_val = sep[pair_idx, 0].X
        #         l_val = sep[pair_idx, 1].X
        #         ratio_resid = frac_l * s_val - frac_s * l_val
        #         if abs(s_val) > tol or abs(l_val) > tol:
        #             print(f"  Pair {pair_idx}: solid={s_val:.6f}, liquid={l_val:.6f}, ratio_residual={ratio_resid:.6e}")

        #     print("-" * 80 + "\n")

        return m
    
    except gp.GurobiError as e:
        print('Error code ' + str(e.errno) + ': ' + str(e))

    except AttributeError:
        print('Encountered an attribute error')

def load_data(year, scenario):
    """Function that loads data from Excel files"""
    # Load key file
    # scenarios_references = pd.read_excel('domesticAl_scenarios.xlsx', index_col=[0], sheet_name="Table")
    scenarios_references = pd.read_excel('domesticABS_scenarios.xlsx', index_col=[0], sheet_name="Table")
    
    # Define rows for baseline and alternative scenarios
    scenario_row = scenarios_references.loc[[scenario]]
    label = scenario_row["label"].values[0]

    # Converge results at year 2025 except Greene (results up until 2025 are the same for all scenarios except Greene)
    if year <= 2025 and scenario != "Greene":
        # scenario_row = scenarios_references.loc[["Baseline"]]
        if "Island Trade" in scenario:
            scenario_row = scenarios_references.loc[["Island Trade Baseline"]]
        elif "Surplus Trade" in scenario:
            scenario_row = scenarios_references.loc[["Surplus Trade Baseline"]]
        elif "Deficit Trade" in scenario:
            scenario_row = scenarios_references.loc[["Deficit Trade Baseline"]]
        elif "Separate consumer durables" in scenario:
            scenario_row = scenarios_references.loc[["Separate consumer durables baseline"]]
        elif "Isolated Ford" in scenario:
            scenario_row = scenarios_references.loc[["Isolated Ford baseline"]]
        else:
            scenario_row = scenarios_references.loc[["Baseline"]]

    # Load separation data
    separation_data_file = scenario_row["separation_data_file"].values[0]                   # Finds name of separation data file
    if pd.isna(separation_data_file):
        separation_data = pd.DataFrame()                                                     # If no separation data file is specified, use an empty DataFrame
    else:
        separation_data = pd.read_excel(separation_data_file, index_col=[0], sheet_name="Key")                                   # Stores separation data into dataframe
    

    # Load demand data
    demand_dict_file = scenario_row["demand_dict_file"].values[0]                           # Finds name of demand data file
    demand_dict = pd.read_excel(demand_dict_file, sheet_name=None)                          # Stores demand data into dictionary of dataframes
    demand_data = pd.concat(demand_dict.values(), ignore_index=True)                        # Concatenates all dataframes in the dictionary into a single dataframe
    demand_data.set_index("Alloy", inplace=True, drop=True)                                  # Sets index of dataframe to "Alloy" column

    # Load forming scrap data
    forming_scrap_dict_file = scenario_row["forming_scrap_dict_file"].values[0]
    forming_scrap_dict = pd.read_excel(forming_scrap_dict_file, sheet_name=None)
    forming_scrap_by_alloy_data = pd.concat(forming_scrap_dict.values(), ignore_index=True)
    forming_scrap_by_alloy_data.set_index("Alloy", inplace=True, drop=True)

    # Load fabrication scrap data
    fabrication_scrap_dict_file = scenario_row["fabrication_scrap_dict_file"].values[0]
    fabrication_scrap_dict = pd.read_excel(fabrication_scrap_dict_file, sheet_name=None)
    fabrication_scrap_by_alloy_data = pd.concat(fabrication_scrap_dict.values(), ignore_index=True)
    fabrication_scrap_by_alloy_data.set_index("Alloy", inplace=True, drop=True)

    # Load composition data
    compositions_dict_file = scenario_row["compositions_dict_file"].values[0] 
    compositions_dict = pd.read_excel(compositions_dict_file, sheet_name=None)
    compositions_data = pd.concat(compositions_dict.values(), ignore_index=True)
    compositions_data.set_index("Alloy", inplace=True, drop=True)

    drop_elements_raw = scenario_row["drop_elements"].values[0] if "drop_elements" in scenario_row.columns else np.nan
    if pd.notna(drop_elements_raw):
        drop_elements_text = str(drop_elements_raw).strip()
        if drop_elements_text and drop_elements_text.upper() != "NULL":
            drop_elements = [element.strip() for element in drop_elements_text.split(",") if element.strip()]
            if drop_elements:
                compositions_data = compositions_data.drop(columns=drop_elements, errors="ignore")

    # Load supply data
    supply_dict_file = scenario_row["supply_dict_file"].values[0]
    suppy_dict = pd.read_excel(supply_dict_file, sheet_name=None)
    supply_data = pd.concat(suppy_dict.values(), ignore_index=True)
    supply_data.set_index("Alloy", inplace=True, drop=True)

    # Load collection rates
    collection_rates_file = scenario_row["collection_rates_data_file"].values[0]
    collection_rates_dict = pd.read_excel(collection_rates_file, sheet_name=None)
    collection_rates_data = pd.concat(collection_rates_dict.values(), ignore_index=True)
    collection_rates_data.set_index("Alloy", inplace=True, drop=True)

    # Load emissions data - now three scenarios: frozen, moderate, aggressive
    emissions_data_file_frozen = scenario_row["emissions_data_file_frozen"].values[0]
    emissions_data_frozen = pd.read_excel(emissions_data_file_frozen)
    emissions_data_frozen.set_index("Process", inplace=True, drop=True)
    
    emissions_data_file_moderate = scenario_row["emissions_data_file_moderate"].values[0]
    emissions_data_moderate = pd.read_excel(emissions_data_file_moderate)
    emissions_data_moderate.set_index("Process", inplace=True, drop=True)
    
    emissions_data_file_aggressive = scenario_row["emissions_data_file_aggressive"].values[0]
    emissions_data_aggressive = pd.read_excel(emissions_data_file_aggressive)
    emissions_data_aggressive.set_index("Process", inplace=True, drop=True)

    # Load product parameters data
    product_parameters_dict_file = scenario_row["product_parameters_dict_file"].values[0]
    product_parameters_dict = pd.read_excel(product_parameters_dict_file, sheet_name=None)
    product_parameters = pd.concat(product_parameters_dict.values(), ignore_index=True)
    product_parameters.set_index("Alloy", inplace=True, drop=True)

    # print("Data loaded")

    loaded_data = {
        "scenario_row": scenario_row,
        "separation_data": separation_data,
        "demand_data": demand_data,
        "forming_scrap_by_alloy_data": forming_scrap_by_alloy_data,
        "fabrication_scrap_by_alloy_data": fabrication_scrap_by_alloy_data,
        "compositions_data": compositions_data,
        "supply_data": supply_data,
        "collection_rates_data": collection_rates_data,
        "emissions_data_frozen": emissions_data_frozen,
        "emissions_data_moderate": emissions_data_moderate,
        "emissions_data_aggressive": emissions_data_aggressive,
        "product_parameters": product_parameters,
        "label": label
    }

    return loaded_data

def input_values(year, scenario):
    """Function that returns input values for the optimization"""
    loaded_data = load_data(year, scenario)
    scenario_row = loaded_data["scenario_row"]
    fc_beta = parse_fc_beta_from_scenario_row(scenario_row)
    fc_sample_frequency = parse_fc_sample_frequency_from_scenario_row(scenario_row)
    separation_data = loaded_data["separation_data"]
    demand_data = loaded_data["demand_data"]
    forming_scrap_by_alloy_data = loaded_data["forming_scrap_by_alloy_data"]
    fabrication_scrap_by_alloy_data = loaded_data["fabrication_scrap_by_alloy_data"]
    compositions_data = loaded_data["compositions_data"]
    supply_data = loaded_data["supply_data"]
    collection_rates_data = loaded_data["collection_rates_data"]
    emissions_data_frozen = loaded_data["emissions_data_frozen"]
    emissions_data_moderate = loaded_data["emissions_data_moderate"]
    emissions_data_aggressive = loaded_data["emissions_data_aggressive"]
    product_parameters = loaded_data["product_parameters"]
    label = loaded_data.get("label")

    # ******FOR TESTING: REMOVE ELEMENTS IN COMPOSITIONS DATAFRAME*******
    # compositions_data = compositions_data.drop(columns=["Fe", "Cu", "Mn", "Mg", "Cr", "Ni", "Zn", "Ti"])
    # compositions_data = compositions_data.drop(columns=["Cr", "Ni", "Ti"])

    # Filter demand_data
    # demand_data = demand_data[demand_data.index.str.contains("Ford")]
    # demand_data = demand_data[demand_data.index.str.contains("Auto")]

    # Filter forming_scrap_by_alloy
    # forming_scrap_by_alloy_data = forming_scrap_by_alloy_data[forming_scrap_by_alloy_data.index.str.contains("Ford")]
    # forming_scrap_by_alloy_data = forming_scrap_by_alloy_data[forming_scrap_by_alloy_data.index.str.contains("Auto")]

    # Filter fabrication_scrap_by_alloy
    # fabrication_scrap_by_alloy_data = fabrication_scrap_by_alloy_data[fabrication_scrap_by_alloy_data.index.str.contains("Ford")]
    # fabrication_scrap_by_alloy_data = fabrication_scrap_by_alloy_data[fabrication_scrap_by_alloy_data.index.str.contains("Auto")]

    # Filter supply_data
    # supply_data = supply_data[supply_data.index.str.contains("Ford")]
    # supply_data = supply_data[supply_data.index.str.contains("Auto")]

    # Extract demand data for the specified year and convert to numpy array
    # demand_data is technically embedded consumption, so needs to be converted to demand after process yields are extracted
    demand = demand_data[year]

    # Set product list from demand data
    product_list = demand.index.to_numpy()
    # print("Product list:", product_list)

    # Extract forming and fabrication scrap data for the specified year
    forming_scrap_by_alloy = forming_scrap_by_alloy_data[year]
    fabrication_scrap_by_alloy = fabrication_scrap_by_alloy_data[year]

    # Set dataframe of all EOL scrap - filter by year
    all_eolscrap_generated = supply_data[year]
    # scrap_list = all_eolscrap.iloc[:, 0].to_numpy()

    # Set collection rates and apply to EOL scrap
    collection_rates = collection_rates_data
    # Applies collection rates and scrap processing yields to EOL scrap and saves in a new dataframe
    all_eolscrap = all_eolscrap_generated.copy()
    
    # Apply collection rates for each alloy individually
    for alloy in all_eolscrap_generated.index:
        if alloy in collection_rates.index:
            # Get the collection rate for this specific alloy and year
            collection_rate_year = float(collection_rates.loc[alloy, year])
            scrap_proc_yield = scenario_row["scrap_proc_yield"].values[0]

            # print(f"Applying collection rate for {alloy} in year {year}: {collection_rate_year} with scrap processing yield {scrap_proc_yield}")
            
            # Multiply the EOL scrap for this alloy by its collection rate and scrap processing yield
            all_eolscrap.loc[alloy] = all_eolscrap_generated.loc[alloy] * collection_rate_year * scrap_proc_yield
        else:
            # If no collection rate is defined for this alloy, use the original quantity (effectively 100% collection rate)
            scrap_proc_yield = scenario_row["scrap_proc_yield"].values[0]
            all_eolscrap.loc[alloy] = all_eolscrap_generated.loc[alloy] * scrap_proc_yield

    # Get list of ALL scrap alloys from supply data (for EOL) and scrap data (for forming/fabrication)
    all_eol_scrap_list = all_eolscrap.index.to_numpy()
    all_forming_scrap_list = forming_scrap_by_alloy.index.to_numpy()
    all_fabrication_scrap_list = fabrication_scrap_by_alloy.index.to_numpy()

    # print("All EOL scrap alloys:", all_eol_scrap_list)
    # print("All forming scrap alloys:", all_forming_scrap_list)
    # print("All fabrication scrap alloys:", all_fabrication_scrap_list)
    # quit()

    # Set furnace charge constraint and mix fraction for each product (product_parameters can store other product-dependent variables if needed)
    process_yield = []
    alpha_furnace = []
    mix_forming_fraction = []
    mix_fabrication_fraction = []
    mix_eol_fraction = []
    # Loop through each product in the product list to extract furnace charge constraint and mix fraction
    for i in product_list:
        result = product_parameters.query('Alloy== @i')["Process Yield"]
        if result.empty:
            raise ValueError(f"Product '{i}' not found in product_parameters. Check that all products in demand data exist in product_parameters file.")
        process_yield.append(result)
        
        result = product_parameters.query('Alloy== @i')["Furnace Charge Constraint"]
        if result.empty:
            raise ValueError(f"Product '{i}' not found in product_parameters. Check that all products in demand data exist in product_parameters file.")
        alpha_furnace.append(result)
    for i in all_forming_scrap_list:
        result = product_parameters.query('Alloy== @i')["Mix Forming Fraction"]
        if result.empty:
            raise ValueError(f"Forming scrap alloy '{i}' not found in product_parameters. Check that all forming scrap alloys exist in product_parameters file.")
        mix_forming_fraction.append(result)
    for i in all_fabrication_scrap_list:
        result = product_parameters.query('Alloy== @i')["Mix Fabrication Fraction"]
        if result.empty:
            raise ValueError(f"Fabrication scrap alloy '{i}' not found in product_parameters. Check that all fabrication scrap alloys exist in product_parameters file.")
        mix_fabrication_fraction.append(result)
    for i in all_eol_scrap_list:
        result = product_parameters.query('Alloy== @i')["Mix EOL Fraction"]
        if result.empty:
            raise ValueError(f"EOL scrap alloy '{i}' not found in product_parameters. Check that all EOL scrap alloys exist in product_parameters file.")
        mix_eol_fraction.append(result)
    process_yield = pd.concat(process_yield)
    alpha_furnace = pd.concat(alpha_furnace).to_numpy()
    mix_forming_fraction = pd.concat(mix_forming_fraction)
    mix_fabrication_fraction = pd.concat(mix_fabrication_fraction)
    mix_eol_fraction = pd.concat(mix_eol_fraction)

    # Set furnace and scrap processing yields
    # Furnace yield: how much material is retained in reverbatory furnace
    furnace_yield = scenario_row["furnace_yield"].values[0]
    # Scrap processing yield: how much scrap is retained during scrap processing (eddy current, magnetic, etc. separation)
    scrap_proc_yield = scenario_row["scrap_proc_yield"].values[0]

    # Set index of scrap source being separated
    scrapsep_index = np.array(json.loads(scenario_row["scrapsep_index"].values[0]), dtype=int)

    # Set scenario of forming and fabrication scrap mixing
    forming_mix_scenario = scenario_row["forming_mix_scenario"].values[0]
    fabrication_mix_scenario = scenario_row["fabrication_mix_scenario"].values[0]
    eol_mix_scenario = scenario_row["eol_mix_scenario"].values[0]

    if fc_beta is None:
        print("FC beta: OFF (no fc_beta specified in domesticAl_scenarios.xlsx)")
    else:
        print(f"FC beta: {fc_beta}")

    if fc_sample_frequency is None:
        print("FC sample frequency: default (all TCPython temperature rows)")
    else:
        print(f"FC sample frequency: every {fc_sample_frequency} rows")

    # Set number of products (extracts from list of products)
    num_products = len(product_list)

    # Set number of elements
    elements_list = compositions_data.columns.values
    num_elements = len(elements_list)

    # Convert embedded consumption to ingot demand
    # demand = (demand / process_yield).to_numpy()
    demand = demand.to_numpy()


    # Build to_mix lists and labels for forming, fabrication, and EOL scrap mixing
    # Pass both product_list (for optimization) and all_scrap_list (for mixing all streams)
    forming_to_mix = build_mix_list(product_list, forming_mix_scenario, all_forming_scrap_list)
    fabrication_to_mix = build_mix_list(product_list, fabrication_mix_scenario, all_fabrication_scrap_list)
    eol_to_mix = build_mix_list(product_list, eol_mix_scenario, all_eol_scrap_list)

    # print("Forming to mix:", forming_to_mix)
    # print("Fabrication to mix:", fabrication_to_mix)
    # print("EOL mix scenario:", eol_mix_scenario)
    # print("EOL to mix:", eol_to_mix)
    # print("Length of EOL to mix:", len(eol_to_mix))
    # exit()

    # Mix forming, fabrication, and EOL scrap streams and store quantities and compositions
    # Now returns product_list_quantities and has_product_list_alloys
    # Compute contamination factors once per (year, scenario) and reuse across all mix() calls.
    contamination_factors_C = calculate_contamination_factors(product_list, compositions_data)
    ford_contamination_factors_C = calculate_contamination_factors(
        product_list, compositions_data, year=2024, target_composition="F-150"
    )

    mixed_forming_quantities, mixed_forming_comps, forming_product_list_quantities, forming_has_product_list = mix(
        forming_to_mix, forming_scrap_by_alloy, compositions_data, mix_forming_fraction, product_list, scenario, year,
        contamination_factors_C=contamination_factors_C,
        ford_contamination_factors_C=ford_contamination_factors_C
    )
    mixed_fabrication_quantities, mixed_fabrication_comps, fabrication_product_list_quantities, fabrication_has_product_list = mix(
        fabrication_to_mix, fabrication_scrap_by_alloy, compositions_data, mix_fabrication_fraction, product_list, scenario, year,
        contamination_factors_C=contamination_factors_C,
        ford_contamination_factors_C=ford_contamination_factors_C
    )
    mixed_eol_quantities, mixed_eol_comps, eol_product_list_quantities, eol_has_product_list = mix(
        eol_to_mix, all_eolscrap, compositions_data, mix_eol_fraction, product_list, scenario, year,
        contamination_factors_C=contamination_factors_C,
        ford_contamination_factors_C=ford_contamination_factors_C
    )

    # print("Mixed forming scrap quantities:", mixed_forming_quantities)
    # print("Mixed forming scrap compositions:", mixed_forming_comps)
    # print("Mixed fabrication scrap quantities:", mixed_fabrication_quantities)
    # print("Mixed fabrication scrap compositions:", mixed_fabrication_comps)
    # print("Mixed EOL scrap quantities (all):", mixed_eol_quantities)
    # print("Mixed EOL scrap quantities (product_list only):", eol_product_list_quantities)
    # print("Mixed EOL scrap compositions:", mixed_eol_comps)
    # print("Contamination factors (C):", contamination_factors_C)
    # exit()


    # Get labels for mixed forming, fabrication, and EOL scrap streams
    mixed_forming_labels = [stream["label"] for stream in forming_to_mix if "label" in stream]
    mixed_fabrication_labels = [stream["label"] for stream in fabrication_to_mix if "label" in stream]
    mixed_eol_labels = [stream["label"] for stream in eol_to_mix if "label" in stream]

    # print("Mixed EOL scrap labels (before filtering):", mixed_eol_labels)
    # print("Number of EOL streams before filtering:", len(mixed_eol_labels))
    
    # Filter mixed streams to only include those with product_list contributions
    # and adjust quantities to only count product_list volumes
    if mixed_forming_quantities.size > 0:
        mixed_forming_quantities, mixed_forming_comps, mixed_forming_labels = filter_scrap(
            mixed_forming_quantities, mixed_forming_comps, mixed_forming_labels, forming_product_list_quantities, forming_has_product_list
        )
    if mixed_fabrication_quantities.size > 0:
        mixed_fabrication_quantities, mixed_fabrication_comps, mixed_fabrication_labels = filter_scrap(
            mixed_fabrication_quantities, mixed_fabrication_comps, mixed_fabrication_labels, fabrication_product_list_quantities, fabrication_has_product_list
        )
    if mixed_eol_quantities.size > 0:
        mixed_eol_quantities, mixed_eol_comps, mixed_eol_labels = filter_scrap(
            mixed_eol_quantities, mixed_eol_comps, mixed_eol_labels, eol_product_list_quantities, eol_has_product_list
        )
    
    # print("Mixed EOL scrap labels (after filtering):", mixed_eol_labels)
    # print("Number of EOL streams after filtering:", len(mixed_eol_labels))
    # print("Filtered EOL scrap quantities (product_list only):", mixed_eol_quantities)

    # Store new mixed scrap streams in DataFrames (when to_mix is empty, no streams are mixed)
    if mixed_forming_quantities.size == 0:
        # If no forming scrap streams are mixed, use the original forming scrap by alloy data
        # Filter to only include product_list alloys
        forming_scrap_df = forming_scrap_by_alloy.copy()
        product_list_alloys_in_forming = [alloy for alloy in product_list if alloy in forming_scrap_df.index]
        forming_scrap_df = forming_scrap_df.reindex(product_list_alloys_in_forming)
        
        # Change the index name and add ' forming scrap' to each index value
        forming_scrap_df.index = forming_scrap_df.index + ' forming scrap'
        forming_scrap_df.index.name = 'Forming scrap streams'
        # Find compositions of forming scrap streams in compositions_data by creating a mask for each all forming scrap alloys that appear in list
        mask = compositions_data.index.str.endswith('midrange') & compositions_data.index.map(
            lambda idx: any(alloy in str(idx) for alloy in product_list_alloys_in_forming)
        )
        forming_scrap_comps = compositions_data.loc[mask]
        forming_scrap_comps.index = forming_scrap_comps.index.str.replace('midrange', 'forming scrap')
        forming_scrap_comps = forming_scrap_comps.fillna(0)
    else:
        forming_scrap_df = pd.Series(mixed_forming_quantities, index=pd.Index(mixed_forming_labels, name='Forming scrap streams'), name=year)
        forming_scrap_comps = pd.DataFrame(mixed_forming_comps, index=mixed_forming_labels, columns=compositions_data.columns)
    if mixed_fabrication_quantities.size == 0:
        # Filter to only include product_list alloys
        fabrication_scrap_df = fabrication_scrap_by_alloy.copy()
        product_list_alloys_in_fabrication = [alloy for alloy in product_list if alloy in fabrication_scrap_df.index]
        fabrication_scrap_df = fabrication_scrap_df.reindex(product_list_alloys_in_fabrication)
        
        fabrication_scrap_df.index = fabrication_scrap_df.index + ' fabrication scrap'
        fabrication_scrap_df.index.name = 'Fabrication scrap streams'
        mask = compositions_data.index.str.endswith('midrange') & compositions_data.index.map(
            lambda idx: any(alloy in idx for alloy in product_list_alloys_in_fabrication)
        )
        fabrication_scrap_comps = compositions_data.loc[mask]
        fabrication_scrap_comps.index = fabrication_scrap_comps.index.str.replace('midrange', 'fabrication scrap')
        fabrication_scrap_comps = fabrication_scrap_comps.fillna(0)
    else:
        fabrication_scrap_df = pd.Series(mixed_fabrication_quantities, index=pd.Index(mixed_fabrication_labels, name='Fabrication scrap streams'), name=year)
        fabrication_scrap_comps = pd.DataFrame(mixed_fabrication_comps, index=mixed_fabrication_labels, columns=compositions_data.columns)
    if mixed_eol_quantities.size == 0:
        # For individual alloy scenarios, filter to only include product_list alloys
        eol_scrap_df = all_eolscrap.copy()
        
        # Filter to only include alloys from product_list
        product_list_alloys_in_eol = [alloy for alloy in product_list if alloy in eol_scrap_df.index]
        eol_scrap_df = eol_scrap_df.reindex(product_list_alloys_in_eol)
        
        # print(f"Filtered individual EOL streams to {len(eol_scrap_df)} alloys (from product_list)")
        
        eol_scrap_df.index = eol_scrap_df.index + ' EOL scrap'
        eol_scrap_df.index.name = 'EOL scrap streams'
        # Find compositions of forming scrap streams in compositions_data by creating a mask for each all forming scrap alloys that appear in list
        mask = compositions_data.index.str.endswith('midrange') & compositions_data.index.map(
            lambda idx: any(alloy in idx for alloy in product_list_alloys_in_eol)
        )
        eol_scrap_comps = compositions_data.loc[mask]
        eol_scrap_comps.index = eol_scrap_comps.index.str.replace('midrange', 'EOL scrap')
        eol_scrap_comps = eol_scrap_comps.fillna(0)
        # print("EOL scrap quantities before applying separation accuracy:\n", eol_scrap_df)
        # Apply separation accuracy for individual stream scenarios
        if "93% accuracy" in eol_mix_scenario:
            print("Applying 93% separation accuracy to individual EOL scrap streams")
            eol_scrap_df, eol_scrap_comps = apply_separation_accuracy(eol_scrap_df, eol_scrap_comps, product_list, 0.93, compositions_data, eol_mix_scenario=eol_mix_scenario)
            # print("EOL scrap quantities after applying separation accuracy:\n", eol_scrap_df)
        elif "100% accuracy" in eol_mix_scenario:
            print("Applying 100% separation accuracy to individual EOL scrap streams")
            eol_scrap_df, eol_scrap_comps = apply_separation_accuracy(eol_scrap_df, eol_scrap_comps, product_list, 1.0, compositions_data, eol_mix_scenario=eol_mix_scenario)
            # print("EOL scrap quantities after applying separation accuracy:\n", eol_scrap_df)
        elif "88% accuracy" in eol_mix_scenario:
            print("Applying 88% separation accuracy to individual EOL scrap streams")
            eol_scrap_df, eol_scrap_comps = apply_separation_accuracy(eol_scrap_df, eol_scrap_comps, product_list, 0.88, compositions_data, eol_mix_scenario=eol_mix_scenario)
            # print("EOL scrap quantities after applying separation accuracy:\n", eol_scrap_df)
    else:
        # For grouped scenarios, use mixed stream data
        if "93% accuracy" in eol_mix_scenario:
            print("Applying 93% separation accuracy to EOL scrap streams")
            separation_acc = 0.93
            eol_scrap_df, eol_scrap_comps = apply_separation_accuracy(
                None, None, product_list, separation_acc, compositions_data,
                mixed_eol_quantities=mixed_eol_quantities,
                mixed_eol_comps=mixed_eol_comps,
                mixed_eol_labels=mixed_eol_labels,
                eol_to_mix=eol_to_mix,
                eol_mix_scenario=eol_mix_scenario
            )
            # print("EOL scrap quantities after applying separation accuracy:\n", eol_scrap_df)
        elif "100% accuracy" in eol_mix_scenario:
            print("Applying 100% separation accuracy to EOL scrap streams")
            separation_acc = 1.0
            eol_scrap_df, eol_scrap_comps = apply_separation_accuracy(
                None, None, product_list, separation_acc, compositions_data,
                mixed_eol_quantities=mixed_eol_quantities,
                mixed_eol_comps=mixed_eol_comps,
                mixed_eol_labels=mixed_eol_labels,
                eol_to_mix=eol_to_mix,
                eol_mix_scenario=eol_mix_scenario
            )
            # print("EOL scrap quantities after applying separation accuracy:\n", eol_scrap_df)
        elif "88% accuracy" in eol_mix_scenario:
            print("Applying 88% separation accuracy to EOL scrap streams")
            separation_acc = 0.88
            eol_scrap_df, eol_scrap_comps = apply_separation_accuracy(
                None, None, product_list, separation_acc, compositions_data,
                mixed_eol_quantities=mixed_eol_quantities,
                mixed_eol_comps=mixed_eol_comps,
                mixed_eol_labels=mixed_eol_labels,
                eol_to_mix=eol_to_mix,
                eol_mix_scenario=eol_mix_scenario
            )
            # print("EOL scrap quantities after applying separation accuracy:\n", eol_scrap_df)
        else:
            # Regular mixed stream scenarios (baseline EOL, no contamination, etc.)
            eol_scrap_df = pd.Series(mixed_eol_quantities, index=pd.Index(mixed_eol_labels, name='EOL scrap streams'), name=year)
            eol_scrap_comps = pd.DataFrame(mixed_eol_comps, index=mixed_eol_labels, columns=compositions_data.columns)

    compositions_data = pd.concat([compositions_data, forming_scrap_comps, fabrication_scrap_comps, eol_scrap_comps])
    # print(eol_scrap_comps)
    # print(compositions_data)
    # exit()
    
    # Combine all scrap stream values into a single scrap array
    # supply = np.concatenate([forming_scrap_df.values.flatten(),
    #                          fabrication_scrap_df.values.flatten(),
    #                          eol_scrap_df.values.flatten()])

    supply_df = pd.concat([forming_scrap_df, fabrication_scrap_df, eol_scrap_df])

    supply = supply_df.to_numpy()
    
    # Track where EOL scrap starts in the supply array (for emissions calculation)
    num_forming_streams = len(forming_scrap_df)
    num_fabrication_streams = len(fabrication_scrap_df)
    eol_scrap_start_index = num_forming_streams + num_fabrication_streams

    # print(supply_df)
    # print(supply)
    # exit()

    # print(compositions_data)
    # Calculate total number of scrap streams
    num_scrap = len(supply)
    # print("Number of scrap streams before separation: ", num_scrap)

    if separation_data.shape[0] > 0:
        # Perform fractional crystallization separation on EOL scrap streams
        sep_result = fc_separate(
            eol_scrap_comps=eol_scrap_comps,
            separation_data=separation_data,
            elements_list=elements_list,
            num_scrap=num_scrap,
            eol_scrap_start_index=eol_scrap_start_index,
            fc_beta=fc_beta,
            fc_sample_frequency=fc_sample_frequency,
            tcpython_output_dir="TC Python/TCPython Outputs",
            scenario_label=label,
            scenario_year=year
        )
        
        num_sep = sep_result["num_sep"]
        SS_comp = sep_result["separated_comps_df"]
        fractions = sep_result["fractions"]
        nonsep_index = sep_result["nonsep_index"]
        scrapsep_index = sep_result["scrapsep_index"]
        sep_structure = sep_result["sep_structure"]
        sep_metadata = sep_result["sep_metadata"]
        
        print(f"\n Fractional crystallization completed:")
        print(f"  Number of separated streams: {num_sep}")
        print(f"  Total scrap sources: {sep_result['scrap_source']}")
        print(f"  Separation success: {sep_result['separation_success']}")
    else:
        nonsep_index = np.arange(num_scrap)
        num_sep = 0
        fractions = np.array([])
        SS_comp = pd.DataFrame()
        scrapsep_index = np.array([])
        sep_structure = {}
        sep_metadata = []
    
    # Total number of scrap sources (including separated streams)
    scrap_source = num_scrap + num_sep

    # Generate 2d array containing compositions of all scrap streams
    scrap_comp_df = pd.concat(
        [forming_scrap_comps, fabrication_scrap_comps, eol_scrap_comps],
        axis=0
    )

    if SS_comp.size > 0:
        scrap_comp_df = pd.concat([scrap_comp_df, SS_comp], axis=0)

    # print(scrap_comp_df)
    # quit()
    
    # ********** TESTING: Override compositions for LIBS fixed comps scenario **********
    # Uncomment the block below to override Twitch-5xxx-PC1 and Twitch-6xxx-PC1 compositions
    if "LIBS fixed comps" in scenario:
        # Override Twitch-5xxx-PC1 composition
        if "Twitch-5xxx-PC1" in scrap_comp_df.index:
            scrap_comp_df.loc["Twitch-5xxx-PC1", "Si"] = 0.86
            scrap_comp_df.loc["Twitch-5xxx-PC1", "Fe"] = 0.365
            scrap_comp_df.loc["Twitch-5xxx-PC1", "Cu"] = 0.255
            scrap_comp_df.loc["Twitch-5xxx-PC1", "Mn"] = 0.175
            scrap_comp_df.loc["Twitch-5xxx-PC1", "Mg"] = 2.7
            scrap_comp_df.loc["Twitch-5xxx-PC1", "Zn"] = 0.15
            print("TESTING: Overrode Twitch-5xxx-PC1 composition for LIBS fixed comps scenario")
        
        # Override Twitch-6xxx-PC1 composition
        if "Twitch-6xxx-PC1" in scrap_comp_df.index:
            scrap_comp_df.loc["Twitch-6xxx-PC1", "Si"] = 0.69
            scrap_comp_df.loc["Twitch-6xxx-PC1", "Fe"] = 0.31
            scrap_comp_df.loc["Twitch-6xxx-PC1", "Cu"] = 0.34
            scrap_comp_df.loc["Twitch-6xxx-PC1", "Mn"] = 0.175
            scrap_comp_df.loc["Twitch-6xxx-PC1", "Mg"] = 0.545
            scrap_comp_df.loc["Twitch-6xxx-PC1", "Zn"] = 0.06
            print("TESTING: Overrode Twitch-6xxx-PC1 composition for LIBS fixed comps scenario")
    # ********** END TESTING BLOCK **********

    # # ********** TESTING: Override Twitch compositions for testing **********
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Si"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Fe"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Cu"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Mn"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Mg"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Zn"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Cr"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Ni"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Ti"] = 0
    # print("TESTING: Overrode Twitch compositions for testing")
    # # ********** END TESTING BLOCK **********
    
    # # ********** TESTING: Override Twitch compositions to Kelly for testing **********
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Si"] = 5.1
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Fe"] = 0.6
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Cu"] = 1.6
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Mn"] = 0.3
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Mg"] = 1.9
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Zn"] = 1.0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Cr"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Ni"] = 0
    # scrap_comp_df.loc[scrap_comp_df.index.str.contains("Twitch"), "Ti"] = 0
    # print("TESTING: Overrode Twitch compositions for testing")
    # # ********** END TESTING BLOCK **********
    
    scrap_comp = scrap_comp_df.to_numpy()
    
    # Temporary override: modify the last sublist in scrap_comp
    # scrap_comp[-1] = [5.1, 0.6, 1.6, 0.3, 1.9]  # Uncomment and modify as needed

    # Extract composition bounds for each product
    compositions_lower = []
    compositions_upper = []
    for i in product_list:
        # Extract the composition bounds for the product
        compositions_lower.append(compositions_data.loc[compositions_data.index.str.endswith('lower') & compositions_data.index.str.startswith(i)])
        compositions_upper.append(compositions_data.loc[compositions_data.index.str.endswith('upper') & compositions_data.index.str.startswith(i)])
    comp_lower = pd.concat(compositions_lower).to_numpy()
    comp_upper = pd.concat(compositions_upper).to_numpy()

    # Extract compositions for primary inputs
    prim_al_comp_df = compositions_data.loc[compositions_data.index.str.contains('Primary') & compositions_data.index.str.contains(scenario_row["prim_comp"].values[0])]

    # Filter for primary alloying elements
    prim_alloying_comps_df = compositions_data.loc[compositions_data.index.str.contains('Primary') & compositions_data.index.str.contains('|'.join(elements_list), regex=True)]

    # Combine primary aluminum composition with primary alloying compositions
    prim_comps_df = pd.concat([prim_al_comp_df, prim_alloying_comps_df])
    prim_comp = prim_comps_df.to_numpy()

    # Find Twitch composition in new compositions dataframe
    # twitch_comp = compositions_data.loc[compositions_data.index.str.contains('Twitch')]
    # print("Twitch composition:\n", twitch_comp)

    # print("forming_scrap_comps:\n", forming_scrap_comps)
    # print("fabrication_scrap_comps:\n", fabrication_scrap_comps)
    # print("eol_scrap_comps:\n", eol_scrap_comps)
    # print("comp_lower:\n", comp_lower)
    # print("comp_upper:\n", comp_upper)
    # print("elements_list:\n", elements_list)
    # print("prim_comps_df:\n", prim_comps_df)
    # print("prim_comp:\n", prim_comp)
    # print("scrap_comp:\n", scrap_comp)
    # quit()

    # PC_comps = compositions_data.loc[compositions_data.index.str.contains('PC') | compositions_data.index.str.contains('EOL')]
    # print("PC composition:\n", PC_comps)

    # print("PC scrap values:\n", eol_scrap_df)

    # UBC_PC_comps = compositions_data.loc[compositions_data.index.str.contains('Cont') & (compositions_data.index.str.contains('PC') | compositions_data.index.str.contains('EOL'))]
    # UBC_PC_quants = eol_scrap_df.loc[eol_scrap_df.index.str.contains('Cont') & eol_scrap_df.index.str.contains('EOL')]

    # print("UBC PC composition:\n", UBC_PC_comps)
    # print("UBC PC quantities:\n", UBC_PC_quants)

    print("Input values generated.")

    input_dict = {
        "num_products": num_products,
        "num_elements": num_elements,
        "product_list": product_list,
        "elements_list": elements_list,
        "scrap_source": scrap_source,
        "num_scrap": num_scrap,
        "scrapsep_index": scrapsep_index,
        "num_sep": num_sep,
        "supply": supply,
        "nonsep_index": nonsep_index,
        "furnace_yield": furnace_yield,
        "demand": demand,
        "fractions": fractions,
        "prim_comp": prim_comp,
        "prim_comp_df": prim_comps_df,
        "comp_lower": comp_lower,
        "comp_upper": comp_upper,
        "scrap_comp": scrap_comp,
        "scrap_comp_df": scrap_comp_df,
        "alpha_furnace": alpha_furnace,
        "emissions_data_frozen": emissions_data_frozen,
        "emissions_data_moderate": emissions_data_moderate,
        "emissions_data_aggressive": emissions_data_aggressive,
        "forming_scrap_df": forming_scrap_df,
        "forming_scrap_comps": forming_scrap_comps,
        "fabrication_scrap_df": fabrication_scrap_df,
        "fabrication_scrap_comps": fabrication_scrap_comps,
        "eol_scrap_df": eol_scrap_df,
        "eol_scrap_comps": eol_scrap_comps,
        "mix_forming_fraction": mix_forming_fraction,
        "mix_fabrication_fraction": mix_fabrication_fraction,
        "mix_eol_fraction": mix_eol_fraction,
        "eol_scrap_start_index": eol_scrap_start_index,
        "sep_structure": sep_structure,
        "sep_metadata": sep_metadata,
        "fc_beta": fc_beta,
        "fc_sample_frequency": fc_sample_frequency,
        "loaded_data": loaded_data
    }

    return input_dict

def build_mix_list(product_list, mix_scenario, all_scrap_list=None):
    """Function that builds a list of mixed streams
    
    Args:
        product_list: List of products to be optimized (from demand data)
        mix_scenario: Scenario for mixing scrap streams
        all_scrap_list: Complete list of all scrap streams from supply_data (optional, defaults to product_list)
    
    Returns:
        List of dictionaries defining mixed streams, each with 'alloys' and 'label' keys
    """
    # If all_scrap_list not provided, use product_list (maintains backward compatibility)
    if all_scrap_list is None:
        all_scrap_list = product_list
    
    # Separate list of ALL scrap streams into different sectors and shapes
    # This ensures all scrap goes through mixing, not just product_list items
    building_sheet = [a for a in all_scrap_list if 'B&C Sheet' in a]
    building_6xxx_extrusion = [a for a in all_scrap_list if 'B&C Extrusion' in a and '6xxx' in a]
    building_non6xxx_extrusion = [a for a in all_scrap_list if 'B&C Extrusion' in a and '6xxx' not in a]
    building_forgings = [a for a in all_scrap_list if 'B&C Forgings' in a]
    building_castings = [a for a in all_scrap_list if 'B&C Castings' in a]
    
    Ford_lowMg = [a for a in all_scrap_list if 'Auto Sheet' in a and 'Ford' in a and 'Low Mg' in a]
    Ford_highMg = [a for a in all_scrap_list if 'Auto Sheet' in a and 'Ford' in a and 'High Mg' in a]
    Ford_lowCu = [a for a in all_scrap_list if 'Auto Sheet' in a and 'Ford' in a and 'Low Cu' in a]
    Ford_highCu = [a for a in all_scrap_list if 'Auto Sheet' in a and 'Ford' in a and 'High Cu' in a]
    Ford_HRC_5xxx = [a for a in all_scrap_list if 'Auto Sheet' in a and 'Ford' in a and '5xxx' in a and 'HRC' in a]
    Ford_HRC_6xxx = [a for a in all_scrap_list if 'Auto Sheet' in a and 'Ford' in a and '6xxx' in a and 'HRC' in a]
    Ford_other_sheet = [a for a in all_scrap_list if 'Auto Sheet' in a and 'Ford' in a and 'Low Mg' not in a and 'High Mg' not in a and 'Low Cu' not in a and 'High Cu' not in a and 'HRC' not in a]
    Ford_extrusion = [a for a in all_scrap_list if 'Auto Extrusion' in a and 'Ford' in a]
    Ford_castings = [a for a in all_scrap_list if 'Auto Castings' in a and 'Ford' in a]
    Ford_nonA356_castings = [a for a in all_scrap_list if 'Auto Castings' in a and 'Ford' in a and 'A356' not in a]
    nonFord_ABS = [a for a in all_scrap_list if 'Auto Sheet' in a and ('5xxx' in a or '6xxx' in a) and 'Ford' not in a]
    nonFord_auto_nonABS_sheet = [a for a in all_scrap_list if 'Auto Sheet' in a and '5xxx' not in a and '6xxx' not in a and 'Ford' not in a]
    auto_sheet = [a for a in all_scrap_list if 'Auto Sheet' in a]
    auto_extrusion = [a for a in all_scrap_list if 'Auto Extrusion' in a]
    nonFord_auto_extrusion = [a for a in all_scrap_list if 'Auto Extrusion' in a and 'Ford' not in a]
    auto_forgings = [a for a in all_scrap_list if 'Auto Forgings' in a]
    auto_castings = [a for a in all_scrap_list if 'Auto Castings' in a]
    nonFord_auto_castings = [a for a in all_scrap_list if 'Auto Castings' in a and 'Ford' not in a]
    auto_A356_castings = [a for a in all_scrap_list if 'Auto Castings' in a and 'A356' in a]
    auto_nonA356_castings = [a for a in all_scrap_list if 'Auto Castings' in a and 'A356' not in a]
    nonFord_auto_A356_castings = [a for a in all_scrap_list if 'Auto Castings' in a and 'A356' in a and 'Ford' not in a]
    nonFord_auto_nonA356_castings = [a for a in all_scrap_list if 'Auto Castings' in a and 'A356' not in a and 'Ford' not in a]

    transport_sheet = [a for a in all_scrap_list if 'Transp. Sheet' in a]
    transport_extrusion = [a for a in all_scrap_list if 'Transp. Extrusion' in a]
    transport_forgings = [a for a in all_scrap_list if 'Transp. Forgings' in a]
    transport_castings = [a for a in all_scrap_list if 'Transp. Castings' in a]
    transport_aero = [a for a in all_scrap_list if 'Transp. ' in a and ('2xxx' in a or '7xxx' in a)]
    transport_nonaero = [a for a in all_scrap_list if 'Transp. ' in a and '2xxx' not in a and '7xxx' not in a]

    consumer_sheet = [a for a in all_scrap_list if 'Cons. Dur. Sheet' in a]
    consumer_extrusion = [a for a in all_scrap_list if 'Cons. Dur. Extrusion' in a]
    consumer_forgings = [a for a in all_scrap_list if 'Cons. Dur. Forgings' in a]
    consumer_castings = [a for a in all_scrap_list if 'Cons. Dur. Castings' in a]

    electrical_sheet = [a for a in all_scrap_list if 'Electrical Sheet' in a]
    electrical_1xxx_wire = [a for a in all_scrap_list if 'Electrical Extrusion' in a and '1xxx' in a]
    electrical_non1xxx_extrusion = [a for a in all_scrap_list if 'Electrical Extrusion' in a and '1xxx' not in a]
    electrical_forgings = [a for a in all_scrap_list if 'Electrical Forgings' in a]
    electrical_castings = [a for a in all_scrap_list if 'Electrical Castings' in a]

    machinery_sheet = [a for a in all_scrap_list if 'M&E Sheet' in a]
    machinery_extrusion = [a for a in all_scrap_list if 'M&E Extrusion' in a]
    machinery_forgings = [a for a in all_scrap_list if 'M&E Forgings' in a]
    machinery_castings = [a for a in all_scrap_list if 'M&E Castings' in a]

    container_3xxx_body_sheet = [a for a in all_scrap_list if 'Cont. & Pack. Sheet' in a and '3xxx' in a]
    container_5xxx_lid_sheet = [a for a in all_scrap_list if 'Cont. & Pack. Sheet' in a and '5xxx' in a]
    container_noncan_sheet = [a for a in all_scrap_list if 'Cont. & Pack. Sheet' in a and '3xxx' not in a and '5xxx' not in a]
    container_extrusion = [a for a in all_scrap_list if 'Cont. & Pack. Extrusion' in a]
    container_forgings = [a for a in all_scrap_list if 'Cont. & Pack. Forgings' in a]
    container_castings = [a for a in all_scrap_list if 'Cont. & Pack. Castings' in a]

    other_sheet = [a for a in all_scrap_list if 'Other Sheet' in a]
    other_extrusion = [a for a in all_scrap_list if 'Other Extrusion' in a]
    other_forgings = [a for a in all_scrap_list if 'Other Forgings' in a]
    other_castings = [a for a in all_scrap_list if 'Other Castings' in a]

    # Pre-define family-grouped variables for separation scenarios
    # BC-Other family groups
    bc_other_alloys = building_sheet + building_non6xxx_extrusion + building_forgings + building_castings
    bc_1xxx = [a for a in bc_other_alloys if '1xxx' in a]
    bc_2xxx = [a for a in bc_other_alloys if '2xxx' in a]
    bc_3xxx = [a for a in bc_other_alloys if '3xxx' in a]
    bc_4xxx = [a for a in bc_other_alloys if '4xxx' in a]
    bc_5xxx = [a for a in bc_other_alloys if '5xxx' in a]
    bc_6xxx = [a for a in bc_other_alloys if '6xxx' in a]
    bc_7xxx = [a for a in bc_other_alloys if '7xxx' in a]
    bc_8xxx = [a for a in bc_other_alloys if '8xxx' in a]
    bc_castings = [a for a in bc_other_alloys if 'Castings' in a]

    # Twitch family groups (includes Ford alloys in their respective families)
    twitch_all_alloys = (auto_sheet + auto_extrusion + auto_forgings + auto_nonA356_castings + 
                        consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings)
    twitch_1xxx = [a for a in twitch_all_alloys if '1xxx' in a]
    twitch_2xxx = [a for a in twitch_all_alloys if '2xxx' in a]
    twitch_3xxx = [a for a in twitch_all_alloys if '3xxx' in a]
    twitch_4xxx = [a for a in twitch_all_alloys if '4xxx' in a]
    twitch_5xxx = [a for a in twitch_all_alloys if '5xxx' in a] + Ford_lowMg + Ford_highMg
    twitch_6xxx = [a for a in twitch_all_alloys if '6xxx' in a] + Ford_lowCu + Ford_highCu
    twitch_7xxx = [a for a in twitch_all_alloys if '7xxx' in a]
    twitch_8xxx = [a for a in twitch_all_alloys if '8xxx' in a]
    twitch_castings = [a for a in twitch_all_alloys if 'Castings' in a]

    # Transport aero family groups
    transport_aero_1xxx = [a for a in transport_aero if '1xxx' in a]
    transport_aero_2xxx = [a for a in transport_aero if '2xxx' in a]
    transport_aero_3xxx = [a for a in transport_aero if '3xxx' in a]
    transport_aero_4xxx = [a for a in transport_aero if '4xxx' in a]
    transport_aero_5xxx = [a for a in transport_aero if '5xxx' in a]
    transport_aero_6xxx = [a for a in transport_aero if '6xxx' in a]
    transport_aero_7xxx = [a for a in transport_aero if '7xxx' in a]
    transport_aero_8xxx = [a for a in transport_aero if '8xxx' in a]
    transport_aero_castings = [a for a in transport_aero if 'Castings' in a]

    # Transport non-aero family groups
    transport_nonaero_1xxx = [a for a in transport_nonaero if '1xxx' in a]
    transport_nonaero_2xxx = [a for a in transport_nonaero if '2xxx' in a]
    transport_nonaero_3xxx = [a for a in transport_nonaero if '3xxx' in a]
    transport_nonaero_4xxx = [a for a in transport_nonaero if '4xxx' in a]
    transport_nonaero_5xxx = [a for a in transport_nonaero if '5xxx' in a]
    transport_nonaero_6xxx = [a for a in transport_nonaero if '6xxx' in a]
    transport_nonaero_7xxx = [a for a in transport_nonaero if '7xxx' in a]
    transport_nonaero_8xxx = [a for a in transport_nonaero if '8xxx' in a]
    transport_nonaero_castings = [a for a in transport_nonaero if 'Castings' in a]

    # Electrical non-1xxx family groups
    electrical_non1xxx_extrusion_all = electrical_non1xxx_extrusion
    electrical_nonextrusions_all = electrical_sheet + electrical_forgings + electrical_castings
    electrical_1xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '1xxx' in a]
    electrical_2xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '2xxx' in a]
    electrical_3xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '3xxx' in a]
    electrical_4xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '4xxx' in a]
    electrical_5xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '5xxx' in a]
    electrical_6xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '6xxx' in a]
    electrical_7xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '7xxx' in a]
    electrical_8xxx_extrusions = [a for a in electrical_non1xxx_extrusion_all if '8xxx' in a]
    electrical_1xxx_other = [a for a in electrical_nonextrusions_all if '1xxx' in a]
    electrical_2xxx_other = [a for a in electrical_nonextrusions_all if '2xxx' in a]
    electrical_3xxx_other = [a for a in electrical_nonextrusions_all if '3xxx' in a]
    electrical_4xxx_other = [a for a in electrical_nonextrusions_all if '4xxx' in a]
    electrical_5xxx_other = [a for a in electrical_nonextrusions_all if '5xxx' in a]
    electrical_6xxx_other = [a for a in electrical_nonextrusions_all if '6xxx' in a]
    electrical_7xxx_other = [a for a in electrical_nonextrusions_all if '7xxx' in a]
    electrical_8xxx_other = [a for a in electrical_nonextrusions_all if '8xxx' in a]
    electrical_castings_grp = [a for a in electrical_nonextrusions_all if 'Castings' in a]


    # Machinery family groups
    machinery_all = machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings
    machinery_1xxx = [a for a in machinery_all if '1xxx' in a]
    machinery_2xxx = [a for a in machinery_all if '2xxx' in a]
    machinery_3xxx = [a for a in machinery_all if '3xxx' in a]
    machinery_4xxx = [a for a in machinery_all if '4xxx' in a]
    machinery_5xxx = [a for a in machinery_all if '5xxx' in a]
    machinery_6xxx = [a for a in machinery_all if '6xxx' in a]
    machinery_7xxx = [a for a in machinery_all if '7xxx' in a]
    machinery_8xxx = [a for a in machinery_all if '8xxx' in a]
    machinery_castings_grp = [a for a in machinery_all if 'Castings' in a]

    # Container other family groups
    container_other_all = container_noncan_sheet + container_extrusion + container_forgings + container_castings
    container_1xxx = [a for a in container_other_all if '1xxx' in a]
    container_2xxx = [a for a in container_other_all if '2xxx' in a]
    container_3xxx_other = [a for a in container_other_all if '3xxx' in a]
    container_4xxx = [a for a in container_other_all if '4xxx' in a]
    container_5xxx_other = [a for a in container_other_all if '5xxx' in a]
    container_6xxx = [a for a in container_other_all if '6xxx' in a]
    container_7xxx = [a for a in container_other_all if '7xxx' in a]
    container_8xxx = [a for a in container_other_all if '8xxx' in a]
    container_castings_grp = [a for a in container_other_all if 'Castings' in a]

    # Other family groups
    other_all = other_sheet + other_extrusion + other_forgings + other_castings
    other_1xxx = [a for a in other_all if '1xxx' in a]
    other_2xxx = [a for a in other_all if '2xxx' in a]
    other_3xxx = [a for a in other_all if '3xxx' in a]
    other_4xxx = [a for a in other_all if '4xxx' in a]
    other_5xxx = [a for a in other_all if '5xxx' in a]
    other_6xxx = [a for a in other_all if '6xxx' in a]
    other_7xxx = [a for a in other_all if '7xxx' in a]
    other_8xxx = [a for a in other_all if '8xxx' in a]
    other_castings_grp = [a for a in other_all if 'Castings' in a]

    # Build list of mixed streams based on mixing scenario
    # This block is activated for forming scrap mixing scenarios
    # As more forming scrap mixing scenarios are added, add definitions here
    if mix_scenario == "Baseline forming":
        to_mix = []
    else:
        pass

    # This block is activated for fabrication scrap mixing scenarios
    # As more fabrication scrap mixing scenarios are added, add definitions here
    if mix_scenario == "Baseline fabrication":
        to_mix = []
        # Each entry in to_mix is a dict that contains streams to be mixed and their associated labels
        streams = [
            {
                "alloys": building_6xxx_extrusion + building_sheet + building_non6xxx_extrusion + building_forgings + building_castings,
                "label": "BC-Fab1"
            },
            {
                "alloys": Ford_lowMg,
                "label": "T-LDV-Fab-LowMg"
            },
            {
                "alloys": Ford_highMg,
                "label": "T-LDV-Fab-HighMg"
            },
            {
                "alloys": Ford_lowCu,
                "label": "T-LDV-Fab-LowCu"
            },
            {
                "alloys": Ford_highCu,
                "label": "T-LDV-Fab-HighCu"
            },
            {
                "alloys": Ford_HRC_5xxx,
                "label": "T-LDV-Fab-FordHRC-5xxx"
            },
            {
                "alloys": Ford_HRC_6xxx,
                "label": "T-LDV-Fab-FordHRC-6xxx"
            },
            {
                "alloys": nonFord_ABS,
                "label": "T-LDV-Fab1"
            },
            {
                "alloys": nonFord_auto_nonABS_sheet,
                "label": "T-LDV-Fab2"
            },
            {
                "alloys": auto_extrusion,
                "label": "T-LDV-Fab3"
            },
            {
                "alloys": auto_forgings,
                "label": "T-LDV-Fab4"
            },
            {
                "alloys": auto_castings,
                "label": "T-LDV-Fab5"
            },
            {
                "alloys": transport_sheet,
                "label": "T-Other-Fab1"
            },
            {
                "alloys": transport_extrusion,
                "label": "T-Other-Fab2"
            },
            {
                "alloys": transport_forgings,
                "label": "T-Other-Fab3"
            },
            {
                "alloys": transport_castings,
                "label": "T-Other-Fab4"
            },
            {
                "alloys": consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings,
                "label": "CD-Fab1"
            },
            {
                "alloys": electrical_1xxx_wire,
                "label": "E-Fab1"
            },
            {
                "alloys": electrical_non1xxx_extrusion,
                "label": "E-Fab2"
            },
            {
                "alloys": electrical_sheet + electrical_forgings + electrical_castings,
                "label": "E-Fab3"
            },
            {
                "alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings,
                "label": "ME-Fab1"
            },
            {
                "alloys": container_3xxx_body_sheet,
                "label": "CP-Can-Fab1"
            },
            {
                "alloys": container_5xxx_lid_sheet,
                "label": "CP-Can-Fab2"
            },
            {
                "alloys": container_noncan_sheet,
                "label": "CP-Foil-Fab1"
            },
            {
                "alloys": container_extrusion + container_forgings + container_castings,
                "label": "CP-Other-Fab1"
            },
            {
                "alloys": other_sheet + other_extrusion + other_forgings + other_castings,
                "label": "O-Fab1"
            }
        ]
        # Filter out empty streams
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "Separate fabrication":
        to_mix = []
    else:
        pass

    # This block is activated for EOL scrap mixing scenarios
    # Only support the 10 allowed scenarios for eol_mix_scenario
    if mix_scenario == "Baseline PC":
        # Each entry in to_mix is a dict that contains streams to be mixed, their associated labels, and their level of contamination
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "B"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "C"},
            {"alloys": auto_sheet + auto_extrusion + auto_forgings + auto_nonA356_castings + consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings, "label": "Twitch-PC1", "contamination": "C"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "C"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "C"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "B"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "C"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "C"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "C"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "C"}
        ]
        # Filter out empty streams
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "No PC contamination":
        # Same mixing as baseline, but all contamination is "A"
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "A"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "A"},
            {"alloys": auto_sheet + auto_extrusion + auto_forgings + auto_nonA356_castings + consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings, "label": "Twitch-PC1", "contamination": "A"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "A"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "A"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "A"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "A"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "A"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "A"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "A"}
        ]
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "Separate consumer durables":
        # Each entry in to_mix is a dict that contains streams to be mixed, their associated labels, and their level of contamination
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "B"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "C"},
            {"alloys": auto_sheet + auto_extrusion + auto_forgings + auto_nonA356_castings, "label": "Twitch-PC1", "contamination": "C"},
            {"alloys": consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings, "label": "Consumer-Durables-PC1", "contamination": "C"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "C"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "C"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "B"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "C"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "C"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "C"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "C"}
        ]
        # Filter out empty streams
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "Separate consumer durables without contamination":
        # Same mixing as baseline, but all contamination is "A"
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "A"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "A"},
            {"alloys": auto_sheet + auto_extrusion + auto_forgings + auto_nonA356_castings, "label": "Twitch-PC1", "contamination": "A"},
            {"alloys": consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings, "label": "Consumer-Durables-PC1", "contamination": "A"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "A"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "A"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "A"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "A"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "A"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "A"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "A"}
        ]
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "Isolated Ford":
        # Each entry in to_mix is a dict that contains streams to be mixed, their associated labels, and their level of contamination
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "B"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "C"},
            {"alloys": Ford_lowMg + Ford_highMg + Ford_lowCu + Ford_highCu + Ford_other_sheet + Ford_extrusion + Ford_nonA356_castings, "label": "Ford-PC1", "contamination": "C"},
            {"alloys": nonFord_ABS + nonFord_auto_nonABS_sheet + nonFord_auto_extrusion + auto_forgings + nonFord_auto_nonA356_castings + consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings, "label": "Twitch-PC1", "contamination": "C"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "C"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "C"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "B"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "C"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "C"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "C"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "C"}
        ]
        # Filter out empty streams
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "Isolated Ford no contamination":
        # Same mixing as baseline, but all contamination is "A"
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "A"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "A"},
            {"alloys": Ford_lowMg + Ford_highMg + Ford_lowCu + Ford_highCu + Ford_other_sheet + Ford_extrusion + Ford_nonA356_castings, "label": "Ford-PC1", "contamination": "A"},
            {"alloys": nonFord_ABS + nonFord_auto_nonABS_sheet + nonFord_auto_extrusion + auto_forgings + nonFord_auto_nonA356_castings + consumer_sheet + consumer_extrusion + consumer_forgings + consumer_castings, "label": "Twitch-PC1", "contamination": "A"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "A"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "A"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "A"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "A"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "A"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "A"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "A"}
        ]
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "Auto castings separated":
        # Each entry in to_mix is a dict that contains streams to be mixed, their associated labels, and their level of contamination
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "B"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "C"},
            {"alloys": auto_sheet + auto_extrusion + auto_forgings + consumer_sheet + consumer_extrusion + consumer_forgings, "label": "Twitch-PC1", "contamination": "C"},
            {"alloys": auto_nonA356_castings + consumer_castings, "label": "Twitch-NonA356-Castings-PC1", "contamination": "C"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "C"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "C"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "B"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "C"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "C"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "C"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "C"}
        ]
        # Filter out empty streams
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "Auto castings separated and no contamination":
        # Each entry in to_mix is a dict that contains streams to be mixed, their associated labels, and their level of contamination
        streams = [
            {"alloys": building_6xxx_extrusion, "label": "BC-6xxx-Extrusions-PC1", "contamination": "B"},
            {"alloys": building_sheet + building_non6xxx_extrusion + building_forgings + building_castings, "label": "BC-Other-PC1", "contamination": "C"},
            {"alloys": auto_sheet + auto_extrusion + auto_forgings + consumer_sheet + consumer_extrusion + consumer_forgings, "label": "Twitch-PC1", "contamination": "A"},
            {"alloys": auto_nonA356_castings + consumer_castings, "label": "Twitch-NonA356-Castings-PC1", "contamination": "A"},
            {"alloys": auto_A356_castings, "label": "LDV-A356-Castings-PC1", "contamination": "A"},
            {"alloys": transport_aero, "label": "T-Other-PC1", "contamination": "C"},
            {"alloys": transport_nonaero, "label": "T-Other-PC2", "contamination": "C"},
            {"alloys": electrical_1xxx_wire, "label": "E-PC1", "contamination": "A"},
            {"alloys": electrical_non1xxx_extrusion, "label": "E-PC2", "contamination": "B"},
            {"alloys": electrical_sheet + electrical_forgings + electrical_castings, "label": "E-PC3", "contamination": "C"},
            {"alloys": machinery_sheet + machinery_extrusion + machinery_forgings + machinery_castings, "label": "ME-PC1", "contamination": "C"},
            {"alloys": container_3xxx_body_sheet + container_5xxx_lid_sheet, "label": "UBC-PC1", "contamination": "A"},
            {"alloys": container_noncan_sheet + container_extrusion + container_forgings + container_castings, "label": "CP-Other-PC1", "contamination": "C"},
            {"alloys": other_sheet + other_extrusion + other_forgings + other_castings, "label": "Other-PC1", "contamination": "C"}
        ]
        # Filter out empty streams
        to_mix = [stream for stream in streams if stream["alloys"]]
    elif mix_scenario == "93% accuracy PC scrap separation by family" or mix_scenario == "100% accuracy PC scrap separation by family":
        # ...existing code for family separation with contamination...
        # Create grouped streams with alloy family separation within each baseline group
        to_mix = []
        
        # BC-6xxx-Extrusions group - only 6xxx extrusions (no change from baseline)
        if building_6xxx_extrusion:
            to_mix.append({
                "alloys": building_6xxx_extrusion,
                "label": "BC-6xxx-Extrusions-PC1",
                "contamination": "B",
                "separation_group": "BC-6xxx-Extrusions"
            })
        
        # BC-Other group - separate by alloy family
        for family_name, alloys in [
            ("BC-1xxx-PC1", bc_1xxx),
            ("BC-2xxx-PC1", bc_2xxx),
            ("BC-3xxx-PC1", bc_3xxx),
            ("BC-4xxx-PC1", bc_4xxx),
            ("BC-5xxx-PC1", bc_5xxx),
            ("BC-6xxx-PC1", bc_6xxx),
            ("BC-7xxx-PC1", bc_7xxx),
            ("BC-8xxx-PC1", bc_8xxx),
            ("BC-Castings-PC1", bc_castings)
        ]:
            if alloys:
                to_mix.append({
                    "alloys": alloys,
                    "label": family_name,
                    "contamination": "C",
                    "separation_group": "BC-Other"
                })
        
        # Twitch group - separate by alloy family (with Ford handling)
        for family_name, alloys in [
            ("Twitch-1xxx-PC1", twitch_1xxx),
            ("Twitch-2xxx-PC1", twitch_2xxx),
            ("Twitch-3xxx-PC1", twitch_3xxx),
            ("Twitch-4xxx-PC1", twitch_4xxx),
            ("Twitch-5xxx-PC1", twitch_5xxx),
            ("Twitch-6xxx-PC1", twitch_6xxx),
            ("Twitch-7xxx-PC1", twitch_7xxx),
            ("Twitch-8xxx-PC1", twitch_8xxx),
            ("Twitch-Castings-PC1", twitch_castings)
        ]:
            if alloys:
                to_mix.append({
                    "alloys": alloys,
                    "label": family_name,
                    "contamination": "C",
                    "separation_group": "Twitch"
                })
        
        # A356 Castings group (unchanged)
        if auto_A356_castings:
            to_mix.append({
                "alloys": auto_A356_castings,
                "label": "LDV-A356-Castings-PC1",
                "contamination": "A",
                "separation_group": "LDV-A356-Castings"
            })
        
        # Transport aero group - separate by alloy family
        if transport_aero:
            for family_name, alloys in [
                ("T-Aero-1xxx-PC1", transport_aero_1xxx),
                ("T-Aero-2xxx-PC1", transport_aero_2xxx),
                ("T-Aero-3xxx-PC1", transport_aero_3xxx),
                ("T-Aero-4xxx-PC1", transport_aero_4xxx),
                ("T-Aero-5xxx-PC1", transport_aero_5xxx),
                ("T-Aero-6xxx-PC1", transport_aero_6xxx),
                ("T-Aero-7xxx-PC1", transport_aero_7xxx),
                ("T-Aero-8xxx-PC1", transport_aero_8xxx),
                ("T-Aero-Castings-PC1", transport_aero_castings)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "C",
                        "separation_group": "T-Aero"
                    })
        
        # Transport non-aero group - separate by alloy family
        if transport_nonaero:
            for family_name, alloys in [
                ("T-Other-1xxx-PC1", transport_nonaero_1xxx),
                ("T-Other-2xxx-PC1", transport_nonaero_2xxx),
                ("T-Other-3xxx-PC1", transport_nonaero_3xxx),
                ("T-Other-4xxx-PC1", transport_nonaero_4xxx),
                ("T-Other-5xxx-PC1", transport_nonaero_5xxx),
                ("T-Other-6xxx-PC1", transport_nonaero_6xxx),
                ("T-Other-7xxx-PC1", transport_nonaero_7xxx),
                ("T-Other-8xxx-PC1", transport_nonaero_8xxx),
                ("T-Other-Castings-PC1", transport_nonaero_castings)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "C",
                        "separation_group": "T-Other"
                    })
        
        # Electrical groups - separate by alloy family
        if electrical_1xxx_wire:
            to_mix.append({
                "alloys": electrical_1xxx_wire,
                "label": "E-1xxx-wire-PC1",
                "contamination": "A",
                "separation_group": "E-1xxx"
            })
        
        # Group non-1xxx electrical extrusions by family
        if electrical_non1xxx_extrusion_all:
            for family_name, alloys in [
                ("E-1xxx-extrusions-PC1", electrical_1xxx_extrusions),
                ("E-2xxx-extrusions-PC1", electrical_2xxx_extrusions),
                ("E-3xxx-extrusions-PC1", electrical_3xxx_extrusions),
                ("E-4xxx-extrusions-PC1", electrical_4xxx_extrusions),
                ("E-5xxx-extrusions-PC1", electrical_5xxx_extrusions),
                ("E-6xxx-extrusions-PC1", electrical_6xxx_extrusions),
                ("E-7xxx-extrusions-PC1", electrical_7xxx_extrusions),
                ("E-8xxx-extrusions-PC1", electrical_8xxx_extrusions)
            ]:
                if alloys:
                    contamination = "B"
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": contamination,
                        "separation_group": "E-Non1xxx-extrusions"
                    })

        # print(to_mix)
        # exit()

        # Group electrical non-extrusions by family
        if electrical_nonextrusions_all:
            for family_name, alloys in [
                ("E-1xxx-PC1", electrical_1xxx_other),
                ("E-2xxx-PC1", electrical_2xxx_other),
                ("E-3xxx-PC1", electrical_3xxx_other),
                ("E-4xxx-PC1", electrical_4xxx_other),
                ("E-5xxx-PC1", electrical_5xxx_other),
                ("E-6xxx-PC1", electrical_6xxx_other),
                ("E-7xxx-PC1", electrical_7xxx_other),
                ("E-8xxx-PC1", electrical_8xxx_other),
                ("E-Castings-PC1", electrical_castings_grp)
            ]:
                if alloys:
                    contamination = "C"
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": contamination,
                        "separation_group": "E-Other"
                    })

        # print(to_mix)
        # exit()

        # Machinery group - separate by alloy family
        if machinery_all:
            for family_name, alloys in [
                ("ME-1xxx-PC1", machinery_1xxx),
                ("ME-2xxx-PC1", machinery_2xxx),
                ("ME-3xxx-PC1", machinery_3xxx),
                ("ME-4xxx-PC1", machinery_4xxx),
                ("ME-5xxx-PC1", machinery_5xxx),
                ("ME-6xxx-PC1", machinery_6xxx),
                ("ME-7xxx-PC1", machinery_7xxx),
                ("ME-8xxx-PC1", machinery_8xxx),
                ("ME-Castings-PC1", machinery_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "C",
                        "separation_group": "ME"
                    })
        
        # UBC group - separate by alloy family (only 3xxx and 5xxx)
        if container_3xxx_body_sheet:
            to_mix.append({
                "alloys": container_3xxx_body_sheet,
                "label": "UBC-3xxx-PC1",
                "contamination": "A",
                "separation_group": "UBC"
            })
        if container_5xxx_lid_sheet:
            to_mix.append({
                "alloys": container_5xxx_lid_sheet,
                "label": "UBC-5xxx-PC1",
                "contamination": "A",
                "separation_group": "UBC"
            })
        
        # Container other group - separate by alloy family
        if container_other_all:
            for family_name, alloys in [
                ("CP-Other-1xxx-PC1", container_1xxx),
                ("CP-Other-2xxx-PC1", container_2xxx),
                ("CP-Other-3xxx-PC1", container_3xxx_other),
                ("CP-Other-4xxx-PC1", container_4xxx),
                ("CP-Other-5xxx-PC1", container_5xxx_other),
                ("CP-Other-6xxx-PC1", container_6xxx),
                ("CP-Other-7xxx-PC1", container_7xxx),
                ("CP-Other-8xxx-PC1", container_8xxx),
                ("CP-Other-Castings-PC1", container_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "C",
                        "separation_group": "CP-Other"
                    })
        
        # Other group - separate by alloy family
        if other_all:
            for family_name, alloys in [
                ("Other-1xxx-PC1", other_1xxx),
                ("Other-2xxx-PC1", other_2xxx),
                ("Other-3xxx-PC1", other_3xxx),
                ("Other-4xxx-PC1", other_4xxx),
                ("Other-5xxx-PC1", other_5xxx),
                ("Other-6xxx-PC1", other_6xxx),
                ("Other-7xxx-PC1", other_7xxx),
                ("Other-8xxx-PC1", other_8xxx),
                ("Other-Castings-PC1", other_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "C",
                        "separation_group": "Other"
                    })
        
        # Filter out empty streams
        to_mix = [stream for stream in to_mix if stream["alloys"]]
    elif mix_scenario == "93% accuracy PC scrap separation by family and no contamination" or mix_scenario == "100% accuracy PC scrap separation by family and no contamination" or mix_scenario == "88% accuracy PC scrap separation by family and no contamination":
        # Create grouped streams with alloy family separation within each baseline group
        to_mix = []
        
        # BC-6xxx-Extrusions group - only 6xxx extrusions (no change from baseline)
        if building_6xxx_extrusion:
            to_mix.append({
                "alloys": building_6xxx_extrusion,
                "label": "BC-6xxx-Extrusions-PC1",
                "contamination": "A",
                "separation_group": "BC-6xxx-Extrusions"
            })
        
        # BC-Other group - separate by alloy family
        for family_name, alloys in [
            ("BC-1xxx-PC1", bc_1xxx),
            ("BC-2xxx-PC1", bc_2xxx),
            ("BC-3xxx-PC1", bc_3xxx),
            ("BC-4xxx-PC1", bc_4xxx),
            ("BC-5xxx-PC1", bc_5xxx),
            ("BC-6xxx-PC1", bc_6xxx),
            ("BC-7xxx-PC1", bc_7xxx),
            ("BC-8xxx-PC1", bc_8xxx),
            ("BC-Castings-PC1", bc_castings)
        ]:
            if alloys:
                to_mix.append({
                    "alloys": alloys,
                    "label": family_name,
                    "contamination": "A",
                    "separation_group": "BC-Other"
                })
        
        # Twitch group - separate by alloy family (with Ford handling)
        for family_name, alloys in [
            ("Twitch-1xxx-PC1", twitch_1xxx),
            ("Twitch-2xxx-PC1", twitch_2xxx),
            ("Twitch-3xxx-PC1", twitch_3xxx),
            ("Twitch-4xxx-PC1", twitch_4xxx),
            ("Twitch-5xxx-PC1", twitch_5xxx),
            ("Twitch-6xxx-PC1", twitch_6xxx),
            ("Twitch-7xxx-PC1", twitch_7xxx),
            ("Twitch-8xxx-PC1", twitch_8xxx),
            ("Twitch-Castings-PC1", twitch_castings)
        ]:
            if alloys:
                to_mix.append({
                    "alloys": alloys,
                    "label": family_name,
                    "contamination": "A",
                    "separation_group": "Twitch"
                })
        
        # A356 Castings group (unchanged)
        if auto_A356_castings:
            to_mix.append({
                "alloys": auto_A356_castings,
                "label": "LDV-A356-Castings-PC1",
                "contamination": "A",
                "separation_group": "LDV-A356-Castings"
            })
        
        # Transport aero group - separate by alloy family
        if transport_aero:
            for family_name, alloys in [
                ("T-Aero-1xxx-PC1", transport_aero_1xxx),
                ("T-Aero-2xxx-PC1", transport_aero_2xxx),
                ("T-Aero-3xxx-PC1", transport_aero_3xxx),
                ("T-Aero-4xxx-PC1", transport_aero_4xxx),
                ("T-Aero-5xxx-PC1", transport_aero_5xxx),
                ("T-Aero-6xxx-PC1", transport_aero_6xxx),
                ("T-Aero-7xxx-PC1", transport_aero_7xxx),
                ("T-Aero-8xxx-PC1", transport_aero_8xxx),
                ("T-Aero-Castings-PC1", transport_aero_castings)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "T-Aero"
                    })
        
        # Transport non-aero group - separate by alloy family
        if transport_nonaero:
            for family_name, alloys in [
                ("T-Other-1xxx-PC1", transport_nonaero_1xxx),
                ("T-Other-2xxx-PC1", transport_nonaero_2xxx),
                ("T-Other-3xxx-PC1", transport_nonaero_3xxx),
                ("T-Other-4xxx-PC1", transport_nonaero_4xxx),
                ("T-Other-5xxx-PC1", transport_nonaero_5xxx),
                ("T-Other-6xxx-PC1", transport_nonaero_6xxx),
                ("T-Other-7xxx-PC1", transport_nonaero_7xxx),
                ("T-Other-8xxx-PC1", transport_nonaero_8xxx),
                ("T-Other-Castings-PC1", transport_nonaero_castings)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "T-Other"
                    })
        
        # Electrical groups - separate by alloy family
        if electrical_1xxx_wire:
            to_mix.append({
                "alloys": electrical_1xxx_wire,
                "label": "E-1xxx-wire-PC1",
                "contamination": "A",
                "separation_group": "E-1xxx"
            })
        
        # Group non-1xxx electrical extrusions by family
        if electrical_non1xxx_extrusion_all:
            for family_name, alloys in [
                ("E-1xxx-extrusions-PC1", electrical_1xxx_extrusions),
                ("E-2xxx-extrusions-PC1", electrical_2xxx_extrusions),
                ("E-3xxx-extrusions-PC1", electrical_3xxx_extrusions),
                ("E-4xxx-extrusions-PC1", electrical_4xxx_extrusions),
                ("E-5xxx-extrusions-PC1", electrical_5xxx_extrusions),
                ("E-6xxx-extrusions-PC1", electrical_6xxx_extrusions),
                ("E-7xxx-extrusions-PC1", electrical_7xxx_extrusions),
                ("E-8xxx-extrusions-PC1", electrical_8xxx_extrusions)
            ]:
                if alloys:
                    contamination = "A"
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": contamination,
                        "separation_group": "E-Non1xxx-extrusions"
                    })

        # Group electrical non-extrusions by family
        if electrical_nonextrusions_all:
            for family_name, alloys in [
                ("E-1xxx-PC1", electrical_1xxx_other),
                ("E-2xxx-PC1", electrical_2xxx_other),
                ("E-3xxx-PC1", electrical_3xxx_other),
                ("E-4xxx-PC1", electrical_4xxx_other),
                ("E-5xxx-PC1", electrical_5xxx_other),
                ("E-6xxx-PC1", electrical_6xxx_other),
                ("E-7xxx-PC1", electrical_7xxx_other),
                ("E-8xxx-PC1", electrical_8xxx_other),
                ("E-Castings-PC1", electrical_castings_grp)
            ]:
                if alloys:
                    contamination = "A"
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": contamination,
                        "separation_group": "E-Other"
                    })
        
        # Machinery group - separate by alloy family
        if machinery_all:
            for family_name, alloys in [
                ("ME-1xxx-PC1", machinery_1xxx),
                ("ME-2xxx-PC1", machinery_2xxx),
                ("ME-3xxx-PC1", machinery_3xxx),
                ("ME-4xxx-PC1", machinery_4xxx),
                ("ME-5xxx-PC1", machinery_5xxx),
                ("ME-6xxx-PC1", machinery_6xxx),
                ("ME-7xxx-PC1", machinery_7xxx),
                ("ME-8xxx-PC1", machinery_8xxx),
                ("ME-Castings-PC1", machinery_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "ME"
                    })
        
        # UBC group - separate by alloy family (only 3xxx and 5xxx)
        if container_3xxx_body_sheet:
            to_mix.append({
                "alloys": container_3xxx_body_sheet,
                "label": "UBC-3xxx-PC1",
                "contamination": "A",
                "separation_group": "UBC"
            })
        if container_5xxx_lid_sheet:
            to_mix.append({
                "alloys": container_5xxx_lid_sheet,
                "label": "UBC-5xxx-PC1",
                "contamination": "A",
                "separation_group": "UBC"
            })
        
        # Container other group - separate by alloy family
        if container_other_all:
            for family_name, alloys in [
                ("CP-Other-1xxx-PC1", container_1xxx),
                ("CP-Other-2xxx-PC1", container_2xxx),
                ("CP-Other-3xxx-PC1", container_3xxx_other),
                ("CP-Other-4xxx-PC1", container_4xxx),
                ("CP-Other-5xxx-PC1", container_5xxx_other),
                ("CP-Other-6xxx-PC1", container_6xxx),
                ("CP-Other-7xxx-PC1", container_7xxx),
                ("CP-Other-8xxx-PC1", container_8xxx),
                ("CP-Other-Castings-PC1", container_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "CP-Other"
                    })
        
        # Other group - separate by alloy family
        if other_all:
            for family_name, alloys in [
                ("Other-1xxx-PC1", other_1xxx),
                ("Other-2xxx-PC1", other_2xxx),
                ("Other-3xxx-PC1", other_3xxx),
                ("Other-4xxx-PC1", other_4xxx),
                ("Other-5xxx-PC1", other_5xxx),
                ("Other-6xxx-PC1", other_6xxx),
                ("Other-7xxx-PC1", other_7xxx),
                ("Other-8xxx-PC1", other_8xxx),
                ("Other-Castings-PC1", other_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "Other"
                    })
        
        # Filter out empty streams
        to_mix = [stream for stream in to_mix if stream["alloys"]]
    elif mix_scenario == "93% accuracy PC scrap separation by family and mid contamination" or mix_scenario == "100% accuracy PC scrap separation by family and mid contamination":
        # Create grouped streams with alloy family separation within each baseline group
        to_mix = []
        
        # BC-6xxx-Extrusions group - only 6xxx extrusions (no change from baseline)
        if building_6xxx_extrusion:
            to_mix.append({
                "alloys": building_6xxx_extrusion,
                "label": "BC-6xxx-Extrusions-PC1",
                "contamination": "A",
                "separation_group": "BC-6xxx-Extrusions"
            })
        
        # BC-Other group - separate by alloy family
        for family_name, alloys in [
            ("BC-1xxx-PC1", bc_1xxx),
            ("BC-2xxx-PC1", bc_2xxx),
            ("BC-3xxx-PC1", bc_3xxx),
            ("BC-4xxx-PC1", bc_4xxx),
            ("BC-5xxx-PC1", bc_5xxx),
            ("BC-6xxx-PC1", bc_6xxx),
            ("BC-7xxx-PC1", bc_7xxx),
            ("BC-8xxx-PC1", bc_8xxx),
            ("BC-Castings-PC1", bc_castings)
        ]:
            if alloys:
                to_mix.append({
                    "alloys": alloys,
                    "label": family_name,
                    "contamination": "A",
                    "separation_group": "BC-Other"
                })
        
        # Twitch group - separate by alloy family (with Ford handling)
        for family_name, alloys in [
            ("Twitch-1xxx-PC1", twitch_1xxx),
            ("Twitch-2xxx-PC1", twitch_2xxx),
            ("Twitch-3xxx-PC1", twitch_3xxx),
            ("Twitch-4xxx-PC1", twitch_4xxx),
            ("Twitch-5xxx-PC1", twitch_5xxx),
            ("Twitch-6xxx-PC1", twitch_6xxx),
            ("Twitch-7xxx-PC1", twitch_7xxx),
            ("Twitch-8xxx-PC1", twitch_8xxx),
            ("Twitch-Castings-PC1", twitch_castings)
        ]:
            if alloys:
                to_mix.append({
                    "alloys": alloys,
                    "label": family_name,
                    "contamination": "B",
                    "separation_group": "Twitch"
                })
        
        # A356 Castings group (unchanged)
        if auto_A356_castings:
            to_mix.append({
                "alloys": auto_A356_castings,
                "label": "LDV-A356-Castings-PC1",
                "contamination": "A",
                "separation_group": "LDV-A356-Castings"
            })
        
        # Transport aero group - separate by alloy family
        if transport_aero:
            for family_name, alloys in [
                ("T-Aero-1xxx-PC1", transport_aero_1xxx),
                ("T-Aero-2xxx-PC1", transport_aero_2xxx),
                ("T-Aero-3xxx-PC1", transport_aero_3xxx),
                ("T-Aero-4xxx-PC1", transport_aero_4xxx),
                ("T-Aero-5xxx-PC1", transport_aero_5xxx),
                ("T-Aero-6xxx-PC1", transport_aero_6xxx),
                ("T-Aero-7xxx-PC1", transport_aero_7xxx),
                ("T-Aero-8xxx-PC1", transport_aero_8xxx),
                ("T-Aero-Castings-PC1", transport_aero_castings)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "T-Aero"
                    })
        
        # Transport non-aero group - separate by alloy family
        if transport_nonaero:
            for family_name, alloys in [
                ("T-Other-1xxx-PC1", transport_nonaero_1xxx),
                ("T-Other-2xxx-PC1", transport_nonaero_2xxx),
                ("T-Other-3xxx-PC1", transport_nonaero_3xxx),
                ("T-Other-4xxx-PC1", transport_nonaero_4xxx),
                ("T-Other-5xxx-PC1", transport_nonaero_5xxx),
                ("T-Other-6xxx-PC1", transport_nonaero_6xxx),
                ("T-Other-7xxx-PC1", transport_nonaero_7xxx),
                ("T-Other-8xxx-PC1", transport_nonaero_8xxx),
                ("T-Other-Castings-PC1", transport_nonaero_castings)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "T-Other"
                    })
        
        # Electrical groups - separate by alloy family
        if electrical_1xxx_wire:
            to_mix.append({
                "alloys": electrical_1xxx_wire,
                "label": "E-1xxx-wire-PC1",
                "contamination": "A",
                "separation_group": "E-1xxx"
            })
        
        # Group non-1xxx electrical extrusions by family
        if electrical_non1xxx_extrusion_all:
            for family_name, alloys in [
                ("E-1xxx-extrusions-PC1", electrical_1xxx_extrusions),
                ("E-2xxx-extrusions-PC1", electrical_2xxx_extrusions),
                ("E-3xxx-extrusions-PC1", electrical_3xxx_extrusions),
                ("E-4xxx-extrusions-PC1", electrical_4xxx_extrusions),
                ("E-5xxx-extrusions-PC1", electrical_5xxx_extrusions),
                ("E-6xxx-extrusions-PC1", electrical_6xxx_extrusions),
                ("E-7xxx-extrusions-PC1", electrical_7xxx_extrusions),
                ("E-8xxx-extrusions-PC1", electrical_8xxx_extrusions)
            ]:
                if alloys:
                    contamination = "A"
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": contamination,
                        "separation_group": "E-Non1xxx-extrusions"
                    })

        # Group electrical non-extrusions by family
        if electrical_nonextrusions_all:
            for family_name, alloys in [
                ("E-1xxx-PC1", electrical_1xxx_other),
                ("E-2xxx-PC1", electrical_2xxx_other),
                ("E-3xxx-PC1", electrical_3xxx_other),
                ("E-4xxx-PC1", electrical_4xxx_other),
                ("E-5xxx-PC1", electrical_5xxx_other),
                ("E-6xxx-PC1", electrical_6xxx_other),
                ("E-7xxx-PC1", electrical_7xxx_other),
                ("E-8xxx-PC1", electrical_8xxx_other),
                ("E-Castings-PC1", electrical_castings_grp)
            ]:
                if alloys:
                    contamination = "A"
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": contamination,
                        "separation_group": "E-Other"
                    })
        
        # Machinery group - separate by alloy family
        if machinery_all:
            for family_name, alloys in [
                ("ME-1xxx-PC1", machinery_1xxx),
                ("ME-2xxx-PC1", machinery_2xxx),
                ("ME-3xxx-PC1", machinery_3xxx),
                ("ME-4xxx-PC1", machinery_4xxx),
                ("ME-5xxx-PC1", machinery_5xxx),
                ("ME-6xxx-PC1", machinery_6xxx),
                ("ME-7xxx-PC1", machinery_7xxx),
                ("ME-8xxx-PC1", machinery_8xxx),
                ("ME-Castings-PC1", machinery_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "ME"
                    })
        
        # UBC group - separate by alloy family (only 3xxx and 5xxx)
        if container_3xxx_body_sheet:
            to_mix.append({
                "alloys": container_3xxx_body_sheet,
                "label": "UBC-3xxx-PC1",
                "contamination": "A",
                "separation_group": "UBC"
            })
        if container_5xxx_lid_sheet:
            to_mix.append({
                "alloys": container_5xxx_lid_sheet,
                "label": "UBC-5xxx-PC1",
                "contamination": "A",
                "separation_group": "UBC"
            })
        
        # Container other group - separate by alloy family
        if container_other_all:
            for family_name, alloys in [
                ("CP-Other-1xxx-PC1", container_1xxx),
                ("CP-Other-2xxx-PC1", container_2xxx),
                ("CP-Other-3xxx-PC1", container_3xxx_other),
                ("CP-Other-4xxx-PC1", container_4xxx),
                ("CP-Other-5xxx-PC1", container_5xxx_other),
                ("CP-Other-6xxx-PC1", container_6xxx),
                ("CP-Other-7xxx-PC1", container_7xxx),
                ("CP-Other-8xxx-PC1", container_8xxx),
                ("CP-Other-Castings-PC1", container_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "CP-Other"
                    })
        
        # Other group - separate by alloy family
        if other_all:
            for family_name, alloys in [
                ("Other-1xxx-PC1", other_1xxx),
                ("Other-2xxx-PC1", other_2xxx),
                ("Other-3xxx-PC1", other_3xxx),
                ("Other-4xxx-PC1", other_4xxx),
                ("Other-5xxx-PC1", other_5xxx),
                ("Other-6xxx-PC1", other_6xxx),
                ("Other-7xxx-PC1", other_7xxx),
                ("Other-8xxx-PC1", other_8xxx),
                ("Other-Castings-PC1", other_castings_grp)
            ]:
                if alloys:
                    to_mix.append({
                        "alloys": alloys,
                        "label": family_name,
                        "contamination": "A",
                        "separation_group": "Other"
                    })
        
        # Filter out empty streams
        to_mix = [stream for stream in to_mix if stream["alloys"]]
    elif mix_scenario == "93% accuracy separation of all PC scrap":
        # Individual alloy streams with 93% separation accuracy - return empty to use individual mode
        to_mix = []
    elif mix_scenario == "93% accuracy separation of all PC scrap with no contamination":
        # Individual alloy streams with 93% separation accuracy - return empty to use individual mode
        to_mix = []
    elif mix_scenario == "100% accuracy separation of all PC scrap":
        # Individual alloy streams with 100% separation accuracy - return empty to use individual mode
        to_mix = []
    elif mix_scenario == "100% accuracy separation of all PC scrap with no contamination":
        # Individual alloy streams with 100% separation accuracy - return empty to use individual mode
        to_mix = []
    # else:
    #     raise ValueError(f"Unsupported eol_mix_scenario: {mix_scenario}")

    # print(to_mix)
    # exit()
    
    # Validate that each alloy appears at most once in to_mix
    # Note: We no longer require all product_list alloys to be present,
    # since we're now mixing ALL scrap from supply_data
    if to_mix:  # Only validate if to_mix is not empty
        # Collect all alloys from all streams in to_mix
        alloys_in_mix = []
        for stream in to_mix:
            alloys_in_mix.extend(stream["alloys"])
        
        # Check for duplicated alloys
        alloy_counts = {}
        for alloy in alloys_in_mix:
            alloy_counts[alloy] = alloy_counts.get(alloy, 0) + 1
        
        duplicated_alloys = {alloy: count for alloy, count in alloy_counts.items() if count > 1}
        if duplicated_alloys:
            raise ValueError(f"Duplicated alloys in to_mix: {duplicated_alloys}")

    # print(to_mix)

    return to_mix

def mix(to_mix, scrap_list, compositions_data, mix_fraction, product_list, scenario=None, year=None,
    contamination_factors_C=None, ford_contamination_factors_C=None):
    """Function that mixes input streams together
    
    Args:
        to_mix: List of dictionaries defining streams to mix
        scrap_list: Series with scrap quantities indexed by alloy name
        compositions_data: DataFrame with composition data
        mix_fraction: Series with mix fractions indexed by alloy name
        product_list: List of products from demand (for tracking contributions)
        scenario: Scenario name (optional, used for Ford-specific contamination factors)
        year: Year for analysis (optional, Ford contamination factors only apply from 2030 onwards)
    
    Returns:
        Tuple of (mixed_quantities, mixed_compositions, product_list_quantities, has_product_list_alloys)
        - mixed_quantities: Total quantities of each mixed stream
        - mixed_compositions: Weighted compositions of each mixed stream
        - product_list_quantities: Quantities from product_list alloys only
        - has_product_list_alloys: Boolean list indicating if stream contains product_list alloys
    """
    mixed_quantities = []
    mixed_compositions = []
    product_list_quantities = []  # Track quantities from product_list alloys
    has_product_list_alloys = []  # Track if stream contains product_list alloys
    
    # Calculate contamination factors once when not provided by caller.
    if contamination_factors_C is None:
        contamination_factors_C = calculate_contamination_factors(product_list, compositions_data)

    if ford_contamination_factors_C is None:
        ford_contamination_factors_C = calculate_contamination_factors(
            product_list, compositions_data, year=2024, target_composition="F-150"
        )
    
    # Check if this is a Kelly scenario with both Twitch-5xxx-PC1 and Twitch-6xxx-PC1
    kelly_contamination_factors = None
    if scenario and "Kelly" in scenario:
        # Check if both Twitch-5xxx-PC1 and Twitch-6xxx-PC1 exist in to_mix
        stream_labels = [stream.get("label", "") for stream in to_mix]
        has_5xxx = "Twitch-5xxx-PC1" in stream_labels
        has_6xxx = "Twitch-6xxx-PC1" in stream_labels
        
        if has_5xxx and has_6xxx:
            print("Kelly scenario detected with both Twitch-5xxx-PC1 and Twitch-6xxx-PC1")
            # kelly_contamination_factors = calculate_kelly_contamination_factors(product_list, compositions_data, year=year if year else 2016)
            kelly_contamination_factors = calculate_kelly_contamination_factors(product_list, compositions_data, year=year if year else 2016)
            # print("Kelly-specific contamination factors calculated for Twitch-5xxx-PC1 and Twitch-6xxx-PC1", kelly_contamination_factors)
    
    # print("Dynamically calculated contamination factors:", contamination_factors_C)
    # exit()
    
    # print("Alloys to mix: ", to_mix)
    # quit()
    for streams in to_mix:
        # print(f"Alloys in stream: {streams['alloys']}")
        # Calculate mixed quantities for each mixed scrap stream
        # print("Alloys to mix: ", alloys)

        alloys = streams["alloys"]

        # Filter to only include alloys that exist in both scrap_list and mix_fraction
        alloys = [a for a in alloys if a in scrap_list.index and a in mix_fraction.index]
        
        if not alloys:  # Skip if no valid alloys
            continue
            
        to_mix_quantities = np.array([scrap_list[alloy] * mix_fraction[alloy] for alloy in alloys])
        mixed_sum = to_mix_quantities.sum()
        mixed_quantities.append(mixed_sum)
        
        # Calculate quantity from product_list alloys only
        product_list_alloys_in_stream = [alloy for alloy in alloys if alloy in product_list]
        product_list_sum = sum([
            scrap_list[alloy] * mix_fraction[alloy] 
            for alloy in product_list_alloys_in_stream
        ])
        product_list_quantities.append(product_list_sum)
        has_product_list_alloys.append(len(product_list_alloys_in_stream) > 0)

        # Calculate mixed compositions for each mixed scrap stream
        if mixed_sum > 0:
            to_mix_compositions = np.vstack([
                compositions_data.loc[compositions_data.index.str.endswith('midrange') & compositions_data.index.str.startswith(alloy)].to_numpy() 
                for alloy in alloys
            ])
            # print(f"To mix quantities: {to_mix_quantities}")
            # print(f"To mix compositions shape: {to_mix_compositions.shape}")
            # print(f"To mix compositions (first 6 cols): {to_mix_compositions[:, :6]}")
            # Turn NaNs in composition array to 0s
            arr = np.nan_to_num(to_mix_compositions, nan=0.0)
            # Stretch to_mix_quantities for element-wise multiplication
            weights = np.broadcast_to(to_mix_quantities[:, None], arr.shape)
            # Compute weighted average, iignoring masked values
            weighted_comps = np.ma.average(arr, axis=0, weights=weights).filled(np.nan)
            # print(f"Weighted composition (before contamination): {weighted_comps[:6]}")
            
            # Apply contamination factors if contamination tag exists
            if "contamination" in streams:
                
                contamination_level = streams["contamination"]
                # print(f"Contamination level: {contamination_level}")
                
                if contamination_level in ["B", "C"]:
                    # Get column names from compositions_data to map elements to indices
                    element_columns = compositions_data.columns.tolist()
                    
                    # Check if this is a Kelly scenario with stream-specific factors
                    stream_label = streams.get("label", "")
                    use_kelly_factors = False
                    if kelly_contamination_factors is not None:
                        if stream_label in kelly_contamination_factors:
                            factors_to_use = kelly_contamination_factors[stream_label]
                            use_kelly_factors = True
                            # print(f"Using Kelly-specific contamination factors for {stream_label}")
                    
                    if not use_kelly_factors:
                        # Use Ford-specific contamination factors if:
                        # 1. This is Ford-PC1 stream with contamination C, OR
                        # 2. The scenario contains "Isolated Ford"
                        # 3. AND the year is 2030 or later
                        use_ford_factors = False
                        if year is not None and year >= 2030:
                            if scenario and "Isolated Ford" in scenario:
                                use_ford_factors = True
                        
                        if use_ford_factors:
                            factors_to_use = ford_contamination_factors_C
                            # print("Using Ford-specific contamination factors")
                        else:
                            factors_to_use = contamination_factors_C
                            # print("Using standard contamination factors")
                    # print(f"Contamination factors: {factors_to_use}")
                    
                    for element, factor_C in factors_to_use.items():
                        if element in element_columns:
                            element_idx = element_columns.index(element)
                            
                            if contamination_level == "C":
                                # Apply full contamination factor for level C
                                contamination_factor = factor_C
                            elif contamination_level == "B":
                                # Apply half contamination factor for level B
                                contamination_factor = factor_C / 2
                            
                            # Increase the composition by the contamination factor
                            # Only apply if the current composition is not NaN
                            if not np.isnan(weighted_comps[element_idx]):
                                weighted_comps[element_idx] *= (1 + contamination_factor)
                
                # For contamination level "A", no additional processing needed (original composition)
        else:
            weighted_comps = np.zeros(compositions_data.shape[1])  # Handle case where mixed sum is zero
            print("WARNING: Mixed sum is zero, using zero composition")
        
        # print(f"Final composition (first 6 elements): {weighted_comps[:6]}")
        mixed_compositions.append(weighted_comps)

    # print("Mixed quantities: ", mixed_quantities)
    # print("Mixed compositions: ", mixed_compositions)

    return np.array(mixed_quantities), np.array(mixed_compositions), np.array(product_list_quantities), has_product_list_alloys

def apply_separation_accuracy(eol_scrap_df, eol_scrap_comps, product_list, separation_accuracy, compositions_data=None, mixed_eol_quantities=None, mixed_eol_comps=None, mixed_eol_labels=None, eol_to_mix=None, eol_mix_scenario=None):
    """Function that applies separation accuracy to EOL scrap streams
    
    Args:
        eol_scrap_df: DataFrame with EOL scrap quantities (for individual streams mode)
        eol_scrap_comps: DataFrame with EOL scrap compositions (for individual streams mode)
        product_list: List of product alloys
        separation_accuracy: Float between 0 and 1 (e.g., 0.93 for 93% accuracy)
        compositions_data: DataFrame with compositions (needed for grouped mode)
        mixed_eol_quantities: Array of mixed stream quantities (for grouped mode)
        mixed_eol_comps: Array of mixed stream compositions (for grouped mode)
        mixed_eol_labels: List of mixed stream labels (for grouped mode)
        eol_to_mix: List of mixing instructions with separation groups (for grouped mode)
        eol_mix_scenario: String describing the scenario (for special case detection)
    """
    # Define separation accuracy and misclassification rates
    misclassification_rate = 1 - separation_accuracy
    
    # print(f"Applying {separation_accuracy*100:.1f}% separation accuracy to EOL scrap streams")
    
    # Special case: fully separated streams with contamination (when to_mix is empty but contamination needed)
    if (eol_mix_scenario and 
        "accuracy separation" in eol_mix_scenario and 
        "no contamination" not in eol_mix_scenario and
        (mixed_eol_quantities is None or len(mixed_eol_quantities) == 0) and
        eol_scrap_df is not None):
        
        print("Applying contamination to fully separated EOL scrap streams based on baseline parent groups")
        
        # Get baseline parent groups to determine contamination sources
        baseline_groups = build_mix_list(product_list, "Baseline PC")
        
        # Calculate contamination factors dynamically based on Twitch composition
        contamination_factors_C = calculate_contamination_factors(product_list, compositions_data)
        
        # Create copies to modify
        new_quantities = eol_scrap_df.copy()
        new_compositions = eol_scrap_comps.copy()
        
        # Apply contamination to each individual EOL scrap stream
        for alloy_stream in eol_scrap_df.index:
            alloy_name = alloy_stream.replace(' EOL scrap', '')
            
            # Find which baseline group this alloy belongs to and get contamination level
            parent_group_alloys = None
            contamination_level = None
            for group in baseline_groups:
                if alloy_name in group["alloys"]:
                    parent_group_alloys = group["alloys"]
                    contamination_level = group.get("contamination", "A")
                    break
            
            if parent_group_alloys and len(parent_group_alloys) > 1:
                # Calculate contaminated quantity (separation accuracy logic)
                original_qty = eol_scrap_df[alloy_stream]
                correct_portion = separation_accuracy * original_qty
                contamination_from_others = 0

                # Add contamination from other alloys in the same baseline group
                for other_alloy in parent_group_alloys:
                    if other_alloy != alloy_name:
                        other_stream = other_alloy + ' EOL scrap'
                        if other_stream in eol_scrap_df.index:
                            contamination_from_others += (misclassification_rate / (len(parent_group_alloys) - 1)) * eol_scrap_df[other_stream]

                new_quantities[alloy_stream] = correct_portion + contamination_from_others
                
                # Calculate contaminated composition
                if new_quantities[alloy_stream] > 0:
                    # Get original composition for this alloy
                    comp_mask = eol_scrap_comps.index.str.startswith(alloy_name)
                    if comp_mask.any():
                        weighted_comp = (correct_portion / new_quantities[alloy_stream]) * eol_scrap_comps.loc[comp_mask].iloc[0]
                        
                        # Add weighted composition from contaminating alloys (separation accuracy contamination)
                        for other_alloy in parent_group_alloys:
                            if other_alloy != alloy_name:
                                other_stream = other_alloy + ' EOL scrap'
                                other_comp_mask = eol_scrap_comps.index.str.startswith(other_alloy)
                                if other_comp_mask.any():
                                    contamination_qty = (misclassification_rate / (len(parent_group_alloys) - 1)) * eol_scrap_df[other_stream]
                                    weighted_comp += (contamination_qty / new_quantities[alloy_stream]) * eol_scrap_comps.loc[other_comp_mask].iloc[0]

                        # Apply external contamination factors based on contamination level
                        if contamination_level in ["B", "C"]:
                            element_columns = compositions_data.columns.tolist()
                            
                            for element, factor_C in contamination_factors_C.items():
                                if element in element_columns:
                                    element_idx = element_columns.index(element)
                                    
                                    if contamination_level == "C":
                                        # Apply full contamination factor for level C
                                        contamination_factor = factor_C
                                    elif contamination_level == "B":
                                        # Apply half contamination factor for level B
                                        contamination_factor = factor_C / 2
                                    
                                    # Increase the composition by the contamination factor
                                    # Only apply if the current composition is not NaN
                                    if not pd.isna(weighted_comp.iloc[element_idx]):
                                        weighted_comp.iloc[element_idx] *= (1 + contamination_factor)

                        new_compositions.loc[comp_mask] = weighted_comp.values
                    else:
                        print(f"Original composition not found for {alloy_name}")
            else:
                # For streams not in multi-alloy groups, still apply external contamination
                if contamination_level in ["B", "C"]:
                    comp_mask = eol_scrap_comps.index.str.startswith(alloy_name)
                    if comp_mask.any():
                        weighted_comp = eol_scrap_comps.loc[comp_mask].iloc[0].copy()
                        element_columns = compositions_data.columns.tolist()
                        
                        for element, factor_C in contamination_factors_C.items():
                            if element in element_columns:
                                element_idx = element_columns.index(element)
                                
                                if contamination_level == "C":
                                    contamination_factor = factor_C
                                elif contamination_level == "B":
                                    contamination_factor = factor_C / 2
                                
                                if not pd.isna(weighted_comp.iloc[element_idx]):
                                    weighted_comp.iloc[element_idx] *= (1 + contamination_factor)
                        
                        new_compositions.loc[comp_mask] = weighted_comp.values

        return new_quantities, new_compositions
    
    # Check if we're in grouped mode (new scenarios) or individual mode
    if mixed_eol_quantities is not None and eol_to_mix is not None:
        # NEW GROUPED MODE: Apply separation accuracy to grouped streams with family separation
        print("Using grouped separation mode with alloy family separation")

        # Create DataFrames from mixed streams
        if compositions_data is None:
            raise ValueError("compositions_data must be provided in grouped mode to set columns for mixed_eol_comps DataFrame.")
        new_quantities = pd.Series(mixed_eol_quantities, index=pd.Index(mixed_eol_labels, name='EOL scrap streams'), name='quantities')
        new_compositions = pd.DataFrame(mixed_eol_comps, index=mixed_eol_labels, columns=compositions_data.columns)
        # print(new_compositions)

        # Group streams by their separation group
        separation_groups = {}
        for stream in eol_to_mix:
            if "separation_group" in stream:
                group_name = stream["separation_group"]
                if group_name not in separation_groups:
                    separation_groups[group_name] = []
                separation_groups[group_name].append(stream["label"])

        # Apply separation accuracy within each group
        for group_name, stream_labels in separation_groups.items():
            group_streams = [label for label in stream_labels if label in new_quantities.index]

            if len(group_streams) > 1:  # Only apply separation logic if there are multiple streams in the group
                # print(f"Processing separation group: {group_name} with streams: {group_streams}")

                # Store original quantities and compositions for this group
                original_quantities = {}
                original_compositions = {}

                for stream_label in group_streams:
                    original_quantities[stream_label] = new_quantities[stream_label]
                    original_compositions[stream_label] = new_compositions.loc[stream_label].copy()

                # Calculate contaminated quantities and compositions for each stream in the group
                for i, stream_i in enumerate(group_streams):
                    original_qty_i = original_quantities[stream_i]

                    # Calculate new quantity: X% stays correct + contamination from others
                    correct_portion = separation_accuracy * original_qty_i
                    contamination_from_others = 0

                    # print(f"Correct portion for {stream_i}: {correct_portion}")

                    # Calculate contamination from other streams in the same separation group
                    for j, stream_j in enumerate(group_streams):
                        if i != j:
                            original_qty_j = original_quantities[stream_j]
                            contamination_from_others += (misclassification_rate / (len(group_streams) - 1)) * original_qty_j

                    # print(f"Contamination from others for {stream_i}: {contamination_from_others}")

                    new_quantities[stream_i] = correct_portion + contamination_from_others

                    # Calculate contaminated composition
                    if new_quantities[stream_i] > 0:
                        # Start with the correct portion weighted by its fraction
                        weighted_comp = (correct_portion / new_quantities[stream_i]) * original_compositions[stream_i]

                        # Add contamination from other streams in the group
                        for j, stream_j in enumerate(group_streams):
                            if i != j:
                                contamination_qty_j = (misclassification_rate / (len(group_streams) - 1)) * original_quantities[stream_j]
                                # print(f"Contamination quantity from {stream_j} to {stream_i}: {contamination_qty_j}")
                                weighted_comp += (contamination_qty_j / new_quantities[stream_i]) * original_compositions[stream_j]

                        # Update the composition in the DataFrame
                        new_compositions.loc[stream_i] = weighted_comp

            elif len(group_streams) == 1:
                print(f"Group {group_name} has only one stream ({group_streams[0]}), no separation needed")
            else:
                print(f"Group {group_name} has no streams in the filtered list, skipping")
        # exit()

        return new_quantities, new_compositions
    
    else:
        # Apply separation accuracy to individual alloy streams
        print("Using individual separation mode")
        
        # Get the baseline EOL groupings from build_mix_list
        baseline_eol_groups = build_mix_list(product_list, "Baseline PC")
        
        # Initialize dataframes for new quantities and compositions
        new_quantities = eol_scrap_df.copy()
        new_compositions = eol_scrap_comps.copy()
        
        # Process each group from baseline EOL scenario
        for group in baseline_eol_groups:
            group_alloys = [alloy + ' EOL scrap' for alloy in group["alloys"] if alloy + ' EOL scrap' in eol_scrap_df.index]
            
            if len(group_alloys) > 1:  # Only apply separation logic if there are multiple alloys in the group
                # Calculate contaminated quantities for each alloy in the group
                for i, alloy_i in enumerate(group_alloys):
                    if alloy_i in eol_scrap_df.index:
                        original_qty_i = eol_scrap_df[alloy_i]
                        
                        # Calculate new quantity: X% stays correct + contamination from others
                        correct_portion = separation_accuracy * original_qty_i
                        contamination_from_others = 0
                        
                        # Calculate contamination from other alloys in the group and add to the new quantity
                        for j, alloy_j in enumerate(group_alloys):
                            if i != j and alloy_j in eol_scrap_df.index:
                                original_qty_j = eol_scrap_df[alloy_j]
                                contamination_from_others += (misclassification_rate / (len(group_alloys) - 1)) * original_qty_j
                        
                        new_quantities[alloy_i] = correct_portion + contamination_from_others
                        
                        # Calculate contaminated composition
                        if new_quantities[alloy_i] > 0:
                            # Get original composition indices (remove ' EOL scrap' suffix)
                            original_alloy_name_i = alloy_i.replace(' EOL scrap', '')
                            
                            # Find composition for alloy i
                            comp_mask_i = eol_scrap_comps.index.str.contains(original_alloy_name_i, regex=False)
                            if comp_mask_i.any():
                                base_comp_i = eol_scrap_comps.loc[comp_mask_i].iloc[0]
                                
                                # Calculate weighted composition
                                weighted_comp = (correct_portion / new_quantities[alloy_i]) * base_comp_i
                                
                                for j, alloy_j in enumerate(group_alloys):
                                    if i != j and alloy_j in eol_scrap_df.index:
                                        original_alloy_name_j = alloy_j.replace(' EOL scrap', '')
                                        comp_mask_j = eol_scrap_comps.index.str.contains(original_alloy_name_j, regex=False)
                                        if comp_mask_j.any():
                                            base_comp_j = eol_scrap_comps.loc[comp_mask_j].iloc[0]
                                            contamination_qty_j = (misclassification_rate / (len(group_alloys) - 1)) * eol_scrap_df[alloy_j]
                                            weighted_comp += (contamination_qty_j / new_quantities[alloy_i]) * base_comp_j
                                        else:
                                            print(f"ERROR: Could not find composition for {original_alloy_name_j}")
                                
                                # Find the correct index in new_compositions that contains alloy_i
                                matching_indices = new_compositions.index[new_compositions.index.str.contains(original_alloy_name_i, regex=False)]
                                if len(matching_indices) > 0:
                                    correct_index = matching_indices[0]
                                    new_compositions.loc[correct_index] = weighted_comp
                                else:
                                    print(f"ERROR: Could not find index containing {original_alloy_name_i} in new_compositions")
        
        return new_quantities, new_compositions

def calculate_kelly_contamination_factors(product_list, compositions_data, year=2016):
    """
    Calculate contamination factors for Kelly scenarios with separate Twitch-5xxx-PC1 and Twitch-6xxx-PC1.
    Uses "93% accuracy PC scrap separation by family and no contamination" as baseline.
    
    Args:
        product_list: List of product alloys
        compositions_data: DataFrame containing composition data
        year: Year for baseline (default 2016)
    
    Returns:
        dict: Dictionary with keys 'Twitch-5xxx-PC1' and 'Twitch-6xxx-PC1', 
              each containing contamination factors for elements
    """
    # Target compositions from lines 702-707 and 712-717
    target_5xxx = {
        'Si': 0.86,
        'Fe': 0.365,
        'Cu': 0.255,
        'Mn': 0.175,
        'Mg': 2.7,
        'Zn': 0.15
    }
    
    target_6xxx = {
        'Si': 0.69,
        'Fe': 0.31,
        'Cu': 0.34,
        'Mn': 0.175,
        'Mg': 0.545,
        'Zn': 0.06
    }
    
    # Load baseline data with "93% accuracy PC scrap separation by family and no contamination"
    loaded_data_baseline = load_data(year, "Baseline")
    supply_data_baseline = loaded_data_baseline["supply_data"]
    collection_rates_data_baseline = loaded_data_baseline["collection_rates_data"]
    scenario_row_baseline = loaded_data_baseline["scenario_row"]
    
    # Get full list of ALL scrap alloys from supply data
    all_eol_scrap_list_baseline = supply_data_baseline[year].index.to_numpy()
    
    # Get EOL groups from build_mix_list for this scenario
    baseline_eol_groups = build_mix_list(product_list, "93% accuracy PC scrap separation by family", all_eol_scrap_list_baseline)
    
    # Find 5xxx and 6xxx alloy groups
    twitch_5xxx_alloys = None
    twitch_6xxx_alloys = None
    for group in baseline_eol_groups:
        if group["label"] == "Twitch-5xxx-PC1":
            twitch_5xxx_alloys = group["alloys"]
        elif group["label"] == "Twitch-6xxx-PC1":
            twitch_6xxx_alloys = group["alloys"]
    
    if twitch_5xxx_alloys is None or twitch_6xxx_alloys is None:
        raise ValueError("Could not find Twitch-5xxx-PC1 or Twitch-6xxx-PC1 groups in baseline scenario")
    
    # Get EOL scrap for the specified year
    all_eolscrap_generated_baseline = supply_data_baseline[year]
    collection_rates_baseline = collection_rates_data_baseline
    all_eolscrap_baseline = all_eolscrap_generated_baseline.copy()
    
    # Apply collection rates
    for alloy in all_eolscrap_generated_baseline.index:
        if alloy in collection_rates_baseline.index:
            collection_rate_year = float(collection_rates_baseline.loc[alloy, year])
            scrap_proc_yield = scenario_row_baseline["scrap_proc_yield"].values[0]
            all_eolscrap_baseline.loc[alloy] = all_eolscrap_generated_baseline.loc[alloy] * collection_rate_year * scrap_proc_yield
        else:
            scrap_proc_yield = scenario_row_baseline["scrap_proc_yield"].values[0]
            all_eolscrap_baseline.loc[alloy] = all_eolscrap_generated_baseline.loc[alloy] * scrap_proc_yield
    
    # Function to calculate contamination factors for a group
    def calc_factors_for_group(twitch_alloys, target_composition):
        compositions = []
        weights = []
        
        for alloy in twitch_alloys:
            comp_mask = compositions_data.index.str.endswith('midrange') & compositions_data.index.str.startswith(alloy)
            if comp_mask.any():
                alloy_comp = compositions_data.loc[comp_mask].iloc[0]
                compositions.append(alloy_comp)
                if alloy in all_eolscrap_baseline.index:
                    weights.append(all_eolscrap_baseline[alloy])
                else:
                    weights.append(0.0)
        
        if not compositions:
            raise ValueError(f"Could not find compositions for alloys: {twitch_alloys}")
        
        weights = np.array(weights)
        total_weight = weights.sum()
        
        if total_weight > 0:
            to_mix_compositions = np.vstack([comp.fillna(0).to_numpy() for comp in compositions])
            weights_broadcast = np.broadcast_to(weights[:, None], to_mix_compositions.shape)
            theoretical_comp_array = np.ma.average(to_mix_compositions, axis=0, weights=weights_broadcast).filled(0.0)
            theoretical_comp = pd.Series(theoretical_comp_array, index=compositions_data.columns)
        else:
            raise ValueError(f"Total weight for alloys is zero: {twitch_alloys}")
        
        # Calculate contamination factors
        contamination_factors = {}
        percent_differences = []
        
        for element in target_composition:
            if element in theoretical_comp.index:
                theoretical_value = theoretical_comp[element]
                target_value = target_composition[element]
                
                if theoretical_value > 0:
                    percent_diff = (target_value - theoretical_value) / theoretical_value
                    contamination_factors[element] = percent_diff
                    percent_differences.append(abs(percent_diff))
                else:
                    contamination_factors[element] = target_value
                    percent_differences.append(target_value)
        
        # Calculate average for Cr, Ni, Ti
        avg_contamination = np.mean(percent_differences) if percent_differences else 0.0
        for element in ['Cr', 'Ni', 'Ti']:
            contamination_factors[element] = avg_contamination
        
        return contamination_factors
    
    # Calculate factors for both groups
    factors_5xxx = calc_factors_for_group(twitch_5xxx_alloys, target_5xxx)
    factors_6xxx = calc_factors_for_group(twitch_6xxx_alloys, target_6xxx)
    print("Calculated Kelly contamination factors for Twitch-5xxx-PC1:", factors_5xxx)
    print("Calculated Kelly contamination factors for Twitch-6xxx-PC1:", factors_6xxx)
    
    return {
        'Twitch-5xxx-PC1': factors_5xxx,
        'Twitch-6xxx-PC1': factors_6xxx
    }

def calculate_contamination_factors(product_list, compositions_data, year=2016, target_composition=None):
    """
    Calculate contamination factors for level C based on percent difference 
    between theoretical uncontaminated Twitch composition and target contaminated composition.
    
    Args:
        product_list: List of product alloys
        compositions_data: DataFrame containing composition data
        year: Year for baseline (default 2016, can be changed to 2024 or other years)
        target_composition: Optional dict with target composition. If None, uses Kelly Twitch equivalent
    
    Returns:
        dict: Contamination factors for each element
    """
    # print("\n=== CALCULATING CONTAMINATION FACTORS ===")
    
    # Target contaminated composition (Kelly Twitch equivalent) - used as default
    if target_composition is None:
        target_composition = {
            'Si': 5.100,
            'Fe': 0.600, 
            'Cu': 1.600,
            'Mn': 0.300,
            'Mg': 1.900,
            'Zn': 1.000
        }
    
    # print(f"Target composition: {target_composition}")
    elif target_composition == "F-150":
        # F-150 shredding trial (UM)
        target_composition = {
            'Si': 3.669,
            'Fe': 0.534, 
            'Cu': 1.160,
            'Mn': 0.331,
            'Mg': 2.324,
            'Zn': 0.606
        }

    # # F-150 shredding trial (Novelis)
    # target_composition = {
    #     'Si': 3.730,
    #     'Fe': 0.450, 
    #     'Cu': 1.130,
    #     'Mn': 0.150,
    #     'Mg': 2.160,
    #     'Zn': 0.650
    # }
    
    # Get EOL scrap quantities for weighting - need to load data for the specified year
    loaded_data_baseline = load_data(year, "Baseline")  # Use Baseline scenario
    supply_data_baseline = loaded_data_baseline["supply_data"]
    
    # Get full list of ALL scrap alloys from supply data (not just product_list)
    all_eol_scrap_list_baseline = supply_data_baseline[year].index.to_numpy()
    # print(f"\nAll EOL scrap alloys in {year}: {len(all_eol_scrap_list_baseline)} alloys")
    
    # Get Twitch alloys from build_mix_list for Baseline EOL scenario
    # IMPORTANT: Pass all_eol_scrap_list_baseline so we get ALL alloys, not just product_list
    baseline_eol_groups = build_mix_list(product_list, "Baseline PC", all_eol_scrap_list_baseline)
    # baseline_eol_groups = build_mix_list(product_list, "Separate consumer durables", all_eol_scrap_list_baseline)
    # baseline_eol_groups = build_mix_list(product_list, "Isolated Ford", all_eol_scrap_list_baseline)
    twitch_alloys = None
    for group in baseline_eol_groups:
        if group["label"] == "Twitch-PC1":
            twitch_alloys = group["alloys"]
            break
    
    if twitch_alloys is None:
        raise ValueError("Could not find Twitch-PC1 group in Baseline PC scenario")
    
    # print(f"\nTwitch alloys identified: {twitch_alloys}")
    # print(f"Number of Twitch alloys: {len(twitch_alloys)}")
    collection_rates_data_baseline = loaded_data_baseline["collection_rates_data"]
    scenario_row_baseline = loaded_data_baseline["scenario_row"]
    
    # Get EOL scrap for the specified year (same logic as in input_values function)
    all_eolscrap_generated_baseline = supply_data_baseline[year]
    collection_rates_baseline = collection_rates_data_baseline
    all_eolscrap_baseline = all_eolscrap_generated_baseline.copy()
    
    # Apply collection rates for each alloy individually
    for alloy in all_eolscrap_generated_baseline.index:
        if alloy in collection_rates_baseline.index:
            # Get the collection rate for this specific alloy and year
            collection_rate_year = float(collection_rates_baseline.loc[alloy, year])
            scrap_proc_yield = scenario_row_baseline["scrap_proc_yield"].values[0]
            
            # Multiply the EOL scrap for this alloy by its collection rate and scrap processing yield
            all_eolscrap_baseline.loc[alloy] = all_eolscrap_generated_baseline.loc[alloy] * collection_rate_year * scrap_proc_yield
        else:
            # If no collection rate is defined for this alloy, use the original quantity (effectively 100% collection rate)
            scrap_proc_yield = scenario_row_baseline["scrap_proc_yield"].values[0]
            all_eolscrap_baseline.loc[alloy] = all_eolscrap_generated_baseline.loc[alloy] * scrap_proc_yield
    
    # Calculate theoretical uncontaminated Twitch composition (weighted average using specified year quantities)
    # print(f"\nExtracting compositions and weights for {year}...")
    twitch_compositions = []
    twitch_weights = []
    
    for alloy in twitch_alloys:
        # Find midrange composition for this alloy
        comp_mask = compositions_data.index.str.endswith('midrange') & compositions_data.index.str.startswith(alloy)
        if comp_mask.any():
            alloy_comp = compositions_data.loc[comp_mask].iloc[0]
            twitch_compositions.append(alloy_comp)
            # Use actual EOL scrap quantities from specified year as weights
            if alloy in all_eolscrap_baseline.index:
                weight = all_eolscrap_baseline[alloy]
                twitch_weights.append(weight)
                # print(f"  {alloy}: weight={weight:.2f} kt, Si={alloy_comp.get('Si', 0):.3f}%, Cu={alloy_comp.get('Cu', 0):.3f}%", f"Fe={alloy_comp.get('Fe', 0):.3f}%, Mn={alloy_comp.get('Mn', 0):.3f}%, Mg={alloy_comp.get('Mg', 0):.3f}%, Zn={alloy_comp.get('Zn', 0):.3f}%")
            else:
                twitch_weights.append(0.0)  # If alloy not found, use zero weight
                # print(f"  {alloy}: NOT FOUND in {year} EOL scrap data, using weight=0")
    
    if not twitch_compositions:
        raise ValueError("Could not find compositions for Twitch alloys")
    
    # Calculate weighted average composition using the same method as in mix function
    twitch_weights = np.array(twitch_weights)
    total_weight = twitch_weights.sum()
    
    # print(f"\nTotal weight of Twitch alloys: {total_weight:.2f} kt")
    
    if total_weight > 0:
        # Convert compositions to numpy arrays
        to_mix_compositions = np.vstack([comp.fillna(0).to_numpy() for comp in twitch_compositions])
        # Use numpy's weighted average with the specified year quantities as weights
        weights = np.broadcast_to(twitch_weights[:, None], to_mix_compositions.shape)
        theoretical_twitch_array = np.ma.average(to_mix_compositions, axis=0, weights=weights).filled(0.0)
        theoretical_twitch = pd.Series(theoretical_twitch_array, index=compositions_data.columns)
        
        # print("\nTheoretical uncontaminated Twitch composition (weighted average):")
        # for elem in ['Si', 'Fe', 'Cu', 'Mn', 'Mg', 'Zn']:
        #     if elem in theoretical_twitch.index:
        #         print(f"  {elem}: {theoretical_twitch[elem]:.3f}%")
    else:
        raise ValueError(f"Total weight for Twitch alloys is zero - no EOL scrap quantities found for {year}")
    
    # # Calculate contamination factors for specified elements
    # print("\n=== CONTAMINATION FACTOR CALCULATIONS ===")
    # print(f"{'Element':<8} {'Theoretical':<12} {'Target':<12} {'Difference':<12} {'Factor':<10}")
    # print("-" * 60)
    
    contamination_factors = {}
    percent_differences = []
    
    for element in target_composition:
        if element in theoretical_twitch.index:
            theoretical_value = theoretical_twitch[element]
            target_value = target_composition[element]
            
            if theoretical_value > 0:
                # Calculate percent difference: (target - theoretical) / theoretical
                # Keep the sign: positive = increase, negative = decrease
                percent_diff = (target_value - theoretical_value) / theoretical_value
                contamination_factors[element] = percent_diff  # Keep sign for proper adjustment
                percent_differences.append(abs(percent_diff))  # For averaging Cr/Ni/Ti, use absolute
                # print(f"{element:<8} {theoretical_value:<12.3f} {target_value:<12.3f} {target_value - theoretical_value:<12.3f} {percent_diff:<10.3f}")
            else:
                # If theoretical is 0, use target value as contamination factor
                contamination_factors[element] = target_value
                percent_differences.append(target_value)
                # print(f"{element:<8} {theoretical_value:<12.3f} {target_value:<12.3f} {target_value:<12.3f} {target_value:<10.3f} (theoretical=0)")
    
    # Calculate average for Cr, Ni, Ti
    avg_contamination = np.mean(percent_differences) if percent_differences else 0.0
    # print(f"\nAverage contamination factor for Cr, Ni, Ti: {avg_contamination:.3f}")
    for element in ['Cr', 'Ni', 'Ti']:
        contamination_factors[element] = avg_contamination
    
    # print("\n=== FINAL CONTAMINATION FACTORS ===")
    # for element, factor in sorted(contamination_factors.items()):
    #     direction = "increase" if factor > 0 else "decrease" if factor < 0 else "no change"
    #     print(f"  {element}: {factor:+.3f} ({direction})")
    # print("=" * 60)

    # quit()
    
    return contamination_factors

def filter_scrap(mixed_quantities, mixed_comps, mixed_labels, product_list_quantities, has_product_list_alloys):
    """Filter scrap streams to only include those with product_list contributions
    
    Args:
        mixed_quantities: Full quantities of each mixed stream
        mixed_comps: Compositions of each mixed stream
        mixed_labels: Labels of each mixed stream
        product_list_quantities: Quantities from product_list alloys in each stream
        has_product_list_alloys: Boolean list indicating if stream contains product_list alloys
    
    Returns:
        Tuple of (filtered_quantities, filtered_comps, filtered_labels) where:
        - Only streams that contain product_list alloys are included
        - Quantities are adjusted to only count product_list contributions
    """
    filtered_quantities = []
    filtered_comps = []
    filtered_labels = []
    
    for i, (qty, comp, label, pl_qty, has_pl) in enumerate(zip(
        mixed_quantities, mixed_comps, mixed_labels, product_list_quantities, has_product_list_alloys
    )):
        # Include streams that contain product_list alloys, even if current quantity is 0
        # This ensures alloys with 0 demand but still in product_list are considered
        if has_pl:
            filtered_quantities.append(pl_qty)  # Use product_list quantity (may be 0)
            filtered_comps.append(comp)  # Keep full composition (includes all alloys mixed)
            filtered_labels.append(label)
    
    return (
        np.array(filtered_quantities) if filtered_quantities else np.array([]),
        np.array(filtered_comps) if filtered_comps else np.array([]),
        filtered_labels
    )

def parse_fc_beta_from_scenario_row(scenario_row):
    """Read optional fc_beta from scenario row. Returns None when unspecified (OFF)."""
    if "fc_beta" not in scenario_row.columns:
        return None

    raw = scenario_row["fc_beta"].values[0]

    if pd.isna(raw):
        return None

    if isinstance(raw, str):
        raw = raw.strip()
        if raw == "":
            return None

    try:
        fc_beta = float(raw)
    except (TypeError, ValueError):
        raise ValueError(f"Invalid fc_beta value '{raw}' in domesticAl_scenarios.xlsx")

    if fc_beta <= 0:
        return None

    return fc_beta

def parse_fc_sample_frequency_from_scenario_row(scenario_row):
    """Read optional FC temperature row sampling frequency from scenario row.

    Returns:
        None when unspecified/blank (default behavior: use all rows)
        Positive int when provided (e.g., 10 means keep rows [0, 10, 20, ...])
    """
    if "fc_sample_frequency" not in scenario_row.columns:
        return None

    raw = scenario_row["fc_sample_frequency"].values[0]

    if pd.isna(raw):
        return None

    if isinstance(raw, str):
        raw = raw.strip()
        if raw == "":
            return None

    try:
        value = float(raw)
    except (TypeError, ValueError):
        raise ValueError(
            f"Invalid fc_sample_frequency value '{raw}' in domesticAl_scenarios.xlsx"
        )

    if value <= 0:
        raise ValueError(
            f"fc_sample_frequency must be > 0, got '{raw}' in domesticAl_scenarios.xlsx"
        )

    if not value.is_integer():
        raise ValueError(
            f"fc_sample_frequency must be an integer number of rows, got '{raw}' in domesticAl_scenarios.xlsx"
        )

    sample_frequency = int(value)
    if sample_frequency <= 1:
        return None

    return sample_frequency

def fc_apply_beta_adjustment(separated_comps_df, separated_metadata, fc_beta):
    """
    Apply optional FC beta solute-trapping adjustment.

    Mechanism (per source stream and temperature pair):
    - trap_mass = min(fc_beta * frac_solid, frac_liquid)
    - new_frac_solid = frac_solid + trap_mass
    - new_frac_liquid = frac_liquid - trap_mass
    - new_solid_comp = (solid_comp*frac_solid + liquid_comp*trap_mass) / new_frac_solid

    If fc_beta is None, NaN, or <= 0, no adjustment is applied.
    """
    if separated_comps_df.empty or not separated_metadata:
        return separated_comps_df, separated_metadata

    if fc_beta is None or not np.isfinite(fc_beta) or fc_beta <= 0:
        return separated_comps_df, separated_metadata

    comps_df = separated_comps_df.copy()
    metadata_out = [dict(m) for m in separated_metadata]

    pair_map = {}
    for idx, m in enumerate(metadata_out):
        key = (int(m["source_eol_idx"]), int(m["temperature"]))
        if key not in pair_map:
            pair_map[key] = {}
        pair_map[key][m["phase"]] = idx

    adjusted_pairs = 0
    for key, phase_indices in pair_map.items():
        if "solid" not in phase_indices or "liquid" not in phase_indices:
            continue

        s_idx = phase_indices["solid"]
        l_idx = phase_indices["liquid"]
        solid_meta = metadata_out[s_idx]
        liquid_meta = metadata_out[l_idx]

        frac_s = float(solid_meta.get("frac_phase", 0.0))
        frac_l = float(liquid_meta.get("frac_phase", 0.0))
        if frac_s <= 0.0 or frac_l <= 0.0:
            continue

        trap_mass = min(fc_beta * frac_s, frac_l)
        if trap_mass <= 0.0:
            continue

        solid_name = solid_meta["separated_stream_name"]
        liquid_name = liquid_meta["separated_stream_name"]
        if solid_name not in comps_df.index or liquid_name not in comps_df.index:
            continue

        solid_comp = comps_df.loc[solid_name].to_numpy(dtype=float)
        liquid_comp = comps_df.loc[liquid_name].to_numpy(dtype=float)

        new_frac_s = frac_s + trap_mass
        new_frac_l = frac_l - trap_mass
        if new_frac_s <= 0.0:
            continue

        new_solid_comp = ((solid_comp * frac_s) + (liquid_comp * trap_mass)) / new_frac_s
        comps_df.loc[solid_name, :] = new_solid_comp

        solid_meta["frac_phase"] = new_frac_s
        liquid_meta["frac_phase"] = max(new_frac_l, 0.0)
        solid_meta["composition"] = new_solid_comp

        adjusted_pairs += 1

    print(f" Applied fc_beta={fc_beta} to {adjusted_pairs} FC solid/liquid temperature pairs")
    return comps_df, metadata_out


def _sanitize_label(s):
    if s is None:
        return ""
    out = str(s)
    out = out.replace(' ', '_')
    for ch in ['/', '\\', ':', '*', '?', '"', '<', '>', '|']:
        out = out.replace(ch, '')
    return out


def _comp_list_name_from_filename(filename):
    filename = str(filename)
    if filename.startswith('TCPython_'):
        filename = filename[len('TCPython_'):]
    if filename.endswith('.xlsx'):
        filename = filename[:-5]
    return filename


def _make_unique_basename(base, output_dir, comp_list_path):
    base = _sanitize_label(base)
    candidate = base
    suffix = 0
    existing_files = set()
    try:
        for f in os.listdir(output_dir):
            existing_files.add(f)
    except Exception:
        existing_files = set()

    existing_names_in_comp_list = set()
    try:
        if os.path.exists(comp_list_path):
            df = pd.read_excel(comp_list_path)
            # The comp-list uses the first column named 'Scrap Stream' to store filenames
            if 'Scrap Stream' in df.columns:
                existing_names_in_comp_list = set(
                    _comp_list_name_from_filename(name)
                    for name in df['Scrap Stream'].astype(str).tolist()
                )
    except Exception:
        existing_names_in_comp_list = set()

    while True:
        filename = f"TCPython_{candidate}.xlsx"
        if filename not in existing_files and candidate not in existing_names_in_comp_list:
            return candidate
        suffix += 1
        candidate = f"{base}-v{suffix}"


def _append_to_comp_list(comp_list_path, filename, composition_dict, elements_list):
    # The comp-list workbook expects the first column to be 'Scrap Stream'
    normalized_filename = _comp_list_name_from_filename(filename)
    row = {'Scrap Stream': normalized_filename}
    for elem in elements_list:
        row[elem] = composition_dict.get(elem, 0.0)

    print(f"[TCPython CompList] Appending row for '{normalized_filename}' to {comp_list_path}")

    if os.path.exists(comp_list_path):
        workbook = load_workbook(comp_list_path)
    else:
        backup_path = os.path.join(os.path.dirname(comp_list_path), 'TCPython_CompList_backup.xlsx')
        if os.path.exists(backup_path):
            workbook = load_workbook(backup_path)
        else:
            workbook = Workbook()
            default_sheet = workbook.active
            default_sheet.title = 'Key'
            workbook.create_sheet('Twitch explanations')

    if 'Key' not in workbook.sheetnames:
        raise ValueError("TCPython comp list workbook is missing the 'Key' worksheet")

    worksheet = workbook['Key']
    headers = [worksheet.cell(1, col).value for col in range(1, worksheet.max_column + 1)]
    if normalized_filename in [str(worksheet.cell(row, 1).value) for row in range(2, worksheet.max_row + 1)]:
        raise ValueError(f"Filename {normalized_filename} already present in comp list")

    new_row = worksheet.max_row + 1
    style_source_row = worksheet.max_row if worksheet.max_row >= 2 else 1
    for col_idx, header in enumerate(headers, start=1):
        cell = worksheet.cell(new_row, col_idx)
        source_cell = worksheet.cell(style_source_row, col_idx)
        cell._style = copy(source_cell._style)
        cell.font = copy(source_cell.font)
        cell.fill = copy(source_cell.fill)
        cell.border = copy(source_cell.border)
        cell.alignment = copy(source_cell.alignment)
        cell.number_format = source_cell.number_format
        cell.protection = copy(source_cell.protection)
        cell.value = row.get(header, None)

    workbook.save(comp_list_path)
    print(f"[TCPython CompList] Wrote {worksheet.max_row} total rows to {comp_list_path}")


def generate_and_register_tcpython(scenario_label, eol_stream_name, year, composition_dict, elements_list, tcpython_output_dir, comp_list_path):
    # Compute a unique base name locally (ensures no filename collision across outputs and comp list)
    base = f"{scenario_label}-{eol_stream_name}-{year}"
    base = _sanitize_label(base)
    unique_base = _make_unique_basename(base, tcpython_output_dir, comp_list_path)
    out_filename = f"TCPython_{unique_base}.xlsx"
    out_path = os.path.join(tcpython_output_dir, out_filename)

    os.makedirs(tcpython_output_dir, exist_ok=True)

    # Run the TC-Python helper script using the interpreter that has tc_python installed.
    # Allow overriding the python executable via the TCPYTHON_PYTHON_EXE environment variable.
    # print(f"Running TCPython for {scenario_label} - {eol_stream_name} ({year}) with output {out_filename}")
    tc_python_exe = os.environ.get('TCPYTHON_PYTHON_EXE', '/Users/alissatsai/.pyenv/versions/3.10.17/bin/python')
    runner = os.path.join(os.path.dirname(__file__), 'TC Python', 'run_tcpython_from_json.py')

    payload = {
        'unique_base': unique_base,
        'composition': composition_dict,
        'out_dir': tcpython_output_dir
    }

    import tempfile, subprocess
    with tempfile.NamedTemporaryFile(mode='w', suffix='.json', delete=False) as tf:
        json.dump(payload, tf)
        tf_name = tf.name

    try:
        proc = subprocess.run([tc_python_exe, runner, tf_name], capture_output=True, text=True)
    finally:
        try:
            os.remove(tf_name)
        except Exception:
            pass

    if proc.returncode != 0:
        # include stdout/stderr to aid debugging
        raise RuntimeError(f"TCPython runner failed (rc={proc.returncode})\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")

    try:
        stdout_lines = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
        if not stdout_lines:
            raise ValueError("TCPython runner produced no stdout")
        res = json.loads(stdout_lines[-1])
    except Exception as e:
        raise RuntimeError(f"Failed to parse TCPython runner output: {e}\nOutput was:\n{proc.stdout}")

    # Verify out_path matches expectation
    out_path_reported = res.get('out_path')
    out_filename_reported = res.get('out_filename')
    if not out_path_reported or not out_filename_reported:
        raise RuntimeError(f"TCPython runner returned unexpected result: {res}")

    # Register in comp list
    _append_to_comp_list(comp_list_path, out_filename_reported, composition_dict, elements_list)

    return unique_base


def fc_separate(eol_scrap_comps, separation_data, elements_list, 
                                                   num_scrap, eol_scrap_start_index,
                                                   fc_beta=None,
                                                   fc_sample_frequency=None,
                                                   tcpython_output_dir="TC Python/TCPython Outputs",
                                                   scenario_label=None,
                                                   scenario_year=None):
    """
    Orchestrate the full fractional crystallization separation workflow.
    
    Ties together: composition matching → TCPython loading → variant generation → 
    mass balance fractions array.
    
    Args:
        eol_scrap_comps: DataFrame with EOL scrap compositions (rows=stream names, cols=elements)
        separation_data: DataFrame with reference compositions for matching (from Excel)
        elements_list: List of element names (e.g., ['Si', 'Fe', 'Cu', ...])
        num_scrap: Current number of scrap streams (before separation)
        eol_scrap_start_index: Index where EOL scrap streams begin in supply array
        fc_beta: Optional solute-trapping factor. If None/<=0, adjustment is OFF.
        fc_sample_frequency: Optional row-step for TCPython temperature sampling.
            None uses all rows. Example: 10 keeps rows [0, 10, 20, ...].
        tcpython_output_dir: Path to TCPython output files
    
    Returns:
        result: Dict with all separation outputs:
        {
            "num_sep": int,  # Total number of separated stream variants
            "scrap_source": int,  # num_scrap + num_sep
            "separated_comps_df": DataFrame,  # New separated stream compositions
            "separated_supply": np.array,  # Quantities (all zeros initially)
            "fractions": np.array,  # 2D mass balance fractions
            "sep_structure": dict,  # Lookup structure for constraints
            "sep_metadata": list,  # Detailed tracking info
            "scrapsep_index": np.array,  # EOL indices eligible for separation
            "nonsep_index": np.array,  # Indices NOT eligible for separation
            "separation_success": bool  # Whether separation was performed
        }
    
    Raises:
        ValueError: If composition matching or TCPython loading fails
    """
    
    # Convert elements_list to regular Python list if it's a numpy array
    if isinstance(elements_list, np.ndarray):
        elements_list = elements_list.tolist()
    
    # Check if separation is needed
    if separation_data.empty:
        
        return {
            "num_sep": 0,
            "scrap_source": num_scrap,
            "separated_comps_df": pd.DataFrame(),
            "separated_supply": np.array([]),
            "fractions": np.array([]),
            "sep_structure": {},
            "sep_metadata": [],
            "scrapsep_index": np.array([]),
            "nonsep_index": np.arange(num_scrap),
            "separation_success": False
        }
    
    # Match each EOL scrap composition to a TCPython reference
    try:
        matches = fc_match_comps(
            eol_scrap_comps, 
            separation_data, 
            tolerance_percent=0.01,  # Small tolerance to absorb Excel/float round-tripping noise
            elements_list=elements_list
        )
    except ValueError as e:
        print(f"\n Separation failed: {e}")
        
        return {
            "num_sep": 0,
            "scrap_source": num_scrap,
            "separated_comps_df": pd.DataFrame(),
            "separated_supply": np.array([]),
            "fractions": np.array([]),
            "sep_structure": {},
            "sep_metadata": [],
            "scrapsep_index": np.array([]),
            "nonsep_index": np.arange(num_scrap),
            "separation_success": False
        }
    except Exception as e:
        print(f"\n Separation failed: {type(e).__name__}: {e}")
        
        return {
            "num_sep": 0,
            "scrap_source": num_scrap,
            "separated_comps_df": pd.DataFrame(),
            "separated_supply": np.array([]),
            "fractions": np.array([]),
            "sep_structure": {},
            "sep_metadata": [],
            "scrapsep_index": np.array([]),
            "nonsep_index": np.arange(num_scrap),
            "separation_success": False
        }
    # If any matched entries were marked as unmatched (label is None), generate TCPython files
    # and register them so subsequent loading will find them.
    unmatched = [(idx, info) for idx, info in matches.items() if info.get('label') is None]
    if unmatched:
        comp_list_path = os.path.join(os.path.dirname(__file__), 'TCPython_CompList.xlsx')
        for eol_idx, info in unmatched:
            eol_name = info.get('eol_stream_name')
            try:
                # Build composition_dict from eol_scrap_comps
                comp_vals = eol_scrap_comps.loc[eol_name, elements_list]
                composition_dict = {elements_list[i]: float(comp_vals.iloc[i]) for i in range(len(elements_list))}

                print(f"\n Generating TCPython for unmatched EOL stream '{eol_name}' with composition: {composition_dict}")

                gen_label = generate_and_register_tcpython(
                    scenario_label or 'scenario',
                    eol_name,
                    scenario_year or 'year',
                    composition_dict,
                    elements_list,
                    tcpython_output_dir,
                    comp_list_path
                )

                print(f"[TCPython CompList] Registered generated TCPython file '{gen_label}'")

                # Update matches dict so downstream loading uses the generated file
                matches[eol_idx]['label'] = gen_label
                matches[eol_idx]['separation_data_comp'] = np.asarray([composition_dict.get(el, 0.0) for el in elements_list], dtype=float)
                matches[eol_idx]['match_error'] = 0.0
                print(f" Generated and registered TCPython file for EOL stream '{eol_name}' as '{gen_label}'")

            except Exception as e:
                print(f"\n Error generating TCPython for unmatched EOL stream '{eol_name}': {e}")
                return {
                    "num_sep": 0,
                    "scrap_source": num_scrap,
                    "separated_comps_df": pd.DataFrame(),
                    "separated_supply": np.array([]),
                    "fractions": np.array([]),
                    "sep_structure": {},
                    "sep_metadata": [],
                    "scrapsep_index": np.array([]),
                    "nonsep_index": np.arange(num_scrap),
                    "separation_success": False
                }
    
    if not matches:
        
        return {
            "num_sep": 0,
            "scrap_source": num_scrap,
            "separated_comps_df": pd.DataFrame(),
            "separated_supply": np.array([]),
            "fractions": np.array([]),
            "sep_structure": {},
            "sep_metadata": [],
            "scrapsep_index": np.array([]),
            "nonsep_index": np.arange(num_scrap),
            "separation_success": False
        }
    
    # Generate 2×N variants for each matched stream (solid + liquid at each temperature)
    try:
        variants_result = fc_generate_separated_streams(
            matches, 
            eol_scrap_comps, 
            elements_list, 
            fc_sample_frequency=fc_sample_frequency,
            tcpython_output_dir=tcpython_output_dir
        )
    except Exception as e:
        print(f"\n Variant generation failed: {e}")
        print("Skipping separation for this scenario.")
        
        return {
            "num_sep": 0,
            "scrap_source": num_scrap,
            "separated_comps_df": pd.DataFrame(),
            "separated_supply": np.array([]),
            "fractions": np.array([]),
            "sep_structure": {},
            "sep_metadata": [],
            "scrapsep_index": np.array([]),
            "nonsep_index": np.arange(num_scrap),
            "separation_success": False
        }
    
    separated_comps_df = variants_result["separated_comps_df"]
    separated_supply = variants_result["separated_supply"]
    sep_metadata = variants_result["separated_metadata"]

    # Optional post-processing: trap part of liquid in solid to mimic imperfect
    # phase separation (solute trapping).
    separated_comps_df, sep_metadata = fc_apply_beta_adjustment(
        separated_comps_df,
        sep_metadata,
        fc_beta
    )

    # Convert local EOL indices (0..len(eol_scrap)-1) to global scrap indices
    # so constraints in optimize() reference the correct rows in supply/scrap variables.
    for metadata in sep_metadata:
        metadata["source_eol_idx"] = int(metadata["source_eol_idx"]) + int(eol_scrap_start_index)
    
    num_sep = len(sep_metadata)
    
    if num_sep == 0:
        
        return {
            "num_sep": 0,
            "scrap_source": num_scrap,
            "separated_comps_df": pd.DataFrame(),
            "separated_supply": np.array([]),
            "fractions": np.array([]),
            "sep_structure": {},
            "sep_metadata": [],
            "scrapsep_index": np.array([]),
            "nonsep_index": np.arange(num_scrap),
            "separation_success": False
        }
    
    # Build fractions array for mass balance constraints
    fractions, sep_structure = fc_build_sep_fractions(
        sep_metadata, 
        num_scrap, 
        num_sep
    )
    
    # Identify which original scrap indices are being separated
    scrapsep_index = np.unique([m["source_eol_idx"] for m in sep_metadata])
    nonsep_index = np.setdiff1d(np.arange(num_scrap), scrapsep_index)
    
    scrap_source = num_scrap + num_sep
    
    print(f"\n Separation: {num_sep} variants ({len(scrapsep_index)} EOL streams), {scrap_source} total scrap sources")
    
    return {
        "num_sep": num_sep,
        "scrap_source": scrap_source,
        "separated_comps_df": separated_comps_df,
        "separated_supply": separated_supply,
        "fractions": fractions,
        "sep_structure": sep_structure,
        "sep_metadata": sep_metadata,
        "scrapsep_index": scrapsep_index,
        "nonsep_index": nonsep_index,
        "separation_success": True
    }

def fc_match_comps(eol_comps_df, separation_data, tolerance_percent=0.1, elements_list=None):
    """
    Match EOL scrap compositions to separation_data rows using element-wise tolerance.
    
    For each EOL scrap stream, finds the closest matching row in separation_data based on 
    composition similarity. Requires EXACT label match in TCPython output folder to proceed.
    
    Args:
        eol_comps_df: DataFrame with EOL scrap compositions (rows=stream names, cols=elements)
        separation_data: DataFrame with reference compositions (rows=labels, cols=elements)
        tolerance_percent: Element-wise tolerance as percentage (default 0.1%)
        elements_list: List of element column names to compare. If None, uses all common columns.
    
    Returns:
        matches: Dict mapping EOL stream index -> {"label": str, "eol_stream_name": str, "match_error": float}
                where match_error is max absolute difference across elements (%)
        
    Raises:
        ValueError: If no match found OR 2+ matches found within tolerance for any EOL stream
    """
    
    if separation_data.empty:
        print("Separation_data is empty; no composition matching performed")
        return {}
    
    # Determine which elements to compare
    if elements_list is None:
        common_cols = eol_comps_df.columns.intersection(separation_data.columns)
        elements_list = common_cols.tolist()
    
    if not elements_list:
        raise ValueError("No common element columns between eol_comps_df and separation_data")
    
    matches = {}
    
    # Iterate through each EOL scrap stream
    for eol_idx, eol_stream_name in enumerate(eol_comps_df.index):
        eol_comp = eol_comps_df.loc[eol_stream_name, elements_list].values
        # Ensure it's a numpy array and convert to float
        eol_comp = np.asarray(eol_comp, dtype=float)
        
        # Find all separation_data rows within tolerance
        valid_matches = []
        
        for sep_label in separation_data.index:
            sep_comp = separation_data.loc[sep_label, elements_list].values
            # Ensure it's a numpy array and convert to float
            sep_comp = np.asarray(sep_comp, dtype=float)
            
            # Calculate relative percent error (relative to eol_comp)
            eps = 1e-9                                  # Small value to prevent division by zero
            differences = 100.0 * np.abs(eol_comp - sep_comp) / np.maximum(np.abs(eol_comp), eps)
            max_error = np.max(differences)  # Worst-case element error
            
            # Check if all elements are within tolerance (use .all() explicitly)
            if np.all(differences <= tolerance_percent):
                valid_matches.append({
                    "label": sep_label,
                    "sep_comp": sep_comp,
                    "max_error": max_error,
                    "element_errors": dict(zip(elements_list, differences.round(3)))
                })
        
        # Select best match based on number of valid options
        if len(valid_matches) == 0:
            # No matches within tolerance - mark as unmatched so caller can generate exact TCPython output
            match = {
                "label": None,
                "sep_comp": None,
                "max_error": None,
                "element_errors": {}
            }
            print(f" WARNING: No exact match within ±{tolerance_percent}% for EOL stream '{eol_stream_name}' (index {eol_idx}). Marking as unmatched (will attempt generation).")
        
        elif len(valid_matches) > 1:
            # Multiple matches found within tolerance - select the one with SMALLEST error
            match = min(valid_matches, key=lambda m: m["max_error"])
            print(f" Multiple matches found for EOL stream '{eol_stream_name}' (index {eol_idx}) within tolerance. Selecting the one with smallest error of {match['max_error']:.2f}%.")
        else:
            # Exactly 1 match: use it
            match = valid_matches[0]
            print(f" Matched EOL stream '{eol_stream_name}' (index {eol_idx}) to '{match['label']}' with error {match['max_error']:.2f}%")
        
        # Store the selected match
        matches[eol_idx] = {
            "label": match["label"],
            "eol_stream_name": eol_stream_name,
            "match_error": match["max_error"],
            "element_errors": match["element_errors"],
            "separation_data_comp": match["sep_comp"]
        }
    
    print(f" Matched {len(matches)}/{len(eol_comps_df)} EOL scrap streams")
    
    return matches

def fc_load_tcpython(label, tcpython_output_dir="TC Python/TCPython Outputs", elements_list=None):
    """
    Load fractional crystallization (Scheil) data from TCPython Excel file.
    
    Args:
        label: Stream label (e.g., "UM-F-150")
        tcpython_output_dir: Path to TCPython files
        elements_list: List of element names to extract, IN THE CORRECT ORDER.
                      Should match the columns in your compositions_data DataFrame.
                      Example: ['Si', 'Fe', 'Cu', 'Mn', 'Mg', 'Cr', 'Ni', 'Zn', 'Ti']
                      If None, defaults to standard order (but BE CAREFUL).
    
    Returns:
        separation_dict: {temp: {"frac_solid", "frac_liquid", "solid_comp", "liquid_comp"}}
        NOTE: Compositions are ordered to match elements_list
    """
    
    # Check cache first
    if label in _tcpython_cache:
        return _tcpython_cache[label]
    
    filepath = os.path.join(tcpython_output_dir, f"TCPython_{label}.xlsx")
    
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"TCPython file not found: {filepath}")
    
    # IMPORTANT: elements_list defines BOTH the order to extract AND the column mapping
    if elements_list is None:
        raise ValueError(f"  ERROR: elements_list is None. Please specify the elements to extract.")
    
    # TCPython file has columns: liqcomp_al, liqcomp_si, ..., solcomp_al, solcomp_si, ...
    # We'll extract in the order specified by elements_list
    expected_liq_cols = [f'liqcomp_{elem.lower()}' for elem in elements_list]
    expected_sol_cols = [f'solcomp_{elem.lower()}' for elem in elements_list]
    
    try:
        df = pd.read_excel(filepath, sheet_name=0)
    except Exception as e:
        raise ValueError(f"Error reading Excel file {filepath}: {e}")
    
    # Validate required columns exist
    missing_cols = set(expected_liq_cols + expected_sol_cols + ['temperature_C', 'mass_liquid', 'mass_solid']) - set(df.columns)
    if missing_cols:
        raise ValueError(f"Missing columns: {missing_cols}\nFound: {df.columns.tolist()}")
    
    print(f"   All required columns found")
    
    separation_dict = {}
    
    for idx, row in df.iterrows():
        temp = int(row['temperature_C'])
        frac_l = float(row['mass_liquid'])
        frac_s = float(row['mass_solid'])
        
        # Extract compositions IN THE ORDER SPECIFIED BY elements_list
        # This is CRITICAL for correct mapping
        liquid_comp = []
        solid_comp = []
        
        for elem in elements_list:  # Iterate in the order of elements_list
            liq_col = f'liqcomp_{elem.lower()}'
            sol_col = f'solcomp_{elem.lower()}'
            
            liq_val = float(row[liq_col]) if pd.notna(row[liq_col]) else 0.0
            sol_val = float(row[sol_col]) if pd.notna(row[sol_col]) else 0.0
            
            # Multiply by 100 to convert to percentage notation
            liquid_comp.append(liq_val * 100.0)
            solid_comp.append(sol_val * 100.0)
        
        separation_dict[temp] = {
            "frac_solid": frac_s,
            "frac_liquid": frac_l,
            "solid_comp": np.array(solid_comp),    # [Si_val, Fe_val, Cu_val, ...]
            "liquid_comp": np.array(liquid_comp)   # [Si_val, Fe_val, Cu_val, ...]
        }
    
    _tcpython_cache[label] = separation_dict
    return separation_dict

def fc_generate_separated_streams(matches, eol_comps_df, elements_list, fc_sample_frequency=None, tcpython_output_dir="TC Python/TCPython Outputs"):
    """
    Generate separated stream variants (solid/liquid at each temperature) for matched EOL streams.
    
    For each EOL stream that matched to a TCPython file, loads the temperature-dependent
    solidification data and creates 2×N new stream compositions (solid + liquid for each T).
    
    Args:
        matches: Dict from fc_match_comps() 
                {eol_idx: {"label": label_name, "eol_stream_name": name, ...}}
        eol_comps_df: DataFrame with original EOL stream compositions (for reference/validation)
        elements_list: List of element names in order (must match TCPython extraction order)
        fc_sample_frequency: Optional row-step for selecting TCPython temperature rows.
                    None uses all rows. Example: 10 keeps rows [0, 10, 20, ...].
        tcpython_output_dir: Path to TCPython output files
    
    Returns:
        result: Dict containing:
            {
                "separated_comps_df": DataFrame with all separated stream compositions
                    (rows = stream names, cols = elements),
                "separated_supply": np.array of quantities for separated streams 
                    (initially all zeros—optimization decides allocation),
                "separated_metadata": List of dicts tracking each separated stream:
                    [
                        {
                            "separated_idx": 0,  # Index in separated_comps_df / separated_supply
                            "source_eol_idx": 5,  # Original EOL stream index
                            "source_eol_name": "Twitch-PC1 EOL",
                            "temperature": 500,
                            "phase": "solid",  # or "liquid"
                            "label": "TCPython_UM-F-150",  # TCPython file label
                            "separated_stream_name": "Twitch-PC1 EOL__T500C_solid"
                        },
                        ...
                    ]
            }
    
    Raises:
        ValueError: If TCPython file cannot be loaded for a matched stream
    """
    
    import pandas as pd
    
    if not matches:
        return {
            "separated_comps_df": pd.DataFrame(),
            "separated_supply": np.array([]),
            "separated_metadata": []
        }
    
    separated_comp_rows = []  # List of Series to concatenate
    separated_supply_list = []  # Quantities (all start at zero)
    separated_metadata = []  # Tracking info
    separated_idx = 0  # Counter for flat indexing
    
    # Iterate through each matched EOL stream
    for eol_idx, match_info in matches.items():
        eol_label = match_info["label"]
        eol_stream_name = match_info["eol_stream_name"]
        
        try:
            # Load TCPython data for this matched stream
            sep_dict = fc_load_tcpython(
                eol_label, 
                tcpython_output_dir=tcpython_output_dir,
                elements_list=elements_list
            )
        except Exception as e:
            raise ValueError(
                f"Failed to load TCPython data for matched EOL stream '{eol_stream_name}' "
                f"(label: {eol_label}): {e}"
            )
        
        # Extract all temperatures and optionally downsample by row frequency.
        # Row-based sampling preserves the first row and then takes every Nth row.
        temperatures_all = sorted(sep_dict.keys())
        if fc_sample_frequency is None:
            temperatures = temperatures_all
        else:
            temperatures = temperatures_all[::fc_sample_frequency]

        if not temperatures:
            print(
                f" WARNING: No temperatures selected for '{eol_stream_name}' "
                f"with fc_sample_frequency={fc_sample_frequency}. Skipping stream."
            )
            continue
        
        # Create 2 variants (solid + liquid) for each temperature
        for temp in temperatures:
            temp_data = sep_dict[temp]
            
            # SOLID PHASE VARIANT
            solid_stream_name = f"{eol_stream_name}__T{temp}C_solid"
            solid_comp = temp_data["solid_comp"]
            solid_series = pd.Series(solid_comp, index=elements_list, name=solid_stream_name)
            
            separated_comp_rows.append(solid_series)
            separated_supply_list.append(0.0)  # Initially zero; optimization decides
            
            separated_metadata.append({
                "separated_idx": separated_idx,
                "source_eol_idx": eol_idx,
                "source_eol_name": eol_stream_name,
                "temperature": temp,
                "phase": "solid",
                "frac_phase": temp_data["frac_solid"],  # For tracking mass balance
                "label": eol_label,
                "separated_stream_name": solid_stream_name,
                "composition": solid_comp  # Store composition
            })
            
            separated_idx += 1
            
            # LIQUID PHASE VARIANT
            liquid_stream_name = f"{eol_stream_name}__T{temp}C_liquid"
            liquid_comp = temp_data["liquid_comp"]
            liquid_series = pd.Series(liquid_comp, index=elements_list, name=liquid_stream_name)
            
            separated_comp_rows.append(liquid_series)
            separated_supply_list.append(0.0)  # Initially zero; optimization decides
            
            separated_metadata.append({
                "separated_idx": separated_idx,
                "source_eol_idx": eol_idx,
                "source_eol_name": eol_stream_name,
                "temperature": temp,
                "phase": "liquid",
                "frac_phase": temp_data["frac_liquid"],  # For tracking mass balance
                "label": eol_label,
                "separated_stream_name": liquid_stream_name,
                "composition": liquid_comp  # Store composition
            })
            
            separated_idx += 1
    
    # Concatenate all separated compositions into a single DataFrame
    if separated_comp_rows:
        separated_comps_df = pd.concat(separated_comp_rows, axis=1).T
    else:
        separated_comps_df = pd.DataFrame()
    
    separated_supply = np.array(separated_supply_list, dtype=float)
    
    return {
        "separated_comps_df": separated_comps_df,
        "separated_supply": separated_supply,
        "separated_metadata": separated_metadata
    }

def fc_build_sep_fractions(separated_metadata, num_scrap, num_sep):
    """
    Build fractions array for mass balance constraints during separation.
    
    Creates a 2D structure that tracks which separated streams come from which 
    original EOL streams, and maintains the solid/liquid mass balance ratios 
    from TCPython data.
    
    Structure:
    - Rows: original EOL stream indices (0 to num_scrap-1)
    - Columns: separated stream indices (0 to num_sep-1)
    - Values: TCPython phase fractions (frac_solid or frac_liquid at separation temp)
    - Non-zero cells appear only for separated variants sourced from that EOL stream
    
    This enables constraints during optimization like:
    "If X kg is separated from EOL stream i at temp T, then:
     - X * frac_solid[T] goes to solid phase
     - X * frac_liquid[T] goes to liquid phase"
    
    Args:
        separated_metadata: List of dicts from fc_generate_separated_streams()
                           Each dict has: source_eol_idx, temperature, phase, frac_phase
        num_scrap: Number of original scrap streams (including EOL)
        num_sep: Total number of separated stream variants
    
    Returns:
        fractions: 2D numpy array (num_scrap × num_sep)
                  where fractions[source_eol_idx, sep_idx] = phase_fraction (or 0)
        
        sep_structure: Dict for easy lookup during constraint building
                      {
                          source_eol_idx: {
                              temp: {"solid": sep_idx, "liquid": sep_idx, "frac_s": float, "frac_l": float}
                          }
                      }
    """
    
    # Initialize fractions array (sparse, mostly zeros)
    fractions = np.zeros((num_scrap, num_sep), dtype=float)
    
    # Build lookup structure
    sep_structure = {}  # source_eol_idx -> {temp -> {solid/liquid -> sep_idx, frac_s, frac_l}}
    
    # Process each separated stream variant
    for metadata in separated_metadata:
        source_eol_idx = metadata["source_eol_idx"]
        sep_idx = metadata["separated_idx"]
        temperature = metadata["temperature"]
        phase = metadata["phase"]
        frac_phase = metadata["frac_phase"]
        
        # Set fraction value in array
        fractions[source_eol_idx, sep_idx] = frac_phase
        
        # Build sep_structure for constraint generation
        if source_eol_idx not in sep_structure:
            sep_structure[source_eol_idx] = {}
        
        if temperature not in sep_structure[source_eol_idx]:
            sep_structure[source_eol_idx][temperature] = {
                "solid": None,
                "liquid": None,
                "frac_s": None,
                "frac_l": None
            }
        
        # Store sep_idx and fraction for this phase
        if phase == "solid":
            sep_structure[source_eol_idx][temperature]["solid"] = sep_idx
            sep_structure[source_eol_idx][temperature]["frac_s"] = frac_phase
        elif phase == "liquid":
            sep_structure[source_eol_idx][temperature]["liquid"] = sep_idx
            sep_structure[source_eol_idx][temperature]["frac_l"] = frac_phase
    
    print(f" {num_sep} separation options built for {len(sep_structure)} EOL streams")
    
    return fractions, sep_structure

def calculate_emissions(emissions_data, model_vars=None, inputs=None, year=None):
    """Flexibly calculate emissions based on available data and model configuration
    
    Args:
        emissions_data: DataFrame with emissions factors indexed by process
        model_vars: Dictionary of Gurobi model variables (for optimization objective)
                   Keys: 'primary', 'secondary_virgin', 'scrap', 'secondary', etc.
        inputs: Dictionary from input_values (for post-optimization calculation)
                Contains num_scrap, scrap_source, prim_comp_df, etc.
        year: Year for emissions data lookup
    
    Returns:
        Gurobi expression (if model_vars provided) or float (if inputs provided)
    """
    if model_vars is None and inputs is None:
        raise ValueError("Must provide either model_vars (for optimization) or inputs (for calculation)")
    
    # Determine if we're in optimization mode or calculation mode
    optimization_mode = model_vars is not None
    
    # Extract available primary elements from emissions data
    available_elements = []
    element_names = ['Al', 'Cu', 'Mg', 'Mn', 'Si', 'Fe', 'Zn']
    emissions_factors = {}
    
    for elem in element_names:
        # Try multiple process name formats
        process_name_options = [
            f'Primary {elem}',
            f'Primary {elem} production',
            f'Primary {elem.lower()}',
            f'Primary {elem.lower()} production'
        ]
        
        for process_name in process_name_options:
            if process_name in emissions_data.index:
                emissions_factors[elem] = emissions_data.loc[process_name, year] if year else emissions_data.loc[process_name].iloc[0]
                available_elements.append(elem)
                break
    
    # Extract process emissions
    process_emissions = {}
    process_names = {
        'scrap_prep': 'Scrap',
        'sec_al': 'Secondary',
        'fc': 'Fractional',
        'libs': 'LIBS',
        'rolling': 'Sheet rolling',
        'blanking_stamping': 'Sheet blanking & stamping',
        'assembly': 'Vehicle assembly'
    }
    
    for key, prefix in process_names.items():
        matching = emissions_data.index[emissions_data.index.str.startswith(prefix)]
        if len(matching) > 0:
            process_emissions[key] = emissions_data.loc[matching[0], year] if year else emissions_data.loc[matching[0]].iloc[0]
        else:
            process_emissions[key] = 0.0  # If process not in data, use 0
    
    # Calculate emissions
    if optimization_mode:
        # Build Gurobi expression for optimization objective
        primary = model_vars['primary']
        secondary_virgin = model_vars['secondary_virgin']
        scrap = model_vars['scrap']
        secondary = model_vars['secondary']
        num_scrap = model_vars['num_scrap']
        scrap_source = model_vars['scrap_source']
        prim_comp = model_vars['prim_comp']
        
        # Map element names to indices in prim_comp
        # Need to get element order from prim_comp_df if available
        element_indices = {}
        if 'prim_comp_df' in model_vars and model_vars['prim_comp_df'] is not None:
            prim_comp_df = model_vars['prim_comp_df']
            for idx, row_name in enumerate(prim_comp_df.index):
                for elem in available_elements:
                    if elem in row_name and 'Primary' in row_name:
                        element_indices[elem] = idx
                        break
        else:
            # Fallback: assume standard order [Si, Fe, Cu, Mn, Mg, Cr, Ni, Zn, Ti]
            # Map only available elements
            standard_order = ['Al', 'Si', 'Fe', 'Cu', 'Mn', 'Mg', 'Cr', 'Ni', 'Zn', 'Ti']
            for elem in available_elements:
                if elem in standard_order[:len(prim_comp)]:
                    element_indices[elem] = standard_order.index(elem)
        
        emissions_expr = 0
        
        # Primary material emissions (for each element)
        for elem in available_elements:
            if elem in element_indices:
                idx = element_indices[elem]
                emissions_expr += emissions_factors[elem] * primary.sum("*", idx)
                emissions_expr += emissions_factors[elem] * secondary_virgin.sum("*", idx)
        
        # Scrap preparation emissions
        if process_emissions['scrap_prep'] != 0:
            emissions_expr += process_emissions['scrap_prep'] * (scrap.sum("*", 0) + sum(scrap.sum("*", i) for i in range(num_scrap, scrap_source)))
        
        # Secondary aluminum production emissions
        if process_emissions['sec_al'] != 0:
            emissions_expr += process_emissions['sec_al'] * secondary.sum()
        
        # Fractional crystallization emissions (only for separated scrap)
        if process_emissions['fc'] != 0:
            emissions_expr += process_emissions['fc'] * sum(scrap.sum("*", i) for i in range(num_scrap, scrap_source))
        
        # LIBS emissions (if applicable)
        if process_emissions['libs'] != 0:
            emissions_expr += process_emissions['libs'] * sum(scrap.sum("*", i) for i in range(num_scrap, scrap_source))
        
        return emissions_expr
    
    else:
        # Post-optimization calculation mode
        gurobi_output = inputs.get('gurobi_output', None)
        num_scrap = inputs['num_scrap']
        
        # Get prim_comp_df to map elements to indices
        prim_comp_df = inputs.get('prim_comp_df', None)
        scrap_source = inputs.get('scrap_source', num_scrap)
        eol_scrapsum_RR = inputs.get('eol_scrapsum_RR', None)
        demand = inputs.get('demand', None)

        # Optional precomputed aggregates (fast path)
        primary_plus_secvirg_by_idx = inputs.get('primary_plus_secvirg_by_idx', None)
        secondary_total_precomputed = inputs.get('secondary_total', None)
        scrap_separated_rr_precomputed = inputs.get('scrap_separated_rr', None)

        # Fallback to legacy extraction if precomputed values are not available
        if primary_plus_secvirg_by_idx is None or secondary_total_precomputed is None or scrap_separated_rr_precomputed is None:
            if gurobi_output is None:
                raise ValueError("gurobi_output is required when precomputed emissions aggregates are missing")

            primary = {k: v for k, v in gurobi_output.items() if 'Primary Material' in k}
            scrap = {k: v for k, v in gurobi_output.items() if 'Scrap Material' in k}
            secondary_virgin = {k: v for k, v in gurobi_output.items() if 'Virgin Material for Secondary Production' in k}
            secondary = {k: v for k, v in gurobi_output.items() if 'Secondary Material Total' in k}

            primary_plus_secvirg_by_idx = {}
            var_idx_pattern = re.compile(r"\[(\d+),(\d+)\]$")

            for var_name, val in primary.items():
                m_idx = var_idx_pattern.search(var_name)
                if m_idx:
                    idx = int(m_idx.group(2))
                    primary_plus_secvirg_by_idx[idx] = primary_plus_secvirg_by_idx.get(idx, 0.0) + val[0]

            for var_name, val in secondary_virgin.items():
                m_idx = var_idx_pattern.search(var_name)
                if m_idx:
                    idx = int(m_idx.group(2))
                    primary_plus_secvirg_by_idx[idx] = primary_plus_secvirg_by_idx.get(idx, 0.0) + val[0]

            secondary_total_precomputed = sum(v[0] for v in secondary.values())

            scrap_separated_rr_precomputed = 0.0
            for var_name, val in scrap.items():
                m_idx = var_idx_pattern.search(var_name)
                if not m_idx:
                    continue
                source_idx = int(m_idx.group(2))
                if num_scrap <= source_idx < scrap_source:
                    scrap_separated_rr_precomputed += val[0]
        
        # Map element names to indices
        element_indices = {}
        if prim_comp_df is not None and available_elements:
            for idx, row_name in enumerate(prim_comp_df.index):
                # Match elements more flexibly - check if element appears in row name
                for elem in available_elements:
                    # Check various patterns: "Primary Al", "Primary Aluminum", or just element name
                    if (elem in row_name or 
                        (elem == 'Al' and 'Aluminum' in row_name) or
                        (elem == 'Si' and 'Silicon' in row_name) or
                        (elem == 'Fe' and 'Iron' in row_name) or
                        (elem == 'Cu' and 'Copper' in row_name) or
                        (elem == 'Mn' and 'Manganese' in row_name) or
                        (elem == 'Mg' and 'Magnesium' in row_name) or
                        (elem == 'Zn' and 'Zinc' in row_name)):
                        element_indices[elem] = idx
                        break
        
        emissions_total = 0.0
        
        # Primary material emissions
        for elem in available_elements:
            if elem in element_indices:
                idx = element_indices[elem]
                elem_amount = primary_plus_secvirg_by_idx.get(idx, 0.0)
                elem_emissions = emissions_factors[elem] * elem_amount
                emissions_total += elem_emissions
        # print(f"       Cumulative emissions: {emissions_total:.2f} kg CO2-eq")
        
        # Scrap preparation emissions (EOL scrap only)
        if process_emissions['scrap_prep'] != 0 and eol_scrapsum_RR is not None:
            scrap_prep_emissions = process_emissions['scrap_prep'] * eol_scrapsum_RR
            emissions_total += scrap_prep_emissions
        
        # Secondary aluminum production emissions
        if process_emissions['sec_al'] != 0:
            sec_al_emissions = process_emissions['sec_al'] * secondary_total_precomputed
            emissions_total += sec_al_emissions
        
        # Fractional crystallization emissions (only separated scrap)
        # print(f"\n--- Fractional Crystallization Emissions ---")
        if process_emissions['fc'] != 0:
            fc_emissions = process_emissions['fc'] * scrap_separated_rr_precomputed
            emissions_total += fc_emissions
            # print(f"  Separated scrap: {scrap_separated:.2f} kg × {process_emissions['fc']:.3f} = {fc_emissions:.2f} kg CO2-eq")
        # else:
            # print(f"  FC factor is 0, skipping")
        
        # LIBS emissions (if applicable)
        if process_emissions['libs'] != 0:
            libs_emissions = process_emissions['libs'] * scrap_separated_rr_precomputed
            emissions_total += libs_emissions
        
        # Rolling emissions (based on demand)
        if process_emissions['rolling'] != 0 and demand is not None:
            total_demand = sum(demand)
            rolling_amount = 0.66 * total_demand
            rolling_emissions = process_emissions['rolling'] * rolling_amount
            emissions_total += rolling_emissions
        
        # Blanking & Stamping emissions (based on demand)
        if process_emissions['blanking_stamping'] != 0 and demand is not None:
            total_demand = sum(demand)
            blanking_amount = 0.66 * 0.95 * 0.70 * total_demand
            blanking_emissions = process_emissions['blanking_stamping'] * blanking_amount
            emissions_total += blanking_emissions
        
        # Assembly emissions (based on demand)
        if process_emissions['assembly'] != 0 and demand is not None:
            total_demand = sum(demand)
            assembly_amount = 0.66 * 0.95 * 0.70 * 0.995 * total_demand
            assembly_emissions = process_emissions['assembly'] * assembly_amount
            emissions_total += assembly_emissions
        
        # Convert from kg CO2-eq to kt CO2-eq
        return emissions_total / 1_000_000

def result_calculations(model, year, scenario):
    '''Function that calculates key values from the optimization output'''

    t_results_start = time.perf_counter()

    input = getattr(model, "_inputs", None)
    if input is None:
        input = input_values(year, scenario)
    num_scrap = input["num_scrap"]
    furnace_yield = input["furnace_yield"]
    demand = input["demand"]
    forming_scrap_df = input["forming_scrap_df"]
    fabrication_scrap_df = input["fabrication_scrap_df"]
    eol_scrap_df = input["eol_scrap_df"]
    eol_scrap_comps = input["eol_scrap_comps"]
    product_list = input["product_list"]
    
    # Get original scrap quantities before collection rates and scrap processing yields
    loaded_data = input.get("loaded_data")
    if loaded_data is None:
        loaded_data = load_data(year, scenario)
    forming_scrap_by_alloy_data = loaded_data["forming_scrap_by_alloy_data"]
    fabrication_scrap_by_alloy_data = loaded_data["fabrication_scrap_by_alloy_data"]
    supply_data = loaded_data["supply_data"]
    
    # Get original quantities for the specified year
    # Filter original_scrap to only include product_list alloys
    all_original_forming_scrap = forming_scrap_by_alloy_data[year]
    original_forming_scrap = all_original_forming_scrap[all_original_forming_scrap.index.isin(product_list)]
    all_original_fabrication_scrap = fabrication_scrap_by_alloy_data[year]
    original_fabrication_scrap = all_original_fabrication_scrap[all_original_fabrication_scrap.index.isin(product_list)]
    all_original_eol_scrap = supply_data[year]
    original_eol_scrap = all_original_eol_scrap[all_original_eol_scrap.index.isin(product_list)]
    # print("original_eol_scrap:", original_eol_scrap)
    
    gurobi_output = {}
    for v in model.getVars():
        gurobi_output[v.varName] = [v.x]

    # Extract and process key variables and information from gurobi_output
    primary = {k: v for k, v in gurobi_output.items() if 'Primary' in k}
    scrap = {k: v for k, v in gurobi_output.items() if 'Scrap Material' in k}
    unsep = {k: v for k, v in gurobi_output.items() if 'Scrap Supply TOTAL' in k}
    sep = {k: v for k, v in gurobi_output.items() if 'Separated Supply TOTAL' in k}
    secondary_virgin = {k: v for k, v in gurobi_output.items() if 'Virgin' in k and 'Secondary' in k}
    secondary = {k: v for k, v in gurobi_output.items() if 'Secondary' in k and 'Total' not in k}

    # Scrap values are labeled with indices [x, y], where x is the index of the product alloy [0, num_products - 1] and 
    # y is the index of the scrap stream [0, num_scrap -1]. 
    # Scrap streams 0 through len(forming_scrap_df) - 1 are forming scrap streams
    # Scrap streams len(forming_scrap_df) through len(forming_scrap_df) + len(fabrication_scrap_df) - 1 are fabrication scrap streams
    # Scrap streams len(forming_scrap_df) + len(fabrication_scrap_df) through len(forming_scrap_df) + len(fabrication_scrap_df) + len(eol_scrap_df) - 1 are EOL scrap streams.

    # 0 -> 101 (len(forming_scrap_df) - 1) = forming scrap streams
    # 102 -> 121 (len(forming_scrap_df)) -> (len(forming_scrap_df) + len(fabrication_scrap_df) - 1) = fabrication scrap streams
    # 122 -> 133 (len(forming_scrap_df) + len(fabrication_scrap_df)) -> (num_scrap) = EOL scrap streams
    # print(scrap)
    # print("Number of product alloys: %d" % num_products)
    # print("Number of scrap streams: %d" % num_scrap)
    # print("Number of forming scrap streams: %d" % len(forming_scrap_df))
    # print("Number of fabrication scrap streams: %d" % len(fabrication_scrap_df))
    # print("Number of EOL scrap streams: %d" % len(eol_scrap_df))

    # Extract forming scrap streams from scrap dictionary
    forming_indices = range(len(forming_scrap_df))
    forming_pattern = re.compile(r",(" + "|".join(str(i) for i in forming_indices) + r")\]")
    forming_scrap = {k: v for k, v in scrap.items() if forming_pattern.search(k)}

    # print("forming_scrap:\n", forming_scrap)

    # Extract fabrication scrap streams from scrap dictionary
    fabrication_indices = range(len(forming_scrap_df), len(forming_scrap_df) + len(fabrication_scrap_df))
    fabrication_pattern = re.compile(r",(" + "|".join(str(i) for i in fabrication_indices) + r")\]")
    fabrication_scrap = {k: v for k, v in scrap.items() if fabrication_pattern.search(k)}

    # print("fabrication_scrap:\n", fabrication_scrap)

    # Extract EOL scrap streams from scrap dictionary
    eol_indices = range(len(forming_scrap_df) + len(fabrication_scrap_df), num_scrap)
    eol_pattern = re.compile(r",(" + "|".join(str(i) for i in eol_indices) + r")\]")
    eol_scrap = {k: v for k, v in scrap.items() if eol_pattern.search(k)}

    # print("eol_scrap:\n", eol_scrap)
    # exit()


    # print(primary)
    # print(sum(v[0] for v in secondary_virgin.values()))
    # print("secondary_virgin:\n", secondary_virgin)
    # exit()

    # Sum of all primary material used before and after melt loss
    prim_preML = sum(v[0] for v in primary.values())
    prim_postML = furnace_yield * prim_preML

    print("Total amount of primary virgin material used (before melt loss): %g" % prim_preML)
    print("Total amount of primary virgin material used (post melt loss): %g \n" % prim_postML)

    # exit()

    # Sum of all secondary virgin material used before and after melt loss
    secvirg_preML = sum(v[0] for v in secondary_virgin.values())
    secvirg_postML = furnace_yield * secvirg_preML

    print("Total amount of secondary virgin material used (before melt loss): %g" % secvirg_preML)
    print("Total amount of secondary virgin material used (post melt loss): %g \n" % secvirg_postML)


    # Sum of forming scrap used
    forming_scrapsum_RR = sum(v[0] for v in forming_scrap.values())
    forming_scrapsum_RC = forming_scrapsum_RR * furnace_yield

    totalforming = sum(forming_scrap_df)
    original_totalforming = sum(original_forming_scrap)

    print("Total forming scrap used (before melt loss): %g" % forming_scrapsum_RR)
    print("Total forming scrap used (post melt loss): %g" % forming_scrapsum_RC)
    print("Total forming scrap generated: %g" % original_totalforming)
    print("Total forming scrap available: %g \n" % totalforming)

    fabrication_scrapsum_RR = sum(v[0] for v in fabrication_scrap.values())
    fabrication_scrapsum_RC = fabrication_scrapsum_RR * furnace_yield

    totalfabrication = sum(fabrication_scrap_df)
    original_totalfabrication = sum(original_fabrication_scrap)

    print("Total fabrication scrap used (before melt loss): %g" % fabrication_scrapsum_RR)
    print("Total fabrication scrap used (post melt loss): %g" % fabrication_scrapsum_RC)
    print("Total fabrication scrap generated: %g" % original_totalfabrication)
    print("Total fabrication scrap available: %g \n" % totalfabrication)

    # exit()

    # Extract separated scrap from the model
    num_sep = input["num_sep"]
    scrapsep_index = input["scrapsep_index"]
    sep_metadata = input["sep_metadata"]
    
    # Extract separated scrap streams from scrap dictionary (indices start at num_scrap)
    sep_scrap = {}
    if num_sep > 0:
        separated_indices = range(num_scrap, num_scrap + num_sep)
        separated_pattern = re.compile(r",(" + "|".join(str(i) for i in separated_indices) + r")\]")
        sep_scrap = {k: v for k, v in scrap.items() if separated_pattern.search(k)}
    
    # Calculate separated scrap total
    sep_scrapsum_RR = sum(v[0] for v in sep_scrap.values())
    sep_scrapsum_RC = sep_scrapsum_RR * furnace_yield
    
    # Combine EOL and separated scrap for total EOL accounting
    eol_scrapsum_RR = sum(v[0] for v in eol_scrap.values()) + sep_scrapsum_RR
    eol_scrapsum_RC = eol_scrapsum_RR * furnace_yield

    totaleol = sum(eol_scrap_df)
    original_totaleol = sum(original_eol_scrap)

    print("Total EOL scrap used (before melt loss): %g" % eol_scrapsum_RR)
    print("Total EOL scrap used (post melt loss): %g" % eol_scrapsum_RC)
    print("Total EOL scrap generated: %g" % original_totaleol)
    print("Total EOL scrap available: %g \n" % totaleol)

    scrapsum_RR = forming_scrapsum_RR + fabrication_scrapsum_RR + eol_scrapsum_RR
    scrapsum_RC = forming_scrapsum_RC + fabrication_scrapsum_RC + eol_scrapsum_RC
    total_scrap = totalforming + totalfabrication + totaleol
    original_total_scrap = original_totalforming + original_totalfabrication + original_totaleol

    print("Total scrap used (before melt loss): %g" % scrapsum_RR)
    print("Total scrap used (post melt loss): %g" % scrapsum_RC)
    print("Total scrap generated: %g" % original_total_scrap)
    print("Total scrap available: %g \n" % total_scrap)

    total_demand = sum(demand)

    print("Total demand: %g \n" % total_demand)


    # RR denominators should reflect scrap volumes available to the optimization model
    RR = scrapsum_RR/original_total_scrap
    RC = scrapsum_RC/total_demand

    RR_EOL = eol_scrapsum_RR/original_totaleol
    RC_EOL = eol_scrapsum_RC/total_demand

    RR_forming = forming_scrapsum_RR/original_totalforming
    RC_forming = forming_scrapsum_RC/total_demand

    RR_fabrication = fabrication_scrapsum_RR/original_totalfabrication
    RC_fabrication = fabrication_scrapsum_RC/total_demand

    RR_manuf = (forming_scrapsum_RR + fabrication_scrapsum_RR) / (original_totalforming + original_totalfabrication)
    RC_manuf = (forming_scrapsum_RC + fabrication_scrapsum_RC) / total_demand

    print("RR: %g" % RR)
    print("RC: %g" % RC)
    print("EOL scrap RR: %g" % RR_EOL)
    print("EOL scrap RC: %g" % RC_EOL)
    print("Forming scrap RR: %g" % RR_forming)
    print("Forming scrap RC: %g" % RC_forming)
    print("Fabrication scrap RR: %g" % RR_fabrication)
    print("Fabrication scrap RC: %g" % RC_fabrication)
    print("Manufacturing scrap RR: %g" % RR_manuf)
    print("Manufacturing scrap RC: %g" % RC_manuf)

    # Calculate individual scrap stream RR and RC values
    # Get necessary data for individual stream calculations
    product_list = input["product_list"]
    forming_scrap_df = input["forming_scrap_df"]
    fabrication_scrap_df = input["fabrication_scrap_df"]
    eol_scrap_df = input["eol_scrap_df"]
    
    # For EOL mixed streams, calculate the "generated" mixed stream quantities
    # before collection rates and scrap processing yields are applied
    eol_mix_scenario = loaded_data["scenario_row"]["eol_mix_scenario"].values[0]
    eol_to_mix = build_mix_list(product_list, eol_mix_scenario)

    # quit()
    
    # Calculate EOL mixed stream generated quantities (before collection rates/processing yields)
    eol_generated_mixed_quantities = {}
    if eol_to_mix:  # If there are mixed streams
        supply_data_current = loaded_data["supply_data"]
        all_eolscrap_generated = supply_data_current[year]  # Before collection rates and processing yields
        mix_eol_fraction = input["mix_eol_fraction"]
        
        for stream in eol_to_mix:
            if "label" in stream:
                # Calculate the generated quantity for this mixed stream (before collection rates and processing yields)
                alloys = stream["alloys"]
                # Sum up the original quantities of constituent alloys
                generated_quantity = sum(all_eolscrap_generated[alloy] * mix_eol_fraction[alloy] 
                                       for alloy in alloys if alloy in all_eolscrap_generated.index and alloy in mix_eol_fraction.index)
                eol_generated_mixed_quantities[stream["label"]] = generated_quantity
    
    # Calculate individual stream RR and RC values
    individual_stream_rr = {}
    individual_stream_rc = {}
    
    # For forming scrap streams
    forming_scrap_labels = forming_scrap_df.index.tolist()
    for forming_label in forming_scrap_labels:
        # Get used quantity from optimization results
        used_quantity = 0
        # Sum across all products for this scrap stream
        forming_idx = forming_scrap_labels.index(forming_label)
        for prod_idx in range(input["num_products"]):
            var_name = f"Scrap Material[{prod_idx},{forming_idx}]"
            if var_name in gurobi_output:
                used_quantity += gurobi_output[var_name][0]
        
        # For mixed streams, use the quantity from forming_scrap_df (generated mixed stream quantity)
        # For individual streams, use original scrap generation
        if forming_label in forming_scrap_df.index:
            generated_quantity = forming_scrap_df[forming_label]
        else:
            # Try to find individual alloy in original data
            alloy_name = forming_label.replace(' forming scrap', '')
            if alloy_name in original_forming_scrap.index:
                generated_quantity = original_forming_scrap[alloy_name]
            else:
                generated_quantity = 0
        
        if generated_quantity > 0:
            individual_stream_rr[forming_label] = used_quantity / generated_quantity
        else:
            individual_stream_rr[forming_label] = 0
        individual_stream_rc[forming_label] = (used_quantity * furnace_yield) / total_demand
    
    # For fabrication scrap streams
    fabrication_scrap_labels = fabrication_scrap_df.index.tolist()
    for fabrication_label in fabrication_scrap_labels:
        # Get used quantity from optimization results
        used_quantity = 0
        # Sum across all products for this scrap stream
        fabrication_idx = len(forming_scrap_labels) + fabrication_scrap_labels.index(fabrication_label)
        for prod_idx in range(input["num_products"]):
            var_name = f"Scrap Material[{prod_idx},{fabrication_idx}]"
            if var_name in gurobi_output:
                used_quantity += gurobi_output[var_name][0]
        
        # For mixed streams, use the quantity from fabrication_scrap_df (generated mixed stream quantity)
        # For individual streams, use original scrap generation
        if fabrication_label in fabrication_scrap_df.index:
            generated_quantity = fabrication_scrap_df[fabrication_label]
        else:
            # Try to find individual alloy in original data
            alloy_name = fabrication_label.replace(' fabrication scrap', '')
            if alloy_name in original_fabrication_scrap.index:
                generated_quantity = original_fabrication_scrap[alloy_name]
            else:
                generated_quantity = 0
        
        if generated_quantity > 0:
            individual_stream_rr[fabrication_label] = used_quantity / generated_quantity
        else:
            individual_stream_rr[fabrication_label] = 0
        individual_stream_rc[fabrication_label] = (used_quantity * furnace_yield) / total_demand
    
    # For EOL scrap streams
    eol_scrap_labels = eol_scrap_df.index.tolist()
    for eol_label in eol_scrap_labels:
        # Get used quantity from optimization results
        used_quantity = 0
        # Sum across all products for this scrap stream
        eol_idx = len(forming_scrap_labels) + len(fabrication_scrap_labels) + eol_scrap_labels.index(eol_label)
        for prod_idx in range(input["num_products"]):
            var_name = f"Scrap Material[{prod_idx},{eol_idx}]"
            if var_name in gurobi_output:
                used_quantity += gurobi_output[var_name][0]
        
        # For EOL streams, we need the generated quantity (before collection rates/processing yields)
        generated_quantity = 0
        
        if eol_label in eol_generated_mixed_quantities:
            # This is a mixed EOL stream
            generated_quantity = eol_generated_mixed_quantities[eol_label]
        elif eol_label in eol_scrap_df.index:
            # This could be an individual stream that appears in the DataFrame
            # We need to find the corresponding original quantity
            alloy_name = eol_label.replace(' EOL scrap', '')
            if alloy_name in original_eol_scrap.index:
                generated_quantity = original_eol_scrap[alloy_name]
        else:
            # Try to find individual alloy in original data
            alloy_name = eol_label.replace(' EOL scrap', '')
            if alloy_name in original_eol_scrap.index:
                generated_quantity = original_eol_scrap[alloy_name]
        
        if generated_quantity > 0:
            individual_stream_rr[eol_label] = used_quantity / generated_quantity
        else:
            individual_stream_rr[eol_label] = 0
        individual_stream_rc[eol_label] = (used_quantity * furnace_yield) / total_demand

    t_pre_emissions_end = time.perf_counter()
    print(f"[TIMER] result_calculations pre-emissions ({scenario}, {year}): {t_pre_emissions_end - t_results_start:.2f}s")

    ##################################################################################################################################
    '''Calculate emissions for all three scenarios (frozen, moderate, aggressive)'''
    ##################################################################################################################################
    t_emissions_start = time.perf_counter()
    
    # print("\nCalculating emissions for all scenarios...")

    # Precompute aggregates used by emissions calculation so all three emissions
    # scenarios can reuse the same parsed variable totals.
    var_idx_pattern = re.compile(r"\[(\d+),(\d+)\]$")

    primary_plus_secvirg_by_idx = {}
    for var_name, val in primary.items():
        m_idx = var_idx_pattern.search(var_name)
        if m_idx:
            idx = int(m_idx.group(2))
            primary_plus_secvirg_by_idx[idx] = primary_plus_secvirg_by_idx.get(idx, 0.0) + val[0]

    for var_name, val in secondary_virgin.items():
        m_idx = var_idx_pattern.search(var_name)
        if m_idx:
            idx = int(m_idx.group(2))
            primary_plus_secvirg_by_idx[idx] = primary_plus_secvirg_by_idx.get(idx, 0.0) + val[0]

    secondary_total = sum(v[0] for v in secondary.values())

    scrap_source = input.get('scrap_source', num_scrap)
    scrap_separated_rr = 0.0
    for var_name, val in scrap.items():
        m_idx = var_idx_pattern.search(var_name)
        if not m_idx:
            continue
        source_idx = int(m_idx.group(2))
        if num_scrap <= source_idx < scrap_source:
            scrap_separated_rr += val[0]
    
    # Prepare inputs for emissions calculation
    emissions_inputs = {
        'gurobi_output': gurobi_output,
        'num_scrap': num_scrap,
        'scrap_source': scrap_source,
        'prim_comp_df': input.get('prim_comp_df', None),
        'eol_scrapsum_RR': eol_scrapsum_RR,
        'demand': input.get('demand', None),
        'primary_plus_secvirg_by_idx': primary_plus_secvirg_by_idx,
        'secondary_total': secondary_total,
        'scrap_separated_rr': scrap_separated_rr
    }
    
    # Calculate emissions for each scenario
    emissions_frozen = calculate_emissions(
        input["emissions_data_frozen"],
        inputs=emissions_inputs,
        year=year
    )
    
    emissions_moderate = calculate_emissions(
        input["emissions_data_moderate"],
        inputs=emissions_inputs,
        year=year
    )
    
    emissions_aggressive = calculate_emissions(
        input["emissions_data_aggressive"],
        inputs=emissions_inputs,
        year=year
    )

    t_emissions_end = time.perf_counter()
    print(f"[TIMER] emissions calculations ({scenario}, {year}): {t_emissions_end - t_emissions_start:.2f}s")
    
    print(f"Emissions (frozen): {emissions_frozen:.6f} kt CO2-eq")
    print(f"Emissions (moderate): {emissions_moderate:.6f} kt CO2-eq")
    print(f"Emissions (aggressive): {emissions_aggressive:.6f} kt CO2-eq")
    print(f"[TIMER] result_calculations total ({scenario}, {year}): {t_emissions_end - t_results_start:.2f}s")

    output = {
        "prim_preML": prim_preML,
        "secvirg_preML": secvirg_preML,
        "forming_scrapsum_RR": forming_scrapsum_RR,
        "fabrication_scrapsum_RR": fabrication_scrapsum_RR,
        "eol_scrapsum_RR": eol_scrapsum_RR,
        "RR": RR,
        "RC": RC,
        "RR_EOL": RR_EOL,
        "RC_EOL": RC_EOL,
        "RR_forming": RR_forming,
        "RC_forming": RC_forming,
        "RR_fabrication": RR_fabrication,
        "RC_fabrication": RC_fabrication,
        "RR_manuf": RR_manuf,
        "RC_manuf": RC_manuf,
        "individual_stream_rr": individual_stream_rr,
        "individual_stream_rc": individual_stream_rc,
        "forming_scrap_labels": forming_scrap_labels,
        "fabrication_scrap_labels": fabrication_scrap_labels,
        "eol_scrap_labels": eol_scrap_labels,
        "emissions_frozen": emissions_frozen,
        "emissions_moderate": emissions_moderate,
        "emissions_aggressive": emissions_aggressive,
        "eol_scrap_comps": eol_scrap_comps
    }

    return output

def decode_constraint_name(constraint_name, indices, product_list, elements_list, scrap_labels=None):
    """Helper function to decode constraint names based on their type and indices.
    
    Args:
        constraint_name: The original constraint name string
        indices: List of extracted indices
        product_list: List of product names
        elements_list: List of element names
        scrap_labels: List/index of scrap stream labels (optional)
        
    Returns:
        Decoded constraint name string
    """
    try:
        # Handle composition constraints with 2 indices [product, element]
        if "composition" in constraint_name.lower() and len(indices) >= 2:
            a, b = int(indices[0]), int(indices[1])
            if "Lower" in constraint_name:
                low_or_up = "Lower"
            elif "Upper" in constraint_name:
                low_or_up = "Upper"
            else:
                low_or_up = "Bound"
            
            if "secondary" in constraint_name.lower():
                prim_or_sec = "secondary"
            elif "primary" in constraint_name.lower():
                prim_or_sec = "primary"
            else:
                prim_or_sec = ""
            
            decoded = f"{low_or_up} bound on {elements_list[b]} in {product_list[a]}"
            if prim_or_sec:
                decoded += f"({prim_or_sec})"
            return decoded
        
        # Handle single-index constraints
        elif len(indices) >= 1:
            idx = int(indices[0])
            
            # Determine if this constraint is scrap-indexed or product-indexed based on constraint name
            scrap_keywords = [
                "scrap supply", "eol source", "mass balance", "supply constraint",
                "zero solid", "zero liquid", "phase ratio"
            ]
            is_scrap_indexed = any(keyword in constraint_name.lower() for keyword in scrap_keywords)
            
            # Try scrap decoding if scrap_labels available and constraint appears scrap-indexed
            if is_scrap_indexed and scrap_labels is not None:
                try:
                    if idx < len(scrap_labels):
                        scrap_label = scrap_labels[idx] if hasattr(scrap_labels, '__getitem__') else scrap_labels.iloc[idx]
                        return f"{constraint_name}[{scrap_label}]"
                except (IndexError, TypeError):
                    pass  # Fall through to product decoding if scrap decoding fails
            
            # Try product decoding
            if idx < len(product_list):
                return f"{constraint_name}[{product_list[idx]}]"
        
        # If decoding not applicable, return original
        return constraint_name
        
    except (ValueError, IndexError):
        return constraint_name  # Return original if decoding fails


def constraints_hierarchy(model, year, scenario):
    '''Function that filters constraints for binding constraints and ranks them by impact on objective'''
    input = input_values(year, scenario)
    product_list = input["product_list"]
    elements_list = input["elements_list"]
    scrap_comp_df = input["scrap_comp_df"]
    scrap_labels = scrap_comp_df.index  # Get scrap stream labels from the index
    # Edit this tuple to change which constraint names are kept.
    constraint_name_keywords = ("demand", "composition")
    # print("Product list: ", product_list)
    # print("Elements list: ", elements_list)
    # exit()

    ranked_constraints = []

    for c in model.getConstrs():
        name = c.ConstrName

        if not any(keyword.lower() in name.lower() for keyword in constraint_name_keywords):
            continue
        
        if abs(c.Slack) > 1e-6 or abs(c.Pi) < 1e-2:
            continue  # Skip if not binding or not impactful

        rhs = c.getAttr("RHS")
        slack = c.Slack
        pi = c.Pi                   # Shadow price
        sarhs_low = c.SARHSLow
        sarhs_up = c.SARHSUp

        allow_dec = rhs - sarhs_low
        allow_inc = sarhs_up - rhs

        # Estimated impact on objective
        impact_dec = abs(pi * allow_dec)
        impact_inc = abs(pi * allow_inc)
        max_impact = max(impact_dec, impact_inc)

        # print(model.getRow(c), c.Sense, c.RHS)
        # continue

        # print (f"Constraint: {name}, Slack: {slack}, Shadow Price: {pi}, Allowable decrease: {allow_dec}, Allowable increase: {allow_inc}")
        # print(c.x)

        # Decode the name by replacing the indices with actual values
        if "[" in name and "]" in name:
            try:
                indices_str = name[name.index("[") + 1 : name.index("]")].split(",")
                decoded_name = decode_constraint_name(name, indices_str, product_list, elements_list, scrap_labels)
            except (ValueError, IndexError):
                decoded_name = name  # If decoding fails, keep the original name
        else:
            decoded_name = name

        ranked_constraints.append((decoded_name, max_impact, slack, pi, allow_dec, allow_inc))

    # Sort by descending impact
    ranked_constraints.sort(key=lambda x: x[1], reverse=True)

    # Convert to a DataFrame
    ranked_constraints_df = pd.DataFrame(
        ranked_constraints,
        columns=["Name", "Max est. impact", "Slack", "Shadow Price", "Allowable decrease", "Allowable increase"]
    )

    # Display results
    # for _, row in ranked_constraints_df.iterrows():
    #     # print(f"{row['Name']}: Max est. impact = {row['Max est. impact']:.4f}, Shadow Price = {row['Shadow Price']:.4f}, Allowable decrease = {row['Allowable decrease']:.4f}, Allowable increase = {row['Allowable increase']:.4f}")
    #     print(f"{row['Name']}: Max est. impact = {row['Max est. impact']}, Slack = {row['Slack']}, Shadow Price = {row['Shadow Price']}, Allowable decrease = {row['Allowable decrease']}, Allowable increase = {row['Allowable increase']}")
    
    print("Ranked constraints generated.")

    return ranked_constraints_df

def check_alternative_solutions(model, year=None, scenario=None):
    """
    Check whether the optimization model has a unique solution or potential alternative solutions.
    
    Args:
        model: Gurobi model object that has been optimized
        year: Year for scenario (optional, needed for variable name decoding)
        scenario: Scenario name (optional, needed for variable name decoding)
        
    Returns:
        tuple: (is_unique, zero_reduced_cost_vars)
            - is_unique (bool): True if solution is unique, False if potential alternatives exist
            - zero_reduced_cost_vars (list): List of decoded variable names with zero reduced cost (non-basic variables)
    """
    
    if model.status != gp.GRB.OPTIMAL:
        return None, ["Model did not reach optimal solution"]
    
    # Check for primal degeneracy (multiple optimal solutions)
    # Look for non-basic variables with zero reduced costs
    zero_reduced_cost_vars = []
    decoded_vars = []
    
    # Get labels for decoding if year and scenario are provided
    if year is not None and scenario is not None:
        try:
            inputs = input_values(year, scenario)
            product_list = inputs["product_list"]
            
            # Get results output to access the label lists
            results_output = result_calculations(model, year, scenario)
            forming_scrap_labels = results_output["forming_scrap_labels"]
            fabrication_scrap_labels = results_output["fabrication_scrap_labels"] 
            eol_scrap_labels = results_output["eol_scrap_labels"]
            
            # Get primary composition data for virgin labels
            prim_comp_df = inputs["prim_comp_df"]
            primary_virgin_labels = prim_comp_df.index.tolist()
            secondary_virgin_labels = [label.replace("Primary", "Secondary Virgin") for label in primary_virgin_labels]
            
            # Combine all scrap labels in order: forming, fabrication, EOL
            all_scrap_labels = forming_scrap_labels + fabrication_scrap_labels + eol_scrap_labels
            
        except Exception as e:
            print(f"Warning: Could not load labels for decoding: {e}")
            product_list = None
            primary_virgin_labels = None
            secondary_virgin_labels = None
            all_scrap_labels = None
    else:
        product_list = None
        primary_virgin_labels = None
        secondary_virgin_labels = None
        all_scrap_labels = None
    
    for var in model.getVars():
        if var.x == 0 and abs(var.rc) < 1e-9:  # Non-basic with zero reduced cost
            var_name = var.varName
            zero_reduced_cost_vars.append(var_name)
            
            # Decode variable name if labels are available
            decoded_name = var_name  # Default to original name
            if product_list is not None:
                # Extract indices from variable name like "Primary Material[1,2]"
                match = re.search(r'\[(\d+),(\d+)\]$', var_name)
                if match:
                    prod_idx, source_idx = int(match.group(1)), int(match.group(2))
                    
                    try:
                        if var_name.startswith("Primary Material"):
                            if primary_virgin_labels and prod_idx < len(product_list) and source_idx < len(primary_virgin_labels):
                                decoded_name = f"{primary_virgin_labels[source_idx]} in {product_list[prod_idx]}"
                        
                        elif var_name.startswith("Virgin Material for Secondary"):
                            if secondary_virgin_labels and prod_idx < len(product_list) and source_idx < len(secondary_virgin_labels):
                                decoded_name = f"{secondary_virgin_labels[source_idx]} in {product_list[prod_idx]}"
                        
                        elif var_name.startswith("Scrap Material"):
                            if all_scrap_labels and prod_idx < len(product_list) and source_idx < len(all_scrap_labels):
                                decoded_name = f"{all_scrap_labels[source_idx]} in {product_list[prod_idx]}"
                    
                    except IndexError:
                        # If indices are out of range, keep original name
                        pass
            
            decoded_vars.append(decoded_name)
    
    is_unique = len(zero_reduced_cost_vars) == 0
    
    if is_unique:
        print("Unique optimal solution found")
    else:
        print("Potential alternative optimal solutions exist")
        print(f"Variables with zero reduced cost: {len(zero_reduced_cost_vars)}")
        if decoded_vars:
            sample_count = min(10, len(decoded_vars))
            print(f"Sample decoded variable names ({sample_count} of {len(decoded_vars)}): {decoded_vars[:sample_count]}")
    
    return is_unique, decoded_vars

def generate_snapshot(model, year, scenario, folder):
    '''Function that generates output Excel workbook with relevant results and data'''
    # Get scenario label from loaded data function
    loaded_data = load_data(year, scenario)
    label = loaded_data["label"]

    # Load the input data
    input = input_values(year, scenario)
    forming_scrap_list = input["forming_scrap_df"].index.tolist()
    fabrication_scrap_list = input["fabrication_scrap_df"].index.tolist()
    eol_scrap_list = input["eol_scrap_df"].index.tolist()
    elements_list = input["elements_list"]
    product_list = input["product_list"]
    furnace_yield = input["furnace_yield"]
    demand = input["demand"]
    prim_comp_df = input["prim_comp_df"]
    forming_scrap_df = input["forming_scrap_df"]
    fabrication_scrap_df = input["fabrication_scrap_df"]
    eol_scrap_df = input["eol_scrap_df"]
    scrap_comp_df = input["scrap_comp_df"]
    num_scrap = input["num_scrap"]
    num_sep = input["num_sep"]
    sep_metadata = input["sep_metadata"]

    # Get calculated results including individual stream RR and RC values
    results_output = result_calculations(model, year, scenario)
    demand = input["demand"]
    prim_comp_df = input["prim_comp_df"]
    forming_scrap_df = input["forming_scrap_df"]
    fabrication_scrap_df = input["fabrication_scrap_df"]
    eol_scrap_df = input["eol_scrap_df"]
    scrap_comp_df = input["scrap_comp_df"]

    # Initialize the output dictionary
    output = {}
    for v in model.getVars():
        output[v.varName] = [v.x]

    # Print the output dictionary for debugging
    # print("Output dictionary:\n", output)
    # print("Elements list:\n", elements_list)
    # print("primary composition DataFrame:\n", prim_comp_df)
    # print(prim_comp_df.index.tolist())
    # exit()

    # gurobi_output_df = pd.DataFrame(output)

    # Run constraints hierarchy function to get ranked constraints
    ranked_constraints_df = constraints_hierarchy(model, year, scenario)

    ##################################################################################################################################
    '''Generate results output table showing material flows by product and stream'''
    ##################################################################################################################################
    
    # Construct column labels
    primary_virgin_labels = prim_comp_df.index.tolist()
    secondary_virgin_labels = [label.replace("Primary", "Secondary Virgin") for label in primary_virgin_labels]
    forming_scrap_labels = [f"{label}" for label in forming_scrap_list]
    fabrication_scrap_labels = [f"{label}" for label in fabrication_scrap_list]
    eol_scrap_labels = [f"{label}" for label in eol_scrap_list]

    # Extract separated scrap labels from metadata
    num_scrap = input["num_scrap"]
    num_sep = input["num_sep"]
    sep_metadata = input["sep_metadata"]
    separated_scrap_labels = []
    
    if num_sep > 0 and sep_metadata:
        for i, metadata in enumerate(sep_metadata):
            separated_scrap_labels.append(metadata.get('separated_stream_name', f'Separated_Scrap_{i}'))
    
    # print("Primary virgin labels:", primary_virgin_labels)
    # print("Secondary virgin labels:", secondary_virgin_labels)
    # print("Forming scrap labels:", forming_scrap_labels)
    # print("Fabrication scrap labels:", fabrication_scrap_labels)
    # print("EOL scrap labels:", eol_scrap_labels)
    # print("Separated scrap labels:", separated_scrap_labels)
    # exit()

    columns = (primary_virgin_labels + 
               secondary_virgin_labels + 
               forming_scrap_labels + 
               fabrication_scrap_labels + 
               eol_scrap_labels +
               separated_scrap_labels
               )

    # Initialize DataFrame to hold results
    results_df = pd.DataFrame(index=product_list, columns=columns)
    
    # Fill in the DataFrame with results from output dictionary
    for key, value in output.items():
        # Check if 'value' is a list and has exactly one element
        if isinstance(value, list) and len(value) == 1 and isinstance(value[0], (int, float)):
            value = value[0]  # Extract the single float from the list
        
        if isinstance(value, (int, float)):  # Ensure extracted value is a number
            if 'Primary Material' in key:
                i, j = map(int, key[len('Primary Material') + 1 : -1].split(','))
                # print(f"Filling results[{i}, {j}] with value {key} value {value}")
                results_df.iat[i, j] = value
            elif 'Virgin Material for Secondary Production' in key:
                i, j = map(int, key[len('Virgin Material for Secondary Production') + 1 : -1].split(','))
                j += len(primary_virgin_labels)
                # print(f"Filling results[{i}, {j}] with value {key} value {value}")
                results_df.iat[i, j] = value
            elif 'Scrap Material' in key:
                i, j = map(int, key[len('Scrap Material') + 1 : -1].split(','))
                j += len(primary_virgin_labels) + len(secondary_virgin_labels)
                # print(f"Filling results[{i}, {j}] with value {key} value {value}")
                results_df.iat[i, j] = value
        else:
            print(f"Skipping key '{key}' with unexpected value type or structure: {value}")

    # Track which separated scrap columns are kept (before filtering)
    nonzero_sep_col_indices = []
    if num_sep > 0:
        sep_scrap_col_start = len(primary_virgin_labels) + len(secondary_virgin_labels) + len(forming_scrap_labels) + len(fabrication_scrap_labels) + len(eol_scrap_labels)
        sep_scrap_col_end = sep_scrap_col_start + len(separated_scrap_labels)
        
        for col_idx in range(sep_scrap_col_start, sep_scrap_col_end):
            if col_idx < len(results_df.columns) and results_df.iloc[:, col_idx].sum() > 1e-6:
                nonzero_sep_col_indices.append(col_idx - sep_scrap_col_start)
    
    # Now filter results_df columns with all zeros (for readability)
    if num_sep > 0:
        # Identify separated scrap column indices
        sep_scrap_col_start = len(primary_virgin_labels) + len(secondary_virgin_labels) + len(forming_scrap_labels) + len(fabrication_scrap_labels) + len(eol_scrap_labels)
        sep_scrap_col_end = sep_scrap_col_start + len(separated_scrap_labels)
        
        # Filter to keep only nonzero separated scrap columns
        cols_to_keep = list(range(sep_scrap_col_start))  # Keep all non-separated columns
        for col_idx in range(sep_scrap_col_start, sep_scrap_col_end):
            if col_idx < len(results_df.columns) and results_df.iloc[:, col_idx].sum() > 1e-6:  # Keep if nonzero
                cols_to_keep.append(col_idx)
        
        # Filter and reset to ensure clean column names
        results_df = results_df.iloc[:, cols_to_keep].copy()
        results_df.columns = pd.Index(results_df.columns, name=None)  # Ensure clean index

    # print("DataFrame:\n", results_df["Auto Sheet Ford Low Mg forming scrap"])

    # quit()

    # Calculate row sums and append as a new column
    results_df['Total Material Used in Furnace'] = results_df.sum(axis=1)

    # Calculate total material used across all products (total material used in furnace adjusted for furnace yield)
    results_df['Total Material Used (adjusted for furnace yield)'] = results_df['Total Material Used in Furnace'] * furnace_yield

    # Check for duplicate column names before concatenating
    if len(results_df.columns) != len(set(results_df.columns)):
        # Remove duplicate columns by keeping only first occurrence
        results_df = results_df.loc[:, ~results_df.columns.duplicated(keep='first')]

    # Calculate and append column sums (excludes new columns)
    # Ensure all data columns are numeric before summing
    data_cols = [col for col in results_df.columns if col not in ['Total Material Used in Furnace', 'Total Material Used (adjusted for furnace yield)']]
    column_sums = results_df[data_cols].sum()
    
    # Create new row as a series for the column totals with explicit index
    total_row = pd.DataFrame({col: [column_sums[col]] for col in column_sums.index}, index=['TOTAL'])
    # Append the total row to the DataFrame
    results_df = pd.concat([results_df, total_row], ignore_index=False)

    # Add individual scrap stream RR and RC calculations using pre-calculated values
    
    # Extract pre-calculated individual stream RR and RC values
    individual_stream_rr = results_output["individual_stream_rr"]
    individual_stream_rc = results_output["individual_stream_rc"]
    forming_scrap_labels = results_output["forming_scrap_labels"]
    fabrication_scrap_labels = results_output["fabrication_scrap_labels"]
    eol_scrap_labels = results_output["eol_scrap_labels"]
    
    # Create empty row
    empty_row = pd.Series(index=results_df.columns, dtype=float, name='')
    results_df = pd.concat([results_df, empty_row.to_frame().T])
    
    # Create RR and RC rows
    rr_row = pd.Series(index=results_df.columns, dtype=float, name='RR')
    rc_row = pd.Series(index=results_df.columns, dtype=float, name='RC')
    
    # Calculate column indices for scrap streams
    scrap_columns_start = len(primary_virgin_labels) + len(secondary_virgin_labels)
    
    # Populate RR and RC rows using pre-calculated values
    # For forming scrap streams
    for i, forming_label in enumerate(forming_scrap_labels):
        col_idx = scrap_columns_start + i
        if col_idx < len(results_df.columns) - 2:  # Exclude the two summary columns
            if forming_label in individual_stream_rr:
                rr_row.iloc[col_idx] = individual_stream_rr[forming_label]
            if forming_label in individual_stream_rc:
                rc_row.iloc[col_idx] = individual_stream_rc[forming_label]
    
    # For fabrication scrap streams  
    for i, fabrication_label in enumerate(fabrication_scrap_labels):
        col_idx = scrap_columns_start + len(forming_scrap_labels) + i
        if col_idx < len(results_df.columns) - 2:
            if fabrication_label in individual_stream_rr:
                rr_row.iloc[col_idx] = individual_stream_rr[fabrication_label]
            if fabrication_label in individual_stream_rc:
                rc_row.iloc[col_idx] = individual_stream_rc[fabrication_label]
    
    # For EOL scrap streams
    for i, eol_label in enumerate(eol_scrap_labels):
        col_idx = scrap_columns_start + len(forming_scrap_labels) + len(fabrication_scrap_labels) + i
        if col_idx < len(results_df.columns) - 2:
            if eol_label in individual_stream_rr:
                rr_row.iloc[col_idx] = individual_stream_rr[eol_label]
            if eol_label in individual_stream_rc:
                rc_row.iloc[col_idx] = individual_stream_rc[eol_label]
    
    # Append RR and RC rows to the DataFrame
    results_df = pd.concat([results_df, rr_row.to_frame().T])
    results_df = pd.concat([results_df, rc_row.to_frame().T])

    # print("Results DataFrame:\n", results_df)
    # exit()

    ##################################################################################################################################
    '''Generate list of DMFA inputs'''
    ##################################################################################################################################

    # Create DataFrame for "Demand alloys"
    demand_alloys_df = pd.DataFrame({'Demand Alloys': product_list, str(year): demand})

    # DataFrames for scrap inputs already imported from input_values function
    # print("Demand Alloys DataFrame:\n", demand_alloys_df)
    # print("Forming Scrap DataFrame:\n", forming_scrap_df)
    # print("Fabrication Scrap DataFrame:\n", fabrication_scrap_df)
    # print("EOL Scrap DataFrame:\n", eol_scrap_df)

    ##################################################################################################################################
    '''Build output file with all results'''
    ##################################################################################################################################

    # filepath = folder + str(year) + '_domesticAl_' + label + '.xlsx'
    filepath = folder + str(year) + '_domesticABS_' + label + '.xlsx'

    # Check for alternative solutions
    is_unique, zero_reduced_cost_vars = check_alternative_solutions(model, year, scenario)

    # Set up ExcelWriter
    with pd.ExcelWriter(filepath, engine='xlsxwriter') as writer:
        # RESULTS sheet
        results_df.to_excel(writer, sheet_name='RESULTS', index=True)

        # RANKED CONSTRAINTS sheet
        ranked_constraints_df.to_excel(writer, sheet_name='RANKED CONSTRAINTS', index=False)

        # ALT. SOLUTIONS sheet
        if is_unique:
            # Create a simple DataFrame with the unique solution message
            alt_solutions_df = pd.DataFrame({'Solution Status': ['Optimized solution is unique.']})
            alt_solutions_df.to_excel(writer, sheet_name='ALT. SOLUTIONS', index=False, header=False)
        else:
            # Create DataFrame with variables that have zero reduced cost
            alt_solutions_data = ['Variables with zero reduced cost'] + zero_reduced_cost_vars
            alt_solutions_df = pd.DataFrame(alt_solutions_data, columns=['Alternative Solutions Analysis'])
            alt_solutions_df.to_excel(writer, sheet_name='ALT. SOLUTIONS', index=False, header=False)

        # DMFA INPUTS sheet
        demand_alloys_df.to_excel(writer, sheet_name='DMFA INPUTS', index=False, startrow=0)
        forming_scrap_df.to_excel(writer, sheet_name='DMFA INPUTS', index=True, startrow=len(demand_alloys_df) + 2)
        fabrication_scrap_df.to_excel(writer, sheet_name='DMFA INPUTS', index=True, startrow=len(demand_alloys_df) + len(forming_scrap_df) + 4)
        eol_scrap_df.to_excel(writer, sheet_name='DMFA INPUTS', index=True, startrow=len(demand_alloys_df) + len(forming_scrap_df) + len(fabrication_scrap_df) + 6)
        # INPUT SCRAP COMPS sheet
        # Keep all scrap compositions, but use proper names for separated variants
        scrap_comps_to_output = scrap_comp_df.copy()
        
        # For separated variants, rename them to match the names from separated_scrap_labels
        if num_sep > 0 and len(separated_scrap_labels) > 0:
            total_nonseparated = len(forming_scrap_list) + len(fabrication_scrap_list) + len(eol_scrap_list)
            new_index = scrap_comps_to_output.index.tolist()
            
            # Rename separated rows with separated_scrap_labels
            for i in range(min(num_sep, len(separated_scrap_labels))):
                row_idx = total_nonseparated + i
                if row_idx < len(new_index):
                    new_index[row_idx] = separated_scrap_labels[i]
            
            scrap_comps_to_output.index = new_index
        
        scrap_comps_to_output.to_excel(writer, sheet_name='INPUT SCRAP COMPS')

        # GUROBI OUTPUTS RAW sheet
        # Can't print this out - too large
        # gurobi_output_df.to_excel(writer, sheet_name='GUROBI OUTPUTS RAW', index=False)

    print(f"Results and data exported to {filepath}")

    return

if __name__ == '__main__':

    year = 2035

    # scenario = "Baseline"
    # scenario = "Fractional Crystallization"
    # scenario = "FC | Beta=1.15"
    # scenario = "93% LIBS + FC"
    scenario = "93% Accurate LIBS"
    # scenario = "93% PC sep by fam no contam"
    folder = r'/Users/alissatsai/Documents/Summer 2026 University of Michigan/Aluminum optimization/Domestic Al Results [TEST] (min prim)/' + scenario + '/'
    # Create folder if it doesn't exist
    os.makedirs(folder, exist_ok=True)

    loaded_data = load_data(year, scenario)

    # inputs = input_values(year, scenario)

    model = optimize("primary", year, scenario)

    output = result_calculations(model, year, scenario)

    # print(type(output))

    # constraints_hierarchy(model, year, scenario)

    # generate_snapshot(model, year, scenario, folder)