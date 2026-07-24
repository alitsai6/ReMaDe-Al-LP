import numpy as np
import matplotlib.pyplot as plt
from tc_python import *
import pandas as pd
import os

def get_composition_from_excel(scrap_stream, excel_filepath):
    """
    Extract composition values for a specific scrap stream from Excel file
    
    Parameters:
    scrap_stream: str - Name of the scrap stream to look up
    excel_filepath: str - Path to the Excel file
    
    Returns:
    dict - Dictionary with element compositions
    """
    # Read the Excel file
    df = pd.read_excel(excel_filepath)
    
    # Find the row with the specified scrap stream name (assuming first column contains names)
    scrap_row = df[df.iloc[:, 0] == scrap_stream]
    
    if scrap_row.empty:
        raise ValueError(f"Scrap stream '{scrap_stream}' not found in Excel file")
    
    # Extract compositions for each element
    compositions = {}
    elements = ["Si", "Fe", "Cu", "Mn", "Mg", "Cr", "Ni", "Zn", "Ti"]
    
    for element in elements:
        if element in df.columns:
            compositions[element] = float(scrap_row[element].iloc[0])
        else:
            compositions[element] = 0.0  # Default to 0 if element not found
            print(f"Warning: Element '{element}' not found in Excel file, setting to 0.0")
    
    return compositions

def run_scheil_calculation(scrap_stream, excel_filepath):
    """
    Scheil-calculation in TC-Python
    """

    # # Specify the scrap stream name you want to analyze
    # scrap_stream = "Twitch-PC1-2025"  # Change this to your desired scrap stream name

    # # Excel file path
    # excel_filepath = '/Users/alissatsai/Documents/Fall 2025 University of Michigan/TC Python/Compositions for TCPython.xlsx'

    # Extract compositions from Excel
    try:
        compositions = get_composition_from_excel(scrap_stream, excel_filepath)
        
        # Set composition values from Excel
        wt_pct_si = compositions["Si"]
        wt_pct_fe = compositions["Fe"]
        wt_pct_cu = compositions["Cu"]
        wt_pct_mn = compositions["Mn"]
        wt_pct_mg = compositions["Mg"]
        wt_pct_cr = compositions["Cr"]
        wt_pct_ni = compositions["Ni"]
        wt_pct_zn = compositions["Zn"]
        wt_pct_ti = compositions["Ti"]
        
        print(f"Compositions for {scrap_stream}:")
        for element, value in compositions.items():
            print(f"{element}: {value} wt%")
            
    except Exception as e:
        print(f"Error reading Excel file: {e}")
        exit()

    database = "TCAL10"
    dependent_element = "Al"
    elements = ["Si", "Fe", "Cu", "Mn", "Mg", "Cr", "Ni", "Zn", "Ti"]

    wt_pct_al = 100 - wt_pct_si - wt_pct_fe - wt_pct_cu - wt_pct_mn - wt_pct_mg - wt_pct_cr - wt_pct_ni - wt_pct_zn - wt_pct_ti
    delta_temp = 1.0  # in K, only used for the equilibrium line

    with TCPython() as session:
        system = (session.
                set_cache_folder(os.path.basename(__file__) + "_cache").
                select_database_and_elements(database, [dependent_element] + elements).
                get_system())

        scheil_calculation = (system.
                            with_scheil_calculation().
                            with_options(ScheilOptions().set_temperature_step(delta_temp)).
                            set_composition_unit(CompositionUnit.MASS_PERCENT).
                            set_composition("Si", wt_pct_si).
                            set_composition("Fe", wt_pct_fe).
                            set_composition("Cu", wt_pct_cu).
                            set_composition("Mn", wt_pct_mn).
                            set_composition("Mg", wt_pct_mg).
                            set_composition("Cr", wt_pct_cr).
                            set_composition("Ni", wt_pct_ni).
                            set_composition("Zn", wt_pct_zn).
                            set_composition("Ti", wt_pct_ti))

        solidification = scheil_calculation.calculate()

        # Extract basic quantities first (using liquid temperature grid as reference)
        temp_liq, liquid_eq_frac = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.mass_fraction_of_all_liquid()
        )
        
        _, solid_eq_frac = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.mass_fraction_of_all_solid_phases()
        )

        # Extract liquid phase compositions (weight_fraction)
        _, liqcomp_al = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Al")
        )
        _, liqcomp_si = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Si")
        )
        _, liqcomp_fe = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Fe")
        )
        _, liqcomp_cu = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Cu")
        )
        _, liqcomp_mn = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Mn")
        )
        _, liqcomp_mg = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Mg")
        )
        _, liqcomp_cr = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Cr")
        )
        _, liqcomp_ni = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Ni")
        )
        _, liqcomp_zn = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Zn")
        )
        _, liqcomp_ti = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Ti")
        )

        # Convert to numpy arrays and apply data filtering
        temp_eq_frac = np.array(temp_liq) - 273.15
        liquid_eq_frac = np.array(liquid_eq_frac)
        solid_eq_frac = np.array(solid_eq_frac)
        
        # Filter out values where solid fraction is 0 or 100%
        valid_indices = np.where((solid_eq_frac < 1.0) & (solid_eq_frac > 0.0001))
        
        temp_eq_frac = temp_eq_frac[valid_indices]
        solid_eq_frac = solid_eq_frac[valid_indices]
        liquid_eq_frac = liquid_eq_frac[valid_indices]
        liqcomp_al = np.array(liqcomp_al)[valid_indices]
        liqcomp_si = np.array(liqcomp_si)[valid_indices]
        liqcomp_fe = np.array(liqcomp_fe)[valid_indices]
        liqcomp_cu = np.array(liqcomp_cu)[valid_indices]
        liqcomp_mn = np.array(liqcomp_mn)[valid_indices]
        liqcomp_mg = np.array(liqcomp_mg)[valid_indices]
        liqcomp_cr = np.array(liqcomp_cr)[valid_indices]
        liqcomp_ni = np.array(liqcomp_ni)[valid_indices]
        liqcomp_zn = np.array(liqcomp_zn)[valid_indices]
        liqcomp_ti = np.array(liqcomp_ti)[valid_indices]
        
        # Back-calculate solid compositions from liquid compositions and mass fractions
        start_comp = np.array([wt_pct_al, wt_pct_si, wt_pct_fe, wt_pct_cu, wt_pct_mn, wt_pct_mg, wt_pct_cr, wt_pct_ni, wt_pct_zn, wt_pct_ti]) / 100
        
        solcomp_al = (start_comp[0] - (liqcomp_al * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_si = (start_comp[1] - (liqcomp_si * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_fe = (start_comp[2] - (liqcomp_fe * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_cu = (start_comp[3] - (liqcomp_cu * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_mn = (start_comp[4] - (liqcomp_mn * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_mg = (start_comp[5] - (liqcomp_mg * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_cr = (start_comp[6] - (liqcomp_cr * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_ni = (start_comp[7] - (liqcomp_ni * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_zn = (start_comp[8] - (liqcomp_zn * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_ti = (start_comp[9] - (liqcomp_ti * liquid_eq_frac)) / (solid_eq_frac)

        # Create the dataframe
        data = {
            'temperature_C': temp_eq_frac,
            'mass_liquid': liquid_eq_frac,
            'mass_solid': solid_eq_frac,
            'liqcomp_al': liqcomp_al,
            'liqcomp_si': liqcomp_si,
            'liqcomp_fe': liqcomp_fe,
            'liqcomp_cu': liqcomp_cu,
            'liqcomp_mn': liqcomp_mn,
            'liqcomp_mg': liqcomp_mg,
            'liqcomp_cr': liqcomp_cr,
            'liqcomp_ni': liqcomp_ni,
            'liqcomp_zn': liqcomp_zn,
            'liqcomp_ti': liqcomp_ti,
            'solcomp_al': solcomp_al,
            'solcomp_si': solcomp_si,
            'solcomp_fe': solcomp_fe,
            'solcomp_cu': solcomp_cu,
            'solcomp_mn': solcomp_mn,
            'solcomp_mg': solcomp_mg,
            'solcomp_cr': solcomp_cr,
            'solcomp_ni': solcomp_ni,
            'solcomp_zn': solcomp_zn,
            'solcomp_ti': solcomp_ti
        }

        df = pd.DataFrame(data)

    return df


def run_scheil_calculation_from_composition(scrap_stream_label, composition_dict):
    """
    Run Scheil calculation from a provided composition dictionary instead of reading from Excel.

    Args:
        scrap_stream_label: str - label used for logging/filename
        composition_dict: dict - keys: Si, Fe, Cu, Mn, Mg, Cr, Ni, Zn, Ti (wt%)

    Returns:
        pandas.DataFrame with the same schema as `run_scheil_calculation`.
    """
    # Extract compositions from provided dict (use 0.0 for missing elements)
    try:
        wt_pct_si = float(composition_dict.get("Si", 0.0))
        wt_pct_fe = float(composition_dict.get("Fe", 0.0))
        wt_pct_cu = float(composition_dict.get("Cu", 0.0))
        wt_pct_mn = float(composition_dict.get("Mn", 0.0))
        wt_pct_mg = float(composition_dict.get("Mg", 0.0))
        wt_pct_cr = float(composition_dict.get("Cr", 0.0))
        wt_pct_ni = float(composition_dict.get("Ni", 0.0))
        wt_pct_zn = float(composition_dict.get("Zn", 0.0))
        wt_pct_ti = float(composition_dict.get("Ti", 0.0))
    except Exception as e:
        raise ValueError(f"Invalid composition_dict provided: {e}")

    database = "TCAL10"
    dependent_element = "Al"
    elements = ["Si", "Fe", "Cu", "Mn", "Mg", "Cr", "Ni", "Zn", "Ti"]

    wt_pct_al = 100 - wt_pct_si - wt_pct_fe - wt_pct_cu - wt_pct_mn - wt_pct_mg - wt_pct_cr - wt_pct_ni - wt_pct_zn - wt_pct_ti
    delta_temp = 1.0  # in K, only used for the equilibrium line

    with TCPython() as session:
        system = (session.
                set_cache_folder(os.path.basename(__file__) + "_cache").
                select_database_and_elements(database, [dependent_element] + elements).
                get_system())

        scheil_calculation = (system.
                            with_scheil_calculation().
                            with_options(ScheilOptions().set_temperature_step(delta_temp)).
                            set_composition_unit(CompositionUnit.MASS_PERCENT).
                            set_composition("Si", wt_pct_si).
                            set_composition("Fe", wt_pct_fe).
                            set_composition("Cu", wt_pct_cu).
                            set_composition("Mn", wt_pct_mn).
                            set_composition("Mg", wt_pct_mg).
                            set_composition("Cr", wt_pct_cr).
                            set_composition("Ni", wt_pct_ni).
                            set_composition("Zn", wt_pct_zn).
                            set_composition("Ti", wt_pct_ti))

        solidification = scheil_calculation.calculate()

        # Extract basic quantities first (using liquid temperature grid as reference)
        temp_liq, liquid_eq_frac = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.mass_fraction_of_all_liquid()
        )
        _, solid_eq_frac = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.mass_fraction_of_all_solid_phases()
        )

        # Extract liquid phase compositions (weight_fraction)
        _, liqcomp_al = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Al")
        )
        _, liqcomp_si = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Si")
        )
        _, liqcomp_fe = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Fe")
        )
        _, liqcomp_cu = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Cu")
        )
        _, liqcomp_mn = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Mn")
        )
        _, liqcomp_mg = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Mg")
        )
        _, liqcomp_cr = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Cr")
        )
        _, liqcomp_ni = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Ni")
        )
        _, liqcomp_zn = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Zn")
        )
        _, liqcomp_ti = solidification.get_values_of(
            ScheilQuantity.temperature(),
            ScheilQuantity.composition_of_phase_as_weight_fraction("LIQUID", "Ti")
        )

        # Convert to numpy arrays and apply data filtering
        temp_eq_frac = np.array(temp_liq) - 273.15
        liquid_eq_frac = np.array(liquid_eq_frac)
        solid_eq_frac = np.array(solid_eq_frac)
        
        # Filter out values where solid fraction is 0 or 100%
        valid_indices = np.where((solid_eq_frac < 1.0) & (solid_eq_frac > 0.0001))
        
        temp_eq_frac = temp_eq_frac[valid_indices]
        solid_eq_frac = solid_eq_frac[valid_indices]
        liquid_eq_frac = liquid_eq_frac[valid_indices]
        liqcomp_al = np.array(liqcomp_al)[valid_indices]
        liqcomp_si = np.array(liqcomp_si)[valid_indices]
        liqcomp_fe = np.array(liqcomp_fe)[valid_indices]
        liqcomp_cu = np.array(liqcomp_cu)[valid_indices]
        liqcomp_mn = np.array(liqcomp_mn)[valid_indices]
        liqcomp_mg = np.array(liqcomp_mg)[valid_indices]
        liqcomp_cr = np.array(liqcomp_cr)[valid_indices]
        liqcomp_ni = np.array(liqcomp_ni)[valid_indices]
        liqcomp_zn = np.array(liqcomp_zn)[valid_indices]
        liqcomp_ti = np.array(liqcomp_ti)[valid_indices]
        
        # Back-calculate solid compositions from liquid compositions and mass fractions
        start_comp = np.array([wt_pct_al, wt_pct_si, wt_pct_fe, wt_pct_cu, wt_pct_mn, wt_pct_mg, wt_pct_cr, wt_pct_ni, wt_pct_zn, wt_pct_ti]) / 100
        
        solcomp_al = (start_comp[0] - (liqcomp_al * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_si = (start_comp[1] - (liqcomp_si * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_fe = (start_comp[2] - (liqcomp_fe * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_cu = (start_comp[3] - (liqcomp_cu * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_mn = (start_comp[4] - (liqcomp_mn * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_mg = (start_comp[5] - (liqcomp_mg * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_cr = (start_comp[6] - (liqcomp_cr * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_ni = (start_comp[7] - (liqcomp_ni * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_zn = (start_comp[8] - (liqcomp_zn * liquid_eq_frac)) / (solid_eq_frac)
        solcomp_ti = (start_comp[9] - (liqcomp_ti * liquid_eq_frac)) / (solid_eq_frac)

        data = {
            'temperature_C': temp_eq_frac,
            'mass_liquid': liquid_eq_frac,
            'mass_solid': solid_eq_frac,
            'liqcomp_al': liqcomp_al,
            'liqcomp_si': liqcomp_si,
            'liqcomp_fe': liqcomp_fe,
            'liqcomp_cu': liqcomp_cu,
            'liqcomp_mn': liqcomp_mn,
            'liqcomp_mg': liqcomp_mg,
            'liqcomp_cr': liqcomp_cr,
            'liqcomp_ni': liqcomp_ni,
            'liqcomp_zn': liqcomp_zn,
            'liqcomp_ti': liqcomp_ti,
            'solcomp_al': solcomp_al,
            'solcomp_si': solcomp_si,
            'solcomp_fe': solcomp_fe,
            'solcomp_cu': solcomp_cu,
            'solcomp_mn': solcomp_mn,
            'solcomp_mg': solcomp_mg,
            'solcomp_cr': solcomp_cr,
            'solcomp_ni': solcomp_ni,
            'solcomp_zn': solcomp_zn,
            'solcomp_ti': solcomp_ti
        }

        df = pd.DataFrame(data)

    return df

if __name__ == "__main__":
    scrap_stream = "Twitch-PC1-2036"

    excel_filepath = '/Users/alissatsai/Documents/Fall 2025 University of Michigan/TC Python/Compositions for TCPython.xlsm'

    # Save to xlsx file with scrap stream name in filename
    output_filename = f'TCPython_{scrap_stream}.xlsx'
    filepath = f'/Users/alissatsai/Documents/Fall 2025 University of Michigan/TC Python/TCPython Outputs/{output_filename}'

    df = run_scheil_calculation(scrap_stream, excel_filepath)
    
    df.to_excel(filepath, index=False)
    
    print(f"Data saved to {filepath}")
    # print(f"DataFrame shape: {df.shape}")