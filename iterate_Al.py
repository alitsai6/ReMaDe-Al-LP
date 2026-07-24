import numpy as np
import pandas as pd
import pathlib
import gurobipy as gp
from gurobipy import GRB
from domestic_Al import optimize, result_calculations, generate_snapshot

objective = "primary"

scenarios_references = pd.read_excel('domesticABS_scenarios.xlsx', index_col=[0], sheet_name="Table")
# scenarios_references = pd.read_excel('domesticAl_scenarios.xlsx', index_col=[0], sheet_name="Table")

# SPECIFY HERE which scenarios to analyze

# scenarios = ["Baseline", "Fractional Crystallization", "FC | Beta=1.15", "93% Accurate LIBS",
# 			 "93% LIBS + FC", "93% LIBS + 1.15 FC"
# 			 ]

# scenarios = ["93% Accurate LIBS",
# 			 "93% LIBS + FC", "93% LIBS + 1.15 FC"
# 			 ]

# scenarios = ["Baseline [deficit]", "Fractional Crystallization [deficit]", "FC | Beta=1.15 [deficit]"
# 			 ]

# scenarios = ["Baseline", "Fractional Crystallization", "FC | Beta=1.15"
# 			 ]


# scenarios = ["Baseline [island]", "Fractional Crystallization [island]", "FC | Beta=1.15 [island]"
# 			 ]

# scenarios = ["Baseline [surplus]", "Fractional Crystallization [surplus]", "FC | Beta=1.15 [surplus]"
# 			 ]

# scenarios = ["Fractional Crystallization", "FC | Beta=1.15"
# 			 ]


# scenarios = [
# 			 "Baseline", "Fractional Crystallization", "FC | Beta=1.15",
# 			 "Fractional Crystallization | f=10", "FC | Beta=1.15 | f=10",
# 			 "Fractional Crystallization | f=20", "FC | Beta=1.15 | f=20",
# 			 "Fractional Crystallization | f=30", "FC | Beta=1.15 | f=30",
# 			 "93% Accurate LIBS", "93% LIBS + FC", "93% LIBS + FC | Beta=1.15", "93% LIBS + FC | f=10", "93% LIBS + FC | Beta=1.15 | f=10"
# 			 ]

# scenarios = [
# 			 "Fractional Crystallization", "FC | Beta=1.15",
# 			 "Fractional Crystallization | f=10", "FC | Beta=1.15 | f=10",
# 			 "Fractional Crystallization | f=20", "FC | Beta=1.15 | f=20",
# 			 "Fractional Crystallization | f=30", "FC | Beta=1.15 | f=30",
# 			 "93% Accurate LIBS", "93% LIBS + FC", "93% LIBS + FC | Beta=1.15", "93% LIBS + FC | f=10", "93% LIBS + FC | Beta=1.15 | f=10"
# 			 ]

scenarios = ["FC | Beta=0.98",
			 "Fractional Crystallization | f=10", "FC | Beta=0.98 | f=10",
			 "Fractional Crystallization | f=20", "FC | Beta=0.98 | f=20",
			 "Fractional Crystallization | f=30", "FC | Beta=0.98 | f=30",
			 "93% LIBS + FC | Beta=0.98", "93% LIBS + FC | Beta=0.98 | f=10"
			 ]

# scenarios = [
# 	         "Baseline", "95% collection rate", "100% collection rate", "Sep fab scrap",
# 			 "No PC scrap contam", "93% PC sep by fam", "93% PC sep by fam no contam", "93% all PC sep",
# 			 "93% all PC sep no contam", "100% PC sep by fam", "100% PC sep by fam no contam", "100% all PC sep", "100% all PC sep no contam",
# 			 "Sep fab + No PC contam", "Sep fab + 93% PC by fam", "Sep fab + 93% PC by fam no contam", "Sep fab + 93% all PC", "Sep fab + 93% all PC no contam",
# 			 "Sep fab + 100% PC by fam", "Sep fab + 100% PC by fam no contam", "Sep fab + 100% all PC", "Sep fab + 100% all PC no contam", "95% CR + 93% all PC sep no contam", "100% CR + Sep fab + 100% all PC no contam",
# 			 "Island Trade Baseline", "Island Trade 95% collection rate", "Island Trade 100% collection rate", "Island Trade Sep fab scrap",
# 			 "Island Trade No PC scrap contam", "Island Trade 93% PC sep by fam", "Island Trade 93% PC sep by fam no contam", "Island Trade 93% all PC sep",
# 			 "Island Trade 93% all PC sep no contam", "Island Trade 100% PC sep by fam", "Island Trade 100% PC sep by fam no contam", "Island Trade 100% all PC sep", "Island Trade 100% all PC sep no contam",
# 			 "Island Trade Sep fab + No PC contam", "Island Trade Sep fab + 93% PC by fam", "Island Trade Sep fab + 93% PC by fam no contam", "Island Trade Sep fab + 93% all PC", "Island Trade Sep fab + 93% all PC no contam",
# 			 "Island Trade Sep fab + 100% PC by fam", "Island Trade Sep fab + 100% PC by fam no contam", "Island Trade Sep fab + 100% all PC", "Island Trade Sep fab + 100% all PC no contam", "Island Trade 95% CR + 93% all PC sep no contam",
# 			 "Island Trade 100% CR + Sep fab + 100% all PC no contam",
# 			 "Surplus Trade Baseline", "Surplus Trade 95% collection rate", "Surplus Trade 100% collection rate", "Surplus Trade Sep fab scrap",
# 			 "Surplus Trade No PC scrap contam", "Surplus Trade 93% PC sep by fam", "Surplus Trade 93% PC sep by fam no contam", "Surplus Trade 93% all PC sep",
# 			 "Surplus Trade 93% all PC sep no contam", "Surplus Trade 100% PC sep by fam", "Surplus Trade 100% PC sep by fam no contam", "Surplus Trade 100% all PC sep", "Surplus Trade 100% all PC sep no contam",
# 			 "Surplus Trade Sep fab + No PC contam", "Surplus Trade Sep fab + 93% PC by fam", "Surplus Trade Sep fab + 93% PC by fam no contam", "Surplus Trade Sep fab + 93% all PC", "Surplus Trade Sep fab + 93% all PC no contam",
# 			 "Surplus Trade Sep fab + 100% PC by fam", "Surplus Trade Sep fab + 100% PC by fam no contam", "Surplus Trade Sep fab + 100% all PC", "Surplus Trade Sep fab + 100% all PC no contam", "Surplus Trade 95% CR + 93% all PC sep no contam",
# 			 "Surplus Trade 100% CR + Sep fab + 100% all PC no contam",
# 			 "Deficit Trade Baseline", "Deficit Trade 95% collection rate", "Deficit Trade 100% collection rate", "Deficit Trade Sep fab scrap",
# 			 "Deficit Trade No PC scrap contam", "Deficit Trade 93% PC sep by fam", "Deficit Trade 93% PC sep by fam no contam", "Deficit Trade 93% all PC sep",
# 			 "Deficit Trade 93% all PC sep no contam", "Deficit Trade 100% PC sep by fam", "Deficit Trade 100% PC sep by fam no contam", "Deficit Trade 100% all PC sep", "Deficit Trade 100% all PC sep no contam",
# 			 "Deficit Trade Sep fab + No PC contam", "Deficit Trade Sep fab + 93% PC by fam", "Deficit Trade Sep fab + 93% PC by fam no contam", "Deficit Trade Sep fab + 93% all PC", "Deficit Trade Sep fab + 93% all PC no contam",
# 			 "Deficit Trade Sep fab + 100% PC by fam", "Deficit Trade Sep fab + 100% PC by fam no contam", "Deficit Trade Sep fab + 100% all PC", "Deficit Trade Sep fab + 100% all PC no contam", "Deficit Trade 95% CR + 93% all PC sep no contam",
# 			 "Deficit Trade 100% CR + Sep fab + 100% all PC no contam",
# 			 "Separate consumer durables baseline", "Separate consumer durables no contam",
# 			 "Isolated Ford baseline", "Isolated Ford no contam"
# 			 ]

# scenarios = [
# 			 "Surplus Trade 93% PC sep by fam", "Surplus Trade 93% PC sep by fam no contam", "Surplus Trade 93% all PC sep",
# 			 "Surplus Trade 93% all PC sep no contam", "Surplus Trade 100% PC sep by fam", "Surplus Trade 100% PC sep by fam no contam", "Surplus Trade 100% all PC sep", "Surplus Trade 100% all PC sep no contam",
# 			 "Surplus Trade Sep fab + No PC contam", "Surplus Trade Sep fab + 93% PC by fam", "Surplus Trade Sep fab + 93% PC by fam no contam", "Surplus Trade Sep fab + 93% all PC", "Surplus Trade Sep fab + 93% all PC no contam",
# 			 "Surplus Trade Sep fab + 100% PC by fam", "Surplus Trade Sep fab + 100% PC by fam no contam", "Surplus Trade Sep fab + 100% all PC", "Surplus Trade Sep fab + 100% all PC no contam", "Surplus Trade 95% CR + 93% all PC sep no contam",
# 			 "Deficit Trade Baseline", "Deficit Trade 95% collection rate", "Deficit Trade 100% collection rate", "Deficit Trade Sep fab scrap",
# 			 "Deficit Trade No PC scrap contam", "Deficit Trade 93% PC sep by fam", "Deficit Trade 93% PC sep by fam no contam", "Deficit Trade 93% all PC sep",
# 			 "Deficit Trade 93% all PC sep no contam", "Deficit Trade 100% PC sep by fam", "Deficit Trade 100% PC sep by fam no contam", "Deficit Trade 100% all PC sep", "Deficit Trade 100% all PC sep no contam",
# 			 "Deficit Trade Sep fab + No PC contam", "Deficit Trade Sep fab + 93% PC by fam", "Deficit Trade Sep fab + 93% PC by fam no contam", "Deficit Trade Sep fab + 93% all PC", "Deficit Trade Sep fab + 93% all PC no contam",
# 			 "Deficit Trade Sep fab + 100% PC by fam", "Deficit Trade Sep fab + 100% PC by fam no contam", "Deficit Trade Sep fab + 100% all PC", "Deficit Trade Sep fab + 100% all PC no contam", "Deficit Trade 95% CR + 93% all PC sep no contam",
# 			 "Separate consumer durables baseline", "Separate consumer durables no contam",
# 			 "Isolated Ford baseline", "Isolated Ford no contam", "EOL Separation Test",
			#  "95% collection rate", "100% collection rate", "Sep fab scrap",
			#  "No PC scrap contam", "93% PC sep by fam", "93% PC sep by fam no contam", "93% all PC sep",
			#  "93% all PC sep no contam", "100% PC sep by fam", "100% PC sep by fam no contam", "100% all PC sep", "100% all PC sep no contam",
			#  "Sep fab + No PC contam", "Sep fab + 93% PC by fam", "Sep fab + 93% PC by fam no contam", "Sep fab + 93% all PC", "Sep fab + 93% all PC no contam",
			#  "Sep fab + 100% PC by fam", "Sep fab + 100% PC by fam no contam", "Sep fab + 100% all PC", "Sep fab + 100% all PC no contam", "95% CR + 93% all PC sep no contam"
			#  ]

# Define the mapping of result_calculations keys to export labels
result_key_mapping = {
    "prim_preML": 'Primary',
    "secvirg_preML": 'Secondary_Virgin', 
    "forming_scrapsum_RR": 'Forming_scrap',
    "fabrication_scrapsum_RR": 'Fabrication_scrap',
    "eol_scrapsum_RR": 'EOL_scrap',
    "RR_forming": 'RR_forming',
    "RC_forming": 'RC_forming', 
    "RR_fabrication": 'RR_fabrication',
    "RC_fabrication": 'RC_fabrication',
    "RR_manuf": 'RR_manuf',
    "RC_manuf": 'RC_manuf',
    "RR_EOL": 'RR_EOL',
    "RC_EOL": 'RC_EOL',
    "RR": 'RR',
    "RC": 'RC',
	'emissions_frozen': 'Emissions_frozen',
	'emissions_moderate': 'Emissions_moderate',
	'emissions_aggressive': 'Emissions_aggressive'
}

export = {'Value': tuple(result_key_mapping.values())}

for scenario in scenarios:
	print("Now running scenario: " + scenario)
	scenario_row = scenarios_references.loc[[scenario]]
	label = scenario_row["label"].values[0]


	# Set folder path based on objective
	if objective == "emissions":
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results (min emissions)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results [DEFICIT] (min emissions)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results [SURPLUS] (min emissions)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results [ISLAND] (min emissions)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Summer 2026 University of Michigan/Aluminum optimization/Domestic Al Results (min emissions)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Summer 2026 University of Michigan/Aluminum optimization/Domestic Al Results [Zhu PC] (min emissions)/' + scenario + '/'
		folder = r'/Users/alissatsai/Documents/Summer 2026 University of Michigan/Aluminum optimization/Domestic ABS Results (min emissions)/' + scenario + '/'
	elif objective == "primary":
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results (min prim)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results [DEFICIT] (min prim)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results [SURPLUS] (min prim)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Winter 2026 University of Michigan/Aluminum optimization/Domestic Auto Results [ISLAND] (min prim)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Summer 2026 University of Michigan/Aluminum optimization/Domestic Al Results (min prim)/' + scenario + '/'
		# folder = r'/Users/alissatsai/Documents/Summer 2026 University of Michigan/Aluminum optimization/Domestic Al Results [Zhu PC] (min prim)/' + scenario + '/'
		folder = r'/Users/alissatsai/Documents/Summer 2026 University of Michigan/Aluminum optimization/Domestic ABS Results (min prim)/' + scenario + '/'
	pathlib.Path(folder).mkdir(parents=True, exist_ok=True)
	
	# Initialize dataframe to accumulate EOL scrap compositions across all years
	eol_comps_accumulated = pd.DataFrame()

	for year in range(2020, 2051):

		model = optimize(objective, year, scenario)
		results_dict = result_calculations(model, year, scenario)
		# Extract only the specified values in the correct order
		export[year] = [results_dict[key] for key in result_key_mapping.keys()]
		
		# Extract EOL scrap compositions and add year to index
		eol_comps = results_dict['eol_scrap_comps'].copy()
		eol_comps.index = eol_comps.index + f' [{year}]'
		eol_comps_accumulated = pd.concat([eol_comps_accumulated, eol_comps])

		# Only generate snapshots for select years to save time and storage, but can adjust as needed
		# if year == 2035 or year == 2025 or year == 2050:
		# 	generate_snapshot(model, year, scenario, folder)
		# else:
		# 	continue
		
		# Generate snapshots for all years
		generate_snapshot(model, year, scenario, folder)
		
		print("Data successfully written for year: "+ str(year))

	print("All years complete")

	# Convert data into dataframe
	print("Converting data to dataframe")
	df = pd.DataFrame(export)

	# save to xlsx file
	# filepath = folder + 'domesticAuto_' + label + '_raw.xlsx'
	# filepath = folder + 'domesticAl_' + label + '_raw.xlsx'
	filepath = folder + 'domesticABS_' + label + '_raw.xlsx'

	df.to_excel(filepath, index=False)
	
	# Save EOL scrap compositions to separate Excel file
	# eol_comps_filepath = folder + 'domesticAuto_' + label + '_eol_comps.xlsx'
	# eol_comps_filepath = folder + 'domesticAl_' + label + '_eol_comps.xlsx'
	eol_comps_filepath = folder + 'domesticABS_' + label + '_eol_comps.xlsx'
	eol_comps_accumulated.to_excel(eol_comps_filepath)