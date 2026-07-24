import pandas as pd

input_sheet = pd.read_excel('Domestic Al Results TEST (min prim)/Fractional Crystallization/2050_domesticABS_FC.xlsx', sheet_name='INPUT SCRAP COMPS', index_col=0)
results_sheet = pd.read_excel('Domestic Al Results TEST (min prim)/Fractional Crystallization/2050_domesticABS_FC.xlsx', sheet_name='RESULTS', index_col=0)

input_sep = input_sheet.index.tolist()[-11:]
results_sep = [c for c in results_sheet.columns if '__' in c and not c.startswith('Total')]

print('INPUT SCRAP COMPS separated variants:')
for a in input_sep:
    print(f'  {a}')

print('\nRESULTS separated columns:')
for c in results_sep:
    print(f'  {c}')

print(f'\nMatch: {set(input_sep) == set(results_sep)}')
