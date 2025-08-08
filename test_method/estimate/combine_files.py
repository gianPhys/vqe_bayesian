import numpy as np
from openpyxl import load_workbook, Workbook
import os
import platform

from tools import tools_estimate


parameters = [
    1,  # n_qubit
    500,  # n_iter
    100  # n_sample
]
name_parameters = [
    'qubit_',
    'iter_',
    'sample'
]
name = 'test_fix_generated_state_x_c0'

# When we combine files at server
theme = '250707_pauli_mat'
name_save = f'({name})'
for i in range(len(parameters)):
    name_save += f'{parameters[i]}{name_parameters[i]}'
    
# Types of the data that are saved in the file
data_list = ['n_meas', 'prob_succ', 'std',
             'prob_data', 'prob_me', 'prob_me_asymp',
             'num_data', 'num_me', 'num_me_asymp',
             'num_acc_data', 'num_acc_me', 'num_acc_me_asymp',
             'prob_ground', 'num_ground',
             'kappa', 'kappa_cal', 'numerator', 'denominator']
column_list = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18]

############################
#####  Algorithm part  #####
############################
main_address = tools_estimate.generate_address(name, [parameters, name_parameters], destination='estimate')

# Workbook to save the combined data
wb_combine = Workbook()
ws_com_estimate = wb_combine.active
ws_com_estimate.title = 'estimates'
ws_com_estimate.append(data_list)
ws_com_estimate['S1'] = len(os.listdir(main_address))    # record n_rep

for i in range(1, len(os.listdir(main_address)) + 1):
    ith_file = f'{main_address}{i}th.xlsx'
    wb = load_workbook(ith_file)
    ws_estimate = wb['estimates']

    # estimate sheet
    # record the number of iterations
    j = 2
    n_iter = 0
    while ws_estimate.cell(row=j, column=1).value is not None:
        n_iter += 1
        j += 1
    ws_com_estimate.append([n_iter])

    # record data
    j = 2
    while ws_estimate.cell(row=j, column=1).value is not None:
        ws_com_estimate.append([ws_estimate.cell(row=j, column=k).value for k in column_list])
        j += 1

if platform.system() == 'Windows':
    save_address = f'{main_address}\\total_data.xlsx'
else:
    if not os.path.exists(f'/home/dksrhkd/vqe_bayesian/datas/estimate/combined_results/{theme}/{name_save}'):
        os.makedirs(f'/home/dksrhkd/vqe_bayesian/datas/estimate/combined_results/{theme}/{name_save}')
    save_address =f'/home/dksrhkd/vqe_bayesian/datas/estimate/combined_results/{theme}/{name_save}/total_data.xlsx'
wb_combine.save(save_address)
