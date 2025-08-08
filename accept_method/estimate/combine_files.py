import numpy as np
from openpyxl import load_workbook, Workbook
import os
import platform

from tools import tools_estimate


parameters = [
    1,  # n_qubit
    500,  # n_iter
    5,  # n_sample
    1,  # n_min_meas
    1  # n_max_meas
]
name_parameters = [
    'qubit_',
    'iter_',
    'sample_',
    'min_meas_',
    'max_meas'
]
name = 'fix_acc_state_and_cal_gen_state'

# When we combine files at server
theme = '250526_graphs'
name_save = f'({name})'
for i in range(len(parameters)):
    name_save += f'{parameters[i]}{name_parameters[i]}'
    
# Types of the data that are saved in the file
data_list = ['n_meas', 'n_accept', 'prob_data', 'prob_me', 'prob_tr', 'num_data', 'num_me', 'num_tr', 
             'prob_ground', 'num_ground']
column_list = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]

############################
#####  Algorithm part  #####
############################
main_address = tools_estimate.generate_address(name, [parameters, name_parameters], destination='estimate')

# Workbook to save the combined data
wb_combine = Workbook()
ws_com_estimate = wb_combine.active
ws_com_estimate.title = 'estimates'
ws_com_estimate.append(data_list)
ws_com_estimate['P1'] = len(os.listdir(main_address))    # record n_rep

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
