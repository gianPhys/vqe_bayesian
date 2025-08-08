import numpy as np
from openpyxl import load_workbook, Workbook
import os
import platform
from scipy.special import iv

from tools import tools_run_setting, tools_main


parameters = [
    1,  # n_qubit
    1000,  # n_iter
    10  # n_sample
]
name_parameters = [
    'qubit_',
    'iter_',
    'sample'
]
name = 'fix_accepted_state_y_w2_est'

# When we combine files at server
theme = '250712_pauli_mat'
name_save = f'({name})'
for i in range(len(parameters)):
    name_save += f'{parameters[i]}{name_parameters[i]}'
    
# Types of the data that are saved in the file
data_list = ['kappa', 'number of meas', 'elapsed time', 'calculated energy', 'fidelity',
             'probability of state', 'measured energy', 'number of used states', 'number of accepted states',
             'probability of accept', 'probability of accept, est']

############################
#####  Algorithm part  #####
############################
main_address = tools_run_setting.generate_address(name, [parameters, name_parameters])

# Workbook to save the combined data
wb_combine, [ws_com_result, ws_com_hamiltonian, ws_com_eigen_s, ws_com_state] = \
            tools_main.generate_sheets()
ws_error_fidelity = wb_combine.create_sheet('error')
ws_com_result['J1'] = len(os.listdir(main_address))    # record n_rep

for i in range(1, len(os.listdir(main_address)) + 1):
    ith_file = f'{main_address}{i}th.xlsx'
    wb = load_workbook(ith_file)
    ws_result, ws_hamiltonian, ws_eigen_s, ws_state = wb['result'], wb['hamiltonian'], wb['eigen_s'], wb['state']

    # [result / state] sheet
    # record the number of iterations
    j = 2
    n_iter = 0
    while ws_result.cell(row=j, column=1).value is not None:
        n_iter += 1
        j += 1
    ws_com_result.append([n_iter])
    ws_com_state.append([n_iter])
    ws_error_fidelity.append([n_iter])

    # record data
    j = 2
    while ws_result.cell(row=j, column=1).value is not None:
        ws_com_result.append([ws_result.cell(row=j, column=k).value for k in range(1, len(data_list) + 1)])
        ws_com_state.append([ws_state.cell(row=j-1, column=k).value for k in range(1, 2**(parameters[0]+1) + 1)])
    
        j += 1
        
    # hamiltonian sheet
    if i == 1:
        for k in range(1, 2**parameters[0]+1):
            ws_com_hamiltonian.append(
                [ws_hamiltonian.cell(row=k, column=m).value for m in range(1, 2**(parameters[0]+1) + 1)])
        # eigenvalue/state sheet
        ws_com_eigen_s.append(['eigenvalues (non-sorted -> sorted)'])
        ws_com_eigen_s.append([ws_eigen_s.cell(row=2, column=k).value for k in range(1, 2**parameters[0] + 1)])
        ws_com_eigen_s.append([ws_eigen_s.cell(row=3, column=k).value for k in range(1, 2**parameters[0] + 1)])
        ws_com_eigen_s.append(['ground state'])
        ws_com_eigen_s.append([ws_eigen_s.cell(row=6, column=k).value for k in range(1, 2**(parameters[0]+1) + 1)])
    #print(f'{i}th file is combined')

    # error sheet
    j = 2
    while ws_result.cell(row=j, column=1).value is not None:
        n_accepted_state = ws_result.cell(row=j, column=9).value
        kappa = ws_result.cell(row=j, column=1).value
        mean_vector = [ws_state.cell(row=j-1, column=k).value for k in range(1, 2**(parameters[0]+1) + 1)]
        delta = [0.001, 0.01, 0.1]

        dim = len(mean_vector)
        ws_error_fidelity.append(list([2 * np.log(1 / delta[k]) / (n_accepted_state * kappa * iv(dim/2, kappa) / iv(dim/2-1, kappa))
                                       for k in range(3)]))
        j += 1
    print(f'{i}th data end')

if platform.system() == 'Windows':
    save_address = f'{main_address}\\total_data.xlsx'
else:
    if not os.path.exists(f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/{name_save}'):
        os.makedirs(f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/{name_save}')
    save_address =f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/{name_save}/total_data.xlsx'
wb_combine.save(save_address)
