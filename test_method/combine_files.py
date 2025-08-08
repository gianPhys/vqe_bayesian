import numpy as np
from openpyxl import load_workbook, Workbook
import os
import platform
from scipy.special import iv

from tools import tools_run_setting, tools_main, tools_several


file_parameters = [
    [1],    # [n_qubit]
    ['qubit_'],
    'sigma_y'
]
update_sample = True
delta_file = 0.1
delta = [0.1]

theme = 'vary_accept_state_halfkappa'

# When we combine files at server
folder_name = '250804_0.01'
theme_save = f'({theme})'
for i in range(len(file_parameters[0])):
    theme_save += f'{file_parameters[0][i]}{file_parameters[1][i]}'
if update_sample:
    theme_save += f'{delta_file}delta_'
theme_save += file_parameters[2]

# Types of the data that are saved in the file
data_list = [
    'kappa', 
    'number of meas', 
    'elapsed time', 
    'calculated energy', 
    'calculated energy (scaled)',
    'measured energy', 
    'measured energy (scaled)', 
    'fidelity',
    'number of used states', 
    'number of accepted states',
    'calculated number of accepted states',
    'success probability',
    'probability of accept', 
    'probability of accept, est'
]

############################
#####  Algorithm part  #####
############################
main_address = tools_run_setting.generate_address(theme, file_parameters, update_sample, delta_file)

# Workbook to save the combined data
wb_combine, [ws_com_result, ws_com_hamiltonian, ws_com_eigen_s, ws_com_state] = \
            tools_main.generate_sheets()
ws_error_fidelity = wb_combine.create_sheet('error')
ws_com_result['T1'] = len(os.listdir(main_address))    # record n_rep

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
        ws_com_state.append([ws_state.cell(row=j-1, column=k).value for k in range(1, 2**(file_parameters[0][0]+1) + 1)])
    
        j += 1
    # hamiltonian sheet
    if i == 1:
        for k in range(1, 2**(file_parameters[0][0]+2)+1 + 1):
            ws_com_hamiltonian.append(
                [ws_hamiltonian.cell(row=k, column=m).value for m in range(1, 2**(file_parameters[0][0]+1) + 1)])
        # eigenvalue/state sheet
        ws_com_eigen_s.append(['eigenvalues (non-sorted -> sorted)'])
        ws_com_eigen_s.append([ws_eigen_s.cell(row=2, column=k).value for k in range(1, 2**file_parameters[0][0] + 1)])
        ws_com_eigen_s.append([ws_eigen_s.cell(row=3, column=k).value for k in range(1, 2**file_parameters[0][0] + 1)])
        ws_com_eigen_s.append(['ground state'])
        ws_com_eigen_s.append([ws_eigen_s.cell(row=6, column=k).value for k in range(1, 2**(file_parameters[0][0]+1) + 1)])
    #print(f'{i}th file is combined')

    # error sheet
    j = 2
    while ws_result.cell(row=j, column=1).value is not None:
        n_accepted_state = ws_result.cell(row=j, column=11).value    # 11 now
        kappa = ws_result.cell(row=j, column=1).value
        mean_vector = [ws_state.cell(row=j-1, column=k).value for k in range(1, 2**(file_parameters[0][0]+1) + 1)]

        dim = len(mean_vector)
        ws_error_fidelity.append(list([2 * np.log(1 / delta[k]) / (n_accepted_state * kappa * tools_several.a_p(kappa, dim))
                                       for k in range(len(delta))]))
        j += 1
    print(f'{i}th data end')

if platform.system() == 'Windows':
    save_address = f'{main_address}\\total_data.xlsx'
else:
    if not os.path.exists(f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{folder_name}/{theme_save}'):
        os.makedirs(f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{folder_name}/{theme_save}')
    save_address =f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{folder_name}/{theme_save}/total_data.xlsx'
wb_combine.save(save_address)
