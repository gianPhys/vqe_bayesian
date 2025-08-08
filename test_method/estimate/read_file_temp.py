from openpyxl import load_workbook, Workbook
import numpy as np
import platform
import data_info
from tools.tools_estimate import c_p


# Parameters to load the data
name_files = [
    #'heh+_forTest_samplenumber_counting',
    #'fix_accepted_state',
    'test_fix_generated_state_x_c0'
    ]

parameters = [    # [n_qubit, n_iter, n_sample]
    [1, 500, 100]
    ]
name_parameters = [
    ['qubit_', 'iter_', 'sample']
    ]
type_list = [
    'accept'
    ]
if (len(name_files) != len(parameters)) or (len(parameters) != len(name_parameters)):
    raise ValueError

theme = '250707_pauli_mat'
main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\estimate\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/estimate/combined_results/{theme}/'

name_data = ['n_meas', 'prob_succ', 'std',
             'prob_data', 'prob_me', 'prob_me_asymp',
             'num_data', 'num_me', 'num_me_asymp',
             'num_acc_data', 'num_acc_me', 'num_acc_me_asymp',
             'prob_ground', 'num_ground',
             'kappa', 'kappa_cal', 'numerator', 'denominator']    # newly added
# Select data to read
read_list = [
    True,  # Read the number of measurements for each state
    True,  # Read the probability of success of the mean direction
    True,  # Read the standard deviation
    True,  # Read the probability from data
    True,  # Read the probability of my estimate
    True,  # Read the asymptotic value of the probability of my estimate 
    True,  # Read the number of generated states from data
    True,  # Read the number of generated states of my estimate
    True,  # Read the asymptotic value of the number of generated states of my estimate
    True,  # Read the number of accepted states
    True,  # Read the number of accepted states of my estimate
    True,  # Read the asymptotic value of the number of accepted states of my estimate
    True,  # Read the probability of the ground state (calculated)
    True,  # Read the number of generated states of the ground state (calculated)
    True,    # newly added
    True,    # newly added
    True,    # newly added
    True    # newly added
    ]

############################
#####  Algorithm part  #####
############################
avg_data_list = []

#################################
coeff_0_list = []
coeff_1_list = []
ratio_list = []
#################################

for i in range(len(read_list)):
    avg_data_list.append([])
    
for i in range(len(parameters)):
    # Set hyper-parameters
    n_qubit, n_iter, n_sample = parameters[i][0], parameters[i][1], parameters[i][2]
    dim = 2 ** (n_qubit + 1)
    
    # addresses
    file_address = f'{main_address}({name_files[i]})'
    for j in range(len(parameters[i])):
        file_address += f'{parameters[i][j]}{name_parameters[i][j]}'
    file_address = f'{file_address}\\total_data.xlsx' if platform.system() == 'Windows' else f'{file_address}/total_data.xlsx'

    wb = load_workbook(file_address)
    estimate_sheet = wb['estimates']

    # Data for checking the change during the algorithm
    n_rep = estimate_sheet['S1'].value
    data_list, max_iter = data_info.various_info(estimate_sheet, n_rep, name_data, read_list)
    
    for j in range(len(read_list)):
        if read_list[j]:
            if max_iter == n_iter:
                avg_data_list[j].append([np.average(np.array(data_list[j])[:, k]) for k in range(n_iter)])
            else:
                avg_data = data_info.data_average(data_list[j], max_iter)
                avg_data_list[j].append(avg_data)
    #################################
    for j in range(n_rep):
        c_kappa_0 = [c_p(data_list[14][j][k], dim) for k in range(n_iter)]
        c_kappa_1 = [c_p(data_list[15][j][k], dim) for k in range(n_iter)]
        coeff = [c_kappa_0[k] / c_kappa_1[k] for k in range(len(c_kappa_0))]

        coeff_0_list.append(c_kappa_0)
        coeff_1_list.append(c_kappa_1)
        ratio_list.append(coeff)
    
    avg_coeff_0_list = [float(np.average(np.array(coeff_0_list)[:, j])) for j in range(n_iter)]
    avg_coeff_1_list = [float(np.average(np.array(coeff_1_list)[:, j])) for j in range(n_iter)]
    avg_ratio_list = [float(np.average(np.array(ratio_list)[:, j])) for j in range(n_iter)]
    #################################

    print(f'{i+1}th file is combined\n======================================================')

print('Data collection end')
# save data
wb_save = Workbook()

data_info.save_datas(wb_save, avg_data_list, name_data)

ws_coeff = wb_save.create_sheet('coefficient')
ws_coeff.append(list(avg_coeff_0_list))
ws_coeff.append(list(avg_coeff_1_list))
ws_coeff.append(list(avg_ratio_list))

save_address = f'{main_address}integrated_result.xlsx'
wb_save.save(save_address)
wb_save.close()
