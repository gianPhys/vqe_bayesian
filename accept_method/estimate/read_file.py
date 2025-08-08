from openpyxl import load_workbook, Workbook
import numpy as np
import platform
import data_info


# Parameters to load the data
name_files = [
    #'heh+_forTest_samplenumber_counting',
    #'fix_accepted_state',
    'fix_acc_state_and_cal_gen_state'
    ]

parameters = [    # [n_qubit, n_iter, n_sample, n_min_meas, n_max_meas]
    #[2, 100, 100, 7],
    [1, 500, 5, 5, 20]
    ]
name_parameters = [
    #['qubit_', 'iter_', 'sample_', 'min_meas_', 'max_meas'],
    ['qubit_', 'iter_', 'sample_', 'min_meas_', 'max_meas']
    ]
type_list = [
    #'accept',
    #'accept',
    'accept'
    ]
if (len(name_files) != len(parameters)) or (len(parameters) != len(name_parameters)):
    raise ValueError

theme = '250526_graphs'
main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\estimate\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/estimate/combined_results/{theme}/'

name_data = ['n_meas', 'n_accept', 'prob_data', 'prob_me', 'prob_tr',
             'num_data', 'num_me', 'num_tr']    # 'prob_ground', 'num_ground'
# Select data to read
read_list = [
    True,  # Read the number of measurements for each state
    True,  # Read the number of accepted states
    True,  # Read the probability from data
    True,  # Read the probability of my estimate
    True,  # Read the probabiity of Trung's estimate
    True,  # Read the number of generated states from data
    True,  # Read the number of generated states of my estimate
    True  # Read the number of generated states of Trung's estimate
    #True,  # Read the probability of the ground state (calculated)
    #True  # Read the number of generated states of the ground state (calculated)
    ]

############################
#####  Algorithm part  #####
############################
avg_data_list = []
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
    n_rep = estimate_sheet['P1'].value
    data_list, max_iter = data_info.various_info(estimate_sheet, n_rep, name_data, read_list)
        
    for j in range(len(read_list)):
        if read_list[j]:
            if max_iter == n_iter:
                print(j)
                avg_data_list[j].append([np.average(np.array(data_list[j])[:, k]) for k in range(n_iter)])
            else:
                avg_data = data_info.data_average(data_list[j], max_iter)
                avg_data_list[j].append(avg_data)

    print(f'{i+1}th file is combined\n======================================================')

print('Data collection end')
# save data
wb_save = Workbook()

data_info.save_datas(wb_save, avg_data_list, name_data)

save_address = f'{main_address}integrated_result.xlsx'
wb_save.save(save_address)
wb_save.close()
