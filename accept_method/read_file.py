from openpyxl import load_workbook, Workbook
import numpy as np
import platform
import data_info


# Parameters to load the data
name_files = [
    #'heh+_forTest_samplenumber_counting',
    #'fix_accepted_state',
    'fix_accepted_state'
    ]

parameters = [    # [n_qubit, n_iter, n_sample, n_min_meas, n_max_meas]
    [1, 500, 5, 5, 20]
    ]
name_parameters = [
    ['qubit_', 'iter_', 'sample_', 'min_meas_', 'max_meas']
    ]
type_list = [
    'accept'
    ]
if (len(name_files) != len(parameters)) or (len(parameters) != len(name_parameters)):
    raise ValueError

theme = '250524_graphs'
main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\algorithm\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/'

name_data = ['kappa', 'r', 'number of meas', 'elapsed time', 'calculated energy', 'fidelity',
             'probability of state', 'measured energy', 'number of used states', 'number of accepted states',
             'asymptotic_num_me', 'asymptotic_num_tr']
# Select data to read
read_list = [
    True,  # Read the concentration parameter
    True, # Read r
    True,  # Read the number of measurements
    True,  # Read elapsed time
    True,  # Read calculated energy
    True,  # Read fidelity
    True,  # Read probability of success of the mean direction
    True,  # Read measured energy
    True,  # Read the number of generated states
    True,  # Read the number of accepted states
    True,  # Read the asymptotic number of measurements, from me
    True  # Read the asymptotic number of measurements, from Trung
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
    result_sheet = wb['result']

    # Data for checking the change during the algorithm
    n_rep = result_sheet['J1'].value
    data_list, max_iter = data_info.various_info(result_sheet, n_rep, name_data, read_list)
        
    for j in range(len(read_list)):
        print(j)
        if read_list[j]:
            if max_iter == n_iter:
                ##########
                if j == 10 or j == 11:
                    avg_data = []
                    for k in range(n_iter):
                        nonzero_list = []
                        one_iter_list = np.array(data_list[j])[:, k]
                        
                        average_value = 0
                        n_nonzero = 0
                        for l in range(len(one_iter_list)):
                            if one_iter_list[l] is not None:
                                average_value += one_iter_list[l]
                                n_nonzero += 1
                        avg_data.append(average_value / n_nonzero)
                    # check
                    if len(avg_data) != n_iter:
                        raise ValueError
                    avg_data_list[j].append(avg_data)
                ##########
                else:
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
