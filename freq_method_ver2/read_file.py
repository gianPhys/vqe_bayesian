from openpyxl import load_workbook, Workbook
import numpy as np
import platform
import data_info


# Parameters to load the data
name_files = [
        #'fix_accepted_state_x_w2',
        #'fix_accepted_state_y_w2',
        #'fix_accepted_state_z_w2',
        'fix_accepted_state_truerandom_w2'
    ]
parameters = [    # [n_qubit, n_iter, n_sample]
    #[1, 500, 10],
    #[1, 500, 10],
    #[1, 500, 10],
    [1, 500, 10]
    ]
name_parameters = [
    #['qubit_', 'iter_', 'sample'],
    #['qubit_', 'iter_', 'sample'],
    #['qubit_', 'iter_', 'sample'],
    ['qubit_', 'iter_', 'sample']
    ]

name_data = ['kappa', 'number of meas', 'elapsed time', 'calculated energy', 'fidelity',
             'probability of state', 'measured energy', 'number of used states', 'number of accepted states',
             'probability of accept', 'probability of accept, est']
# Select data to read
read_list = [
    True,  # Read the concentration parameter
    True,  # Read the number of measurements
    True,  # Read elapsed time
    True,  # Read calculated energy
    True,  # Read fidelity
    True,  # Read probability of success of the mean direction
    True,  # Read measured energy
    True,  # Read the number of generated states
    True,  # Read the number of accepted states
    True,  # Read probability of accept for each sampled vector 
    True  # Read estimated value of probability of accept for each sampled vector 
    ]

if (len(name_files) != len(parameters)) or (len(parameters) != len(name_parameters)):
    raise ValueError

theme = '250711_rand_mat'
main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\algorithm\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/'

############################
#####  Algorithm part  #####
############################
avg_data_list = []
avg_error_list = []
eigenvalue_list = []
avg_std_list = []

for i in range(len(read_list)):
    avg_data_list.append([])
    
for i in range(len(parameters)):
    avg_error_list.append([])
    
    # Set hyper-parameters
    n_qubit, n_iter, n_sample = parameters[i][0], parameters[i][1], parameters[i][2]
    dim = 2 ** (n_qubit + 1)
    
    # Addresses
    file_address = f'{main_address}({name_files[i]})'
    for j in range(len(parameters[i])):
        file_address += f'{parameters[i][j]}{name_parameters[i][j]}'
    file_address = f'{file_address}\\total_data.xlsx' if platform.system() == 'Windows' else f'{file_address}/total_data.xlsx'

    wb = load_workbook(file_address)
    result_sheet, eigenvalue_sheet, error_fidelity_sheet = wb['result'], wb['eigen_s'], wb['error']

    # Data for checking the change during the algorithm
    n_rep = result_sheet['J1'].value
    data_list, max_iter = data_info.various_info(result_sheet, n_rep, name_data, read_list)
    error_list = data_info.error_info(error_fidelity_sheet, n_rep)
        
    for j in range(len(read_list)):
        if read_list[j]:
            if max_iter == n_iter:
                avg_data_list[j].append([np.average(np.array(data_list[j])[:, k]) for k in range(n_iter)])
            else:
                avg_data = data_info.data_average(data_list[j], max_iter)
                avg_data_list[j].append(avg_data)

    # Eigenvalues of given Hamiltonian
    eigenvalue_list.append([eigenvalue_sheet.cell(row=3, column=j).value for j in range(1, 2**parameters[i][0] + 1)])

    # Error for the fidelity
    for j in range(len(error_list)):
        if max_iter == n_iter:
            avg_error_list[i].append([np.average(np.array(error_list[j])[:, k]) for k in range(n_iter)])
        else:
            avg_error_data = data_info.data_average(error_list[j], max_iter)
            avg_error_list[i].append(avg_error_data)

    # Standard deviation of the number of accepted states
    data_n_gen = np.array(data_list[7])
    data_prob_accept_est = np.array(data_list[10])
    std_list = []
    for j in range(n_iter):
        n_gen = data_n_gen[:, j]
        prob_accept_est = data_prob_accept_est[:, j]
        std_val = np.average([np.sqrt(n_gen[k] * prob_accept_est[k] * (1 - prob_accept_est[k])) for k in range(n_rep)])
        std_list.append(std_val)
    avg_std_list.append(std_list)
    
    print(f'{i+1}th file is combined\n======================================================')

print('Data collection end')

# Save all data
wb_save = Workbook()
data_info.save_datas(wb_save, avg_data_list, name_data)

ws_eigenvalue, ws_error, ws_std = wb_save.create_sheet('eigenvalue'), wb_save.create_sheet('error'), wb_save.create_sheet('std')
for i in range(len(eigenvalue_list)):
    ws_eigenvalue.append(eigenvalue_list[i])
for i in range(len(avg_error_list)):
    ws_error.append([len(avg_error_list[i])])
    for j in range(len(avg_error_list[i])):
        ws_error.append(avg_error_list[i][j])
for i in range(len(avg_std_list)):
    ws_std.append(avg_std_list[i])

save_address = f'{main_address}integrated_result.xlsx'
wb_save.save(save_address)
wb_save.close()
