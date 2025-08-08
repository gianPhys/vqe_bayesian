from openpyxl import load_workbook, Workbook
import numpy as np
import platform
from tools import tools_read_file


# Parameters to load the data
theme = '250804_0.01'
theme_files = [
    #'fix_accept_state_ideal',
    'vary_accept_state_halfkappa',
    'fix_accept_state_halfkappa'
]
file_parameters = [
    #[[1, 0.1], ['qubit_', 'delta_'], 'sigma_x'],
    [[1, 0.1], ['qubit_', 'delta_'], 'sigma_y'],
    [[1], ['qubit_'], 'sigma_y']
]
n_rep_use = 100

[kappa_index,
 n_meas_index,
 n_gen_index,
 prob_accept_est_index] = [1, 2, 8, 13]    # Current index

name_data = [
    'kappa', 
    'number of meas', 
    'elapsed time', 
    'calculated energy', 
    'calculated energy (scaled)',
    'measured energy', 
    'measured energy (scaled)', 
    'fidelity',
    'number of generated states', 
    'number of accepted states',
    'cal_num of accepted states',
    'success probability',
    'probability of accept', 
    'probability of accept, est'
]

# Select data to read
read_list = [
    True,  # Read the concentration parameter
    True,  # Read the number of measurements
    True,  # Read elapsed time
    True,  # Read calculated energy
    True,  # Read calculated energy for the scaled Hamiltonian
    True,  # Read measured energy
    True,  # Read measured energy for the scaled Hamiltonian
    True,  # Read fidelity
    True,  # Read the number of generated states
    True,  # Read the actual number of accepted states
    True,  # Read the calculated number of accepted states
    True,  # Read probability of success of the mean direction
    True,  # Read probability of accept for each sampled vector 
    True  # Read estimated value of probability of accept for each sampled vector 
]

main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\algorithm\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/'

############################
#####  Algorithm part  #####
############################
avg_data_list, avg_error_list, avg_std_prob_list, avg_std_n_list, avg_gamma_list, avg_optimal_gamma_list = \
               [], [], [], [], [], []

hamiltonian_list = []
eigenvalue_list = []

for i in range(len(read_list)):
    avg_data_list.append([])

for i in range(len(theme_files)):
    # Set hyper-parameters
    n_qubit = file_parameters[i][0][0]
    dim = 2 ** (n_qubit + 1)
    
    # Addresses
    file_address = f'{main_address}({theme_files[i]})'
    for j in range(len(file_parameters[i][0])):
        file_address += f'{file_parameters[i][0][j]}{file_parameters[i][1][j]}'
    file_address += file_parameters[i][2]
    file_address = f'{file_address}\\total_data.xlsx' if platform.system() == 'Windows' else f'{file_address}/total_data.xlsx'

    # Load files
    wb = load_workbook(file_address)
    result_sheet, eigenvalue_sheet, infidelity_sheet, state_sheet = wb['result'], wb['eigen_s'], wb['error'], wb['state']
    
    # Check the error for the number of repetition that we want to use
    n_rep = result_sheet['T1'].value
    if n_rep_use > n_rep:
        print('Required number of datum is larger than exinsing number of datum.')
        raise ValueError

    # Averaged datum of overall datum
    avg_data = tools_read_file.get_averaged_data(result_sheet, n_rep_use, name_data, read_list)
    for j in range(len(read_list)):
        avg_data_list[j].append(avg_data[j])

    # Error datum
    avg_error = tools_read_file.get_error_data(infidelity_sheet, n_rep_use)
    avg_error_list.append(avg_error)

    # Standard deviation of the number of accepted states
    avg_std_prob = tools_read_file.get_std_data(result_sheet, n_rep_use, n_gen_index, prob_accept_est_index, data_type='prob_accept')
    avg_std_n = tools_read_file.get_std_data(result_sheet, n_rep_use, n_gen_index, prob_accept_est_index, data_type='n_accept')
    avg_std_prob_list.append(avg_std_prob)
    avg_std_n_list.append(avg_std_n)

    # Hamiltonian collect
    hamiltonian_sheet = wb['hamiltonian']
    for j in range(1, 2**(n_qubit+2)+1 + 1):
        hamiltonian_list.append([hamiltonian_sheet.cell(row=j, column=k).value for k in range(1, 2**(n_qubit+1) + 1)])
    
    # Eigenvalues of given (original/scaled) Hamiltonian
    eigenvalue_list.append([eigenvalue_sheet.cell(row=2, column=j).value for j in range(1, 2**n_qubit + 1)])
    upper_bound = hamiltonian_sheet.cell(row=2**n_qubit+1, column=1).value
    lower_bound = hamiltonian_sheet.cell(row=2**n_qubit+1, column=2).value
    eigenvalue_list.append([(eigenvalue_sheet.cell(row=2, column=j).value - lower_bound) * (np.pi/2) / (upper_bound - lower_bound)
                            for j in range(1, 2**n_qubit + 1)])

    # Gamma sheet
    real_hamiltonian = []
    for j in range(2**(n_qubit+1)+1 + 1, 2**(n_qubit+2)+1 +1):
        real_hamiltonian.append([hamiltonian_sheet.cell(row=j, column=k).value for k in range(1, 2**(n_qubit+1) + 1)])
    gamma_list, optimal_gamma_list = tools_read_file.get_gamma_data(result_sheet, state_sheet, real_hamiltonian, n_rep_use,
                                                                    kappa_index, n_meas_index)
    avg_gamma_list.append(gamma_list)
    avg_optimal_gamma_list.append(optimal_gamma_list)
    
    #print(f'{i+1}th file is combined\n======================================================')

print('Data collection end')

# Save all data
wb_save = Workbook()
tools_read_file.save_datas(wb_save, avg_data_list, avg_error_list, avg_std_prob_list, avg_std_n_list,
                           avg_gamma_list, avg_optimal_gamma_list, name_data)

# Save Hamiltonian and its eigenvalues
ws_hamiltonian, ws_eigenvalue = wb_save.create_sheet('hamiltonian'), wb_save.create_sheet('eigenvalue')
for i in range(len(hamiltonian_list)):
    ws_hamiltonian.append(hamiltonian_list[i])
for i in range(len(eigenvalue_list)):
    ws_eigenvalue.append(eigenvalue_list[i])

save_address = f'{main_address}integrated_result.xlsx'
wb_save.save(save_address)
wb_save.close()
