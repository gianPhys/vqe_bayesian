from openpyxl import load_workbook, Workbook
import numpy as np
import platform
import data_info


names = [
         #'test_5qubit',
         'h2_trPH',
         'h2_stPH'
         ]
# parameters    (order: n_qubit, n_iter, n_sample, n_meas)
parameters = [
    # [4, 300, 10, 10000],
    [4, 300, 50, 10000],
    [4, 300, 50, 10000]
]
parameter_names_list = [
    # ['qubit_', 'iter_', 'sample_', 'meas'],
    ['qubit_', 'iter_', 'sample_', 'meas'],
    ['qubit_', 'iter_', 'sample_', 'meas']
]
if (len(names) != len(parameters)) or (len(parameters) != len(parameter_names_list)):
    raise ValueError

theme = '250120_forpres'
main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\{theme}' if platform.system() == 'Windows' \
               else f'/home/dksrhkd/vqe_bayesian/datas/{theme}'

# switch of using some functions
# select data to read
read_list = [True,  # read kappa
             True,  # read r
             True,  # read exponent
             False,  # read elapsed time
             True,  # read calculated energy
             True,  # read fidelity
             True,  # read probability
             True,  # read measured energy
             ]

# from here, we don't need to touch anything.
# main process
# check one thing

# check_several_hamiltonian_usage = input('Are several different Hamiltonian included in the data? [y/n]: ')

check_several_hamiltonian_usage = 'n'

avg_data_list = [[], [], [], [], [], [], [], []]
# [kappa, r, exponent, time, cal_energy, fidelity, prob, meas_energy] list
last_data_list = [[], [], [], [], [], [], [], []]
# [kappa, r, exponent, time, cal_energy, fidelity, prob, meas_energy] list
for i in range(len(parameters)):
    # set hyper-parameters
    [n_qubit,
     n_iter,
     n_sample,
     n_meas
     ] = parameters[i]
    parameter_names = parameter_names_list[i]
    dim = 2 ** (n_qubit + 1)
    # addresses
    file_address = f'{main_address}\\({names[i]})' if platform.system() == 'Windows' else f'{main_address}/({names[i]})'
    for j in range(len(parameter_names)):
        file_address += f'{parameters[i][j]}{parameter_names[j]}'
    file_path = f'{file_address}\\total_data.xlsx' if platform.system() == 'Windows' else f'{file_address}/total_data.xlsx'

    wb = load_workbook(file_path)
    result_sheet = wb['result']
    hamiltonian_sheet = wb['hamiltonian']
    eigen_sheet = wb['eigen_s']
    state_sheet = wb['state']

    # data for checking the change during the algorithm
    n_rep = result_sheet['J1'].value
    data_list, max_iter = data_info.various_info(result_sheet, n_rep, read_list)
    # [kappa, r, time, cal_energy, fidelity, prob, meas_energy] list in regular sequence

    # data of the final iteration
    if check_several_hamiltonian_usage == 'n' or check_several_hamiltonian_usage == 'N':
        if i == 0:
            ground_energy, first_excited, second_excited = data_info.eigen_energy(eigen_sheet)
        last_data_list[7].append([data_list[7][j][-1] for j in range(n_rep)])    # last measured energy data
        if max_iter == n_iter:
            avg_data_list[7].append([np.average(np.array(data_list[7])[:, j]) for j in range(n_iter)])
        else:
            avg_data = data_info.data_average(data_list[7], max_iter)
            avg_data_list[7].append(avg_data)
    last_data_list[5].append([data_list[5][j][-1] for j in range(n_rep)])    # last fidelity data
    if max_iter == n_iter:
        avg_data_list[5].append([np.average(np.array(data_list[5])[:, j]) for j in range(n_iter)])
    else:
        avg_data = data_info.data_average(data_list[5], max_iter)
        avg_data_list[5].append(avg_data)
    for index in [0, 1, 2, 3, 4, 6]:
        if len(data_list[index]) != 0:
            if data_list[index][0][0] is None:
                continue
            last_data_list[index].append([data_list[index][j][-1] for j in range(n_rep)])
            if max_iter == n_iter:
                avg_data_list[index].append([np.average(np.array(data_list[index])[:, j]) for j in range(n_iter)])
            else:
                avg_data = data_info.data_average(data_list[index], max_iter)
                avg_data_list[index].append(avg_data)
    print(f'{i+1}th file is combined\n======================================================')

print('Data collection end')
# save data
wb_save = Workbook()
'''
ws_final = wb_save.active
ws_final.title = 'last data'
ws_final.append(['order: kappa, r, time, cal_energy, fidelity, prob, meas_energy'])
for i in range(7):
    if len(last_data_list[i]) != 0:
        for j in range(len(add_param)):
            ws_final.append(last_data_list[i][j])
    else:
        for j in range(len(add_param)):
            ws_final.append([''])
'''
# ws_fidelity = wb_save.create_sheet('fidelity')
ws_fidelity = wb_save.active
ws_fidelity.title = 'fidelity'
for i in range(len(parameters)):
    ws_fidelity.append(avg_data_list[5][i])
data_info.store_datas(wb_save, avg_data_list, len(parameters))
if check_several_hamiltonian_usage == 'n':
    ws_eigenvalues = wb_save.create_sheet('eig_val')
    ws_eigenvalues.append(['ground energy', '1st excited energy', '2nd excited energy'])
    ws_eigenvalues.append([ground_energy, first_excited, second_excited])

save_address = f'{main_address}\\integrated_result.xlsx' if platform.system() == 'Windows' \
               else f'{main_address}/integrated_result.xlsx'
wb_save.save(save_address)
wb_save.close()
