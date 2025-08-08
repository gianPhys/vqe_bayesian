import numpy as np
from openpyxl import load_workbook, Workbook
import os
import platform


parameters = [
    4,  # n_qubit
    300,  # n_iter
    50,  # n_sample
    10000,  # n_meas
]
parameter_names = [
    'qubit_',
    'iter_',
    'sample_',
    'meas',
]
name = 'h2_stPH'
# when we combine files at server
theme = '250120_forpres'


main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\({name})' if platform.system() == 'Windows' \
    else f'/home/dksrhkd/vqe_bayesian/datas/({name})'
save_server_name = f'({name})'
for i in range(len(parameters)):
    main_address += f'{parameters[i]}{parameter_names[i]}'
    save_server_name += f'{parameters[i]}{parameter_names[i]}'
    
# Combined data
wb_combine = Workbook()
ws_com_result = wb_combine.active
ws_com_result.title = 'result'
ws_com_hamiltonian = wb_combine.create_sheet('hamiltonian')
ws_com_eigen_s = wb_combine.create_sheet('eigen_s')
ws_com_state = wb_combine.create_sheet('state')
ws_com_state_no_gp = wb_combine.create_sheet('state_no_global_phase')

ws_com_result.append(['kappa', 'r', 'exponent', 'elapsed time',
                      'calculated energy', 'fidelity', 'probability', 'measured energy'])
ws_com_result['J1'] = len(os.listdir(main_address))    # record n_rep
for i in range(1, len(os.listdir(main_address)) + 1):
    ith_file = f'{main_address}\\{i}th.xlsx' if platform.system() == 'Windows' else f'{main_address}/{i}th.xlsx'
    wb = load_workbook(ith_file)
    ws_result = wb['result']
    ws_hamiltonian = wb['hamiltonian']
    ws_eigen_s = wb['eigen_s']
    ws_state = wb['state']
    ws_state_no_gp = wb['state_no_global_phase']

    # [result / state / state with no global phase] sheet
    # record the number of iterations
    j = 2
    n_iter = 0
    while ws_result.cell(row=j, column=1).value is not None:
        n_iter += 1
        j += 1
    ws_com_result.append([n_iter])
    ws_com_state.append([n_iter])
    ws_com_state_no_gp.append([n_iter])

    # record data
    j = 2
    while ws_result.cell(row=j, column=1).value is not None:
        ws_com_result.append([ws_result.cell(row=j, column=k).value for k in range(1, 8 + 1)])
        ws_com_state.append([ws_state.cell(row=j-1, column=k).value for k in range(1, 2**(parameters[0]+1) + 1)])
        ws_com_state_no_gp.append(
            [ws_state_no_gp.cell(row=j-1, column=k).value for k in range(1, 2**(parameters[0]+1) + 1)])
        j += 1
    # ws_com_result.append([''])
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
        ws_com_eigen_s.append(['ground state with no global phase'])
        ws_com_eigen_s.append([ws_eigen_s.cell(row=8, column=k).value for k in range(1, 2**(parameters[0]+1) + 1)])
    print(f'{i}th file is combined')

if platform.system() == 'Windows':
    save_address = f'{main_address}\\total_data.xlsx'
else:
    if not os.path.exists(f'/home/dksrhkd/vqe_bayesian/datas/{theme}/{save_server_name}'):
        os.makedirs(f'/home/dksrhkd/vqe_bayesian/datas/{theme}/{save_server_name}')
    save_address =f'/home/dksrhkd/vqe_bayesian/datas/{theme}/{save_server_name}/total_data.xlsx'
wb_combine.save(save_address)
