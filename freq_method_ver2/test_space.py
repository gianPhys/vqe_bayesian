import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from scipy.linalg import expm, eig, eigvals
from scipy.special import iv
import matplotlib.pyplot as plt
from openpyxl import Workbook, load_workbook
import platform
import time
import os

from qiskit import QuantumCircuit
import data_info
from tools import tools_run_setting, tools_sampling, tools_several, molecular_info, tools_main


# Parameters to load the data
name_files = [
        'test_fix_generated_state_c0',
        'test_fix_generated_state_w2'
    ]

parameters = [    # [n_qubit, n_iter, n_sample]
    [1, 500, 100],
    [1, 500, 100]
    ]
name_parameters = [
    ['qubit_', 'iter_', 'sample'],
    ['qubit_', 'iter_', 'sample']
    ]
type_list = [
    'accept',
    'accept'
    ]
if (len(name_files) != len(parameters)) or (len(parameters) != len(name_parameters)):
    raise ValueError

theme = '250612_pauli_z'
main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\algorithm\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/'

delta_list = [0.1, 0.01, 0.001]

############################
#####  Algorithm part  #####
############################

infidelity_list = []
multiply_list = []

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
    data_list, max_iter = data_info.temporary_info(result_sheet, n_rep)

    one_infidelity = []
    one_multiply = []
    for k in range(n_iter):
        infidelity = np.average(
            np.array([2 / (data_list[1][j][k] * data_list[0][j][k] * iv(2**n_qubit, data_list[0][j][k]) / iv(2**n_qubit-1, data_list[0][j][k]))
                      for j in range(n_rep)])
            )
        multiply = np.average(
            np.array([data_list[0][j][k] * data_list[1][j][k] for j in range(n_rep)])
            )
        one_infidelity.append(infidelity)
        one_multiply.append(multiply)
    
    infidelity_list.append(one_infidelity)
    multiply_list.append(one_multiply)
    print(f'{i+1}th file is combined\n======================================================')

print('Data collection end')

plt.figure(figsize=(16, 9))
for i in range(len(delta_list)):
    plt.plot(np.arange(len(infidelity_list[0]))+1, np.array(infidelity_list[0]) * np.log(1/delta_list[i]),
             lw=4, label=rf'$\delta$ = {delta_list[i]}')
plt.legend()
plt.grid()
plt.ylim(0, 0.25)
plt.savefig(f'{main_address}c0.png')

plt.figure(figsize=(16, 9))
for i in range(len(delta_list)):
    plt.plot(np.arange(len(infidelity_list[1]))+1, np.array(infidelity_list[1]) * np.log(1/delta_list[i]),
             lw=4, label=rf'$\delta$ = {delta_list[i]}')
plt.legend()
plt.grid()
plt.ylim(0, 0.25)
plt.savefig(f'{main_address}w2.png')

############################

plt.figure(figsize=(16, 9))
for i in range(len(delta_list)):
    plt.plot(np.arange(len(multiply_list[0]))+1, multiply_list[0], lw=4)
#plt.legend()
plt.grid()
#plt.ylim(0, 0.25)
plt.savefig(f'{main_address}c0_mul.png')

plt.figure(figsize=(16, 9))
for i in range(len(delta_list)):
    plt.plot(np.arange(len(multiply_list[1]))+1, multiply_list[1], lw=4)
#plt.legend()
plt.grid()
#plt.ylim(0, 0.25)
plt.savefig(f'{main_address}w2_mul.png')




