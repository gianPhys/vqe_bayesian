import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from scipy.linalg import expm, eig
import matplotlib.pyplot as plt
from openpyxl import Workbook, load_workbook
import time

import os
from tools import tools_estimate, tools_several, molecular_info


# Parameters to call the files
theme_call = 'fix_accepted_state'
parameters_call = [1,  # n_qubit
                   500,  # n_iter
                   5,  # n_sample
                   1,  # min_num_of_meas
                   1  # max_num_of_meas
                   ]
name_parameters_call = ['qubit_',
                       'iter_',
                       'sample_',
                       'min_meas_',
                       'max_meas'
                       ]

# Theme of the data to be saved
theme_save = 'fix_acc_state_and_cal_gen_state'

# Parameters in the algorithm
n_qubit = parameters_call[0]
n_iter = parameters_call[1]
n_sample = 10000    # The number of vectors to be generated in the algorithm

# Starting index
n_rep = 20
start_index = 1

# Set addresses to load and save the data
main_address = tools_estimate.generate_address(theme_call, [parameters_call, name_parameters_call])
save_address = tools_estimate.generate_address(theme_save, [parameters_call, name_parameters_call], destination='estimate')

if not os.path.exists(save_address):
    os.makedirs(save_address)

############################
#####  Algorithm part  #####
############################

#hamiltonian = molecular_info.helium_hydride_hamiltonian()
hamiltonian = np.array([[1, 0], [0, -1]]) + np.pi / 2 * np.eye(2)
ground_vector = tools_several.find_ground_state(hamiltonian)

#upper, lower = tools_estimate.find_bounds(hamiltonian)
upper, lower = np.pi, 0
real_hamiltonian = tools_estimate.real_hamiltonian(hamiltonian, upper, lower)

# Main algorithm
for order in range(n_rep):
    file_name = f'{main_address}{order + start_index}th.xlsx'

    # Collect the desired data
    wb_save = tools_estimate.estimate_data(real_hamiltonian, ground_vector, n_qubit, n_iter, n_sample, file_name)
    wb_save.save(f'{save_address}{order+start_index}th.xlsx')
    wb_save.close()
    
    # print(f'{order+1}th end')

        
