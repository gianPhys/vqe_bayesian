import numpy as np
from scipy.linalg import expm, eig
import matplotlib.pyplot as plt
from openpyxl import Workbook, load_workbook
import time
import os

from tools import tools_graph, tools_run_setting, molecular_info, tools_main


# Parameters to call the file
theme_call = [
    'fix_accepted_state_then_cal_gen_state'
    ]

parameters_call = [
    [1, 500, 5, 1, 1]  # [n_qubit, n_iter, n_sample, min_num_of_meas, max_num_of_meas]
    ]

name_parameters_call = [
    ['qubit_', 'iter_', 'sample_', 'min_meas_', 'max_meas']
    ]

# Options for drawing the graph. If we want some parameters not to be used, that parameter will be 'None'.
# The order of columns is 'data', 'me', and 'tr'.
# The order of rows is as follows: [linewidth, linecolor, linestyle, alpha, label]
graph_options = [
    [4, 4, 4],  # linewidth
    ['k', 'r', 'b'],  # linecolor
    ['-', '-', '-'],  # linestyle
    [1, 1, 1],  # alpha
    ['data', r'$1/\hat{p}$', r'$\hat{N}$']  # label
    ]

# Names of the data we want to collect (for drawing graphs)
name_data = [
    'probability',
    'number of generated vectors',
    'probabiltiy, ground',
    'number of generated vectors, ground'
    ]

# Collect the data we want for each theme
data_total = [
    [],  # Probability of the data
    [],  # Probability from my estimation
    [],  # Probability from Trung's estimation
    [],  # The number of generated vectors of the data
    [],  # The number of generated vectors from my estimation
    [],  # The number of generated vectors from Trung's estimation
    [],  # Probability w.r.t. the ground vector
    []  # The number of generated vectors w.r.t. the ground vector
    ]

############################
#####  Algorithm part  #####
############################

# Data collection
address_list = []
n_iter_list = []
for i in range(len(theme_call)):
    # Parameter setting
    n_iter = parameters_call[i][1]
    n_iter_list.append(n_iter)
    
    # Call the file
    main_address = tools_run_setting.generate_address(theme_call[i], [parameters_call[i], name_parameters_call[i]])
    address_list.append(main_address)
    n_rep = len(os.listdir(main_address))
    
    # Collect data for one theme
    data_one_theme = [
         [],  # The number of accepted vectors of the data
         [],  # Probability of the data
         [],  # Probability from my estimation
         [],  # Probability from Trung's estimation
         [],  # The number of generated vectors of the data
         [],  # The number of generated vectors from my estimation
         [],  # The number of generated vectors from Trung's estimation
         [],  # Probability w.r.t. the ground vector
         []  # The number of generated vectors w.r.t. the ground vector
         ]

    ##############################################################################################
    hamiltonian = np.diag([1, -1]) + np.pi / 2 * np.eye(2)
    upper, lower = np.pi, 0
    real_hamiltonian = tools_main.real_hamiltonian(hamiltonian, upper, lower, style='second')
    address = '/home/dksrhkd/vqe_bayesian/datas/(fix_accepted_state)'
    for j in range(5):
        address += f'{parameters_call[i][j]}{name_parameters_call[i][j]}'

    prob_list = []
    prob_data_list = []
    for j in range(n_rep):
        one_prob_list = []
        one_prob_data_list = []
        wb_data = load_workbook(f'{address}/{j+1}th.xlsx')
        ws_result = wb_data['result']
        ws_state = wb_data['state']

        for k in range(1, n_iter+1):
            n_meas = ws_result.cell(row=k+1, column=3).value
            one_prob_data_list.append(ws_result.cell(row=k+1, column=7).value)
            state = [ws_state.cell(row=k, column=l).value for l in range(1, 2**(parameters_call[i][0]+1)+1)]
            state = np.array(state)
            prob = (0.5 * (1 + np.dot(state, np.dot(real_hamiltonian, state)))) ** n_meas
            one_prob_list.append(prob)
        prob_list.append(one_prob_list)
        prob_data_list.append(one_prob_data_list)

        wb_data.close()
    prob_list = np.array(prob_list)
    prob_data_list = np.array(prob_data_list)
    avg_prob = [np.average(prob_list[:, j]) for j in range(n_iter)]
    avg_data_prob = [np.average(prob_data_list[:, j]) for j in range(n_iter)]
        
    ##############################################################################################
    
    for j in range(n_rep):
        file_name = f'{main_address}{j + 1}th.xlsx'

        # Load the data for one repetition
        wb = load_workbook(file_name)
        ws_est = wb['estimates']
        
        # Save the data
        tools_graph. collect_data_for_one_rep(ws_est, data_one_theme, n_iter)

    avg_data_one_theme = tools_graph.calculate_avg(data_one_theme, n_iter)
    del data_one_theme

    # Append to the total data list
    for j in range(len(data_total)):
        data_total[j].append(avg_data_one_theme[j])

# Graph generation
plt.figure(figsize=(16, 9))

for i in range(len(theme_call)):
    plt.plot(np.arange(n_iter_list[i]), data_total[1][i],  # Probability of the data
             lw=graph_options[0][0], c=graph_options[1][0], ls=graph_options[2][0], alpha=graph_options[3][0], label=graph_options[4][0])
    plt.plot(np.arange(n_iter_list[i]), data_total[2][i],  # Probability from my estimation
             lw=graph_options[0][1], c=graph_options[1][1], ls=graph_options[2][1], alpha=graph_options[3][1], label=graph_options[4][1])
    plt.plot(np.arange(n_iter_list[i]), data_total[3][i],  # Probability from Trung's estimation
             lw=graph_options[0][2], c=graph_options[1][2], ls=graph_options[2][2], alpha=graph_options[3][2], label=graph_options[4][2])
    ##############################################################################################
    plt.plot(np.arange(n_iter_list[i]), avg_prob, lw=3, c='violet', ls=':', label=r'$Pr(\vec{0}|\mu)$')
    ##############################################################################################
    
plt.xlabel('iteration', fontsize=24)
plt.ylabel('probability', fontsize=24)
plt.xticks(fontsize=18)
plt.yticks(fontsize=18)
plt.legend(frameon=False, fontsize=16)
plt.savefig(f'/home/dksrhkd/vqe_bayesian/datas/prob_figure.png', bbox_inches='tight')

plt.figure(figsize=(16, 9))

for i in range(len(theme_call)):
    plt.plot(np.arange(n_iter_list[i]), data_total[4][i],  # The number of generated vectors of the data
             lw=graph_options[0][0], c=graph_options[1][0], ls=graph_options[2][0], alpha=graph_options[3][0], label=graph_options[4][0])
    plt.plot(np.arange(n_iter_list[i]), data_total[5][i],  # The number of generated vectors from my estimation
             lw=graph_options[0][1], c=graph_options[1][1], ls=graph_options[2][1], alpha=graph_options[3][1], label=graph_options[4][1])
    plt.plot(np.arange(n_iter_list[i]), data_total[6][i],  # The number of generated vectors from Trung's estimation
             lw=graph_options[0][2], c=graph_options[1][2], ls=graph_options[2][2], alpha=graph_options[3][2], label=graph_options[4][2])
    ##############################################################################################
    plt.plot(np.arange(n_iter_list[i]), [parameters_call[i][2]/avg_prob[j] for j in range(n_iter_list[i])],
             lw=3, c='violet', ls=':', label=r'$1/Pr(\vec{0}|\mu)$')
    ##############################################################################################

plt.xlabel('iteration', fontsize=24)
plt.ylabel('number of generated sample', fontsize=24)
plt.xticks(fontsize=18)
plt.yticks(fontsize=18)
# plt.ylim(150, 350)
plt.legend(frameon=False, fontsize=16)
plt.savefig(f'/home/dksrhkd/vqe_bayesian/datas/num_figure.png', bbox_inches='tight')

plt.figure(figsize=(16, 9))
plt.plot(np.arange(len(avg_prob)), [avg_prob[i] - avg_data_prob[i] for i in range(len(avg_prob))])
plt.savefig(f'/home/dksrhkd/vqe_bayesian/datas/diff_figure.png', bbox_inches='tight')
