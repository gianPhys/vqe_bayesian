import os

import numpy as np
from datafile import Excel
from visualize import Graph


def trim_data(data, n_trim=0):
    sorted_data = data.copy()
    sorted_data.sort()
    for i in range(len(sorted_data)-1):
        if sorted_data[i] > sorted_data[i+1]:
            raise ValueError

    trimmed_data = []
    for i in range(n_trim, len(data)-n_trim):
        trimmed_data.append(sorted_data[i])
    return np.array(trimmed_data)

# Hyperparameters for algorithm
name_folder = '260212_from_hartreeFock'
name_file = [
    #'heh+_compare_2',
    #'heh+_existing_Na_0.1inf_5initKappa',
    'heh+_fromHartree_0.01inf_5initKappa',
    'heh+_fromHartree_0.01inf_5initKappa_test',
    #'heh+_5initialKappa_noFixedInitialNState',
    #'peruzzo_400iter'
    ]
n_data = 1
n_trim = 2
average = True
# Options: kappa, n_accept, prob_success, prob_accept, n_generate, n_measure, energy, scaled energy,
#          fidelity, overlap, n_actual_accept, total number of measure,
#          kappa_theory, fidelity_theory, difference_norm, error_norm, difference_fidelity, error_fidelity

name_graph = ['kappa', 'fidelity', 'number of measure', 'total number of measure', 'n_accept',
              'n_actual_accept', 'n_measure', 'overlap',
              'prob_accept', 'n_generate', 'energy', 'scaled energy',
              'kappa_theory', 'fidelity_theory', 'difference_norm', 'difference_fidelity']
y_title_graph = [r'$\kappa$', 'fidelity', 'number of measurement', 'total number of measurement', 'number of accepted states',
                 'number of actually accepted states', r'$m$', 'overlap',
                 r'$p_a$', r'$N_g$', 'energy', 'energy (scaled)',
                 r'$\kappa$', 'fidelity', r'$\frac{||\hat{\kappa}\hat{\mu}-\kappa \mu ||^2}{\kappa \hat{\kappa}}$', r'$1-(\mu^T \hat{\mu})^2$']
x_lim = (0, None)
y_lim = [(5, None), (0.5, 1), (0, None), (0, None), None,
         None, None, None,
         (0, 1), (0, None), None, None,
         None, (0.9, 1), (0, 1), None]
y_ticks = [None, [0.9, 0.95, 1], None, None, None,
           None, None, None,
           None, None, None, None,
           None, [0.9, 0.95, 0.99, 1], None, None]
'''
name_graph = ['energy', 'fidelity']
y_title_graph = ['energy', 'fidelity']
x_lim = (0, None)
y_lim = [None, (0.5, 1)]
y_ticks = [None, [0.9, 0.95, 1]]
'''
# Options related to the graph itself
# Single graph
#[start_index, final_index, linewidth, linestyle, color, marker, markersize, labels] \
#        = [0,        None,         4,       '-',   'k',    None,         12,   None]
# Several graphs
[start_index, final_index, linewidth, linestyle, color, marker, markersize, labels] \
        = [0,    # start_index
           None,    # final_index
           [4, 4, 4, 4, 4, 4],    # linewidth
           ['-', '-', '-', '-', '-', '-'],    # linestyle
           ['k', 'g', 'b', 'r', 'orange', 'violet'],    # color (order: r, g, k, b, orange, violet)
           None,    # marker
           12,    # markersize
           [
            #r'$HeH^+$',
            r'$N_{a}$: func', r'$N_{a}: fix$', r'$m=\kappa/6$', r'$\kappa=0.1$']    # labels
           ]

main_address = '/home/kwangil/data/'
if not os.path.exists(f'{main_address}{name_folder}'):
    os.makedirs(f'{main_address}{name_folder}')
    os.makedirs(f'{main_address}{name_folder}/excel')
    os.makedirs(f'{main_address}{name_folder}/figures')
excel_address = f'{main_address}{name_folder}/excel/'

graph_data = Graph(n_data, main_address, name_folder, name_file)
for idx, name in enumerate(name_graph):
    figure = graph_data.plot_and_save(name_data=name, average=average,
                                      start_index=start_index, final_index=final_index,
                                      lw=linewidth, ls=linestyle, c=color, marker=marker, ms=markersize, label=labels,
                                      y_title=y_title_graph[idx], x_lim=x_lim, y_lim=y_lim[idx], y_ticks=y_ticks[idx])
from scipy.linalg import eigvals
kappa_list = []
kappa_predict_list = []
energy_list = []
for i in range(len(name_file)):
    workbook = Excel(name_file[i]).load_wb()
    hamiltonian = workbook.load_hamiltonian().to_array()
    min_energy = min(eigvals(hamiltonian).real)
    sort = np.sort(eigvals(hamiltonian).real)
    kappa_list.append(np.array(workbook.load_data('kappa', n_data, average=average))[1:])
    kappa_predict_list.append(workbook.load_data('kappa_predict', n_data, average=average))
    energy_list.append(workbook.load_data('energy', n_data, average=average))

    if not os.path.isfile(f'{excel_address}{name_file[i]}.xlsx'):
        workbook.data_treat.save(f'{excel_address}{name_file[i]}.xlsx')
    del workbook
# r'$\frac{|\kappa - \hat{\kappa}|}{\sqrt{\kappa \hat{\kappa}}}$'
# r'$|\kappa - \hat{\kappa}|$'
figure2 = graph_data.plot_difference(kappa_list, kappa_predict_list, r'$\frac{|\kappa - \hat{\kappa}|}{\sqrt{\kappa \hat{\kappa}}}$',
                                     c=color, label=labels, y_lim=(0, 0.0005))
figure3 = graph_data.plot_energy_difference(energy_list[0], min_energy, y_title='Energy difference', label=r'$HeH^+$', y_lim=(0, 0.04))

##############################################################################
##############################################################################
print('++++++++++++++++++++++++++++')
import matplotlib.pyplot as plt
fig = plt.figure(figsize=(16, 9))

kappa_nonAvg_list = []
kappa_th_nonAvg_list = []
mu_list = []
mu_th_list = []
for i in range(len(name_file)):
    workbook = Excel(name_file[i]).load_wb()
    kappa_nonAvg_list.append(workbook.load_data('kappa', n_data, average=False))
    kappa_th_nonAvg_list.append(workbook.load_data('kappa_theory', n_data, average=False))
    mu_list.append(workbook.load_data('mean direction', n_data))
    mu_th_list.append(workbook.load_data('mean_direction_theory', n_data))

for file in range(len(name_file)):
    one_file_list = []
    for ith_data in range(len(kappa_th_nonAvg_list[0])):
        one_data_list = []
        for jth_iter in range(len(kappa_th_nonAvg_list[0][0])):
            difference_vector = kappa_nonAvg_list[file][ith_data][jth_iter+1] * np.array(mu_list[file][ith_data][jth_iter+1]) \
                                - kappa_th_nonAvg_list[file][ith_data][jth_iter] * np.array(mu_th_list[file][ith_data][jth_iter])
            value = np.linalg.norm(difference_vector) \
                    / np.sqrt(kappa_nonAvg_list[file][ith_data][jth_iter+1] * kappa_th_nonAvg_list[file][ith_data][jth_iter])
            one_data_list.append(value ** 2)
        one_file_list.append(one_data_list)
    one_file_list = np.array(one_file_list)

    average_list = [np.average(one_file_list[:, i]) for i in range(len(one_file_list[0]))]
    plt.plot(np.arange(len(average_list))+1, average_list,
             lw=4, c=color[file], label=labels[file])
    
plt.xlabel('iteration', fontsize=28)
plt.ylabel(r'$\frac{||\kappa_{th}\mu_{th} - \hat{\kappa}\hat{\mu}||^2}{\kappa_{th}\hat{\kappa}}$', fontsize=28)
plt.xticks(fontsize=24)
plt.yticks(fontsize=24)

plt.tick_params(axis='both', direction='in', length=10)
plt.legend()
ax = plt.gca()
ax.spines['top'].set_color('none')
ax.spines['right'].set_color('none')
plt.grid()

plt.savefig('/home/kwangil/data/norm_theory_est.png', bbox_inches='tight', transparent=True)
plt.close()
