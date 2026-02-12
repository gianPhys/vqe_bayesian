import numpy as np
from object import Vector
from parameter import Parameter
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
name_file = [
    #'pauli_z_10Na_predictAdd',
    'pauli_x_suggest833',
    'pauli_x_suggest1250',
    'pauli_x_suggest1875'
]
n_data = 10
n_trim = 2
average = True
# Options: kappa, n_accept, prob_success, prob_accept, n_generate, n_measure, energy, scaled energy,
#          fidelity, overlap, n_actual_accept, total number of measure,
#          kappa_theory, fidelity_theory, difference_norm, error_norm, difference_fidelity, error_fidelity
name_graph = ['difference_norm', 'difference_fidelity', 'kappa', 'kappa_theory', 'kappa_predict',
              'n_actual_accept', 'n_accept'
              #'custom'
              ]
# r'$||\hat{\kappa}\hat{\mu}-\kappa \mu ||$'
y_title_graph = [r'$\frac{||\hat{\kappa}\hat{\mu}-\kappa \mu ||}{\sqrt{\kappa \hat{\kappa}}}$', r'$1-(\mu^T \hat{\mu})^2$', r'$\kappa$', r'$\kappa_{theory}$', r'$\kappa_{predict}$',
                 'Number of actually accepted states', r'$N_a$'
                 #r'$|\kappa-\hat{\kappa}|$'
                 ]
x_lim = (0, None)
y_lim = [(0, 0.14), (-0.001, 0.01), None, None, None,
         None, None,
         None]
y_ticks = [None, None, None, None, None,
           None, None,
           None]
custom_list = [
    {
        'name': ['kappa', 'kappa_theory'],
        'operation_individual': ['minus'],
        'operation_total': 'one_norm'
    }
]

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
           ['r', 'g', 'b', 'k', 'orange', 'violet'],    # color (order: r, g, k, b, orange, violet)
           None,    # marker
           12,    # markersize
           [#r'$N_a =\lceil \frac{2}{\epsilon^2 \kappa A_d (\kappa)} \ln(\frac{1}{\delta})\rceil$',
            #r'$N_a =\lceil \frac{4(d-1)}{\epsilon^4 \kappa^2} \ln(\frac{1}{\delta})\rceil$',
            'Up to 5 iter', 'Up to 10 iter', 'Up to 15 iter', 'Up to 20 iter'
            #r'$N_{a}=833$', r'$N_{a}=1,250$', r'$N_{a}=1,875$', r'$N_{a}=10000$',
            r'$\kappa=100$', r'$\kappa=50$', r'$\kappa=20$', r'$\kappa=49$']    # labels
           ]

graph_data = Graph(n_data, name_file)

for idx, name in enumerate(name_graph):
    figure = graph_data.plot_and_save(name_data=name, average=average,
                                      start_index=start_index, final_index=final_index,
                                      lw=linewidth, ls=linestyle, c=color, marker=marker, ms=markersize, label=labels,
                                      y_title=y_title_graph[idx], x_lim=x_lim, y_lim=y_lim[idx], y_ticks=y_ticks[idx])
kappa_list = []
kappa_predict_list = []
for i in range(len(name_file)):
    workbook = Excel(name_file[i]).load_wb()
    kappa_list.append(np.array(workbook.load_data('kappa', n_data, average=average))[1:])
    kappa_predict_list.append(workbook.load_data('kappa_predict', n_data, average=average))
# r'$\frac{|\kappa - \hat{\kappa}|}{\sqrt{\kappa \hat{\kappa}}}$'
# r'$|\kappa - \hat{\kappa}|$'
figure2 = graph_data.plot_difference(kappa_list, kappa_predict_list, r'$\frac{|\kappa - \hat{\kappa}|}{\sqrt{\kappa \hat{\kappa}}}$',
                                     c=color, label=labels, y_lim=(0, 0.0005))
print('done')

'''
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
            one_data_list.append(np.linalg.norm(difference_vector) \
                                 / np.sqrt(kappa_nonAvg_list[file][ith_data][jth_iter+1] * kappa_th_nonAvg_list[file][ith_data][jth_iter]))
        one_file_list.append(one_data_list)
    one_file_list = np.array(one_file_list)

    average_list = [np.average(one_file_list[:, i]) for i in range(len(one_file_list[0]))]
    plt.plot(np.arange(len(average_list))+1, average_list,
             lw=4, c=color[file], label=labels[file])
    
plt.xlabel('iteration', fontsize=28)
plt.ylabel(r'$\frac{||\kappa_{th}\mu_{th} - \hat{\kappa}\hat{\mu}||}{\sqrt{\kappa_{th}\hat{\kappa}}}$', fontsize=28)
plt.xticks(fontsize=24)
plt.yticks(fontsize=24)

plt.tick_params(axis='both', direction='in', length=10)
ax = plt.gca()
ax.spines['top'].set_color('none')
ax.spines['right'].set_color('none')
plt.grid()

plt.savefig('/home/dksrhkd/vqe_bayesian/datas/algorithm/figures/norm_theory_est.png', bbox_inches='tight', transparent=True)
plt.close()
'''


