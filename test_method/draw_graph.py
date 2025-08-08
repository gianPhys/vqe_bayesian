from openpyxl import load_workbook
import matplotlib.pyplot as plt
from matplotlib import cm
import numpy as np
import os
import platform
import tools
from tools import tools_draw_graph


theme = '250804_0.01'
name_data = [
    'kappa', 
    'number of meas',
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
    'probability of accept, est',
    'gamma'
]
num_data = 2    # The number of data that is averaged (= The number of nonzero rows in the file)

# Options that are used when we draw plot
graph_options = {
    'linewidth': [4, 4, 4],
    'color': ['k', 'r', 'b'],
    'linestyle': ['-', '-', '-'],
    'alpha': [1, 1, 1],
    'legend': [r'$\sigma_y$', r'$\sigma_y$',r'$\sigma_z$']
}
y_label = [
    r'$\kappa$',
    'number of measurement',
    'energy',
    'energy (scaled)',
    'measured energy',
    'measured energy (scaled)',
    'fidelity',
    'number of generated states',
    'number of accepted states',
    'number of accepted states (calculated)',
    'success probability',
    'accepting probability',
    'accepting probability (estimated)',
    r'$\gamma$'
]
y_lim = [
    None,#(1, 17),  # kappa
    None,#(1, 9),  # m
    None,#(0.5, 2.6),  # E_cal
    None,#(0.25, 1.3),  # E_cal (scaled)
    None,#(0.5, 2.6),  # E_meas
    None,#(0.25, 1.3),  # E_meas (scaled)
    (0.5, 1),  # fidelity
    None,#(0, 110),  # N_g
    None,#(0, 70),  # N_a
    None,#(0, 70),  # N_a (cal)
    None,#(0.5, 1),  # p_succ
    None,#(0.5, 1),  # p_a
    None,#(0.5, 1),  # p_a (est)
    None,#(1, 4)  # gamma
]
# To check the error
if len(name_data) != len(y_label) or len(y_label) != len(y_lim):
    print('There is a mismatch between parameters')
    raise ValueError
    
# Options related to the additional plot
additional_graph_options = {
    'plot_eigenvalue': True,
    'plot_infidelity': True,
    'plot_std': True,
    'factor': 1,    # For the error (=energy difference) plot
    'color': graph_options['color']
}
start_indices = [0, 0, 0]
final_indices = [None, None, None]

# Other options
need_grid = True
transparent = True

############################
#####  Algorithm part  #####
############################
main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\algorithm\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/'
figure_address = f'{main_address}figures'
if not os.path.exists(figure_address):
    os.makedirs(figure_address)

# Load the averaged data
load_address = f'{main_address}\\integrated_result.xlsx' if platform.system() == 'Windows' \
    else f'{main_address}/integrated_result.xlsx'
wb = load_workbook(load_address)

for i in range(len(name_data)):
    plt.figure(figsize=(16, 9))
    tools_draw_graph.draw_single_graph(wb, name_data[i], num_data, start_indices, final_indices,
                                       additional_graph_options, graph_options)
    tools_draw_graph.graph_options(y_label[i], y_lim[i], need_grid)

    one_figure_address = f'{figure_address}\\{name_data[i]}.png' if platform.system() == 'Windows' \
                         else f'{figure_address}/{name_data[i]}.png'
                     
    plt.savefig(one_figure_address, bbox_inches='tight', transparent=transparent)

    print(f'{name_data[i]} end')
