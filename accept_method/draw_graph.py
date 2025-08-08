from openpyxl import load_workbook
import matplotlib.pyplot as plt
import numpy as np
import os
import platform
import tools
from tools import tools_draw_graph


theme = '250524_graphs'
name_parameters = ['kappa', 'number of meas', 'elapsed time', 'calculated energy', 'fidelity',
                   'probability of state', 'measured energy', 'number of used states', 'number of accepted states',
                   'asymptotic_num_me', 'asymptotic_num_tr']
num_data = 1    # The number of data that is averaged (= The number of nonzero rows in the file)

# Data corresponding to one group will be drawn in single graph.
# So, 'len(groups)' corresponds to the number of graphs that will be drawn.
'''
Index:
    0: kappa, 1: number of meas, 2: elapsed time, 3: calculated energy, 4: fidelity,
    5: probability of state, 6: measured energy, 7: number of used states, 8: number of accepted states,
    9: 'asymptotic_num_me', 10: 'asymptotic_num_tr'
'''
groups = [    
    [0],
    [1],
    [4],
    [6],
    [7, 9]
    ]

# List of options corresponding to each graph
# Order: title, fontsize_title, x_title, y_title, fontxize_xy_title,
#        x_ticks, y_ticks, fontsize_xy_ticks, x_lim(tuple), y_lim(tuple)
# If you don't want to use some option, please write 'None' to that option.
list_graph_options = [
    [None, None, 'iteration', 'kappa', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'number of measurements', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'fidelity', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'energy', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'number of generated states', 28,
     None, None, 26, None, None]
    ]

# List of lists of options corresponding to the data in each graph
# Order: linewidth, linecolor, linestyle, alpha, label
list_data_options = [
    [[4, 4, 4], ['k', 'g', 'k'], ['-', '-', '-'], [1, 1, 1], ['kappa', '5/25', r'$\kappa_0/\mu^T\mu_0$']],
    [[4, 4, 4], ['k', 'g', 'k'], ['-', '-', '-'], [1, 1, 1], ['n_meas', '5/25', r'$\kappa_0/\mu^T\mu_0$']],
    [[4, 4, 4], ['k', 'g', 'k'], ['-', '-', '-'], [1, 1, 1], ['fidelity', '5/25', r'$\kappa_0/\mu^T\mu_0$']],
    [[4, 4, 4], ['k', 'g', 'k'], ['-', '-', '-'], [0, 1, 1], ['energy', '5/25', r'$\kappa_0/\mu^T\mu_0$']],
    [[4, 4], ['k', 'r'], ['-', '-'], [1, 1], ['data', r'$N_{acc}/\hat{p}$']]
    ]

# Index where we start to plot the data. The value is from 0.
# The length of lists in 'start_indexes' should be equal to the number of data that are drawn in one data.
start_indexes = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0]
]

# Index where we finish to plot the data. It is 'None' if we want to draw the data to the end.
final_indexes = [
    [None, None, None],
    [None, None, None],
    [None, None, None],
    [None, None, None],
    [None, None]
]

# Other options
need_grid = True
transparent = False

main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\algorithm\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/algorithm/combined_results/{theme}/'
figure_address = f'{main_address}figures'
if not os.path.exists(figure_address):
    os.makedirs(figure_address)

############################
#####  Algorithm part  #####
############################

# Load the averaged data
load_address = f'{main_address}integrated_result.xlsx'
wb = load_workbook(load_address)

for i in range(len(groups)):
    # If we want to compare several data under the same name of parameter
    
    if len(groups[i]) == 1:
        plt.figure(figsize=(16, 9))
        
        index = groups[i][0]
        ws = wb[name_parameters[index]]

        for row in range(1, num_data+1):
            list_data = []
            column = 1
            while ws.cell(row=row, column=column).value is not None:
                list_data.append(ws.cell(row=row, column=column).value)
                column += 1

            start_index = start_indexes[i][row-1]
            final_index = final_indexes[i][row-1] if final_indexes[i][row-1] is not None else len(list_data)

            # Plot one data
            plt.plot((np.arange(len(list_data)) + 1)[start_index:final_index], list_data[start_index:final_index],
                     lw=list_data_options[i][0][row-1],
                     c=list_data_options[i][1][row-1],
                     ls=list_data_options[i][2][row-1],
                     alpha=list_data_options[i][3][row-1],
                     label=list_data_options[i][4][row-1])

        tools_draw_graph.graph_options(list_graph_options[i], need_grid)
        one_figure_address = f'{figure_address}\\{name_parameters[index]}.png' if platform.system() == 'Windows' \
                             else f'{figure_address}/{name_parameters[index]}.png'
        plt.savefig(one_figure_address, bbox_inches='tight', transparent=transparent)

    # If we want to compare several data that correspond to different name of parameters respectively
    else:
        for row in range(1, num_data+1):
            plt.figure(figsize=(16, 9))
            for j in range(len(groups[i])):
                index = groups[i][j]
                ws = wb[name_parameters[index]]

                list_data = []
                column = 1

                while ws.cell(row=row, column=column).value is not None:
                    list_data.append(ws.cell(row=row, column=column).value)
                    column += 1

                #############
                if index == 9:
                    ws_gen = wb['number of accepted states']
                    list_data = [5 * list_data[t] for t in range(len(list_data))]
                    #list_data = [list_data[t] for t in range(len(list_data))]
                    '''
                    acc_data = []
                    column = 1
                    while ws_gen.cell(row=row, column=column).value is not None:
                        acc_data.append(ws_gen.cell(row=row, column=column).value)
                        column += 1
                    modify_list = [abs(acc_data[t] - list_data[t]) for t in range(len(list_data))]
                    list_data = modify_list
                    #list_data = [+ws_gen.cell(row=row, column=t+1).value - list_data[t] for t in range(len(list_data))]
                    '''
                #############
                
                start_index = start_indexes[i][row-1]
                final_index = final_indexes[i][row-1] if final_indexes[i][row-1] is not None else len(list_data)

                # Plot one data
                plt.plot((np.arange(len(list_data)) + 1)[start_index:final_index], list_data[start_index:final_index],
                         lw=list_data_options[i][0][j],
                         c=list_data_options[i][1][j],
                         ls=list_data_options[i][2][j],
                         alpha=list_data_options[i][3][j],
                         label=list_data_options[i][4][j])

            tools_draw_graph.graph_options(list_graph_options[i], need_grid)
            one_figure_address = f'{figure_address}\\graph_group_{row}th.png' if platform.system() == 'Windows' \
                                 else f'{figure_address}/graph_group{i+1}_{row}th.png'
            plt.savefig(one_figure_address, bbox_inches='tight', transparent=transparent)

    print(f'{i+1}th group end')
