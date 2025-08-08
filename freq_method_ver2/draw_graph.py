from openpyxl import load_workbook
import matplotlib.pyplot as plt
from matplotlib import cm
import numpy as np
import os
import platform
import tools
from tools import tools_draw_graph


theme = '250711_rand_mat'
name_parameters = ['kappa', 'number of meas', 'elapsed time', 'calculated energy', 'fidelity',
                   'probability of state', 'measured energy', 'number of used states', 'number of accepted states',
                   'probability of accept']
num_data = 1    # The number of data that is averaged (= The number of nonzero rows in the file)

# Data corresponding to one group will be drawn in single graph.
# So, 'len(groups)' corresponds to the number of graphs that will be drawn.
'''
Index:
    0: kappa, 1: number of meas, 2: elapsed time, 3: calculated_energy, 4: fidelity,
    5: probability of state, 6: measured energy, 7: number of used states, 8: number of accepted states,
    9: probability of accept
'''
groups = [    
    [0],
    [1],
    [3],
    [4],
    [5],
    [6],
    [7],
    [8],
    [9]
    ]

# List of options corresponding to each graph
# Order: title, fontsize_title, x_title, y_title, fontxize_xy_title,
#        x_ticks, y_ticks, fontsize_xy_ticks, x_lim(tuple), y_lim(tuple)
# If you don't want to use some option, please write 'None' to that option.
list_graph_options = [
    [None, None, 'iteration', 'kappa', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'number of meas', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'calculated energy', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'fidelity', 28,
     None, None, 26, None, (0, 1)],
    [None, None, 'iteration', 'Probability of state', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'measured energy', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'number of used states', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'number of accepted states', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'probability of accept', 28,
     None, None, 26, None, None]
    ]

# List of lists of options corresponding to the data in each graph
# Order: linewidth, linecolor, linestyle, alpha, label
list_data_options = [
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']],
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$', 'random']]
    #[[4, 4, 4], ['k', 'r', 'b'], ['-', '-', '-'], [1, 1, 1], [r'$\sigma_{x}+I/2$', r'$\sigma_{y}+I/2$', r'$\sigma_{z}+I/2$']]
    ]

# Index where we start to plot the data. The value is from 0.
# The length of lists in 'start_indexes' should be equal to the number of data that are drawn in one data.
start_indexes = [
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0, 0]
]

# Index where we finish to plot the data. It is 'None' if we want to draw the data to the end.
final_indexes = [
    [None, None, None, None],
    [None, None, None, None],
    [None, None, None, None],
    [None, None, None, None],
    [None, None, None, None],
    [None, None, None, None],
    [None, None, None, None],
    [None, None, None, None],
    [None, None, None, None]
]

# For the fidelity graph
# If you don't want to show error on the graph, it's okay to just remove elements of 'list_delta'.
list_data_options_delta = [
    [[0.001, 0.01, 0.1], [0, 0, 0], ['g', 'b', 'r'], [0.1, 0.1, 0.1]]     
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
load_address = f'{main_address}\\integrated_result.xlsx' if platform.system() == 'Windows' \
    else f'{main_address}/integrated_result.xlsx'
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

            #  Additional option for fidelity graph
            if index == 4:
                # Paint the error range, if it is needed
                try:
                    delta = list_data_options_delta[row-1][0]
                    ws_error = wb['error']
                    error_list = []
                    
                    for j in range(len(delta)):
                        error = []
                        column = 1
                        while ws_error.cell(row=(len(delta)+1) * (row-1) + j+2, column=column).value is not None:
                            error.append(ws_error.cell(row=(len(delta)+1) * (row-1) + j+2, column=column).value)
                            column += 1
                        error_list.append(error)
                    
                    one_list = np.ones(len(error_list[0]))
                    # Append list of 0 to 'error_list'
                    error_list.append(np.zeros(len(error_list[0])))
                    error_list = np.array(error_list)
                    
                    for j in range(len(error_list) - 1):
                        plt.fill_between(np.arange(len(error_list[j])), one_list - error_list[j], one_list - error_list[j+1],
                                         linewidth=list_data_options_delta[row-1][1][j],
                                         color=list_data_options_delta[row-1][2][j],
                                         alpha=list_data_options_delta[row-1][3][j])
                    del ws_error
                    
                except:
                    pass
                

            # Additional option for energy graph
            elif index == 3 or index == 6:
                if row == 1:
                    ws_eigenvalue = wb['eigenvalue']
                    eigenvalues = []
                    column = 1
                    while ws_eigenvalue.cell(row=row, column=column).value is not None:
                        eigenvalues.append(ws_eigenvalue.cell(row=row, column=column).value)
                        column += 1
                    for j in range(len(eigenvalues)):
                        plt.plot((np.arange(len(list_data)) + 1)[start_index:final_index], np.ones(len(list_data)) * eigenvalues[j],
                                 c=cm.inferno(1 - 1/(j+1)), ls='-.', lw=3, label=f'{j}th excited energy')
                    del eigenvalues
                
                
            # Additional option for the number of accepted state graph
            elif index == 8:
                ws_std = wb['std']
                std_list = []
                column = 1
                while ws_std.cell(row=row, column=column).value is not None:
                    std_list.append(ws_std.cell(row=row, column=column).value)
                    column += 1
                plt.fill_between((np.arange(len(list_data)) + 1)[start_index:final_index],
                                 list_data[start_index:final_index] - (np.array(std_list) / 1)[start_index:final_index],
                                 list_data[start_index:final_index] + (np.array(std_list) / 1)[start_index:final_index],
                                 color=list_data_options[i][1][row-1],
                                 linewidth=0, alpha=0.2
                                 )
                del std_list
                '''
                plt.errorbar((np.arange(len(list_data)) + 1)[start_index:final_index], list_data[start_index:final_index],
                             yerr = std_list, ecolor='k', elinewidth=2, capsize=5, capthick=2,
                             lw=list_data_options[i][0][row-1],
                             c=list_data_options[i][1][row-1],
                             ls=list_data_options[i][2][row-1],
                             alpha=0.3,#list_data_options[i][3][row-1],
                             label=list_data_options[i][4][row-1])
                '''
                

            #  Additional option for probability of accept graph
            elif index == 9:
                ws_std = wb['std']
                ws_n_gen = wb['number of used states']
                std_list_for_prob = []
                column = 1
                while ws_std.cell(row=row, column=column).value is not None:
                    std_list_for_prob.append(ws_std.cell(row=row, column=column).value / ws_n_gen.cell(row=row, column=column).value)
                    column += 1
                plt.fill_between((np.arange(len(list_data)) + 1)[start_index:final_index],
                                 list_data[start_index:final_index] - (np.array(std_list_for_prob) / 1)[start_index:final_index],
                                 list_data[start_index:final_index] + (np.array(std_list_for_prob) / 1)[start_index:final_index],
                                 color=list_data_options[i][1][row-1],
                                 linewidth=0, alpha=0.2
                                 )
                del std_list_for_prob

            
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

                #####
                if index == 3 or index == 4:
                    ws_plus = wb[name_parameters[index+3]]
                    add_list_data = []
                    column = 1

                    while ws_plus.cell(row=row, column=column).value is not None:
                        add_list_data.append(ws_plus.cell(row=row, column=column).value)
                        column += 1

                    list_data = [list_data[k] * add_list_data[k] for k in range(len(list_data))]
                #####
                    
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
