from openpyxl import load_workbook
import matplotlib.pyplot as plt
import numpy as np
import os
import platform
import tools
from tools import tools_draw_graph


theme = '250707_pauli_mat'
name_parameters = ['n_meas', 'prob_succ', 'std',
                   'prob_data', 'prob_me', 'prob_me_asymp',
                   'num_data', 'num_me', 'num_me_asymp',
                   'num_acc_data', 'num_acc_me', 'num_acc_me_asymp',
                   'prob_ground', 'num_ground',
                   'kappa', 'kappa_cal', 'numerator', 'denominator']
num_data = 1    # The number of data that is averaged (= The number of nonzero rows in the file)

# Data corresponding to one group will be drawn in single graph.
# So, 'len(groups)' corresponds to the number of graphs that will be drawn.
'''
Index:
    0: n_meas, 1: prob_succ, 2: std,
    3: prob_data, 4: prob_me, 5: prob_me_asymp,
    6: num_data, 7: num_me, 8: num_me_asymp,
    9: num_acc_data, 10: num_acc_me, 11: num_acc_me_asymp,
    12: prob_ground, 13: num_ground,
    14: kappa, 15: kappa_cal
'''
groups = [    
    [3, 4, 5, 1],
    [9, 10, 11],
    [0],
    [16, 17]
    ]

# List of options corresponding to each graph
# Order: title, fontsize_title, x_title, y_title, fontxize_xy_title,
#        x_ticks, y_ticks, fontsize_xy_ticks, x_lim(tuple), y_lim(tuple)
# If you don't want to use some option, please write 'None' to that option.
list_graph_options = [
    [None, None, 'iteration', 'probability of accept', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'number of accepted states', 28,
     None, None, 26, None, (0, 100)],
    [None, None, 'iteration', 'number of measurements', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'value', 28,
     None, None, 26, None, None]
    ]

# List of lists of options corresponding to the data in each graph
# Order: linewidth, linecolor, linestyle, alpha, label
list_data_options = [
    [[4, 4, 4, 4], ['k', 'r', 'b', 'orange'], ['-', '-', '-', '-'], [1, 1, 1, 1], ['data', r'$\hat{p}$',
                                                                                   r'$C_{d}(\kappa_0)/C_{d}(\kappa_1)$', '1']],
    [[4, 4, 2], ['k', 'r', 'b'], ['-', '-', '-'], [1, 1, 1], ['data', r'$\hat{p}$', r'$\hat{p}_{asympt}$']],
    [[4, 4, 2], ['k', 'r', 'b'], ['-', '-', '-'], [1, 1, 1], ['data', r'$\hat{p}$', r'$\hat{p}_{asympt}$']],
    [[4, 4], ['k', 'b'], ['-', '-'], [1, 1], [r'numerator', r'denominator']]
    ]

# Index where we start to plot the data. The value is from 0.
# The length of lists in 'start_indexes' should be equal to the number of data that are drawn in one data.
start_indexes = [
    [0],
    [0],
    [0],
    [0]
]

# Index where we finish to plot the data. It is 'None' if we want to draw the data to the end.
final_indexes = [
    [None],
    [None],
    [None],
    [None]
]

# Other options
need_grid = True
transparent = False

main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\estimate\\combined_results\\{theme}\\' \
               if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/estimate/combined_results/{theme}/'
figure_address = f'{main_address}figures_estimate'
if not os.path.exists(figure_address):
    os.makedirs(figure_address)

############################
#####  Algorithm part  #####
############################

# Load the averaged data
load_address = f'{main_address}\\integrated_result.xlsx' if platform.system() == 'Windows' \
    else f'{main_address}/integrated_result.xlsx'
wb = load_workbook(load_address)

############################################
ws_coeff = wb['coefficient']
c_0 = [ws_coeff.cell(row=1, column=k).value for k in range(1, 501)]
c_1 = [ws_coeff.cell(row=2, column=k).value for k in range(1, 501)]
ratio = [c_0[k] / c_1[k] for k in range(500)]
#ratio = [ws_coeff.cell(row=3, column=k).value for k in range(1, 501)]
############################################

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
                
                #####
                '''
                if index == 3 or index == 4:
                    list_data = [5 / list_data[k] for k in range(len(list_data))]
                '''
                if index == 1:
                    ws_meas = wb['n_meas']
                    meas_list = []
                    column = 1
                    while ws_meas.cell(row=row, column=column).value is not None:
                        meas_list.append(ws_meas.cell(row=row, column=column).value)
                        column += 1
                    list_data = [list_data[k] ** meas_list[k] for k in range(column-1)]

                elif index == 5:
                    ws_meas = wb['n_meas']
                    meas_list = []
                    column = 1
                    while ws_meas.cell(row=row, column=column).value is not None:
                        meas_list.append(ws_meas.cell(row=row, column=column).value)
                        column += 1

                    ws = wb[name_parameters[1]]
                    list_data = []
                    column = 1
                    while ws.cell(row=row, column=column).value is not None:
                        list_data.append(ws.cell(row=row, column=column).value)
                        column+=1
                    
                    print(list_data[2])
                    list_data = [list_data[k] ** meas_list[k] * ratio[k] for k in range(500)]
                        

                #####
                
                start_index = start_indexes[i][row-1]
                final_index = final_indexes[i][row-1] if final_indexes[i][row-1] is not None else len(list_data)

                # Plot one data
                if index == 10:
                    ws_std = wb['std']

                    std_data = []
                    column = 1

                    while ws_std.cell(row=row, column=column).value is not None:
                        std_data.append(ws_std.cell(row=row, column=column).value)
                        column += 1

                    plt.fill_between((np.arange(len(list_data)) + 1)[start_index:final_index],
                                     np.array(list_data[start_index:final_index]) - np.array(std_data[start_index:final_index])/2,
                                     np.array(list_data[start_index:final_index]) + np.array(std_data[start_index:final_index])/2,
                                     color=list_data_options[i][1][j],
                                     alpha=0.3)
                    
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

###################################

plt.figure(figsize=(16, 9))
plt.plot(np.arange(500)+1, c_0, c='k', lw=4, label=r'$C_d(\kappa_0)$')
plt.plot(np.arange(500)+1, c_1, c='b', lw=4, label=r'$C_d(\kappa_1)$')
tools_draw_graph.graph_options([None, None, 'iteration', 'normalization constant', 28, None, None, 26, None, None], need_grid)

one_figure_address = f'{figure_address}\\graph_group_{row}th.png' if platform.system() == 'Windows' \
                     else f'{figure_address}/kappa.png'
plt.savefig(one_figure_address, bbox_inches='tight', transparent=transparent)


plt.figure(figsize=(16, 9))
plt.plot(np.arange(500)+1, ratio, c='k', lw=4, label=r'$C_d(\kappa_0)/C_d(\kappa_1)$')
tools_draw_graph.graph_options([None, None, 'iteration', 'ratio', 28, None, None, 26, None, None], need_grid)


one_figure_address = f'{figure_address}\\graph_group_{row}th.png' if platform.system() == 'Windows' \
                     else f'{figure_address}/ratio.png'
plt.savefig(one_figure_address, bbox_inches='tight', transparent=transparent)


