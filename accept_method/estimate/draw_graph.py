from openpyxl import load_workbook
import matplotlib.pyplot as plt
import numpy as np
import os
import platform
import tools
from tools import tools_draw_graph


theme = '250526_graphs'
name_parameters = ['n_meas', 'n_accept', 'prob_data', 'prob_me', 'prob_tr', 'num_data', 'num_me', 'num_tr']
                   #'prob_ground', 'num_ground']
num_data = 1    # The number of data that is averaged (= The number of nonzero rows in the file)

# Data corresponding to one group will be drawn in single graph.
# So, 'len(groups)' corresponds to the number of graphs that will be drawn.
'''
Index:
    0: n_meas, 1: n_accept, 2: prob_data, 3: prob_me, 4: prob_tr,
    5: num_data, 6: num_me, 7: num_tr, 8: prob_ground, 9: num_ground
'''
groups = [    
    [2, 3],
    [5, 6]
    ]

# List of options corresponding to each graph
# Order: title, fontsize_title, x_title, y_title, fontxize_xy_title,
#        x_ticks, y_ticks, fontsize_xy_ticks, x_lim(tuple), y_lim(tuple)
# If you don't want to use some option, please write 'None' to that option.
list_graph_options = [
    [None, None, 'iteration', 'probability of accept', 28,
     None, None, 26, None, None],
    [None, None, 'iteration', 'number of generatd states', 28,
     None, None, 26, None, None]
    ]

# List of lists of options corresponding to the data in each graph
# Order: linewidth, linecolor, linestyle, alpha, label
list_data_options = [
    [[4, 4], ['k', 'r'], ['-', '-'], [1, 1], ['data', r'$1/\hat{p}$']],
    [[4, 4], ['k', 'violet'], ['-', '-'], [1, 1], ['data', r'1/$\hat{p}$']]
    ]

# Index where we start to plot the data. The value is from 0.
# The length of lists in 'start_indexes' should be equal to the number of data that are drawn in one data.
start_indexes = [
    [0],
    [0]
]

# Index where we finish to plot the data. It is 'None' if we want to draw the data to the end.
final_indexes = [
    [None],
    [None]
]

# Other options
need_grid = True
transparent = True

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
