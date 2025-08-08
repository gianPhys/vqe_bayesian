from openpyxl import load_workbook
import matplotlib.pyplot as plt
import numpy as np
import os
import platform
import tools
from graph_tools import graph_option, option_query


theme = '250120_forpres'
parameter_name = ['kappa', 'r', 'exponent', 'elapsed time',
                  'calculated energy', 'fidelity', 'probability', 'measured energy']
y_lim_list = [
    None,    # kappa
    None,    # r
    None,    # exponent
    None,    # elapsed time
    None,    # calculated energy
    None,    # fidelity
    None,    # probability
    None    # measured energy
]
# legend of figure
legends = [
    # 'first type',
    # '200iter',
    r'truncated PH',
    'standard PH'
]    # it is factor now (We need to change it whenever the parameter changes)
start_index = []
show_graph = False
need_grid = False
transparent = True

main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\{theme}' if platform.system() == 'Windows'\
    else f'/home/dksrhkd/vqe_bayesian/datas/{theme}'
figure_address = f'{main_address}\\figures' if platform.system() == 'Windows' else f'{main_address}/figures'
if not os.path.exists(figure_address):
    os.makedirs(figure_address)
# load the averaged data
load_address = f'{main_address}\\integrated_result.xlsx' if platform.system() == 'Windows' \
    else f'{main_address}/integrated_result.xlsx'
wb = load_workbook(load_address)

# energy, fidelity = tools.peruzzo_heh_data()
for i in range(len(parameter_name)):
    try:
        ws = wb[parameter_name[i]]
        plt.figure(figsize=(16, 9))
        if i == 4 or i == 7:    # calculated energy, measured energy
            # plt.plot((np.arange(len(energy))+1), energy, lw=3.5, c='g', label='Peruzzo')
            try:
                ws_eigenvalues = wb['eig_val']
                [ground_energy, first_excited, second_excited] = \
                    [ws_eigenvalues.cell(row=2, column=j).value for j in range(1, 4)]

                # this code is for knowing just the number of iterations.
                length = 0
                column = 1
                while wb['fidelity'].cell(row=1, column=column).value is not None:
                    length += 1
                    column += 1
                plt.plot([1, length], [ground_energy, ground_energy], c='k', lw=6, label='ground energy')
                plt.plot([1, length], [first_excited, first_excited], c='r', lw=6, alpha=0.1,
                         label=r'$1^{st} excited energy$')
                plt.plot([1, length], [second_excited, second_excited], c='r', lw=6, alpha=0.4,
                         label=r'$2^{nd} excited energy$')
            except KeyError:
                pass
        # if i == 4:    # fidelity
            # plt.plot((np.arange(len(fidelity))+1), fidelity, lw=3.5, c='k', label='Peruzzo')
        # for seeing tendency of kappa
        '''
        if i == 0:    # kappa
            c0 = 0.9396376
            # c0 = 0.9804227136137953
            p0 = (1 + c0) / 2

            ws_fail = wb['the number of measfail']
            n_meas = []
            column = 1
            while ws_fail.cell(row=1, column=column).value is not None:
                #n_meas.append(25 - ws_fail.cell(row=1, column=column).value)
                n_meas.append(ws_fail.cell(row=1, column=column).value)
                column += 1
            n = [0]
            for j in range(len(n_meas)):
                n.append(n[-1] + n_meas[j])
            plt.plot(np.arange(len(n)), c0 / p0 * np.array(n), lw=5, c='k')
        '''
        for j in range(1, len(legends) + 1):
            one_avg_data = []
            column = 1
            while ws.cell(row=j, column=column).value is not None:
                one_avg_data.append(ws.cell(row=j, column=column).value)
                column += 1
            plt.plot((np.arange(len(one_avg_data[2:]))) * 50, one_avg_data[2:], lw=4, label=f'{legends[j-1]}')
            #plt.plot(x_axis_list[j-1] * 50, [one_avg_data[k + start_iter_list[j-1]] for k in x_axis_list[j-1]], lw=3.5,
            #         label=f'{legends[j - 1]}')

        graph_option(
            None,  # title
            24,  # font size of the title
            'trial states proved',  # x_title
            parameter_name[i],  # y_title
            26,  # font size of the x/y title
            None,  # x_ticks
            None,  # y_ticks
            24,  # font size of the x/y ticks
            (0, 1000),  # x_lim
            y_lim_list[i]  # y_lim
        )
        plt.legend(frameon=False, fontsize=14, ncol=2)
        if need_grid:
            plt.grid()
        one_figure_address = f'{figure_address}\\{parameter_name[i]}.png' if platform.system() == 'Windows' \
            else f'{figure_address}/{parameter_name[i]}.png'
        plt.savefig(one_figure_address, bbox_inches='tight',
                    transparent=transparent)
        if show_graph:
            plt.show()
    except KeyError:
        print(f'{parameter_name[i]} is not included in this file')
'''
# additional graph
continue_query = input('All graph has been drawn.\nDo you want to draw an additional graph? [y/n]: ')
while continue_query == 'y' or continue_query == 'Y':
    graph_parameter = input('Please enter the parameter. ')
    ws = wb[graph_parameter.lower()]

    plt.figure(figsize=(16, 9))
    for j in range(1, len(legends) + 1):
        one_avg_data = []
        column = 1
        while ws.cell(row=j, column=column).value is not None:
            one_avg_data.append(ws.cell(row=j, column=column).value)
            column += 1
        plt.plot(np.arange(len(one_avg_data)) + 1, one_avg_data, lw=3.5,
                 label=f'{legends[j]}')

    graph_query = input('Do you want to change the parameters of the graph? [y/n]: ')
    [title, size_title, x_title, y_title, size_xy_title, x_ticks, y_ticks, size_xy_ticks, x_lim, y_lim, filename] = \
        [
            None,  # title
            30,  # font size of the title
            'Iteration',  # x_title
            f'{parameter_name[i].title()}',  # y_title
            24,  # font size of the x/y title
            None,  # x_ticks
            None,  # y_ticks
            18,  # font size of the x/y ticks
            None,  # x_lim (need to input using the form like [a, b])
            None,  # y_lim (need to input using the form like [a, b])
            'custom'  # filename
        ]
    if graph_query == 'y' or graph_query == 'Y':
        title, size_title, x_title, y_title, size_xy_title, x_ticks, y_ticks, size_xy_ticks, x_lim, y_lim, filename = \
            option_query()
    graph_option(title, size_title, x_title, y_title, size_xy_title, x_ticks, y_ticks, size_xy_ticks, x_lim, y_lim)
    plt.legend(frameon=False, fontsize=14)
    plt.savefig(f'{main_address}\\figures\\{filename}.png', transparent=True)
    if show_graph:
        plt.show()
    continue_query = input('Do you want to draw an additional graph? [y/n]: ')
'''
