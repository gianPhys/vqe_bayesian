import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm


def additional_plot(wb, name, first_index, final_index, data_list, option):
    '''
    Draw addtional graph for a given name.

    Input:
        wb: Workbook that contains all integrated data
        name: Name of the parameter that we want to draw
        first_index: First index for the additional graph
        final_index: Final index for the additional graph

        data_list: List of original data, which is used when we do standard deviation plotting
        option: Options whether we plot additional graph or not, and factor which is related to the error plot

    Output:
    
    '''

    # List of 'name' that may need the additional options
    energy_list = ['calculated energy', 'measured energy']
    scaled_energy_list = ['calculated energy (scaled)', 'measured energy (scaled)']

    # Eigenvalue plotting
    if (name in energy_list) and option['plot_eigenvalue']:
        plot_eigenvalues(wb, first_index, final_index, option['factor'])
    if (name in scaled_energy_list) and option['plot_eigenvalue']:
        plot_eigenvalues(wb, first_index, final_index, option['factor'], scale=True)

    # Infidelity area plotting
    if (name == 'fidelity') and option['plot_infidelity']:
        plot_infidelity(wb, first_index, final_index, option['color'])

    # Standard deviation area plotting
    if (name == 'probability of accept') and option['plot_std']:
        plot_std(wb, first_index, final_index, option['color'], data_list, data_type='prob_accept')
    if (name == 'number of accepted states') and option['plot_std']:
        plot_std(wb, first_index, final_index, option['color'], data_list, data_type='n_accept')

    # Optimal gamma plotting
    if name == 'gamma':
        plot_optimal_gamma(wb, first_index, final_index, option['color'])


def draw_single_graph(wb, name, n_data,
                      start_indexes, final_indices, ylim, option, graph_option):
    '''
    Draw graph for the given name.

    Input:
        wb: Workbook that contains all integrated data
        name: Name of the parameter that we want to draw
        n_data: The number of data about the given name

        start_indices: List of indices which determine where we start to plot
        final_indices: List of indices which determine where we finish to plot
        ylim: Limit for the y-axis for the graph
        option: Options whether we plot additional graph or not, and factor which is related to the error plot
        graph_option: Options related to the main graph

    Output:
        
    '''

    data_list = []
    # Load the data corresponds to 'name'
    ws = wb[name]
    row = 1
    for i in range(n_data):
        data = []
        
        column = 1
        while ws.cell(row, column).value is not None:
            data.append(ws.cell(row, column).value)
        data_list.append(data)
        row += 1

    # Determine first/final index for the additional plot
    first_index_additional_plot = min(start_indices)
    try:
        final_index_additional_plot = max(final_indices)
    except:
        final_index_additional_plot = max([len(data_list[i]) for i in range(n_data)])
        
    # Draw additional plotting according to 'name'
    additional_plot(wb, name, first_index_additional_plot, final_index_additional_plot,
                    data_list, option)

    # Draw main plotting
    for i in range(n_data):
        plt.plot((np.arange(len(data_list[i])) + 1)[first_index:final_index],
                 data_list[i][first_index:final_index],
                 lw=graph_option['linewidth'][i],
                 c=graph_option['color'][i],
                 ls=graph_option['linestyle'][i],
                 alpha=graph_option['alpha'][i],
                 label=graph_option['legend'][i]
                 )
    
    

def graph_options(list_graph_options, need_grid):
    '''
    Design the graph given options.

    Input:
        list_graph_options: List containing the options for graph
        need_grid: Boolean of whether we need a grid on a graph or not

    Output:
        No output. It just designs the graph.
    '''

    [title, fontsize_title, x_title, y_title, fontsize_xy_title,
     x_ticks, y_ticks, fontsize_xy_ticks, x_lim, y_lim] = list_graph_options
    
    if title is not None:
        plt.title(title, fontsize=fontsize_title)
    if x_title is not None:
        plt.xlabel(x_title, fontsize=fontsize_xy_title, labelpad=15)
    if y_title is not None:
        plt.ylabel(y_title, fontsize=fontsize_xy_title, labelpad=20)
    if x_ticks is not None:
        plt.xticks(x_ticks, fontsize=fontsize_xy_ticks)
    else:
        plt.xticks(fontsize=fontsize_xy_ticks)
    if y_ticks is not None:
        plt.yticks(y_ticks, fontsize=fontsize_xy_ticks)
    else:
        plt.yticks(fontsize=fontsize_xy_ticks)
    if x_lim is not None:
        plt.xlim(x_lim[0], x_lim[1])
    if y_lim is not None:
        plt.ylim(y_lim[0], y_lim[1])
        
    plt.tick_params(axis='both', direction='in', length=10)
    ax = plt.gca()
    ax.spines['top'].set_color('none')
    ax.spines['right'].set_color('none')

    handles, labels = plt.gca().get_legend_handles_labels()
    if labels:
        plt.legend(frameon=True, fontsize=18, ncol=1)
        #pass
    else:
        pass

    if need_grid:
        plt.grid()


def plot_eigenvalues(wb, first_index, final_index, factor, scale=False):
    '''
    Plot the line of eigenvalues on the graph.

    Input:
        wb: Workbook that contains all integrated data
        first_index: First index for the additional graph
        final_index: Final index for the additional graph
        factor: Factor that is multiplied to the eigenvalues to adjust the unit
        scale: Option of whether we use scaled eigenvalues or not.

    Output:
        No output. It just plots the eigenvalues.
    '''

    ws_eigenvalue = wb['eigenvalue']
    eigenvalue = []
    if not scale:
        row = 1
        column = 1
        while ws_eigenvalue.cell(row, column).value is not None:
            eigenvalue.append(ws_eigenvalue.cell(row, column).value)
            column += 1
            # To restrict the value that will be plotted to third eigenvalue
            if column > 4:
                break
    else:
        row = 2
        column = 1
        while ws_eigenvalue.cell(row, column).value is not None:
            eigenvalue.append(ws_eigenvalue.cell(row, column).value)
            column += 1
            # To restrict the value that will be plotted to third eigenvalue
            if column > 4:
                break
    print(eigenvalue)
    raise ValueError

    # Plot eigenvalues on the graph
    for i in range(len(eigenvalue)):
        plt.plot((np.arange(final_index) + 1)[start_index:final_index],
                 (np.ones(final_index) * factor * eigenvalue[i])[start_index:final_index],
                 c=cm.inferno(1 - 1/(i+1)), ls='-.', lw=3, label=f'{i}th excited energy')


def plot_infidelity(wb, first_index, final_index, color):
    '''
    Plot the area of infidelity on the graph.

    Input:
        wb: Workbook that contains all integrated data
        first_index: First index for the additional graph
        final_index: Final index for the additional graph
        color: Color of the areas
        
    Output:
        No output. It just plots the infidelity area.
    '''

    ws_error = wb['error']
    infidelity_list = []
    # Collect the data of the infidelity
    row = 1
    while ws_error.cell(row, 1).value is not None:
        
        if ws_error.cell(row, 2).value is None:
            infidelity_list[-1].append(np.ones(len(infidelity)))
            n_infidelity = ws_error.cell(row, 1)
            infidelity_list.append([])
            
        else:
            infidelity = []
            column = 1
            while ws_error.cell(row, column).value is not None:
                infidelity.append(ws_error.cell(row, column).value)
                column += 1
            infidelity_list[-1].append(np.array(infidelity))
        row += 1

    # Plot the infidelity area
    for i in range(len(infidelity_list[0])):
        for j in range(len(infidelity_list)):
            plt.fill_between((np.arange(len(infidelity_list[j][i])) + 1)[first_index:final_index],
                             (infidelity_list[j][i+1] - infidelity_list[j][i])[first_index:final_index],
                             (infidelity_list[j][i+1])[first_index:final_index],
                             lineidth=0,
                             color=color[j],
                             alpha=0.5 / (2*j + 1)
                             )


def plot_optimal_gamma(wb, first_index, final_index, color):
    '''
    Plot the graph of the optimal gamma on the graph.

    Input:
        wb: Workbook that contains all integrated data
        first_index: First index for the additional graph
        final_index: Final index for the additional graph
        color: Color of the areas
        
    Output:
        No output. It just plots the infidelity area.
    '''

    ws_gamma = wb['gamma']
    n_gamma = 0
    while ws_gamma.cell(n_gamma+1, 1).value is not None:
        n_gamma += 1
    n_gamma = int(n_gamma / 2)

    optimal_gamma_list = []
    for i in range(n_gamma):
        optimal_gamma = []
        column = 1
        while ws_gamma.cell((i+1) * 2, column).value is not None:
            optimal_gamma.append(ws_gamma.cell((i+1) * 2, column).value)
            column += 1
        optimal_gamma_list.append(optimal_gamma)

    for i in range(len(optimal_gamma_list)):
        plt.plot((np.arange(len(optimal_gamma_list[i]))+1)[first_index:final_index],
                 optimal_gamma_list[i][first_index:final_index],
                 c=color[i],
                 linewidth=4
                 )


def plot_std(wb, first_index, final_index, color, data_list, data_type):
    '''
    Plot the area of the standard deviation, which is related to the probability of accept, on the graph.

    Input:
        wb: Workbook that contains all integrated data
        first_index: First index for the additional graph
        final_index: Final index for the additional graph
        color: Color of the areas

        data_list: List of original data
        data_type: Type of data, which is 'prob_accept' or 'n_accept'
        
    Output:
        No output. It just plots the standard deviation area.
    '''

    if data_type == 'prob_accept':
        ws_std = wb['std_prob']
    elif data_type == 'n_accept':
        ws_std = wb['std_n']

    # Collect the data of the standard deviation    
    std_list = []
    row = 1
    while ws_std.cell(row, 1).value is not None:
        std = []
        column = 1
        while ws_std.cell(row, column).value is not None:
            std.append(ws_std.cell(row, column).value)
            column += 1
        std_list.append(np.array(std))
        row += 1

    # Plot the standard deviation data
    for i in range(len(std_list)):
        plt.fill_between((np.arange(len(data_list[i])) + 1)[first_index:final_index],
                         data_list[i][first_index:final_index] - std_list[i][first_index:final_index],
                         data_list[i][first_index:final_index] + std_list[i][first_index:final_index],
                         color=color[i],
                         linewidth=0, alpha=0.2
                         )
