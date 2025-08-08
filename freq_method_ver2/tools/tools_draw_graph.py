import numpy as np
import matplotlib.pyplot as plt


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
    try:
        plt.legend(frameon=True, fontsize=18, ncol=1)
        pass
    except:
        pass

    if need_grid:
        plt.grid()
