import numpy as np
import matplotlib.pyplot as plt


def custom_graph(x_data, y_data, save_address, show=False):
    # some queries
    fig_size, title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim, filename = option_query()
    # plot graph
    for i in range(1, len(x_data)+1):
        figure = plt.figure(figsize=fig_size)
        plt.plot(x_data[i-1], y_data[i-1], c='k', lw=3.5)
        graph_option(title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim)
        plt.savefig(fname=f'{save_address}\\{filename}_{i}th.png', bbox_inches='tight')
        if show:
            plt.show(figure)
        plt.close(figure)


def custom_graph_double(y_data1, y_data2, save_address, show=False, use_label=False):
    x_data = np.arange(len(y_data1[0])) + 1
    # some queries
    fig_size, title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim, filename = option_query()
    if input('Do you need labels for data? [yes / no] ') == 'yes':
        use_label = True
        label1 = input('What is a label for first data? ')
        label2 = input('What is a label for second data? ')
    # plot graph
    for i in range(1, len(y_data1)+1):
        fig, ax1 = plt.subplots(figsize=fig_size)
        ax2 = ax1.twinx()
        if use_label:
            line1 = ax1.plot(x_data, y_data1[i-1], c='r', lw=3.5, label=label1)
            line2 = ax2.plot(x_data, y_data2[i-1], c='b', lw=3.5, label=label2)
            lines = line1 + line2
            labels = [u.get_label() for u in lines]
            ax1.legend(lines, labels, frameon=False)
        else:
            ax1.plot(x_data, y_data1[i-1], c='r', lw=3.5)
            ax2.plot(x_data, y_data2[i-1], c='b', lw=3.5)
        graph_option(title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim)
        plt.savefig(fname=f'{save_address}\\{filename}_{i}th.png', bbox_inches='tight')
        if show:
            plt.show(fig)
        plt.close(fig)


def final_graph(data_avg, data_std, save_address, eigen_energy=None, fig_size=(16, 9), title=None,
                x_title=None, y_title=None, x_ticks=None, y_ticks=None, x_lim=None, y_lim=None,
                filename='Default', show=False):
    figure = plt.figure(figsize=fig_size)
    x_variable = np.arange(len(data_avg)) + 1

    if eigen_energy is not None:
        plt.plot(x_variable, eigen_energy[0], c='none', marker='s', ms=8, mec='g', mfc='none', mew=3.5,
                 label='Ground')
        plt.plot(x_variable, eigen_energy[1], c='none', marker='x', ms=8, mec='r', mfc='none', mew=3.5, alpha=0.1,
                 label=r'$1^{st}$ energy')
        plt.plot(x_variable, eigen_energy[2], c='none', marker='x', ms=8, mec='r', mfc='none', mew=3.5, alpha=0.4,
                 label=r'$2^{nd}$ energy')
    plt.errorbar(x_variable, data_avg, yerr=data_std, c='none', marker='o', ms=8, mec='b', mfc='none', mew=3.5,
                 capthick=1.5, capsize=5, ecolor='b', elinewidth=1.5, label='Result')
    graph_option(title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim)
    plt.legend(ncol=4, frameon=False)
    plt.savefig(fname=f'{save_address}\\{filename}.png', bbox_inches='tight')
    if show:
        plt.show(figure)
    plt.close(figure)


def final_graph_summary(data_avg, data_std, label, save_address, eigen_energy=None, fig_size=(16, 9), title=None,
                        x_title=None, y_title=None, x_ticks=None, y_ticks=None, x_lim=None, y_lim=None,
                        filename='Default', show=False):
    figure = plt.figure(figsize=fig_size)
    x_variable = np.arange(len(data_avg[0])) + 1

    if eigen_energy is not None:
        plt.plot(x_variable, eigen_energy[0], c='none', marker='s', ms=8, mec='g', mfc='none', mew=3.5,
                 label='Ground')
        plt.plot(x_variable, eigen_energy[1], c='none', marker='x', ms=8, mec='r', mfc='none', mew=3.5, alpha=0.1,
                 label=r'$1^{st}$ energy')
        plt.plot(x_variable, eigen_energy[2], c='none', marker='x', ms=8, mec='r', mfc='none', mew=3.5, alpha=0.4,
                 label=r'$2^{nd}$ energy')
    for i in range(len(data_avg)):
        print(f'check: {len(x_variable), len(data_avg[i]), len(data_std[i]), i}')
        plt.errorbar(x_variable, data_avg[i], yerr=data_std[i],
                     c='none', marker='o', ms=8, mfc='none', mew=3.5, capthick=1.5, capsize=5, elinewidth=1.5,
                     label=label[i])
    graph_option(title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim)
    plt.legend(frameon=False)
    plt.savefig(fname=f'{save_address}\\{filename}.png', bbox_inches='tight')
    if show:
        plt.show(figure)
    plt.close(figure)


def graph_option(title, size_title, x_title, y_title, size_xy_title, x_ticks, y_ticks, size_xy_ticks, x_lim, y_lim):
    if title is not None:
        plt.title(title, fontsize=size_title)
    if x_title is not None:
        plt.xlabel(x_title, fontsize=size_xy_title, labelpad=15)
    if y_title is not None:
        plt.ylabel(y_title, fontsize=size_xy_title, labelpad=20)
    if x_ticks is not None:
        plt.xticks(x_ticks, fontsize=size_xy_ticks)
    else:
        plt.xticks(fontsize=size_xy_ticks)
    if y_ticks is not None:
        plt.yticks(y_ticks, fontsize=size_xy_ticks)
    else:
        plt.yticks(fontsize=size_xy_ticks)
    if x_lim is not None:
        plt.xlim(x_lim[0], x_lim[1])
    if y_lim is not None:
        plt.ylim(y_lim[0], y_lim[1])
    plt.tick_params(axis='both', direction='in', length=10)
    ax = plt.gca()
    ax.spines['top'].set_color('none')
    ax.spines['right'].set_color('none')


def iteration_graph(data_list, save_address, order, eigen_energy=None, fig_size=(16, 9), title=None,
                    x_title=None, y_title=None, x_ticks=None, y_ticks=None, x_lim=None, y_lim=None,
                    filename='Default', show=False):
    figure = plt.figure(figsize=fig_size)
    x_variable = np.arange(len(data_list)) + 1
    if eigen_energy is not None:
        plt.plot([1, len(data_list)], [eigen_energy[0][order-1], eigen_energy[0][order-1]],
                 c='k', lw=3.5, label='Ground')
        plt.plot([1, len(data_list)], [eigen_energy[1][order-1], eigen_energy[1][order-1]],
                 c='b', lw=3.5, label=r'$1^{st}$ energy', alpha=0.4)
        plt.plot([1, len(data_list)], [eigen_energy[2][order-1], eigen_energy[2][order-1]],
                 c='b', lw=3.5, label=r'$2^{nd}$ energy', alpha=0.1)
    plt.plot(x_variable, data_list, c='r', lw=3.5)
    graph_option(title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim)
    plt.savefig(fname=f'{save_address}\\{filename}_{order}th.png', bbox_inches='tight')
    if show:
        plt.show(figure)
    plt.close(figure)


def iteration_graph_summary(data_list, label, save_address, fig_size=(16, 9), eigen_energy=None, title=None,
                            x_title=None, y_title=None, x_ticks=None, y_ticks=None, x_lim=None, y_lim=None,
                            filename='Default', show=False):
    figure = plt.figure(figsize=fig_size)
    if eigen_energy is not None:
        eigen_label = ['ground', r'$1^{st}$', r'$2^{nd}$']
        print(eigen_energy)
        for i in range(3):
            plt.plot([1, len(data_list[0][0])], [eigen_energy[i], eigen_energy[i]], lw=3.5, c='k', alpha = 0.1 * 2**i,
                     label=eigen_label[i])
    for i in range(len(data_list)):
        x_variable = np.arange(len(data_list[i][0])) + 1
        plt.plot(x_variable, data_list[i][0], lw=3.5, label=label[i])

    print('done1')
    graph_option(title, x_title, y_title, x_ticks, y_ticks, x_lim, y_lim)
    print('done2')
    plt.legend(frameon=False, fontsize=14)
    print('done3')
    plt.savefig(fname=f'{save_address}\\{filename}.png', bbox_inches='tight')
    print('done4')
    if show:
        plt.show()
    plt.close(figure)


def option_query():
    title = input('What is the title of the graph? ')
    title = title if title != '' else None
    size_title = input('What is the size of the title? ')
    size_title = int(size_title) if size_title != '' else 30
    x_title = input('What is the name of x axis? ')
    x_title = x_title if x_title != '' else None
    y_title = input('What is the name of y axis? ')
    y_title = y_title if y_title != '' else None
    size_xy_title = input('What is the size of x/y label? ')
    size_xy_title = int(size_xy_title) if size_xy_title != '' else 24
    x_ticks = input('What is ticks of x axis? ')
    x_ticks = x_ticks if x_ticks != '' else None
    y_ticks = input('What is ticks of y axis? ')
    y_ticks = y_ticks if y_ticks != '' else None
    size_xy_ticks = input('What is the size of x/y ticks? ')
    size_xy_ticks = int(size_xy_ticks) if size_xy_ticks != '' else 18
    x_lim_min = input('What is the minimum of x axis? ')
    x_lim_max = input('What is the maximum of x axis? ')
    x_lim = [float(x_lim_min), float(x_lim_max)] if (x_lim_min != '' and x_lim_max != '') else None
    y_lim_min = input('What is the minimum of y axis? ')
    y_lim_max = input('What is the maximum of y axis? ')
    y_lim = [float(y_lim_min), float(y_lim_max)] if (y_lim_min != '' and y_lim_max != '') else None
    filename = input('What is the name of the file? ')
    filename = filename if filename != '' else 'custom'

    return title, size_title, x_title, y_title, size_xy_title, x_ticks, y_ticks, size_xy_ticks, x_lim, y_lim, filename
