import numpy as np
from scipy.linalg import eigvals
import matplotlib.pyplot as plt
from matplotlib import cm
from object import Matrix
from datafile import Excel


class Graph:
    def __init__(
            self,
            n_data: int,
            directory_name: str,
            folder_name: str,
            filename,
    ):
        self.n_data = n_data
        self.filename = filename
        self.folder_name = folder_name
        self.directory_name = directory_name
        self.max_iteration = 0


    def plot(self, name_data, average=False, start_index=0, final_index=None,
             lw=4, ls='-', c='k', marker='o', ms=12, label=None, **kwargs):
        fig = plt.figure(figsize=(16, 9))
        if type(self.filename) == list:
            for idx, file in enumerate(self.filename):
                data_book = Excel(filename=file).load_wb()
                self._plot_individual_graph(data_book, name_data, average=average,
                                            start_index=start_index, final_index=final_index,
                                            lw=lw[idx], ls=ls[idx], c=c[idx], marker=marker, ms=ms, label=label[idx],
                                            index=idx)
        else:
            data_book = Excel(filename=self.filename).load_wb()
            self._plot_individual_graph(data_book, name_data, average=average,
                                        start_index=start_index, final_index=final_index,
                                        lw=lw, ls=ls, c=c, marker=marker, ms=ms, label=label)
        self.graph_options(**kwargs)
        return fig


    def plot_and_save(self, name_data, **kwargs):
        self.plot(name_data, **kwargs)
        self.save(name_data)


    def plot_difference(self, data1, data2, y_title, lw=4, ls='-', c='k', marker='o', ms=0, label=None, y_lim=None):
        fig = plt.figure(figsize=(16, 9))

        for idx in range(len(self.filename)):
            data_1 = np.array(data1[idx])
            data_2 = np.array(data2[idx])
            difference = np.absolute(data_1 - data_2)
            ########## Added part ##########
            
            sqrt_list = [np.sqrt(data_1[i] * data_2[i]) for i in range(len(data_1))]
            difference = [difference[i] / sqrt_list[i] for i in range(len(data_1))]
            
            ################################
            plt.plot(np.arange(len(difference)), difference, lw=lw, ls=ls, c=c[idx], marker=marker, ms=ms,
                     label=label[idx])

        self.graph_options(y_title=y_title, y_lim=y_lim)
        self.save(f'difference')
        plt.close(fig)


    def plot_energy_difference(self, energy_data, min_energy, y_title, label, y_lim):
        fig = plt.figure(figsize=(16, 9))
        energy_difference = (np.array(energy_data) - np.ones(len(energy_data)) * min_energy)
        plt.fill_between(np.arange(len(energy_data))+1, np.zeros(len(energy_data)), np.ones(len(energy_data)),
                         lw=0, color='b', alpha=0.1)
        plt.plot(np.arange(len(energy_data))+1, energy_difference, c='k', label=label, lw=4)
        self.graph_options(y_title=y_title, y_lim=y_lim, y_ticks=[y_lim[0], 0.016, y_lim[1]])
        self.save(f'energy difference')
        plt.close(fig)


    def save(self, name_data):
        print(name_data)
        plt.savefig(f'{self.directory_name}{self.folder_name}/figures/{name_data}.png', bbox_inches='tight', transparent=True)
        print(f'{name_data} saved')


    def graph_options(self, title=None, x_title='iteration', y_title=None,
                      x_ticks=None, y_ticks=None, x_ticks_label=None, y_ticks_label=None,
                      fontsize_title=28, fontsize_ticks=24, x_lim=None, y_lim=None, need_grid=True, **kwargs):
        '''
        Design the graph given options.

        Input:

        Output:
            No output. It just designs the graph.
        '''
        if x_lim is None:
            x_lim = (0, None)
        if y_lim is None and y_title in ['fidelity']:
            y_lim = (0.5, 1)
            y_ticks = [0.5, 0.8, 0.9, 1]
        elif y_lim is None and y_title in ['total number of measurement']:
            y_lim = (0, None)

        plt.title(title, fontsize=fontsize_title)
        plt.xlabel(x_title, fontsize=fontsize_title, labelpad=15)
        plt.ylabel(y_title, fontsize=fontsize_title, labelpad=20)
        plt.xticks(x_ticks, labels=x_ticks_label, fontsize=fontsize_ticks)
        plt.yticks(y_ticks, labels=y_ticks_label, fontsize=fontsize_ticks)
        plt.xlim(x_lim)
        plt.ylim(y_lim)

        plt.tick_params(axis='both', direction='in', length=10)
        ax = plt.gca()
        ax.spines['top'].set_color('none')
        ax.spines['right'].set_color('none')

        handles, labels = ax.get_legend_handles_labels()
        if labels:
            plt.legend(frameon=True, fontsize=18, ncol=1)
        if need_grid:
            plt.grid()


    def _cover(self, data):
        if type(data[0]) != list:
            return [data]
        else:
            return data


    def _get_adder(self, name):
        if name in ['overlap', 'n_actual_accept', 'total number of measure', 'kappa_theory']:
            return 1
        else:
            return 0


    def _plot_additional_thing(self, workbook, data, name_data, length_main_data, adder,
                               average=False, start_index=0, final_index=None, c='k', index=0):
        if name_data in ['energy', 'scaled energy']:
            self._plot_energy_levels(workbook, name_data, length_main_data, adder,
                                     start_index=start_index, final_index=final_index, legend_index=index)
        elif name_data in ['n_actual_accept']:
            self._paint_std_area(workbook, data, adder,
                                 average=average, start_index=start_index, final_index=final_index, c=c)
        elif name_data in ['kappa']:
            self._plot_increment(workbook, data, start_index=start_index, final_index=final_index, c=c)

        elif name_data in ['difference_norm', 'difference_fidelity']:
            self._paint_error_area(workbook, name_data, data, adder,
                                  average=average, start_index=start_index, final_index=final_index, c=c)


    def _plot_individual_graph(self, workbook, name_data, average=False, start_index=0, final_index=None,
                               lw=4, ls='-', c='k', marker='o', ms=12, alpha=1, label=None, index=0):
        if name_data in ['number of measure', 'total number of measure']:
            data = self._cover(workbook.load_total_number_of_measure(self.n_data, keyword=name_data, average=average))
        else:    # normal graph
            data = self._cover(workbook.load_data(name_data, self.n_data, average=average))

        max_iter = max([len(data[i]) for i in range(len(data))])
        if max_iter > self.max_iteration:
            self.max_iteration = max_iter
        adder = self._get_adder(name_data)
        self._plot_additional_thing(workbook, data, name_data, max([len(data[i]) for i in range(len(data))]), adder,
                                    average=average, start_index=start_index, final_index=final_index, c=c,
                                    index=index)
        ########## Added ##########
        
        if name_data == 'difference_norm':
            kappa_data = workbook.load_data('kappa', self.n_data, average=average)
            kappa_predict_data = workbook.load_data('kappa_predict', self.n_data, average=average)
            data = [(data[i] / np.sqrt(kappa_data[i+1] * kappa_predict_data[i]))**2 for i in range(len(data))]
        
        ###########################

        for i in range(len(data)):
            if not average and i != 0:
                label = None
            plt.plot((np.arange(len(data[i])) + adder)[start_index:final_index],
                     data[i][start_index:final_index],
                     lw=lw, ls=ls, c=c, marker=marker, ms=ms, alpha=alpha, label=label)

    ####################################################################################################################
    def _paint_error_area(self, workbook, name_data, data, adder,
                          average=False, start_index=0, final_index=None, c='k'):
        if not average:
            pass
        else:
            if name_data == 'difference_norm':
                error = workbook.load_data('error_norm', self.n_data, average=True)
                plt.fill_between((np.arange(len(error)) + adder)[start_index:final_index],
                                 np.zeros(len(data[0]))[start_index:final_index],
                                 (np.zeros(len(data[0])) + error)[start_index:final_index],
                                 linewidth=0, color=c, alpha=0.2)
            elif name_data == 'difference_fidelity':
                error = workbook.load_data('error_fidelity', self.n_data, average=True)
                plt.fill_between((np.arange(len(error))+adder)[start_index:final_index],
                                 np.zeros(len(data[0]))[start_index:final_index],
                                 (np.array(data[0]) + error)[start_index:final_index],
                                 linewidth=0, color=c, alpha=0.2)


    def _paint_std_area(self, workbook, data, adder, average=False, start_index=0, final_index=None, c='k'):
        if not average:
            pass
        else:
            list_std = workbook.load_std(n_data=self.n_data)
            plt.fill_between((np.arange(len(list_std))+adder)[start_index:final_index],
                             (np.array(data[0]) - list_std)[start_index:final_index],
                             (np.array(data[0]) + list_std)[start_index:final_index],
                             linewidth=0, color=c, alpha=0.2)


    def _plot_energy_levels(self, workbook, name, length_main_data, adder,
                            start_index=0, final_index=None, legend_index=0):
        matrix = workbook.load_hamiltonian()
        if name == 'scaled energy':
            matrix = matrix.as_scaled()

        matrix = matrix.to_array()
        eigen_values = np.sort(eigvals(matrix).real)
        index = 0
        while index < 4:
            try:
                if legend_index == 0:
                    plt.plot((np.arange(length_main_data) + adder)[start_index:final_index],
                             (np.ones(length_main_data) * eigen_values[index])[start_index:final_index],
                             c=cm.spring(1 - 1 / (index + 1)), ls='-.', lw=3, label=f'{index}th excited energy')
                else:
                    plt.plot((np.arange(length_main_data) + adder)[start_index:final_index],
                             (np.ones(length_main_data) * eigen_values[index])[start_index:final_index],
                             c=cm.spring(1 - 1 / (index + 1)), ls='-.', lw=3)
                index += 1
            except:
                break


    def _plot_increment(self, workbook, data, start_index=0, final_index=None, c='k'):
        list_increment = workbook.kappa_increment(n_data=self.n_data)
        data_kappa_increase = [data[0][0]]
        for increment in list_increment:
            data_kappa_increase.append(data_kappa_increase[-1] + increment)
        plt.plot((np.arange(len(data[0])))[start_index:final_index], data_kappa_increase[start_index:final_index],
                 lw=4, c=c, alpha=0.4, label='calculation')
