import numpy as np
from openpyxl import load_workbook, Workbook
from openpyxl.styles import Alignment
from object import Matrix, GeneratedVector
from parameter import Parameter
from operation import a_d, expectation
import os
import platform


class Excel:
    def __init__(
            self,
            filename: str,
            comment: str=None,
            parameter_class: Parameter=None,
            directory_name: str="/home/kwangil/data/"
            #'/home/dksrhkd/vqe_bayesian/datas/algorithm/' if platform.system() == 'Linux'
    ):
        self.parameter_class = parameter_class
        self.filename = filename
        self.comment = comment
        self.directory_name = directory_name


    def generate_initial_file(self, hyperparameters, repetition, start_number, overwrite):
        if os.path.isfile(f'{self.directory_name}{self.filename}.xlsx'):
            # print('The file already exists.')
            pass
        else:
            wb = Workbook()
            ws = wb.active

            # Save comment and hyperparameters for the data
            self._save_comment(ws)
            self._save_hyperparameter(wb, hyperparameters)

            # Generate sheets
            data_names = self._call_data_names()
            self._generate_sheets(wb, data_names)

            wb.save(f'{self.directory_name}{self.filename}.xlsx')
            wb.close()
        self.save_data(repetition, start_number, 0,
                       None, None, initial=True, overwrite=overwrite)


    def load_wb(self):
        return LoadedData(load_workbook(f'{self.directory_name}{self.filename}.xlsx'))


    def save_data(self, repetition, start_number, iteration,
                  n_actual_accept, overlap, initial=False, overwrite=False):

        wb = load_workbook(f'{self.directory_name}{self.filename}.xlsx')
        data_dict = self._call_data(n_actual_accept, overlap, initial)
        n_iter = self.parameter_class.n_iteration()
        for key in data_dict.keys():
            ws = wb[key]

            add_column = 1
            '''
            add_row = 0
            if not overwrite:
                while ws.cell(repetition + 1 + add_row, iteration + 1).value is not None:
                    add_row += 1
            '''
            if initial or key in ['overlap', 'n_actual_accept']:
                add_column = 0
                correction = repetition
            else:
                correction = repetition + 1

            if key == 'mean direction':
                data = data_dict[key]
                for i in range(1, len(data)+1):
                    ws.cell(
                        n_iter*(repetition+start_number-1)+iteration+correction + 1, i,
                        value=data[i-1])
            else:
                ws.cell(repetition + start_number, iteration+1 + add_column, value=data_dict[key])
        wb.save(f'{self.directory_name}{self.filename}.xlsx')
        wb.close()


    def save_subdata(self, repetition, start_number, iteration,
                     kappa_theory, mean_direction_theory, kappa_est, mean_direction_est):
        # Data generation
        difference_norm, error_norm = self.parameter_class.difference_with_error(kappa_est, mean_direction_est)
        difference_fidelity, error_fidelity = self.parameter_class.difference_with_error(kappa_est, mean_direction_est,
                                                                                         style='fidelity')
        kappa_predict, mean_direction_predict = self.parameter_class.update_kappa_mean_direction_theory()
        fidelity_theory = self._fidelity(mean_direction=mean_direction_theory)

        wb = load_workbook(f'{self.directory_name}{self.filename}.xlsx')
        subdata_dict = {
            'kappa_theory': kappa_theory,
            'mean_direction_theory': mean_direction_theory,
            'kappa_predict': kappa_predict,
            'mean direction_predict': mean_direction_predict,
            'fidelity_theory': fidelity_theory,
            'difference_norm': difference_norm,
            'error_norm': error_norm,
            'difference_fidelity': difference_fidelity,
            'error_fidelity': error_fidelity
        }
        n_iter = self.parameter_class.n_iteration()
        for key in subdata_dict.keys():
            ws = wb[key]

            if key in ['mean_direction_theory', 'mean direction_predict']:
                data = subdata_dict[key]
                for i in range(1, len(data)+1):
                    ws.cell(
                        n_iter*(repetition+start_number-1)+iteration + 1, i,
                        value=data[i-1])
            else:
                ws.cell(repetition + start_number, iteration+1, value=subdata_dict[key])
        wb.save(f'{self.directory_name}{self.filename}.xlsx')
        wb.close()


    def _call_data(self, n_actual_accept, overlap, initial):
        additional_data = {
            'energy': self._energy(),
            'scaled energy': self._energy(scaled=True),
            'fidelity': self._fidelity(),
            'overlap': overlap,
            'n_actual_accept': n_actual_accept,
            'kappa_theory': 0
        }
        total_data = self.parameter_class.info() | additional_data
        if initial:
                del total_data['overlap'], total_data['n_actual_accept']
        return total_data


    def _call_data_names(self):
        basic_data_names = self.parameter_class.info(with_value=False)
        additional_data_names = ['energy', 'scaled energy', 'fidelity', 'overlap', 'n_actual_accept']
        subdata_names = self._call_subdata_names()

        return basic_data_names + additional_data_names + subdata_names


    def _call_subdata_names(self):
        return ['kappa_theory', 'mean_direction_theory', 'fidelity_theory',
                'difference_norm', 'error_norm', 'difference_fidelity', 'error_fidelity',
                'kappa_predict', 'mean direction_predict']


    def _call_matrix(self):
        return Matrix(self.parameter_class.matrix_dict,
                      n_qubits=int(np.log2(len(self.parameter_class.mean_direction))-1)).generate()


    def _energy(self, scaled=False):
        matrix = self._call_matrix()
        if scaled:
            matrix = matrix.as_scaled()
        return expectation(matrix, GeneratedVector(self.parameter_class.mean_direction).to_ket())[0]


    def _fidelity(self, mean_direction=None):
        if mean_direction is None:
            mean_direction_ket = GeneratedVector(self.parameter_class.mean_direction).to_ket().to_array()
        else:
            mean_direction_ket = GeneratedVector(mean_direction).to_ket().to_array()
        ground_state = self._call_matrix().ground_state(quantum=True).to_array()
        return abs(np.vdot(mean_direction_ket, ground_state))**2


    def _generate_sheets(self, workbook, data_names):
        for name in data_names:
            workbook.create_sheet(name)


    def _save_comment(self, worksheet):
        worksheet.title = 'comment'
        worksheet['A1'] = self.comment
        worksheet['A1'].alignment = Alignment(wrapText=True)
        worksheet.column_dimensions['A'].width = 200
        worksheet.row_dimensions[1].height = 400


    def _save_hyperparameter(self, workbook, hyperparameters):
        keys, values = zip(*hyperparameters.items())

        ws = workbook.create_sheet('hyperparameters')
        for i in range(1, len(keys)+1):
            ws.cell(2*i - 1, 1, value=keys[i-1])
            try:
                if type(values[i-1]) == str:
                    raise TypeError
                for j in range(1, len(values[i-1])+1):
                    ws.cell(2*i, j, value=values[i-1][j-1])
            except:
                ws.cell(2*i, 1, value=values[i-1])


class LoadedData:
    def __init__(
            self,
            data_treat
    ):
        self.data_treat = data_treat


    def kappa_increment(self, n_data):
        data_kappa = self.load_data('kappa', n_data)
        data_n_actual_accept = self.load_data('n_actual_accept', n_data)
        dim = 2 ** (self.load_hyperparameter('n_qubits')[0][0] + 1)

        list_increment = []
        for i in range(n_data):
            line_increment = []
            for kappa, n_accept in zip(data_kappa[i][:-1], data_n_actual_accept[i]):
                line_increment.append((dim-1) / (2 * n_accept * a_d(kappa, dim)))
            list_increment.append(line_increment)
        list_increment = self._data_average(list_increment)
        return list_increment


    def load_data(self, name_data, n_data, average=False):
        list_data = []
        if name_data in ['mean direction', 'mean_direction_theory']:
            n_qubit = self.data_treat['hyperparameters'].cell(2, 1).value
            dim = 2 ** (n_qubit+1)

            row = 1
            raw_data = []
            while self.data_treat[name_data].cell(row, 1).value is not None:
                raw_data.append([self.data_treat[name_data].cell(row, column).value
                                 for column in range(1, dim+1)])
                row += 1
            data = []
            for i in range(n_data):
                data.append([])
            n_data_in_one_file = int(len(raw_data) / n_data)
            for i in range(n_data):
                for j in range(n_data_in_one_file):
                    data[i].append(raw_data[n_data_in_one_file * i + j])
            return data

        else:
            for row in range(1, n_data+1):
                data = []
                column = 1
                while self.data_treat[name_data].cell(row, column).value is not None:
                    data.append(self.data_treat[name_data].cell(row, column).value)
                    column += 1
                list_data.append(data)
            if average:
                list_data = self._data_average(list_data)
        return list_data


    def load_hamiltonian(self):
        hamiltonian_string = []
        hamiltonian_coefficient = []
        column = 1
        while self.data_treat['hyperparameters'].cell(16, column).value is not None:
            hamiltonian_string.append(self.data_treat['hyperparameters'].cell(16, column).value)
            hamiltonian_coefficient.append(self.data_treat['hyperparameters'].cell(18, column).value)
            column += 1
        hamiltonian_dict = {
            'name': 'pauli',
            'strings': hamiltonian_string,
            'coefficients': hamiltonian_coefficient,
            'processed': True
        }
        return Matrix(hamiltonian_dict).generate()


    def load_hyperparameter(self, list_name):
        if type(list_name) == str:
            list_name = [list_name]

        hyperparameter_sheet = self.data_treat['hyperparameters']
        list_hyperparameters = []
        for name in list_name:
            index = 1
            while hyperparameter_sheet.cell(index, 1).value != name:
                index += 2
            hyperparameters = []
            column = 1
            while hyperparameter_sheet.cell(index+1, column).value is not None:
                hyperparameters.append(hyperparameter_sheet.cell(index+1, column).value)
                column += 1
            list_hyperparameters.append(hyperparameters)
        return list_hyperparameters


    def load_total_number_of_measure(self, n_data, keyword, average=False):
        data_n_gen = self.load_data('n_generate', n_data)
        data_n_measure = self.load_data('n_measure', n_data)

        if keyword == 'total number of measure':
            list_total_measure = []
            for i in range(n_data):
                total_measure = [data_n_gen[i][0] * data_n_measure[i][0]]
                for j in range(1, len(data_n_gen[i])-1):
                    total_measure.append(total_measure[-1] + data_n_gen[i][j] * data_n_measure[i][j])
                list_total_measure.append(total_measure)
        else:
            list_total_measure = []
            for i in range(n_data):
                total_measure = []
                for j in range(len(data_n_gen[i]) - 1):
                    total_measure.append(data_n_gen[i][j] * data_n_measure[i][j])
                list_total_measure.append(total_measure)
        if average:
            list_total_measure = self._data_average(list_total_measure)

        print(f'current keyword: {keyword}')
        print(f'total number of measure: {list_total_measure[-1]}')
        return list_total_measure


    def load_std(self, n_data):
        data_n_gen = self.load_data('n_generate', n_data)
        data_prob_accept = self.load_data('prob_accept', n_data)

        list_std = []
        for i in range(n_data):
            list_std.append([np.sqrt(data_n_gen[i][j] * data_prob_accept[i][j] * (1-data_prob_accept[i][j]))
                             for j in range(len(data_n_gen[i]))])
        list_std = self._data_average(list_std)[:-1]    # Final value is not related to 'n_actual_accept'.
        return np.array(list_std)


    def _data_average(self, data):
        max_iter = max([len(data[i]) for i in range(len(data))])

        ith_iter_data = []
        for i in range(max_iter):
            ith_iter_data.append([])
        for i in range(max_iter):
            for j in range(len(data)):
                try:
                    ith_iter_data[i].append(data[j][i])
                except IndexError:
                    pass

        average_list = []
        for i in range(max_iter):
            average_list.append(np.average(ith_iter_data[i]))

        return average_list
