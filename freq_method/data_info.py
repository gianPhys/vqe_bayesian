import tools
import numpy as np


def data_average(data, max_iter):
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


def eigen_energy(eigen_sheet):
    ground_energy = eigen_sheet.cell(row=3, column=1).value
    first_excited_energy = eigen_sheet.cell(row=3, column=2).value
    second_excited_energy = eigen_sheet.cell(row=3, column=3).value
    return ground_energy, first_excited_energy, second_excited_energy


def get_last_data(energy_cal_list, energy_meas_list, fidelity_list):
    last_energy_cal = []
    last_energy_meas = []
    last_fidelity = []
    for i in range(len(energy_cal_list)):
        last_energy_cal.append(energy_cal_list[i][-1])
    for i in range(len(energy_meas_list)):
        last_energy_meas.append(energy_meas_list[i][-1])
    for i in range(len(fidelity_list)):
        last_fidelity.append(fidelity_list[i][-1])
    return last_energy_cal, last_energy_meas, last_fidelity


def hamiltonian_info(sheet, n_qubit):
    hamiltonian = []
    for j in range(1, 2**n_qubit+1):
        one_line = [sheet.cell(row=j, column=k).value for k in range(1, 2**(n_qubit+1) + 1)]
        hamiltonian.append(tools.real_vec_to_ket_vec(one_line))
    return hamiltonian


def various_info(sheet, n_rep, read_list):
    data_list = [[], [], [], [], [], [], [], []]
    # [kappa, r, exponent, time, cal_energy, fidelity, prob, meas_energy] list
    data_name = ['kappa', 'r', 'exponent', 'time', 'cal_energy', 'fidelity', 'prob', 'meas_energy']
    max_iter = 0
    for i in range(len(read_list)):
        if read_list[i]:
            print(f'data of {data_name[i]} is started to be collected')
            order = 2
            for j in range(n_rep):
                n_iter = sheet.cell(row=order, column=1).value
                if n_iter > max_iter:
                    max_iter = n_iter
                data_list[i].append(
                    [sheet.cell(row=index, column=i+1).value for index in range(order+1, order+1+n_iter)]
                )
                order += (n_iter + 1)
                print(f'{j+1}th repetition is end')
            print('=======================================')
    return data_list, max_iter


def store_datas(wb, data_list, n_file):
    if len(data_list[0]) != 0:
        ws_kappa = wb.create_sheet('kappa')
        for i in range(n_file):
            ws_kappa.append(data_list[0][i])
    if len(data_list[1]) != 0:
        ws_r = wb.create_sheet('r')
        for i in range(n_file):
            ws_r.append(data_list[1][i])
    if len(data_list[2]) != 0:
        ws_time = wb.create_sheet('exponent')
        for i in range(n_file):
            ws_time.append(data_list[2][i])
    if len(data_list[3]) != 0:
        ws_used_samples = wb.create_sheet('elapsed time')
        for i in range(n_file):
            ws_used_samples.append(data_list[3][i])
    if len(data_list[4]) != 0:
        ws_cal_energy = wb.create_sheet('calculated energy')
        for i in range(n_file):
            ws_cal_energy.append(data_list[4][i])
    # fidelity data are already saved
    '''
    if len(data_list[5]) != 0:
        ws_prob = wb.create_sheet('fidelity')
        for i in range(n_file):
            ws_prob.append(data_list[5][i])
    '''
    if len(data_list[6]) != 0:
        ws_prob = wb.create_sheet('probability')
        for i in range(n_file):
            ws_prob.append(data_list[6][i])
    if len(data_list[7]) != 0:
        ws_meas_energy = wb.create_sheet('measured energy')
        for i in range(n_file):
            ws_meas_energy.append(data_list[7][i])
