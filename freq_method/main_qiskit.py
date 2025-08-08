import numpy as np
from scipy.linalg import expm
from tools import tools_main, tools_sampling, tools_several, tools_measurement
import time


def data_collect(hamiltonian, parameters, first_index, simulator):
    # Set hyper-parameters
    [n_iter, n_sample, n_meas, n_rep, loc_kappa, use_local,
     save_address, upper_bound, lower_bound] = parameters

    # Data we want to gather
    for order in range(n_rep):
        # generate sheets to save the datum
        wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states, ws_states_no_gp, ws_freq] = \
            tools_main.generate_sheets()

        # Save the Hamiltonian and eigenvalues/states
        # get ground state as a return since it is needed for the following code
        ground_state = tools_main.save_system_info(hamiltonian, ws_hamiltonian, ws_eigen_info)

        # manipulate the Hamiltonian
        r_hamiltonian = tools_main.real_hamiltonian(hamiltonian, upper_bound, lower_bound)

        # run the VQE algorithm
        code_flow(hamiltonian, r_hamiltonian, simulator,
                  n_iter, n_sample, n_meas, loc_kappa, use_local, upper_bound, lower_bound, ground_state,
                  ws_result, ws_states, ws_states_no_gp, ws_freq, None)

        # save the data
        address_data = f'{save_address}{order + first_index}th.xlsx'
        wb.save(address_data)
        wb.close()


def data_collect_continue_pre(hamiltonian, parameters, first_index, simulator):
    # Set hyper-parameters
    [n_iter, n_sample, n_meas, n_rep, loc_kappa, use_local,
     save_address, upper_bound, lower_bound] = parameters

    # Data we want to gather
    for order in range(n_rep):
        # generate sheets to save the datum
        wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states, ws_states_no_gp, ws_freq] = \
            tools_main.generate_sheets()
        '''
        # Save the previous data
        for j in range(1, n_iter_previous + 1):
            ws.append([wb['result'].cell(row=1 + j + order * n_iter_previous, column=k).value for k in range(1, 8)])
            ws4.append(wb['state'].cell(row=j, column=k).value for k in range(1, 2 ** (n_qubit + 1) + 1))
            ws5.append(
                wb['state_no_global_phase'].cell(row=j, column=k).value for k in range(1, 2 ** (n_qubit + 1) + 1))
        '''
        # Save the Hamiltonian and eigenvalues/states
        # get ground state as a return since it is needed for the following code
        ground_state = tools_main.save_system_info(hamiltonian, ws_hamiltonian, ws_eigen_info)

        # manipulate the Hamiltonian
        r_hamiltonian = tools_main.real_hamiltonian(hamiltonian, upper_bound, lower_bound)
        '''
        # Because the learning should be continued, some variables need to be inherited
        mean_vector = [wb['state'].cell(row=(order + 1) * n_iter_previous, column=j).value
                       for j in range(1, 2 ** (n_qubit + 1) + 1)]
        kappa = wb['result'].cell(row=(order + 1) * n_iter_previous + 1, column=1).value
        '''
        # run the VQE algorithm
        code_flow(hamiltonian, r_hamiltonian,
                  n_iter, n_sample, n_meas, loc_kappa, use_local, upper_bound, lower_bound, ground_state,
                  ws_result, ws_states, ws_states_no_gp, ws_freq, None)

        # save the data
        address_data = f'{save_address}{order + first_index}th.xlsx'
        wb.save(address_data)
        wb.close()


# execute calculations
def code_flow(origin_hamiltonian, real_hamiltonian, simulator,
              n_iter, n_sample, n_meas, loc_kappa, use_local, upper_bound, lower_bound, ground_state,
              ws_result, ws_states, ws_states_no_gp, ws_freq, inherited_list=None):
    # initial setting
    dim = len(ground_state) * 2
    update_kappa = True

    # initial setting for the mean vector and concentration parameter
    if inherited_list is not None:
        [mean_vector, kappa] = inherited_list
        if abs(np.linalg.norm(mean_vector) - 1) > 10 ** (-8):
            print('There may exists an error')
            raise ValueError
        exponent = tools_main.get_exponent(real_hamiltonian, kappa, mean_vector)
    else:
        kappa = 0
        mean_vector = np.random.randn(len(real_hamiltonian))
        mean_vector = mean_vector / np.linalg.norm(mean_vector)
        exponent = 1

    # first iteration (sampling ~ update)
    start = time.time()
    sample_state_list = tools_sampling.sample_states(kappa, mean_vector, dim, n_sample)
    exp_hamiltonian = expm(-1j * tools_main.hamiltonian_scaling(origin_hamiltonian, upper_bound, lower_bound))
    success_freq_list = tools_measurement.measure_states_qiskit(exp_hamiltonian, simulator, sample_state_list,
                                                                n_meas, ws_freq, freq_exponent=exponent)
    kappa, mean_vector, r = tools_main.update_params(sample_state_list, success_freq_list, dim, loc_kappa, update_kappa)
    elapsed_time = time.time() - start

    if kappa >= loc_kappa:
        if use_local:
            kappa = loc_kappa
            update_kappa = False
        else:
            # record datum
            energy, fidelity = data_save(origin_hamiltonian, real_hamiltonian, mean_vector, ground_state,
                                         kappa, r, exponent, elapsed_time, upper_bound, lower_bound,
                                         ws_result, ws_states, ws_states_no_gp)
            return None
    # record datum
    energy, fidelity = data_save(origin_hamiltonian, real_hamiltonian, mean_vector, ground_state,
                                 kappa, r, exponent, elapsed_time, upper_bound, lower_bound,
                                 ws_result, ws_states, ws_states_no_gp)

    # from the second iteration
    for i in range(1, n_iter):
        print(f'{i + 1}th iter start')
        # determine the exponent
        exponent = tools_main.get_exponent(real_hamiltonian, kappa, mean_vector)
        # initialize the mean vector

        start = time.time()
        # sampling
        sample_state_list = tools_sampling.sample_states(kappa, mean_vector, dim, n_sample)

        # measurement
        success_freq_list = tools_measurement.measure_states_qiskit(exp_hamiltonian, simulator, sample_state_list,
                                                                    n_meas, ws_freq, freq_exponent=exponent)
        # update parameters
        kappa, mean_vector, r = tools_main.update_params(sample_state_list, success_freq_list, dim,
                                                         loc_kappa, update_kappa)
        elapsed_time = time.time() - start

        # print('update end')
        if kappa >= loc_kappa:
            if use_local:
                kappa = loc_kappa
                update_kappa = False
            else:
                # record datas
                energy, fidelity = data_save(origin_hamiltonian, real_hamiltonian, mean_vector, ground_state,
                                             kappa, r, exponent, elapsed_time, upper_bound, lower_bound,
                                             ws_result, ws_states, ws_states_no_gp)
                break

        # record datas
        energy, fidelity = data_save(origin_hamiltonian, real_hamiltonian, mean_vector, ground_state,
                                     kappa, r, exponent, elapsed_time, upper_bound, lower_bound,
                                     ws_result, ws_states, ws_states_no_gp)


def data_save(origin_hamiltonian, real_hamiltonian, mean_vector, ground_state,
              kappa, r, exponent, elapsed_time, upper_bound, lower_bound,
              ws, ws2, ws3):
    mean_vector_ket = tools_several.real_vec_to_ket_vec(mean_vector)
    mean_vector_ket_dagger = np.conj(mean_vector_ket)
    fidelity = abs(np.dot(mean_vector_ket_dagger, ground_state)) ** 2

    calculated_energy = np.dot(mean_vector_ket_dagger, np.matmul(origin_hamiltonian, mean_vector_ket)).real
    # This equation is based on the belief that the state we save is the ground state.
    probability = (1 + np.dot(mean_vector, np.matmul(real_hamiltonian, mean_vector))) * 0.5
    rand_num = np.random.rand(100000)
    freq = len(list(filter(lambda x: x <= probability, rand_num))) / 100000
    measured_energy = (np.arccos(2 * freq - 1) * ((upper_bound - lower_bound) / np.pi) + lower_bound).real

    ws.append([float(kappa), float(r), exponent, elapsed_time, float(calculated_energy), float(fidelity),
               float(probability), float(measured_energy)])
    ws2.append([float(i) for i in mean_vector])
    angle = np.arctan(float(mean_vector[1]) / float(mean_vector[0]))
    mean_vector_without_global_phase = tools_several.real_vec_to_ket_vec(mean_vector) * np.exp(-1j * angle)
    ws3.append(tools_several.ket_vec_to_real_vec(mean_vector_without_global_phase))
    return measured_energy, fidelity
