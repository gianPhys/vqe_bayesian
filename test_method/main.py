import numpy as np
from scipy.linalg import eig
from openpyxl import load_workbook
from tools import tools_main, tools_sampling, tools_several, tools_measurement
from tools.tools_run_setting import find_bounds
import time


def data_collect(hamiltonian, parameters, first_index):
    '''
    Collect the data from VQE and save them as a file.

    Input:
        hamiltonian: Hamiltonian matrix
        parameters: Parameters that are used in the algorithm. It contains 14 parameters-
            [n_qubit, allowance, n_rep, option of whether we update the number of samples, delta, infidelity,
             n_gen_option, n_previous_iter, upper_bound, lower_bound, init_mean_vector, init_kappa, init_inner_prod, save_address]
        first_index: First index, for saving the data

    Output:
        No output. This algorithm just saves the data from VQE.
    '''
    # Set hyper-parameters
    [_, allowance, n_rep, update_sample, delta, infidelity, n_gen_option, n_previous_iter,
     upper_bound, lower_bound, init_mean_vector, init_kappa, init_inner_prod, save_address] = parameters
    del parameters

    for order in range(n_rep):
        # Generate sheets to save the data
        wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states] = \
            tools_main.generate_sheets()

        # Manipulate the Hamiltonian to get the real Hamiltonian
        scaled_hamiltonian, real_hamiltonian = tools_main.real_hamiltonian(hamiltonian, upper_bound, lower_bound,
                                                                           style='second')
        # Save the (original/scaled) Hamiltonian and eigenvalues/states
        tools_main.save_system_info(hamiltonian, scaled_hamiltonian, real_hamiltonian, upper_bound, lower_bound,
                                    ws_hamiltonian, ws_eigen_info)

        # Calculate the number of iterations
        n_iter = tools_main.calculate_n_iter(scaled_hamiltonian, infidelity)
        del scaled_hamiltonian

        # Run the VQE algorithm
        code_flow(hamiltonian, real_hamiltonian, init_mean_vector, init_kappa, init_inner_prod,
                  n_iter, allowance, update_sample, delta, infidelity, n_gen_option, n_previous_iter,
                  upper_bound, lower_bound, ws_result, ws_states)

        # Save the resultant data
        address_data = f'{save_address}{order + first_index}th.xlsx'
        wb.save(address_data)
        wb.close()


def code_flow(qubit_hamiltonian, real_hamiltonian, init_mean_vector, init_kappa, init_inner_prod,
              n_iter, allowance, update_sample, delta, infidelity, n_gen_option, n_previous_iter,
              upper_bound, lower_bound, ws_result, ws_states):
    '''
    Main VQE algorithm.

    Input:
        qubit_hamiltonian: The qubit Hamiltonian
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian. It has twice the size of the qubit Hamiltonian.
        init_mean_vector: Initial mean direction
        init_kappa: Initial concentration parameter
        init_inner_prod: Initial inner product value between two mean vectors, which is used as a threshold of updating 'kappa'

        n_iter: The number of iteration
        allowance: Allowed number of 'fail' measurement

        update_sample: Option of whether we update the number of samples that are generated during the algorithm
        delta: Delta, which is used when 'update_sample' is 'True'
        infidelity: Infidelity, which is used when 'update_sample' is 'True'

        n_gen_option: Option which equation for the number of generated states will be used.
                      It is 'approx' or 'est'.
        n_previous_iter: The number of iterations in the previous run. It is None if we don't use the continuous learning.

        upper_bound: Upper bound of the eigenvalues of the qubit Hamiltonian
        lower_bound: Lower bound of the eigenvalues of the qubit Hamiltonian

        ws_result: Worksheet to save the several quantities, for example, fidelity or the energy of the mean direction.
        ws_states: Worksheet to save the mean direction at each iteration

    Output:
        No output. This algorithm just saves the data.
    '''
    
    # Initial setting
    dim = len(init_mean_vector)    # dimension of the real vector
    
    # Initial setting of the mean vector and the concentration parameter
    mean_vector, kappa = init_mean_vector, init_kappa
    del init_mean_vector, init_kappa    # These will not be used no more
    n_meas = tools_main.calculate_n_meas(kappa, mean_vector, real_hamiltonian)

    # update the number of vectors that are accepted when it is required
    n_sample = tools_main.calculate_n_sample(kappa, dim, infidelity, delta, update_sample)
    n_sample_cal = n_sample

    ############################
    #####  Algorithm part  #####
    ############################
    # Initial setting
    elapsed_iteration = 0
    # First iteration (sampling ~ update)
    start = time.time()
    # Get the vectors according to the condition 'It has only the 'success' measurement events'
    inner_prod = 0    # Inner product between a priori mean direction and posterior mean direction
    while inner_prod < init_inner_prod:
        accepted_states, frequency_list, n_used_states, n_accepted_states, prob_accept, prob_accept_est = \
                         tools_main.generate_and_accept_vectors(kappa, mean_vector, dim, n_sample, n_gen_option,
                                                                real_hamiltonian, n_meas, allowance)
        # Update parameters
        new_mean_vector = tools_main.update_mu(accepted_states, frequency_list)
        elapsed_time = time.time() - start

        # record data
        tools_main.save_data(qubit_hamiltonian, real_hamiltonian, mean_vector,
                             kappa, n_meas, elapsed_time, n_used_states, n_accepted_states, n_sample_cal,
                             upper_bound, lower_bound, ws_result, ws_states)

        inner_prod = np.dot(mean_vector, new_mean_vector)
        mean_vector = new_mean_vector
        elapsed_iteration += 1
        #print(inner_prod)
        #print(f'{elapsed_iteration} iterations completed')
        if elapsed_iteration == n_iter:
            break

    # Prepare for the next iteration, after getting out of the while loop
    kappa, mean_vector = tools_main.update_params(accepted_states, frequency_list, kappa, mean_vector, dim)
    
    # From now on, the concentration parameter will be updated
    for k in range(elapsed_iteration, n_iter):
        # print(f'{k + 1}th iter start')
        # update the number of vectors that are accepted when it is required
        n_sample = tools_main.calculate_n_sample(kappa, dim, infidelity, delta, update_sample)
        n_sample_cal = n_sample
        
        # renew n_meas
        n_meas = tools_main.calculate_n_meas(kappa, mean_vector, real_hamiltonian)

        start = time.time()
        # Get the vectors according to the condition 'It has only the 'success' measurement events'
        accepted_states, frequency_list, n_used_states, n_accepted_states, prob_accept, prob_accept_est = \
                         tools_main.generate_and_accept_vectors(kappa, mean_vector, dim, n_sample, n_gen_option,
                                                                real_hamiltonian, n_meas, allowance)

        # update parameters
        new_kappa, mean_vector = tools_main.update_params(accepted_states, frequency_list, kappa, mean_vector, dim)
        elapsed_time = time.time() - start

        # record data
        tools_main.save_data(qubit_hamiltonian, real_hamiltonian, mean_vector,
                             kappa, n_meas, elapsed_time, n_used_states, n_accepted_states, n_sample_cal,
                             upper_bound, lower_bound, ws_result, ws_states)
        kappa = new_kappa
        print(f'{k+1}th iterations completed')
        print(f'kappa: {kappa}')
