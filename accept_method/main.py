import numpy as np
from openpyxl import load_workbook
from tools import tools_main, tools_sampling, tools_several, tools_measurement
from tools.tools_run_setting import find_bounds
import time


def data_collect(hamiltonian, parameters, first_index):
    '''
    Collect the data from VQE and save them as a file.

    Input:
        hamiltonian: Hamiltonian matrix
        parameters: Parameters that are used in the algorithm. It contains 15 parameters-
            [n_qubit, n_iter, n_sample, n_min_meas, n_max_meas, allowance, n_rep, loc_kappa,
             option of the number of samples, option of whether we update the number of samples,
             n_previous_iter, upper_bound, lower_bound, init_mean_vector, init_kappa, save_address]

    Output:
        No output. This algorithm just saves the data from VQE.
    '''
    # Set hyper-parameters
    [n_qubit, n_iter, n_sample, n_min_meas, n_max_meas, allowance, n_rep, loc_kappa, sample_option, update_sample,
     n_previous_iter, upper_bound, lower_bound, init_mean_vector, init_kappa, save_address] = parameters
    del n_qubit    # Delete this parameter because it is not used

    for order in range(n_rep):
        # Generate sheets to save the data
        wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states] = \
            tools_main.generate_sheets()

        # Save the Hamiltonian and eigenvalues/states
        tools_main.save_system_info(hamiltonian, ws_hamiltonian, ws_eigen_info)

        # Manipulate the Hamiltonian to get the real Hamiltonian
        real_hamiltonian = tools_main.real_hamiltonian(hamiltonian, upper_bound, lower_bound, style='second')

        # Run the VQE algorithm
        code_flow(hamiltonian, real_hamiltonian, init_mean_vector, init_kappa,
                  n_iter, n_sample, n_min_meas, n_max_meas, allowance, loc_kappa, sample_option, update_sample,
                  n_previous_iter, upper_bound, lower_bound, ws_result, ws_states)

        # Save the resultant data
        address_data = f'{save_address}{order + first_index}th.xlsx'
        wb.save(address_data)
        wb.close()


def code_flow(qubit_hamiltonian, real_hamiltonian, init_mean_vector, init_kappa,
              n_iter, n_sample, n_min_meas, n_max_meas, allowance, loc_kappa, sample_option, update_sample,
              n_previous_iter, upper_bound, lower_bound, ws_result, ws_states):
    '''
    Main VQE algorithm.

    Input:
        qubit_hamiltonian: The qubit Hamiltonian
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian. It has twice the size of the qubit Hamiltonian.
        init_mean_vector: Initial mean direction
        init_kappa: Initial concentration parameter

        n_iter: The number of iteration
        n_sample: The number of samples we want to collect
        min_meas: Minimum of the number of measurements
        max_meas: Maximum of the number of measurements
        allowance: Allowed number of 'fail' measurement

        loc_kappa: Threshold of the concentration parameter. It is None when we don't use the local search.
        sample_option: Option of the number of samples.
                       It is 'accept' if we fix the number of samples we will accept, and
                       'generate' if we fix the number of samples we will generate.
        update_sample: Option of whether we update the number of samples that are generated during the algorithm

        n_previous_iter: The number of iterations in the previous run. It is None if we don't use the continuous learning.
        upper_bound: Upper bound of the eigenvalues of the qubit Hamiltonian
        lower_bound: Lower bound of the eigenvalues of the qubit Hamiltonian

        ws_result: Worksheet to save the several quantities, for example, fidelity or the energy of the mean direction.
        ws_states: Worksheet to save the mean direction at each iteration

    Output:
        No output. This algorithm just saves the data.
    '''
    
    # Initial setting
    dim = len(real_hamiltonian)    # dimension of the real vector
    update_kappa = True

    meas_factor = 1 / 9    # to adjust the speed of change of the number of measurements
    sample_factor = 3    # it determines the number of samples generated at a time
    
    # Initial setting of the mean vector and the concentration parameter
    mean_vector, kappa = init_mean_vector, init_kappa
    del init_mean_vector, init_kappa    # These will not used no more

    # update the number of vectors that are generated when it is required
    '''
    if update_sample:
        n_accepted_states = int(n_sample / 2)
        n_sample, _ = tools_estimate.value_estimate(real_hamiltonian, kappa, mean_vector, n_accepted_states, 100000, n_meas)
            # 100000: The number of samples that will be generated to estimate 'n_sample'
    '''
    
    n_meas = int(np.floor((1/meas_factor) * np.log(1 + (kappa / loc_kappa) * (np.exp(meas_factor * (n_max_meas - n_min_meas)) - 1))) \
                 + n_min_meas)

    ############################
    #####  Algorithm part  #####
    ############################
    # First iteration (sampling ~ update)
    start = time.time()
    
    # Get the asymptotic values of the number of measurements that are expected to be generated at this iteration
    asymptotic_num_me, asymptotic_num_tr = tools_main.get_asymptotic_values(real_hamiltonian, n_meas, kappa, mean_vector)
    
    # Get the vectors according to the condition 'It has only the 'success' measurement events'
    accepted_states, frequency_list, n_used_states, n_accepted_states = \
                     tools_main.generate_and_accept_vectors(kappa, mean_vector, dim,
                                                            sample_option, n_sample, sample_factor,
                                                            real_hamiltonian, n_meas, allowance)
    # Update parameters
    kappa, mean_vector, r = tools_main.update_params(accepted_states, frequency_list, dim, loc_kappa, update_kappa)
    elapsed_time = time.time() - start

    # Fix the concentration parameter if local search is used
    if loc_kappa is not None and kappa >= loc_kappa:
        kappa = loc_kappa
        update_kappa = False
    
    # record data
    tools_main.save_data(qubit_hamiltonian, real_hamiltonian, mean_vector,
                         kappa, r, n_meas, elapsed_time, n_used_states, n_accepted_states, asymptotic_num_me, asymptotic_num_tr,
                         upper_bound, lower_bound, ws_result, ws_states)
    #print('1st iter end')
    
    # from the second iteration
    for k in range(1, n_iter):
        # print(f'{k + 1}th iter start')
        # renew n_meas
        n_meas = int(np.floor((1/meas_factor) * np.log(1 + (kappa / loc_kappa) * (np.exp(meas_factor * (n_max_meas - n_min_meas)) - 1)))
                     + n_min_meas)

        start = time.time()

        # Get the asymptotic values of the number of measurements that are expected to be generated at this iteration
        asymptotic_num_me, asymptotic_num_tr = tools_main.get_asymptotic_values(real_hamiltonian, n_meas, kappa, mean_vector)
        
        # Get the vectors according to the condition 'It has only the 'success' measurement events'
        accepted_states, frequency_list, n_used_states, n_accepted_states = \
                         tools_main.generate_and_accept_vectors(kappa, mean_vector, dim,
                                                                sample_option, n_sample, sample_factor,
                                                                real_hamiltonian, n_meas, allowance)
        # update parameters
        kappa, mean_vector, r = tools_main.update_params(accepted_states, frequency_list, dim, loc_kappa, update_kappa)
        elapsed_time = time.time() - start

        # Fix the concentration parameter if local search is used
        if loc_kappa is not None and kappa >= loc_kappa:
            kappa = loc_kappa
            update_kappa = False

        # record data
        tools_main.save_data(qubit_hamiltonian, real_hamiltonian, mean_vector,
                             kappa, r, n_meas, elapsed_time, n_used_states, n_accepted_states, asymptotic_num_me, asymptotic_num_tr,
                             upper_bound, lower_bound, ws_result, ws_states)
        # print(f'{k+1}th iter end')
