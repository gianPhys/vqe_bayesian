import numpy as np
from openpyxl import load_workbook
from tools import tools_main, tools_sampling, tools_several, tools_measurement, molecular_info
from tools.tools_run_setting import find_bounds
import time


def data_collect(hamiltonian, parameters, first_index):
    '''
    Collect the data from VQE and save them as a file.

    Input:
        hamiltonian: Hamiltonian matrix
        parameters: Parameters that are used in the algorithm. It contains 15 parameters-
            [n_qubit, n_iter, n_sample, allowance, n_rep,
             option of the number of samples, option of whether we update the number of samples,
             n_previous_iter, upper_bound, lower_bound, init_mean_vector, init_kappa, save_address]

    Output:
        No output. This algorithm just saves the data from VQE.
    '''
    # Set hyper-parameters
    [n_qubit, n_iter, n_sample, allowance, n_rep, sample_option, update_sample,
     n_previous_iter, upper_bound, lower_bound, init_mean_vector, init_kappa, save_address] = parameters
    del n_qubit    # Delete this parameter because it is not used

    for order in range(n_rep):
        # Generate sheets to save the data
        wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states] = \
            tools_main.generate_sheets()

        # Save the Hamiltonian and eigenvalues/states
        tools_main.save_system_info(hamiltonian, ws_hamiltonian, ws_eigen_info)

        # Manipulate the Hamiltonian to get the real Hamiltonian
        real_hamiltonian = molecular_info.helium_hydride_hamiltonian()
        
        # Run the VQE algorithm
        code_flow(hamiltonian, real_hamiltonian, init_mean_vector, init_kappa,
                  n_iter, n_sample, allowance, sample_option, update_sample,
                  n_previous_iter, upper_bound, lower_bound, ws_result, ws_states)

        # Save the resultant data
        address_data = f'{save_address}{order + first_index}th.xlsx'
        wb.save(address_data)
        wb.close()


def code_flow(qubit_hamiltonian, real_hamiltonian, init_mean_vector, init_kappa,
              n_iter, n_sample, allowance, sample_option, update_sample,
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
        allowance: Allowed number of 'fail' measurement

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
    
    #n_meas = int(np.floor((1/meas_factor) * np.log(1 + (kappa / loc_kappa) * (np.exp(meas_factor * (n_max_meas - n_min_meas)) - 1))) \
    #             + n_min_meas)
    n_meas = tools_main.calculate_n_meas(kappa, mean_vector, real_hamiltonian)
    '''
    n_meas = int(np.floor(kappa))
    if n_meas < 1:
        n_meas = 1
    '''
    ############################
    #####  Algorithm part  #####
    ############################
    # First iteration (sampling ~ update)
    start = time.time()
    # Get the vectors according to the condition 'It has only the 'success' measurement events'
    accepted_states, frequency_list, n_used_states, n_accepted_states, prob_accept, prob_accept_est = \
                     tools_main.generate_and_accept_vectors(kappa, mean_vector, dim,
                                                            sample_option, n_sample, sample_factor,
                                                            real_hamiltonian, n_meas, allowance)
    sampled_states = 

    # Update parameters
    new_kappa, mean_vector = tools_main.update_params(accepted_states, frequency_list, kappa, mean_vector, dim)
    elapsed_time = time.time() - start
    
    # record data
    tools_main.save_data(qubit_hamiltonian, real_hamiltonian, mean_vector, prob_accept, prob_accept_est,
                         kappa, n_meas, elapsed_time, n_used_states, n_accepted_states, upper_bound, lower_bound,
                         ws_result, ws_states)
    kappa = new_kappa
    #print('1st iter end')
    
    
    # from the second iteration
    for k in range(1, n_iter):
        # print(f'{k + 1}th iter start')
        # renew n_meas
        #n_meas = int(np.floor((1/meas_factor) * np.log(1 + (kappa / loc_kappa) * (np.exp(meas_factor * (n_max_meas - n_min_meas)) - 1)))
        #             + n_min_meas)
        n_meas = tools_main.calculate_n_meas(kappa, mean_vector, real_hamiltonian)
        '''
        n_meas = int(np.floor(kappa))
        if n_meas < 1:
            n_meas = 1
        '''
        start = time.time()
        # Get the vectors according to the condition 'It has only the 'success' measurement events'
        accepted_states, frequency_list, n_used_states, n_accepted_states, prob_accept, prob_accept_est = \
                         tools_main.generate_and_accept_vectors(kappa, mean_vector, dim,
                                                                sample_option, n_sample, sample_factor,
                                                                real_hamiltonian, n_meas, allowance)

        # update parameters
        new_kappa, mean_vector = tools_main.update_params(accepted_states, frequency_list, kappa, mean_vector, dim)
        elapsed_time = time.time() - start

        # record data
        tools_main.save_data(qubit_hamiltonian, real_hamiltonian, mean_vector, prob_accept, prob_accept_est,
                             kappa, n_meas, elapsed_time, n_used_states, n_accepted_states, upper_bound, lower_bound,
                             ws_result, ws_states)
        kappa = new_kappa
        print(f'{k+1}th iter end')
