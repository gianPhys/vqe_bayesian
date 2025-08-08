import numpy as np
from scipy.linalg import eig, eigvals, expm
from openpyxl import Workbook
from .tools_several import ket_vec_to_real_vec, ket_vec_to_skewed_real_vec, real_vec_to_ket_vec, find_ground_state, a_p
from .tools_sampling import sample_states
from .tools_measurement import measure_states


def calculate_n_iter(scaled_hamiltonian, infidelity):
    '''
    Return the number of iterations.

    Input:
        scaled_Hamiltonian: Hamiltonian that its eigenvalue is manipulated to be in the interval (0, pi/2).
        infidelity: Infidelity

    Output:
        n_iter: The number of iteration
    '''

    eigen_value = list(eigvals(scaled_hamiltonian).real)
    eigen_value.sort()
    
    energy_difference = np.cos(eigen_value[0]) - np.cos(eigen_value[1])
    # Check error
    if energy_difference < 0:
        raise ValueError
    dim = 2 * len(scaled_hamiltonian)
    # Original equation for the number of iteration: int(np.ceil(np.log(dim) / (infidelity * energy_difference)**2))
    #n_iter = int(np.ceil(np.log(dim) * (dim/2 - 1)**2 / infidelity)) * 1    # moderate value, instead of 'energy_difference'
                                                                            # 4 is intentially multiplied
    #print(n_iter)
    n_iter = 300
    return n_iter


def calculate_n_meas(kappa, mean_vector, real_hamiltonian):
    '''
    Return the number of measurement for each vector.

    Input:
        kappa: Concentration parameter of the current iteration
        mean_vector: Mean direction of the current iteration
        real_hamiltonian: Hamiltonian that is transformed from qubit Hamiltonian

    Output:
        n_meas: The number of measurements for each vector
    '''

    
    eigen_value = eigvals(real_hamiltonian)
    eigen_value = eigen_value.real
    ground_value = max(eigen_value)

    expectation_w = np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector))
    #expectation_w = np.round(expectation_w, 9)    # decimal
    expectation_w_square = np.dot(mean_vector, np.dot(real_hamiltonian, np.dot(real_hamiltonian, mean_vector)))
    #expectation_w_square = np.round(expectation_w_square, 9)    # decimal
    prob_success = 0.5 * (1 + expectation_w)
    
    #n_meas = int(np.ceil((kappa * prob_success) * (np.sqrt(expectation_w_square) - expectation_w) / np.round(expectation_w_square - expectation_w ** 2, 9)))    # decimal
    #n_meas = int(np.ceil(kappa * prob_success))

    n_meas = int(np.ceil(kappa / 2))
    if n_meas < 1:
        n_meas = 1
    return n_meas


def calculate_n_sample(kappa, dim, infidelity, delta, update_sample, allowed_n_sample=1000):
    '''
    Return the number of states that we expect to accept.

    Input:
        kappa: Concentration parameter
        dim: Dimension of the vector
        infidelity: Infidelity
        delta: Degree of how much we allow the deviation
        update_sample: Option of whether we update the number of states in each iteration

    Output:
        n_sample: The number of states that we expect to accept
    '''

    if update_sample:
        n_sample = int(np.ceil(2 / (infidelity * kappa * a_p(kappa, dim)) * np.log(1/delta)))
        if n_sample > allowed_n_sample:
            n_sample = allowed_n_sample
    else:
        n_sample = 25

    return n_sample


def decide_n_gen(n_accepted_states, prob_approx, prob_est, n_gen_option):
    '''
    Return the number of generated states based on the option.

    Input:
        n_accepted_states: The number of states that we expect to be accepted
        prob_approx: Accepting probability that is approximated
        prob_est: Accepting probability that is estimated
        n_gen_option: Option which equation for the number of generated states will be used.
                      It is 'approx' or 'est'.

    Output:
        n_gen: The number of generated states
    '''
    
    if n_gen_option == 'approx':
        return int(np.ceil(n_accepted_states / prob_approx))
    elif n_gen_option == 'est':
        return int(np.ceil(n_accepted_states / prob_est))
    else:
        print('The option is not exact')
        raise ValueError


def generate_and_accept_vectors(kappa, mean_vector, dim, n_sample, n_gen_option,
                                real_hamiltonian, n_meas, allowance):
    '''
    Return the list of accepted vectors,and the number of samples that were used to get the accepted vectors.
    The process becomes a little different according to the parameter 'sample_option'.

    Input:
        kappa: Concentration parameter
        mean_vector: Mean direction
        dim: Dimension of the vectors to be sampled

        n_sample: the number of samples. The essence is determined according to the parameter 'sample_option'.
        n_gen_option: Option which equation for the number of generated states will be used.
                      It is 'approx' or 'est'.

        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        n_meas: The number of measurements for each generated vector
        allowance: Allowed number of 'fail' measurement events

    Output:
        accepted_states: List of the vectors that were accepted
        frequency_list: List of the frequencies corresponding to the accepted vectors
        n_used_state: The number of vectors that were used to get the accepted vectors
        n_accepted_state: The number of vectors that were actually accepted
        prob_accept: Probability of accept for each generated vector, approximated value from Taylor expansion up to first order
        prob_accept_est: Probability of accept for each generated vector, estimated
    '''
    
    # Initialization
    accepted_states = []
    frequency_list = []    # It is actually meaningful when the parameter 'allowance' is positive
    n_used_states = 0

    # Main algorithm
    # Version 1 - Use approximate value of accepting probability by Taylor expansion up to first order
    expectation_w = np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector))
    #expectation_w = np.round(expectation_w, 9)    # decimal
    prob_success = 0.5 * (1 + expectation_w)
    #prob_success = np.round(prob_success, 9)    # decimal
    prob_accept = prob_success ** n_meas # * (1 - 0.5 * (n_meas / prob_success)**2 / kappa)
    #prob_accept = np.round(prob_accept, 9)    # decimal

    # Version 2 - Use estimated value of accepting probability
    samples_for_estimator = sample_states(kappa, mean_vector, dim, 10000)
    prob_accept_est = np.sum([((1 + np.dot(sample, np.dot(real_hamiltonian, sample))) / 2) ** n_meas \
                              for sample in samples_for_estimator])
    prob_accept_est /= 10000
    #prob_accept_est = np.round(prob_accept_est, 9)    # decimal
        
    del samples_for_estimator
        
    n_gen_sample = decide_n_gen(n_sample, prob_accept, prob_accept_est, n_gen_option)

    # Sample 'n_gen_sample' vectors from vMF distribution
    sampled_states = sample_states(kappa, mean_vector, dim, n_gen_sample)
    # To prevent algorithm shutdown
    n_succeed_states = 0
    while n_succeed_states == 0:
        success_frequency, n_succeed_states = \
                        measure_states(real_hamiltonian, sampled_states, n_meas, allowance)
        
    for i in range(n_gen_sample):
        if success_frequency[i] != 0:
            accepted_states.append(sampled_states[i])
            frequency_list.append(success_frequency[i])
        n_used_states += 1
    
    frequency_list = np.array(frequency_list) / n_succeed_states    # It may need to be removed after
    #frequency_list = np.round(frequency_list, 9)     # decimal
    
    # Check the error
    if len(accepted_states) != len(list(filter(lambda x: x != 0, success_frequency))):
        print('There is an error of the number of accepted samples')
        raise ValueError

    # Finally, we get the number of aceepted states
    n_accepted_states = len(accepted_states)
    
    return accepted_states, frequency_list, n_used_states, n_accepted_states, prob_accept, prob_accept_est


def generate_sheets():
    '''
    Generate Worksheets for saving the data from VQE

    Input:
        No input

    Output:
        wb: Workbook
        ws_result: Worksheet to save the several results
        ws_hamiltonian: Worksheet to save the Hamiltonian
        ws_eigen_info: Worksheet to save the eigenvalues and the ground state
        ws_states: Worksheet to save the mean directions at each iteration
    '''
    
    wb = Workbook()
    ws_result = wb.active
    ws_result.title = 'result'
    data_list = [
        'kappa',
        'number of meas',
        'elapsed time',
        'calculated energy',
        'calculated energy (scaled)',
        'measured energy',
        'measured energy (scaled)',
        'fidelity',
        'number of used states',
        'number of accepted states',
        'calculated number of accepted states',
        'success probability',
        'probability of accept',
        'prob_accept_estimate'
    ]
    ws_result.append(data_list)
    ws_hamiltonian = wb.create_sheet('hamiltonian')
    ws_eigen_info = wb.create_sheet('eigen_s')
    ws_states = wb.create_sheet('state')
    
    return wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states]


# scale the eigenvalues of the Hamiltonian from 0 to pi
def hamiltonian_scaling(hamiltonian, upper_bound, lower_bound):
    '''
    Return the Hamiltonian with adjusting the eigenvalues to be in the interval (0, pi)
    by using the upper bound and the lower bound.

    Input:
        hamiltonian: Hamiltonian matrix
        upper_bound: Upper bound of eigenvalues
        lower_bound: Lower bound of eigenvalues

    Output:
        scaled_hamiltonian: Matrix from the Hamiltonian, with adjusted eigenvalues
    '''

    scaled_hamiltonian = hamiltonian - lower_bound * np.eye(len(hamiltonian))
    scaled_hamiltonian = scaled_hamiltonian * (np.pi/2) / (upper_bound - lower_bound)    
    #scaled_hamiltonian = np.round(scaled_hamiltonian, 9)    # decimal
    return scaled_hamiltonian


# convert original Hamiltonian to real-value Hamiltonian
def real_hamiltonian(hamiltonian, upper_bound, lower_bound, style='first'):
    '''
    Return 'real_hamiltonian', the matrix from the Hamiltonian for the real vector.
    It has the dimension twice as the dimension of hamiltonian.

    Input:
        hamiltonian: Hamiltonian matrix
        upper_bound: Upper bound of eigenvalues
        lower_bound: Lower bound of eigenvalues
        style: 'first' or 'second'

    Output:
        real_hamiltonian: Matrix from the Hamiltonian, for the real vector
    '''

    # Hamiltonian scaling
    scaled_hamiltonian = hamiltonian_scaling(hamiltonian, upper_bound, lower_bound)

    # Obtain real Hamiltonian
    if style == 'first':
        # Obtain 'real_hamiltonian' from the tensor product
        exp_hamiltonian = expm(-1j * scaled_hamiltonian)
        mat_real_part = exp_hamiltonian.real
        mat_imaginary_part = exp_hamiltonian.imag
        real_hamiltonian = np.kron(mat_real_part, np.eye(2)) + \
            np.kron(mat_imaginary_part, np.array([[0, -1], [1, 0]]))

    elif style == 'second':
        # Obtain 'real_hamiltonian' from the eigenvalue decomposition
        eigen_val, eigen_vec = eig(scaled_hamiltonian)
        eigen_val = eigen_val.real

        # make a real Hamiltonian
        real_hamiltonian = np.zeros((len(eigen_val) * 2, len(eigen_val) * 2))
        for i in range(len(eigen_val)):
            ith_eigen_vec = eigen_vec[:, i]
            ith_real_vec = np.array(ket_vec_to_real_vec(ith_eigen_vec)).reshape(-1, 1)
            ith_real_vec_dagger = np.transpose(ith_real_vec)
            ith_skewed_real_vec = np.array(ket_vec_to_skewed_real_vec(ith_eigen_vec)).reshape(-1, 1)
            ith_skewed_real_vec_dagger = np.transpose(ith_skewed_real_vec)
            real_hamiltonian += np.cos(eigen_val[i]) * np.matmul(ith_real_vec, ith_real_vec_dagger)
            real_hamiltonian += np.cos(eigen_val[i]) * np.matmul(ith_skewed_real_vec, ith_skewed_real_vec_dagger)

    #real_hamiltonian = np.round(real_hamiltonian, 9)    # decimal     
    return scaled_hamiltonian, real_hamiltonian


def save_data(qubit_hamiltonian, real_hamiltonian, mean_vector,
              kappa, n_meas, elapsed_time, n_generated_states, n_accepted_states, calculated_n_accepted_states,
              upper_bound, lower_bound, ws_result, ws_states):
    '''
    Save the data generated during one iteration in the workbook.

    Input:
        qubit_hamiltonian: Hamiltonian matrix
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian

        mean_vector: Current mean direction
        kappa: Current concentration parameter

        n_meas: The number of measurements in this iteration
        elapsed time: Time elapsed for the main process
        n_generated_states: Used states to get the desired number of vector that are accepted
        n_accepted_states: Actually accepted states
        calculated_n_accepted_states: Calculated number of accepted states

        upper_bound: Upper bound of the qubit Hamiltonian
        lower_bound: Lower bound of the qubit Hamiltonian

        ws_result: Worksheet to save the several results
        ws_states: Worksheet to save the mean directions at each iteration

    Output:
        No output. It just saves the data.
    '''

    # Find the ground state
    ground_state = find_ground_state(qubit_hamiltonian, form='state')

    # Calculate fidelity
    mean_vector_ket = real_vec_to_ket_vec(mean_vector)
    mean_vector_ket_dagger = np.conj(mean_vector_ket)
    fidelity = abs(np.dot(mean_vector_ket_dagger, ground_state)) ** 2

    # Calculate energy of (original/scaled) Hamiltonian
    calculated_energy = np.dot(mean_vector_ket_dagger, np.matmul(qubit_hamiltonian, mean_vector_ket)).real
    scaled_calculated_energy = (calculated_energy - lower_bound) * (np.pi/2) / (upper_bound - lower_bound)

    # Calculate success probabililty
    success_probability = (1 + np.dot(mean_vector, np.matmul(real_hamiltonian, mean_vector))) * 0.5

    # Measure energy of (original/scaled) Hamiltonian
    # This equation is based on the belief that the state we save is the ground state.
    rand_num = np.random.rand(100000)
    freq = len(list(filter(lambda x: x <= success_probability, rand_num))) / 100000
    scaled_measured_energy = np.arccos(2 * freq - 1).real
    measured_energy = scaled_measured_energy * ((upper_bound - lower_bound) / (np.pi/2)) + lower_bound

    # Calculate (approximated/estimated) accepting probability
    # Version 1 - Use approximate value of accepting probability by Taylor expansion up to first order
    expectation_w = np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector))
    expectation_w = np.round(expectation_w, 9)    # decimal
    prob_success = 0.5 * (1 + expectation_w)
    #prob_success = np.round(prob_success, 9)    # decimal
    prob_accept = prob_success ** n_meas # * (1 - 0.5 * (n_meas / prob_success)**2 / kappa)
    #prob_accept = np.round(prob_accept, 9)    # decimal

    # Version 2 - Use estimated value of accepting probability
    dim = len(mean_vector)
    samples_for_estimator = sample_states(kappa, mean_vector, dim, 10000)
    prob_accept_est = np.sum([((1 + np.dot(sample, np.dot(real_hamiltonian, sample))) / 2) ** n_meas \
                              for sample in samples_for_estimator])
    prob_accept_est /= 10000
    #prob_accept_est = np.round(prob_accept_est, 9)    # decimal
    del samples_for_estimator

    # Save the data
    ws_result.append([
        float(kappa),
        n_meas,
        elapsed_time,
        float(calculated_energy),
        float(scaled_calculated_energy),
        float(measured_energy),
        float(scaled_measured_energy),
        float(fidelity),
        n_generated_states,
        n_accepted_states,
        calculated_n_accepted_states,
        float(success_probability),
        prob_accept,
        prob_accept_est
    ])
    ws_states.append([float(i) for i in mean_vector])
    
    return measured_energy, fidelity


def save_system_info(hamiltonian, scaled_hamiltonian, real_hamiltonian, upper_bound, lower_bound,
                     ws_hamiltonian, ws_eigen_info):
    '''
    Save the information of the system.
    Here, the system means the Hamiltonian

    Input:
        hamiltonian: Original Hamiltonian matrix
        scaled_hamiltonian: Hamiltonian that is rescaled for eigenvalues to be in interval 0 to (pi/2).
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        upper_bound: Upper bound for eigenvalues of given original Hamiltonian
        lower_bound: Lower bound for eigenvalues of given original Hamiltonian
        
        ws_hamiltonian: Worksheet to save the Hamiltonian
        ws_eigen_info: Worksheet to save the eigenvalues and the ground state

    Output:
        No output
    '''

    # Save several Hamiltonian
    for j in range(len(hamiltonian)):
        ws_hamiltonian.append(list(ket_vec_to_real_vec(hamiltonian[j])))
    ws_hamiltonian.append([upper_bound, lower_bound])
    for j in range(len(hamiltonian)):
        ws_hamiltonian.append(list(ket_vec_to_real_vec(scaled_hamiltonian[j])))
    for j in range(len(real_hamiltonian)):
        ws_hamiltonian.append(list(real_hamiltonian[j]))

    # Get the eigenvalues and the groundstate for the given Hamiltonian
    eigenvalue, eigenstate = eig(hamiltonian)
    eigenvalue = list(eigenvalue.real)
    ground_state = eigenstate[:, np.argmin(eigenvalue)]
    expectation_check = np.dot(np.conjugate(np.transpose(ground_state)), np.dot(hamiltonian, ground_state))
    if abs(expectation_check - min(eigenvalue)) > 10 ** (-8):
        print('this is not a ground state')
        print(f'expectation: {expectation_check}, minimum: {min(eigenvalue)}')
        raise ValueError

    # Save the eigenvalues and the ground state
    ws_eigen_info.append(['eigenvalues'])
    eigenvalue.sort()
    ws_eigen_info.append(eigenvalue)
    ws_eigen_info.append(['ground state'])
    ws_eigen_info.append(list(ket_vec_to_real_vec(ground_state)))


def update_mu(state_list, frequency_list):
    '''
    Return the updated mean vector.
    It is used for the initial iteration, where the concentration parameter is not updated.

    Input:
        state_list: List of state vectors
        frequency_list: List of frequencies

    Output:
        mean_vector: Updated mean vector
    '''

    new_mean_vector = np.zeros_like(state_list[0])
    n_sample = len(state_list)

    # weighted sum of sampled states
    for i in range(n_sample):
        new_mean_vector += state_list[i] * frequency_list[i]
    new_mean_vector /= np.linalg.norm(new_mean_vector)

    # Check the error
    if abs(np.linalg.norm(new_mean_vector) - 1) > 1e-8:
        raise ValueError

    return new_mean_vector


def update_params(state_list, frequency_list, kappa, mean_vector, dim):
    '''
    Return the updated parameters related to the vMF distribution.

    Input:
        state_list: List of vectors that will be used to update the parameters
        frequency_list: List of success frequencies w.r.t. the vectors in 'sample_state_list'
        dim: Dimension of the vectors in 'sample_state_list', and the mean direction

    Output:
        new_kappa: Updated concentration parameter
        new_mean_vector: Updated mean direction
    '''

    if len(state_list) != len(frequency_list):
        raise ValueError
    
    new_mean_vector = np.zeros_like(state_list[0])
    n_sample = len(state_list)

    # weighted sum of sampled states
    for i in range(n_sample):
        new_mean_vector += state_list[i] * frequency_list[i]
            
    # update mean vector
    new_mean_vector = new_mean_vector / np.linalg.norm(new_mean_vector)
    # new_mean_vector = np.round(new_mean_vector, 9)    # decimal
    # error check
    if abs(np.linalg.norm(new_mean_vector) - 1) > 1e-8:
        raise ValueError

    # update concentration parameter
    new_kappa = kappa / abs(np.dot(new_mean_vector, mean_vector))
    #new_kappa = round(new_kappa, 9)    # decimal

    return new_kappa, new_mean_vector
