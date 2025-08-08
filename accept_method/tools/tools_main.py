import numpy as np
from scipy.linalg import eig, expm
from scipy.special import iv
from openpyxl import Workbook
from .tools_several import ket_vec_to_real_vec, ket_vec_to_skewed_real_vec, real_vec_to_ket_vec, find_ground_state
from .tools_sampling import sample_states
from .tools_measurement import measure_states


def generate_and_accept_vectors(kappa, mean_vector, dim, sample_option, n_sample, sample_factor,
                                real_hamiltonian, n_meas, allowance):
    '''
    Return the list of accepted vectors, ,and the number of samples that were used to get the accepted vectors.
    The process becomes a little different according to the parameter 'sample_option'.

    Input:
        kappa: Concentration parameter
        mean_vector: Mean direction
        dim: Dimension of the vectors to be sampled

        sample_option: Option between fixing the number of 'samples we will accept' and 'samples we will generate'.
                       It is 'accept' if we fix the number of samples we will accept.
                       It is 'generate' if we fix the number of samples we will generate.
        n_sample: the number of samples. The essense is determined according to the parameter 'sample_option'.

        sample_factor: Factor that is multiplied to 'n_sample' if we fix the number of samples we will accept

        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        n_meas: The number of measurements for each generated vector
        allowance: Allowed number of 'fail' measurement events

    Output:
        accepted_states: List of the vectors that were accepted
        frequency_list: List of the frequencies corresponding to the accepted vectors
        n_used_state: The number of vectors that were used to get the accepted vectors
    '''
    
    # Initialization
    accepted_states = []
    frequency_list = []    # It is actually meaningful when the parameter 'allowance' is positive
    n_used_states = 0

    # Main algorithm
    if sample_option == 'accept':
        while len(accepted_states) < n_sample:
            sampled_states = sample_states(kappa, mean_vector, dim, sample_factor * n_sample)
            succ_frequency, n_succeed_states = \
                            measure_states(real_hamiltonian, sampled_states, n_meas, allowance)
            for i in range(sample_factor * n_sample):
                if succ_frequency[i] != 0:
                    accepted_states.append(sampled_states[i])
                    frequency_list.append(succ_frequency[i])
                n_used_states += 1
                if len(accepted_states) == n_sample:
                    break

        frequency_list = np.array(frequency_list) / n_sample    # It may need to be removed after
        # Check the error
        if len(accepted_states) != n_sample:
            print('There is an error of the number of samples')
            raise ValueError

    elif sample_option == 'generate':
        sampled_states = sample_states(kappa, mean_vector, dim, n_sample)
        succ_frequency, n_succeed_states = \
                        measure_states(real_hamiltonian, sampled_states, n_meas, allowance)
        
        succ_frequency = np.array(succ_frequency) / n_succeed_states    # It may need to be removed after
        for i in range(n_sample):
            if succ_frequency[i] != 0:
                accepted_states.append(sampled_states[i])
                frequency_list.append(succ_frequency[i])
            n_used_states += 1
            
    # Finally, we get the number of aceepted states
    n_accepted_states = len(accepted_states)

    return accepted_states, frequency_list, n_used_states, n_accepted_states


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
    data_list = ['kappa', 'r', 'number of meas', 'elapsed time', 'calculated energy', 'fidelity',
                 'probability of state', 'measured energy', 'number of used states', 'number of accepted states',
                 'asymptotic number of used states, me', 'asymptotic number of used states, tr']
    ws_result.append(data_list)
    ws_hamiltonian = wb.create_sheet('hamiltonian')
    ws_eigen_info = wb.create_sheet('eigen_s')
    ws_states = wb.create_sheet('state')
    
    return wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states]


def get_asymptotic_values(real_hamiltonian, n_meas, kappa, mean_vector):
    '''
    Return the asymptotic value of the number of measurements that are expected to be generated at this iteration.

    Input:
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        n_meas: The number of measurements for each vector
        kappa: Concentration parameter at this iteration
        mean_vector: Mean direction at this iteration

    Output:
        asymptotic_num_me: Asymptotic value of the number of samples that are expected to be generated at next iteration,
                           related to my method
        asymptotic_num_tr: Asymptotic value of the number of samples that are expected to be generated at next iteration,
                           related to Trung's method
    '''

    expectation_w = np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector))
    expectation_w_square = np.dot(mean_vector, np.dot(real_hamiltonian, np.dot(real_hamiltonian, mean_vector)))
    variance = expectation_w_square - expectation_w ** 2

    prob_success = 0.5 * (1 + expectation_w)
    prob_m_success = prob_success ** n_meas
    
    kappa_for_calc = kappa * np.sqrt(1 + n_meas**2 * variance / (kappa**2 * prob_success**2))

    dim = len(real_hamiltonian)
    c_kappa_0 = kappa ** int(dim/2-1) / ((2 * np.pi) ** int(dim/2) * iv(int(dim/2-1), kappa))
    c_kappa_1 = kappa_for_calc ** int(dim/2-1) / ((2 * np.pi) ** int(dim/2) * iv(int(dim/2-1), kappa_for_calc))

    asymptotic_num_me = c_kappa_1 / c_kappa_0 / prob_m_success
    asymptotic_num_tr = c_kappa_0 / c_kappa_1 / prob_m_success

    return asymptotic_num_me, asymptotic_num_tr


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
    scaled_hamiltonian = scaled_hamiltonian * np.pi / (upper_bound - lower_bound)
    return scaled_hamiltonian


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
            
    return real_hamiltonian


def save_data(qubit_hamiltonian, real_hamiltonian, mean_vector,
              kappa, r, n_meas, elapsed_time, n_used_states, n_accepted_states, asymptotic_num_me, asymptotic_num_tr,
              upper_bound, lower_bound, ws_result, ws_states):
    '''
    Save the data generated during one iteration in the workbook.

    Input:
        qubit_hamiltonian: Hamiltonian matrix
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian

        mean_vector: Current mean direction
        kappa: Current concentration parameter
        r: Current r value, where r is the norm of the mean direction before normalization

        n_meas: The number of measurements in this iteration
        elapsed time: Time elapsed for the main process
        n_used_states: Used states to get the desired number of vector that are accepted.
                       It varies if 'sample_option == accept', and is fixed if 'sample_option == generate'.

        asymptotic_num_me: Asymptotic value of the number of samples that are expected to be generated at next iteration,
                           related to my method
        asymptotic_num_tr: Asymptotic value of the number of samples that are expected to be generated at next iteration,
                           related to Trung's method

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

    # Calculate energy, both by the calculation and by the simulation
    calculated_energy = np.dot(mean_vector_ket_dagger, np.matmul(qubit_hamiltonian, mean_vector_ket)).real

    # This equation is based on the belief that the state we save is the ground state.
    probability = (1 + np.dot(mean_vector, np.matmul(real_hamiltonian, mean_vector))) * 0.5
    rand_num = np.random.rand(100000)
    freq = len(list(filter(lambda x: x <= probability, rand_num))) / 100000
    measured_energy = (np.arccos(2 * freq - 1) * ((upper_bound - lower_bound) / np.pi) + lower_bound).real

    # Save the data
    ws_result.append([float(kappa), float(r), n_meas, elapsed_time, float(calculated_energy), float(fidelity),
               float(probability), float(measured_energy), n_used_states, n_accepted_states, asymptotic_num_me, asymptotic_num_tr])
    ws_states.append([float(i) for i in mean_vector])
    
    return measured_energy, fidelity


def save_system_info(hamiltonian, ws_hamiltonian, ws_eigen_info):
    '''
    Save the information of the system.
    Here, the system means the Hamiltonian

    Input:
        hamiltonian: Hamiltonian matrix
        ws_hamiltonian: Worksheet to save the Hamiltonian
        ws_eigen_info: Worksheet to save the eigenvalues and the ground state

    Output:
        No output
    '''

    # Save the Hamiltonian
    for j in range(len(hamiltonian)):
        ws_hamiltonian.append(list(ket_vec_to_real_vec(hamiltonian[j])))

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
    ws_eigen_info.append(['eigenvalues (not sorted -> sorted)'])
    ws_eigen_info.append(eigenvalue)
    eigenvalue.sort()
    ws_eigen_info.append(eigenvalue)
    ws_eigen_info.append([''])
    ws_eigen_info.append(['ground state'])
    ws_eigen_info.append(list(ket_vec_to_real_vec(ground_state)))
    

# main function for updating mean vector, concentration, and r.
def update_params(sampled_state_list, frequency_list, dim, local_kappa, update_kappa):
    '''
    Return the updated parameters related to the vMF distribution.

    Input:
        sample_state_list: List of vectors that are used to update the parameters
        frequency_list: List of success frequencies w.r.t. the vectors in 'sample_state_list'
        dim: Dimension of the vectors in 'sample_state_list', and the mean direction
        local_kappa: Threshold of the concentration parameter. It is for the local search.
        update_kappa: Option of whether we update the value of the concentration parameter or not.

    Output:
        new_kappa: Updated concentration parameter
        new_mean_vector: Updated mean direction
        r: Value that is used to update the concentration parameter
    '''

    if len(sampled_state_list) != len(frequency_list):
        raise ValueError
    
    new_mean_vector = np.zeros_like(sampled_state_list[0])
    n_sample = len(sampled_state_list)

    # Weighted sum of sampled states
    for i in range(n_sample):
        new_mean_vector += sampled_state_list[i] * frequency_list[i]
    # Update r
    r = np.linalg.norm(new_mean_vector)
    # Error check
    if r < new_mean_vector[0] or r > 1:
        raise ValueError

    # Update mean vector
    new_mean_vector = new_mean_vector / r
    # error check
    if abs(np.linalg.norm(new_mean_vector) - 1) > 10**(-6):
        raise ValueError

    # Update concentration parameter
    if update_kappa:
        new_kappa = r*(dim - r**2) / (1.00000001 - r**2)
    else:
        new_kappa = local_kappa

    # Calculate the asymptotic values

    return new_kappa, new_mean_vector, r
