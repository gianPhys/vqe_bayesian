import numpy as np
from scipy.linalg import expm, eig, eigvals
from scipy.special import iv
from math import floor
from openpyxl import load_workbook, Workbook
import os
import platform
from .tools_several import ket_vec_to_real_vec, ket_vec_to_skewed_real_vec


def asymptotic_prob_estimate(real_hamiltonian, kappa, mean_vector, prob_success, n_meas):
    '''
    Return the estimate of the asymptotic value that we have interest,
    the number of vectors that are needed to be generated or the probabilitiy for a state to be accepted.

    Input:
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        kappa: The concentration parameter
        mean_vector: The mean direction

        prob_success: Probability of measuring success event about current mean direction
        n_meas: The number of measurements for each vector

    Output:
        asymptotic_prob_me: Asymptotic value of the probability of accept, for my method
        (not using now) asymptotic_prob_tr: Asymptotic value of the probability of accept, for Trung's method
    '''

    # Prepare some parameters
    dim = len(mean_vector)
    prob_accept = prob_success ** n_meas
    expectation_w = np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector))

    # 'K_0 + kappa_0' in the note
    transforming_matrix = (n_meas / prob_success) * (real_hamiltonian - expectation_w * np.eye(dim)) + kappa * np.eye(dim)

    kappa_for_cal = np.linalg.norm(np.dot(transforming_matrix, mean_vector))
    asymptotic_prob_me = c_p(kappa, dim) / c_p(kappa_for_cal, dim) * prob_accept

    return asymptotic_prob_me, kappa_for_cal


def estimate_data(real_hamiltonian, ground_vector, n_qubit, n_iter, n_sample, load_address):
    '''
    Collect the data of the desired estimates.
    More precisely, the data of 'the number of vectors that are needed to be generated' and
    'the probabilitiy for a state to be accepted' will be collected.
    Then, this function outputs the workbook containing the collected estimates.

    Input:
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        ground_vector: Ground state in real vector form

        n_qubit: The number of qubits
        n_iter: The number of iteration

        n_sample: The number of vectors that will be generated here to estimate the desired probability

        load_address: Address to load the existing data from VQE algorithm

    Output:
        wb_save: Workbook to save the data
    '''

    # Prepare the parameter
    prob_success_ground = 0.5 * (1 + np.dot(ground_vector, np.dot(real_hamiltonian, ground_vector)))

    ###########################################
    eigenvalues = eigvals(real_hamiltonian)
    '''
    print(eigenvalues)
    c_0 = max(eigenvalues.real)
    print(c_0)
    raise ValueError
    '''
    c_0 = max(eigenvalues.real)
    ###########################################
    
    # Load the previous data, and generate new workbook to save the data from this algorithm
    wb_load, ws_result, ws_state, wb_save, ws_estimate = load_generate_sheets(load_address)

    # Collect the data
    for i in range(2, n_iter+2):
        # Obtain some parameters
        kappa = ws_result.cell(row=i, column=1).value
        n_meas = ws_result.cell(row=i, column=2).value
        mean_vector = [ws_state.cell(row=i-1, column=j).value for j in range(1, 2**(n_qubit+1) + 1)]

        # Obtain some previous data
        n_used_states = ws_result.cell(row=i, column=8).value
        n_accepted_states = ws_result.cell(row=i, column=9).value
        prob_success = ws_result.cell(row=i, column=6).value

        # Calculate the probability and number of vectors to be generated for the ground vector
        prob_accept_ground = prob_success_ground ** n_meas
        num_ground = n_accepted_states / prob_accept_ground
        
        # Standard deviation ('prob_success ** n_meas': Probability of accept for current mean direction)
        # It is for the number of accepted states, and is not related to the probability of accept.
        std = float(np.sqrt(n_used_states * (prob_success ** n_meas) * (1 - prob_success ** n_meas)))
        
        # Estimate the desired values
        num_me = value_estimate(real_hamiltonian, kappa, mean_vector, n_accepted_states, n_sample, n_meas)
        prob_me = value_estimate(real_hamiltonian, kappa, mean_vector, n_accepted_states, n_sample, n_meas, estimate='prob')
        num_accept_me = n_used_states * prob_me

        asymptotic_prob_me, kappa_for_cal = asymptotic_prob_estimate(real_hamiltonian, kappa, mean_vector, prob_success, n_meas)
        asymptotic_num_me = n_accepted_states / asymptotic_prob_me
        asymptotic_num_accept_me = n_used_states * asymptotic_prob_me

        ###########################################
        expectation_w = np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector))
        expectation_w_square = np.dot(mean_vector, np.dot(real_hamiltonian, np.dot(real_hamiltonian, mean_vector)))
        numerator = c_0 - expectation_w
        denominator = expectation_w_square - expectation_w ** 2
        ###########################################

        ws_estimate.append([n_meas, prob_success, std,
                            n_accepted_states / n_used_states,    # For now, 'prob (data)' is defined like this.
                                                                  # This may be changed later.
                            prob_me, asymptotic_prob_me,
                            n_used_states, num_me, asymptotic_num_me,
                            n_accepted_states, num_accept_me, asymptotic_num_accept_me,
                            prob_accept_ground, num_ground,
                            kappa, kappa_for_cal, numerator, denominator])
        # print(f'{i-1} iter end')
    wb_load.close()
    
    return wb_save


def c_p(kappa, dim):
    return kappa ** (dim/2 - 1) / ((2 * np.pi)**(dim/2) * iv(dim/2-1, kappa))
                                

def estimate_num_sample(real_hamiltonian, sampled_vectors, n_accepted_states, n_meas):
    '''
    Return the number of vectors to be generated.

    Input:
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        sampled_vectors: Vectors that were sampled from the vMF distribution
        n_accepted_states: The number of states that were accepted
        n_meas: The number of measurements for each vector

    Output:
        num_me: The estimated number of vectors from my method
        (not using now) num_tr: The estimated number of vectors from Trung's method
    '''

    # Parameter setting
    n_sample = len(sampled_vectors)

    # Calculate the number of desired samples from two methods
    probability_me = np.sum([((1 + np.dot(sample, np.dot(real_hamiltonian, sample))) / 2) ** n_meas \
                             for sample in sampled_vectors])
    probability_me /= n_sample
    num_me = n_accepted_states / probability_me
    '''
    num_tr = np.sum([1 / ((1 + np.dot(sample, np.dot(real_hamiltonian, sample))) / 2) ** n_meas \
                     for sample in sampled_vectors])
    num_tr = num_tr / n_sample * n_accepted_states
    '''
    return num_me


def estimate_prob(real_hamiltonian, sampled_vectors, n_accepted_states, n_meas):
    '''
    Return the probability for a vector to be accepted.

    Input:
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        sampled_vectors: Vectors that were sampled from the vMF distribution
        n_accepted_states: The number of states that were accepted
        n_meas: The number of measurements for each vector

    Output:
        prob_me: The estimated probability from my method
        (not using now) prob_tr: The estimated probability from Trung's method
    '''

    # Parameter setting
    n_sample = len(sampled_vectors)

    # Calculate the desired probability from two methods
    num_me = estimate_num_sample(real_hamiltonian, sampled_vectors, n_accepted_states, n_meas)
    prob_me = n_accepted_states / num_me
    
    return prob_me


def find_bounds(matrix):
    '''
    Return the uppper/lower bound of the given matrix.

    Input:
        matrix: Matrix we are interested in

    Output:
        upper bound (= (maximum - 200) in algorithm): Upper bound of given matrix
        lpper bound (= (maximum - 200) in algorithm): Lpper bound of given matrix
    '''
    dim = len(matrix)
    maximum = -100000
    minimum = 100000
    
    matrix = matrix + 200 * np.eye(dim)
    for i in range(dim):
        max_candidate = 0
        min_candidate = 0
        for j in range(dim):
            max_candidate += abs(matrix[i, j])
            min_candidate -= abs(matrix[i, j])
        min_candidate += 2 * abs(matrix[i, i])
        if max_candidate >= maximum:
            maximum = max_candidate
        if min_candidate <= minimum:
            minimum = min_candidate
    eigenvalues = np.linalg.eigvals(matrix)
    eigenvalues = eigenvalues.real

    # Check whether the error exists
    if min(eigenvalues) < minimum or max(eigenvalues) > maximum:
        print(f'lower bound is calculated by {minimum}, but the minimum of eigenvalues was {min(eigenvalues)}.')
        print(f'upper bound is calculated by {maximum}, but the maximum of eigenvalues was {max(eigenvalues)}.')
        raise ValueError
    
    return maximum - 200, minimum - 200


def find_w_list(kappa, dim, n_sample):
    '''
    Return the sequences of w that satisfies the relation F(w)=z
    for the randomly sampled z from the interval [0, 1].

    Input:
        kappa: The concentration parameter
        dim: Dimension of the samples that will be generated
        n_sample: Number of samples that will be generated

    Output:
        w_list: List of w that satisfies the relation F(w)=z
    '''

    # Initial setting
    w_list = []
    n_step = 10000
    delta_x = 2.0 / n_step
    f_values_vec = np.zeros(n_step + 1)
    f_current = 0.0
    z_k = 0
    z_num_vec = np.sort(np.random.rand(n_sample))
    finding = False
    exp_delta = np.exp(-kappa * delta_x)

    # Prevent the overflow by the high value of the concentration parameter
    factor = 701 * (floor(kappa // 701))

    # Find w that satisfies F(w)=z for the values of z in the list 'z_num_vec'
    for k in range(1, n_step + 1):
        x_k = -1.0 + k * delta_x
        exponent = kappa * x_k - factor
        exp_k = np.exp(exponent)
        f_current += ((1 - x_k ** 2) ** ((dim - 3) / 2.0) * exp_k +
                      (1 - (x_k - delta_x) ** 2) ** ((dim - 3) / 2.0) * exp_k * exp_delta) * delta_x / 2.0
        f_values_vec[k] = f_current
    norm_const = f_values_vec[-1]
    f_values_vec = f_values_vec / norm_const
    for j in range(len(f_values_vec)):
        f_j = f_values_vec[j]
        while z_num_vec[z_k] < f_j:
            w_list.append(-1.0 + j * delta_x)
            z_k += 1
            if z_k >= len(z_num_vec):
                finding = True
                break
        if finding is True:
            break

    w_list = np.array(w_list)
    return w_list


def generate_address(theme, sub_address_components, n_previous_iter=None, destination='algorithm'):
    '''
    Return the address for saving the data according to the platform, Windows or Linux.

    Input:
        theme: The concept of the data
        sub_address_components: Components that composes the sub-address
                                The first component: Parameters
                                The second component: Name of the parameters
                                
        n_previous_iter: The number of iterations that is run before
                         It is not None if the data is recorded following previous data

    Output:
        total_address: Address that is required
    '''
    
    # When recording new data following previous data
    if n_previous_iter is not None:
        sub_address_components[0][1] += n_previous_iter    # sub_address_components[0][1]: 'n_iter' of the current algorithm
    
    # Main algorithm
    main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\{destination}' \
                   if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/{destination}'
    sub_address = f'({theme})'
    for i in range(len(sub_address_components[1])):
        sub_address = sub_address + str(sub_address_components[0][i]) + sub_address_components[1][i]
        
    total_address = f'{main_address}\\{sub_address}\\' if platform.system() == 'Windows' else f'{main_address}/{sub_address}/'
    if not os.path.exists(total_address):
        os.makedirs(total_address)
        
    return total_address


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
    return scaled_hamiltonian


def load_generate_sheets(load_address):
    '''
    Load the workbook of VQE algorithm, and generate the workbook and several worksheets for saving the data of the estimation.

    Input:
        load_address: Address to load the existing data from VQE algorithm

    Output:
        wb_load: Loaded workbook
        ws_result: Worksheet of the several results from 'wb_load'
        ws_states: Worksheet of the mean directions at each iteration, from 'wb_load'

        wb_save: Workbook to save the data
        ws_estimate: Worksheet to save the data with respective to the estimation
    '''

    wb_load = load_workbook(load_address)
    ws_result = wb_load['result']
    ws_state = wb_load['state']

    wb_save = Workbook()
    ws_estimate = wb_save.active
    ws_estimate.title = 'estimates'

    ws_estimate.append(['num of meas',
                        'prob of succ',
                        'standard deviation',
                        'prob (data)',
                        'prob (me)',
                        'prob (me, asymptotic)',
                        'num (data)',
                        'num (me)',
                        'num (me, asymptotic)',
                        'num_accept (data)',
                        'num_accept (me)',
                        'num_accept (me, asymptotic)',
                        'prob (ground state)',
                        'num (ground state)',
                        'kappa',    # newly added
                        'kappa for cal'    # newly added
                        ])

    return wb_load, ws_result, ws_state, wb_save, ws_estimate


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


def rotation_matrix_transpose(mean_vector):
    '''
    Return the rotation matrix that transforms the initial vector [1, 0, ..., 0] into the mean direction
    of the current iteration, with transpose.
    The reason why the transpose of the rotation matrix is the output is, the matrix multiplication will be done
    like v'=vQ^T, where
    - Q: The rotation matrix that rotates the initial vector into the true mean direction
    - v: List of the row vectors, where each vector is sampled from vMF distribution
         centered on the initial vector
    - v': List of the row vectors, where each vector is equivalent to be sampled from vMF distribution
          centered on the true mean direction, from the relation above.
    That is, because the sampled vectors in v are the row vectors. For your information, the original equation is
        x'=Qx,
    where x and x' are the lists of column vectors.

    Input:
        mean_vector: The mean direction of current iteration

    Output:
        rot_matrix: The rotation matrix with transpose
    '''

    vec_b = mean_vector
    # Make initial vector a = [1, 0, 0, ...]
    vec_a = np.zeros_like(vec_b)
    vec_a[0] = 1
    # There appear a lot of errors when we assign the type of q_matrix
    dim = len(vec_a)
    rot_matrix = np.zeros((dim, dim))

    # Find the element of the rotation matrix
    for i in range(dim):
        for j in range(dim):
            kron_delta = 1 if i == j else 0
            sum_c = 0.0
            c_ij = vec_b[i] * vec_a[j] - vec_b[j] * vec_a[i]
            for k in range(dim):
                c_ik = vec_b[i] * vec_a[k] - vec_b[k] * vec_a[i]
                c_kj = vec_b[k] * vec_a[j] - vec_b[j] * vec_a[k]
                sum_c += c_ik * c_kj
            # Here, the transpose is performed
            rot_matrix[j][i] = kron_delta + sum_c / (1 + vec_b[0]) + c_ij
    return rot_matrix


def sample_states(kappa, mean_vector, dim, n_sample):
    '''
    Return the list of the vectors sampled from the vMF distribution.

    Input:
        kappa: Concentration parameter of the vMF distribution
        mean_vector: Mean direction of the vMF distribution
        dim: Dimension of the vectors to be generated
        n_sample: The number of samples we want to generate

    Output:
        sample_states: List of the vectors sample from the vMF distribution
    '''

    rot_matrix_transpose = rotation_matrix_transpose(mean_vector)
    sample_states = vector_sampling_before_rotation(kappa, dim, n_sample)
    sample_states = np.matmul(sample_states, rot_matrix_transpose)

    return sample_states


def value_estimate(real_hamiltonian, kappa, mean_vector, n_accepted_states, n_sample, n_meas, estimate='number'):
    '''
    Return the estimate of the value that we have interest,
    the number of vectors that are needed to be generated or the probabilitiy for a state to be accepted.

    Input:
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        kappa: The concentration parameter
        mean_vector: The mean direction

        n_accepted_states: The number of vectors that were accepted
        n_sample: The number of vectors that will be generated here to estimate the desired probability
        n_meas: The number of measurements for each vector
        estimate: Option of the estimate.
                  It is 'number' if the number of vectors that are needed to be generated is our interest.
                  It is 'prob' if the probability for a state to be accepted is our interest.

    Output:
        value_me: The estimate that we have interest, for my method
        (not using now) value_tr: The estimate that we have interest, for Trung's method
    '''

    # Parameter setting
    dim = len(real_hamiltonian)

    # Randomly sample the vectors
    samples = sample_states(kappa, mean_vector, dim, n_sample)

    if estimate == 'number':
        value_me = estimate_num_sample(real_hamiltonian, samples, n_accepted_states, n_meas)

    elif estimate == 'prob':
        value_me = estimate_prob(real_hamiltonian, samples, n_accepted_states, n_meas)

    return value_me


def vector_sampling_before_rotation(kappa, dim, n_sample):
    '''
    Return the list of the vectors sampled from the vMF distribution centered on the vector [1, 0, ..., 0].

    Input:
        kappa: Concentration parameter of the vMF distribution
        dim: Dimension of the vectors to be generated
        n_sample: The number of samples we want to generate

    Output:
        sample_states: List of the vectors sample from the vMF distribution centered on the vector [1, 0, ..., 0]
    '''

    sample = np.random.multivariate_normal(np.zeros(dim - 1), np.eye(dim - 1), n_sample)
    sample = [i / np.linalg.norm(i) for i in sample]
    w_list = find_w_list(kappa, dim, n_sample)
    vector_list = [np.sqrt(1 - w_list[i] ** 2) * sample[i] for i in range(n_sample)]
    vector_list = np.concatenate([w_list.reshape(-1, 1), vector_list], axis=1)

    return vector_list
