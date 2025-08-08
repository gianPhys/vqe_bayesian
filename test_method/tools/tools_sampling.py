import numpy as np
from scipy.linalg import expm
from math import floor
from scipy.integrate import quad
from tools import tools_several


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

    w_list = np.round(w_list, 9)    # decimal
    return w_list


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

    #rot_matrix = np.round(rot_matrix, 9)    # decimal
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
    for state in sample_states:
        if (np.linalg.norm(state) - 1) > 10**(-8):
            print('The norm is not 1')
            raise ValueError
    sample_states = np.matmul(sample_states, rot_matrix_transpose)
    #sample_states = np.round(sample_states, 9)     # decimal
    for state in sample_states:
        if (np.linalg.norm(state) - 1) > 10**(-8):
            print('The norm is not 1')
            raise ValueError

    return sample_states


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

    #vector_list = np.round(vector_list, 9)    # decimal
    return vector_list


'''=================================================================================================================='''


# sub-function of 'pauli_string_h2' function
def operator_on_state(state, first_strings, second_strings, first_coefficients, second_coefficients):
    matrix = np.zeros((len(state), len(state)))
    # first excited matrices
    for i in range(len(first_strings)):
        matrix += first_coefficients[i] * generate_pauli_operator(first_strings[i], int(np.log2(len(state))),
                                                                  type='first')
    # second excited matrices
    for i in range(len(second_strings)):
        matrix += second_coefficients[i] * generate_pauli_operator(second_strings[i], int(np.log2(len(state))),
                                                                   type='second')
    # generate unitary operator by using the matrix
    unitary_operator = expm(1j * matrix).transpose()
    return np.matmul(state, unitary_operator)


# sub-function of 'operator_on_state' function
def generate_pauli_operator(string, n_qubit, type='first'):
    # generate pauli string
    # index: 0-identity, 1-pauli_z, 2-plus, 3-minus
    if type == 'first':
        creation_operator = jw_operator(string[0], 2, n_qubit)
        annihilation_operator = jw_operator(string[1], 3, n_qubit)
        operator = np.matmul(creation_operator, annihilation_operator)
        del creation_operator, annihilation_operator
        return operator
    if type == 'second':
        creation_operator1 = jw_operator(string[0], 2, n_qubit)
        creation_operator2 = jw_operator(string[1], 2, n_qubit)
        annihilation_operator1 = jw_operator(string[2], 3, n_qubit)
        annihilation_operator2 = jw_operator(string[3], 3, n_qubit)
        operator = np.matmul(creation_operator1,
                             np.matmul(creation_operator2,
                                       np.matmul(annihilation_operator1, annihilation_operator2)))
        del creation_operator1, creation_operator2, annihilation_operator1, annihilation_operator2
        return operator


# sub-function of 'generate_pauli_operator' function
def jw_operator(criterion, criterion_value, n_qubit):
    # required operators
    identity_op = np.eye(2)
    pauli_z_op = np.diag([1, -1])
    plus_op = np.array([[0, 0], [1, 0]])
    minus_op = np.array([[0, 1], [0, 0]])
    pauli_ops = [identity_op, pauli_z_op, plus_op, minus_op]

    # generate one string
    string = []
    # index: 0-identity, 1-pauli_z, 2-plus, 3-minus
    for i in range(n_qubit):
        if i < criterion:
            string.append(1)
        elif i == criterion:
            string.append(criterion_value)
        else:
            string.append(0)
            # generate corresponding operator
    operator = pauli_ops[string[0]]
    for index in string[1:]:
        operator = np.kron(operator, pauli_ops[index])

    return operator


# for the second quantization, find effective terms about a given quantum state
def find_operating_pauli_string(state):
    n_qubit = int(np.log2(len(state)))

    # first excited operators
    first_excited_strings = []
    for j in range(n_qubit):
        annihilation_op = jw_operator(j, 3, n_qubit)
        for i in range(n_qubit):
            creation_op = jw_operator(i, 2, n_qubit)
            ij_op = np.matmul(creation_op, annihilation_op)
            if abs(np.linalg.norm(np.dot(ij_op, state)) - 1) < 10 ** (-8):
                first_excited_strings.append([i, j])
    # add additional strings to satisfy the Hermitian condition
    first_string_number = len(first_excited_strings)
    for i in range(first_string_number):
        permuted_string = [first_excited_strings[i][1], first_excited_strings[i][0]]
        if permuted_string not in first_excited_strings:
            first_excited_strings.append(permuted_string)
    # print(f'final result: \n{first_excited_strings}')

    # second excited operators
    second_excited_strings = []
    for l in range(n_qubit):
        annihilation_op1 = jw_operator(l, 3, n_qubit)
        for k in range(n_qubit):
            annihilation_op2 = jw_operator(k, 3, n_qubit)
            for j in range(n_qubit):
                creation_op1 = jw_operator(j, 2, n_qubit)
                for i in range(n_qubit):
                    creation_op2 = jw_operator(i, 2, n_qubit)
                    ijkl_op = np.matmul(creation_op2,
                                        np.matmul(creation_op1,
                                                  np.matmul(annihilation_op2,
                                                            annihilation_op1)
                                                  )
                                        )
                    if abs(np.linalg.norm(np.dot(ijkl_op, state)) - 1) < 10 ** (-8):
                        second_excited_strings.append([i, j, k, l])
    # add additional strings to satisfy the Hermitian condition
    second_string_number = len(second_excited_strings)
    for i in range(second_string_number):
        permuted_string = [second_excited_strings[i][3], second_excited_strings[i][2],
                           second_excited_strings[i][1], second_excited_strings[i][0]]
        if permuted_string not in second_excited_strings:
            second_excited_strings.append(permuted_string)
    # print(f'final result: {second_excited_strings}')

    return first_excited_strings, second_excited_strings


# sub-function of 'pauli_string_h2' function
def generate_pauli_strings(n_qubit):
    # string of single particle
    first_strings = []
    for i in range(n_qubit):
        for j in range(n_qubit):
            first_strings.append([i, j])
    # string of double particles
    second_strings = []
    for i in range(n_qubit):
        for j in range(n_qubit):
            for k in range(n_qubit):
                for l in range(n_qubit):
                    if i != j and k != l:
                        second_strings.append([i, j, k, l])
    return first_strings, second_strings


# sub-function of 'pauli_string_h2' function
def generate_coefficients(first_strings, second_strings):
    first_coefficients = {}
    second_coefficients = {}
    # generate first coefficients
    used_first_strings = []
    for i in range(len(first_strings)):
        first_string = first_strings[i]
        new_coefficient = True
        permuted_string = [first_string[1], first_string[0]]
        if permuted_string in used_first_strings:
            first_coefficients[f'{first_strings[i]}'] = first_coefficients[f'{permuted_string}']
            new_coefficient = False
        if new_coefficient:
            first_coefficients[f'{first_strings[i]}'] = np.random.uniform(-100, 100)
            used_first_strings.append(first_strings[i])
    del used_first_strings

    # generate second coefficients
    used_second_strings = []
    for i in range(len(second_strings)):
        second_string = second_strings[i]
        new_coefficient = True
        permuted_string = [second_string[3], second_string[2], second_string[1], second_string[0]]
        if permuted_string in used_second_strings:
            second_coefficients[f'{second_strings[i]}'] = second_coefficients[f'{permuted_string}']
            new_coefficient = False
        if new_coefficient:
            second_coefficients[f'{second_strings[i]}'] = np.random.uniform(0, 2 * np.pi)
            used_second_strings.append(second_strings[i])
    del used_second_strings

    return list(first_coefficients.values()), list(second_coefficients.values())


# generate a state based on some ansatz
def generate_state_h2(method='ph'):
    zero = np.array([1, 0])
    one = np.array([0, 1])
    state = np.kron(one, np.kron(one, np.kron(zero, zero)))  # |1100> state
    if method == 'ph':
        # first_string, second_string = generate_pauli_strings(n_qubit=4)    # it generates all pauli strings
        first_string, second_string = find_operating_pauli_string(state)    # it generates only surviving pauli strings
        first_coefficients, second_coefficients = generate_coefficients(first_string, second_string)
        state = operator_on_state(state, first_string, second_string, first_coefficients, second_coefficients)
    # check
    if abs(np.sqrt(np.dot(np.conjugate(state), state)) - 1) > 10**(-8):
        raise ValueError
    return state


# sub-function for 'vector_sampling_from_circ' function
def sample_from_ph_circ(mole):
    if mole == 'h2':
        state = generate_state_h2(method='ph')
    '''
    elif mole == 'h3+':
        state = np.kron(one, np.kron(one, np.kron(one, np.kron(zero, np.kron(zero, zero)))))
    elif mole == 'h3':
        state = np.kron(one, np.kron(one, np.kron(zero, np.kron(zero, np.kron(zero, zero)))))
    elif mole == 'h4':
        state = np.kron(one, np.kron(one, np.kron(one, np.kron(one, np.kron(zero, np.kron(zero,
                                                                                          np.zero(zero, zero)))))))
    '''
    return state


def vector_sampling_from_circ(mole, method):
    if method == 'ph':
        state = sample_from_ph_circ(mole)

    return state


# sub-function of 'sample_states_santagati' function
def rejection_filtering(w, kappa, dim_real, normalizing_factor, max_vmf_value):
    f_w = (1 - w**2) ** ((dim_real-3)/2) * np.exp(kappa * w) / normalizing_factor
    z = np.random.rand()
    if z <= f_w / max_vmf_value:
        return True
    else:
        return False


# sample states according to the ansatze in Santagati's paper
def sample_states_santagati(kappa, mean_vector, dim_real, n_sample, mole='h2', method='ph'):
    # initial setting
    def vmf_density(w, kappa=kappa, dim_real=dim_real):
        return (1 - w**2) ** ((dim_real-3)/2) * np.exp(kappa * w)
    # these values are needed for the Monte-Carlo sampling
    normalizing_factor = quad(vmf_density, -1, 1)[0]
    max_vmf_value = max(vmf_density(np.linspace(-1, 1, 10001)) / normalizing_factor)

    # inverse of rotation matrix
    rot_matrix_transpose = rotation_matrix_transpose(mean_vector)
    rot_matrix_inverse = np.linalg.inv(rot_matrix_transpose)
    del rot_matrix_transpose
    sample_state_list = []
    while len(sample_state_list) != n_sample:
        sample_state = vector_sampling_from_circ(mole, method)
        sample_state_real = np.array(tools_several.ket_vec_to_real_vec(sample_state))
        del sample_state
        rotated_sample = np.matmul(sample_state_real, rot_matrix_inverse)
        # check
        if abs(np.linalg.norm(rotated_sample) - 1) > 10**8:
            print('there is something wrong')
            raise ValueError

        accept = rejection_filtering(rotated_sample[0], kappa, dim_real, normalizing_factor, max_vmf_value)
        if accept:
            sample_state_list.append(sample_state_real)
    # check
    if len(sample_state_list) != n_sample:
        raise ValueError

    return sample_state_list
