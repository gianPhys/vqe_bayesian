import numpy as np


# check whether the matrix input is hermitian
def is_hermitian(matrix):
    for i in range(len(matrix[0])):
        for j in range(len(matrix[0])):
            if abs(matrix[i, j] - matrix[j, i]) > 10**(-8):
                print('it is not Hermitian')
                raise ValueError


# convert ket vector to real vector
def ket_vec_to_real_vec(vec_input):
    ket_dim = len(vec_input)
    real_vec = []
    for i in range(ket_dim):
        real_vec.append(vec_input[i].real)
        real_vec.append(vec_input[i].imag)
    return real_vec


def ket_vec_to_skewed_real_vec(vec_input):
    ket_dim = len(vec_input)
    skewed_real_vec = []
    for i in range(ket_dim):
        skewed_real_vec.append(-vec_input[i].imag)
        skewed_real_vec.append(vec_input[i].real)
    return skewed_real_vec


def phase_removed_real_vec(vec_input):
    ket_vec = real_vec_to_ket_vec(vec_input)
    angle = np.angle(ket_vec[0])
    ket_vec = ket_vec * np.exp(-1j*angle)
    return ket_vec_to_real_vec(ket_vec)


# convert real vector to ket vector
def real_vec_to_ket_vec(vec_input):
    real_dim = len(vec_input)
    ket_vec = []
    for i in range(int(real_dim / 2)):
        ket_vec.append(vec_input[2*i] + vec_input[2*i+1] * 1j)
    return np.array(ket_vec)


'''=================================================== garbage ======================================================'''


'''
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
    # print(f'final result: {second_excited_strings}')
    return first_excited_strings, second_excited_strings
'''
