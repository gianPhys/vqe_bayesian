import numpy as np
from openpyxl import load_workbook


# combine addresses to save the data
def combine_addresses(parameters, data_iter, filename, system):
    [n_qubit, n_hamiltonian, n_repetition, _, n_state, n_meas] = parameters
    common_address_win = 'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\연구관련파일\\datas\\' \
                         f'({filename}){n_qubit}qubit_{n_state}sample_{n_meas}meas_{data_iter}iter'
    common_address_lin = '/home/dksrhkd/vqe_bayesian/datas/' \
                         f'({filename}){n_qubit}qubit_{n_state}sample_{n_meas}meas_{data_iter}iter'
    if system == 'Windows':
        common_address = common_address_win
        addresses = [f'{common_address}\\{n_qubit}qubit_{n_hamiltonian}matrix_'
                     f'{n_state}state_{n_meas}meas_{data_iter}iter_{i}th.xlsx' for i in range(1, n_repetition + 1)]
    else:
        common_address = common_address_lin
        addresses = [f'{common_address}/{n_qubit}qubit_{n_hamiltonian}matrix_'
                     f'{n_state}state_{n_meas}meas_{data_iter}iter_{i}th.xlsx' for i in range(1, n_repetition + 1)]
    return addresses


# create a random Hamiltonian
def create_hamiltonian(dim):
    hamiltonian = np.random.randn(dim, dim) + np.random.randn(dim, dim) * 1j
    hamiltonian = (hamiltonian + np.transpose(np.conj(hamiltonian))) / 2
    return hamiltonian


# find a lower bound and an upper bound of a Hamiltonian
def find_bounds(matrix):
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
    if min(eigenvalues) < minimum or max(eigenvalues) > maximum:
        print(f'lower bound is calculated by {minimum}, but the minimum of eigenvalues was {min(eigenvalues)}.')
        print(f'upper bound is calculated by {maximum}, but the maximum of eigenvalues was {max(eigenvalues)}.')
        raise ValueError
    return maximum - 200, minimum - 200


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
            if abs(np.linalg.norm(np.dot(ij_op, state)) - 1) < 10**(-8):
                first_excited_strings.append([i, j])
    print(f'final result: \n{first_excited_strings}')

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
                    if abs(np.linalg.norm(np.dot(ijkl_op, state)) - 1) < 10**(-8):
                        second_excited_strings.append([i, j, k, l])
    print(f'final result: {second_excited_strings}')
    

# sub-function of 'find_operating_pauli_string' function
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


# scale the eigenvalues of the Hamiltonian from 0 to pi
def hamiltonian_scaling(hamiltonian, upper_bound, lower_bound):
    scaled_hamiltonian = hamiltonian - lower_bound * np.eye(len(hamiltonian))
    scaled_hamiltonian = scaled_hamiltonian * np.pi / (upper_bound - lower_bound)
    return scaled_hamiltonian


# convert ket vector to real vector
def ket_vec_to_real_vec(vec_input):
    ket_dim = len(vec_input)
    real_vec = []
    for i in range(ket_dim):
        real_vec.append(vec_input[i].real)
        real_vec.append(vec_input[i].imag)
    return real_vec


# convert original Hamiltonian to real-value Hamiltonian
def real_hamiltonian(exp_hamiltonian):
    mat_real_part = exp_hamiltonian.real
    mat_imaginary_part = exp_hamiltonian.imag
    real_hamiltonian_mat = np.kron(mat_real_part, np.eye(2)) + \
        np.kron(mat_imaginary_part, np.array([[0, -1], [1, 0]]))
    return real_hamiltonian_mat


# convert real vector to ket vector
def real_vec_to_ket_vec(vec_input):
    real_dim = len(vec_input)
    ket_vec = []
    for i in range(int(real_dim / 2)):
        ket_vec.append(vec_input[2*i] + vec_input[2*i+1] * 1j)
    return np.array(ket_vec)


'''
========================================================================================================================
================================================ Molecular Hamiltonians ================================================
======================================================================================================================== 
'''
def commute_group_divisor(pauli_string):
    matrix = 1
    groups = []
    strings = []
    
    for i in range(len(pauli_string[-1])):
        matrix = tools.pauli_matrix_attach(pauli_string[-1][i], matrix)
    groups.append([matrix])
    strings.append([pauli_string[-1]])
    
    for i in range(len(pauli_string) - 1):
        matrix = 1
        one_string = pauli_string[i]
        for j in range(len(pauli_string[i])):
            matrix = tools.pauli_matrix_attach(one_string[j], matrix)

        included = False
        for j in range(len(groups)):
            n_elements = len(groups[j])
            n_commute = 0
            for element in groups[j]:
                commutator = np.matmul(element, matrix) - np.matmul(matrix, element)

                pass_turn = False
                commute_boolean = compare_element(commutator,
                                                  np.zeros((len(commutator), len(commutator))))
                if commute_boolean:
                    n_commute += 1
            if n_commute == n_elements:
                groups[j].append(matrix)
                strings[j].append(one_string)
                included = True

        if not included:
            groups.append([])
            strings.append([])
            groups[-1].append(matrix)
            strings[-1].append(one_string)
                
    print(f'Given Pauli group is divided into {len(groups)} groups')
    print(strings)


def compare_element(mat1, mat2):
    pass_turn = False
    
    for i in range(len(mat1)):
        for j in range(len(mat1)):
            if abs(mat1[i][j] - mat2[i][j]) > 10**(-8):
                pass_turn = True
        if pass_turn:
            break
    if pass_turn:
        return False
    else:
        return True


def beryllium_hydride_hamiltonian():
    # BeH2 at bond length 1.334 angstrom, sto-3g basis
    i = [[1, 0], [0, 1]]
    x = [[0, 1], [1, 0]]
    y = [[0, -1j], [1j, 0]]
    z = [[1, 0], [0, -1]]
    coefficient = [-14.512197, 0.309786, 0.128535, 0.041110, 0.012360, 0.012360, 0.079954, 0.061871, 0.108772,
                   0.003666, 0.089155, 0.321081, 0.309786, 0.099645, 0.041110, 0.012360, 0.061871, 0.092313,
                   0.092313, 0.003666, 0.003666, 0.089155, 0.321081, 0.128535, 0.041110, 0.041110, 0.012360,
                   0.102981, 0.102981, 0.079954, 0.003666, 0.085489, 0.085489]
    iiiiii = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))
    iiiizz = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, z)))))
    iiziii = np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))
    iziiii = np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))
    izyzyi = np.kron(i, np.kron(z, np.kron(y, np.kron(z, np.kron(y, i)))))
    izzzzz = np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(z, z)))))
    xzxiii = np.kron(x, np.kron(z, np.kron(x, np.kron(i, np.kron(i, i)))))
    yziiyi = np.kron(y, np.kron(z, np.kron(i, np.kron(i, np.kron(y, i)))))
    ziiiii = np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))
    ziziii = np.kron(z, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))
    zziizi = np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(z, i)))))
    iiiiiz = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, z)))))
    iixixz = np.kron(i, np.kron(i, np.kron(x, np.kron(i, np.kron(x, z)))))
    iizizi = np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, i)))))
    izizii = np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(i, i)))))
    izzzii = np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(i, i)))))
    xiiixz = np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(x, z)))))
    xzxzii = np.kron(x, np.kron(z, np.kron(x, np.kron(z, np.kron(i, i)))))
    yzyiii = np.kron(y, np.kron(z, np.kron(y, np.kron(i, np.kron(i, i)))))
    ziiizi = np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))
    zizzii = np.kron(z, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))
    zziizz = np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(z, z)))))
    iiiizi = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))
    iiyiyz = np.kron(i, np.kron(i, np.kron(y, np.kron(i, np.kron(y, z)))))
    iizizz = np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, z)))))
    izxzxi = np.kron(i, np.kron(z, np.kron(x, np.kron(z, np.kron(x, i)))))
    izzzzi = np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(z, i)))))
    xziixi = np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(x, i)))))
    yiiiyz = np.kron(y, np.kron(i, np.kron(i, np.kron(i, np.kron(y, z)))))
    yzyzii = np.kron(y, np.kron(z, np.kron(y, np.kron(z, np.kron(i, i)))))
    ziiizz = np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(z, z)))))
    zziiii = np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))
    zzziii = np.kron(z, np.kron(z, np.kron(z, np.kron(i, np.kron(i, i)))))

    hamiltonian = coefficient[0] * iiiiii + coefficient[1] * iiiizz + coefficient[2] * iiziii + \
                  coefficient[3] * iziiii + coefficient[4] * izyzyi + coefficient[5] * izzzzz + \
                  coefficient[6] * xzxiii + coefficient[7] * yziiyi + coefficient[8] * ziiiii + \
                  coefficient[9] * ziziii + coefficient[10] * zziizi + coefficient[11] * iiiiiz + \
                  coefficient[12] * iixixz + coefficient[13] * iizizi + coefficient[14] * izizii + \
                  coefficient[15] * izzzii + coefficient[16] * xiiixz + coefficient[17] * xzxzii + \
                  coefficient[18] * yzyiii + coefficient[19] * ziiizi + coefficient[20] * zizzii + \
                  coefficient[21] * zziizz + coefficient[22] * iiiizi + coefficient[23] * iiyiyz + \
                  coefficient[24] * iizizz + coefficient[25] * izxzxi + coefficient[26] * izzzzi + \
                  coefficient[27] * xziixi + coefficient[28] * yiiiyz + coefficient[29] * yzyzii + \
                  coefficient[30] * ziiizz + coefficient[31] * zziiii + coefficient[32] * zzziii
    return hamiltonian


def helium_hydride_hamiltonian():
    # HeH+ at an inter-atomic distance of 90pm, determined using the PSI3 compuational package (supplement of Peruzzo)
    identity = [[1, 0], [0, 1]]
    pauli_x = [[0, 1], [1, 0]]
    pauli_z = [[1, 0], [0, -1]]
    coefficient = [-3.8505, -0.2288, -1.0466, -0.2288, 0.2613, 0.2288, -1.0466, 0.2288, 0.2356]
    hamiltonian = coefficient[0] * np.kron(identity, identity) + coefficient[1] * np.kron(identity, pauli_x) + \
                  coefficient[2] * np.kron(identity, pauli_z) + coefficient[3] * np.kron(pauli_x, identity) + \
                  coefficient[4] * np.kron(pauli_x, pauli_x) + coefficient[5] * np.kron(pauli_x, pauli_z) + \
                  coefficient[6] * np.kron(pauli_z, identity) + coefficient[7] * np.kron(pauli_z, pauli_x) + \
                  coefficient[8] * np.kron(pauli_z, pauli_z)
    return hamiltonian


def hydrogen_molecule_hamiltonian():
    # H_2 at an inter-atomic distance of 0.745 angstrom, 6-31G basis
    identity = [[1, 0], [0, 1]]
    pauli_x = [[0, 1], [1, 0]]
    pauli_y = [[0, -1j], [1j, 0]]
    pauli_z = [[1, 0], [0, -1]]
    coefficient = [-0.363395, -0.260044, -0.482367, -0.007374, 0.029427, -0.061555, -0.260044, -0.482367,
                   -0.007374, 0.029427, -0.061555, 0.007946, -0.001401, 0.004264, -0.001401, 0.010898, -0.011880,
                   0.004264, -0.011880, 0.025182, 0.001979, -0.004488, 0.005020, 0.006781, -0.021515, 0.044350,
                   0.010276, -0.011928, -0.011928, 0.094119, 0.005441, -0.054641, -0.016451, 0.046704, 0.001979,
                   0.006781, -0.004488, -0.021515, 0.005020, 0.044350, 0.007491, 0.010322, 0.010322, 0.080979,
                   0.005441, -0.016451, -0.054641, 0.046704, 0.032133, -0.025336, -0.025336, 0.054367]
    iiii = np.kron(identity, np.kron(identity, np.kron(identity, identity)))
    xiii = np.kron(pauli_x, np.kron(identity, np.kron(identity, identity)))
    iziz = np.kron(identity, np.kron(pauli_z, np.kron(identity, pauli_z)))
    xzii = np.kron(pauli_x, np.kron(pauli_z, np.kron(identity, identity)))
    iiiz = np.kron(identity, np.kron(identity, np.kron(identity, pauli_z)))
    iizz = np.kron(identity, np.kron(identity, np.kron(pauli_z, pauli_z)))
    ziii = np.kron(pauli_z, np.kron(identity, np.kron(identity, identity)))
    iixi = np.kron(identity, np.kron(identity, np.kron(pauli_x, identity)))
    zzii = np.kron(pauli_z, np.kron(pauli_z, np.kron(identity, identity)))
    iizi = np.kron(identity, np.kron(identity, np.kron(pauli_z, identity)))
    iixz = np.kron(identity, np.kron(identity, np.kron(pauli_x, pauli_z)))
    izzz = np.kron(identity, np.kron(pauli_z, np.kron(pauli_z, pauli_z)))
    izzi = np.kron(identity, np.kron(pauli_z, np.kron(pauli_z, identity)))
    ziiz = np.kron(pauli_z, np.kron(identity, np.kron(identity, pauli_z)))
    zziz = np.kron(pauli_z, np.kron(pauli_z, np.kron(identity, pauli_z)))
    zizi = np.kron(pauli_z, np.kron(identity, np.kron(pauli_z, identity)))
    xiiz = np.kron(pauli_x, np.kron(identity, np.kron(identity, pauli_z)))
    zzzi = np.kron(pauli_z, np.kron(pauli_z, np.kron(pauli_z, identity)))
    xizi = np.kron(pauli_x, np.kron(identity, np.kron(pauli_z, identity)))
    izii = np.kron(identity, np.kron(pauli_z, np.kron(identity, identity)))
    xizz = np.kron(pauli_x, np.kron(identity, np.kron(pauli_z, pauli_z)))
    xziz = np.kron(pauli_x, np.kron(pauli_z, np.kron(identity, pauli_z)))
    xzzi = np.kron(pauli_x, np.kron(pauli_z, np.kron(pauli_z, identity)))
    xzzz = np.kron(pauli_x, np.kron(pauli_z, np.kron(pauli_z, pauli_z)))
    zizz = np.kron(pauli_z, np.kron(identity, np.kron(pauli_z, pauli_z)))
    zzzz = np.kron(pauli_z, np.kron(pauli_z, np.kron(pauli_z, pauli_z)))

    ixix = np.kron(identity, np.kron(pauli_x, np.kron(identity, pauli_x)))
    ixzx = np.kron(identity, np.kron(pauli_x, np.kron(pauli_z, pauli_x)))
    zxix = np.kron(pauli_z, np.kron(pauli_x, np.kron(identity, pauli_x)))
    zxzx = np.kron(pauli_z, np.kron(pauli_x, np.kron(pauli_z, pauli_x)))
    xxix = np.kron(pauli_x, np.kron(pauli_x, np.kron(identity, pauli_x)))
    xxzx = np.kron(pauli_x, np.kron(pauli_x, np.kron(pauli_z, pauli_x)))
    yyix = np.kron(pauli_y, np.kron(pauli_y, np.kron(identity, pauli_x)))
    yyzx = np.kron(pauli_y, np.kron(pauli_y, np.kron(pauli_z, pauli_x)))
    izxi = np.kron(identity, np.kron(pauli_z, np.kron(pauli_x, identity)))
    izxz = np.kron(identity, np.kron(pauli_z, np.kron(pauli_x, pauli_z)))
    zixi = np.kron(pauli_z, np.kron(identity, np.kron(pauli_x, identity)))
    zixz = np.kron(pauli_z, np.kron(identity, np.kron(pauli_x, pauli_z)))
    zzxi = np.kron(pauli_z, np.kron(pauli_z, np.kron(pauli_x, identity)))
    zzxz = np.kron(pauli_z, np.kron(pauli_z, np.kron(pauli_x, pauli_z)))
    xixi = np.kron(pauli_x, np.kron(identity, np.kron(pauli_x, identity)))
    xixz = np.kron(pauli_x, np.kron(identity, np.kron(pauli_x, pauli_z)))
    xzxi = np.kron(pauli_x, np.kron(pauli_z, np.kron(pauli_x, identity)))
    xzxz = np.kron(pauli_x, np.kron(pauli_z, np.kron(pauli_x, pauli_z)))
    ixxx = np.kron(identity, np.kron(pauli_x, np.kron(pauli_x, pauli_x)))
    ixyy = np.kron(identity, np.kron(pauli_x, np.kron(pauli_y, pauli_y)))
    zxxx = np.kron(pauli_z, np.kron(pauli_x, np.kron(pauli_x, pauli_x)))
    zxyy = np.kron(pauli_z, np.kron(pauli_x, np.kron(pauli_y, pauli_y)))
    xxxx = np.kron(pauli_x, np.kron(pauli_x, np.kron(pauli_x, pauli_x)))
    xxyy = np.kron(pauli_x, np.kron(pauli_x, np.kron(pauli_y, pauli_y)))
    yyxx = np.kron(pauli_y, np.kron(pauli_y, np.kron(pauli_x, pauli_x)))
    yyyy = np.kron(pauli_y, np.kron(pauli_y, np.kron(pauli_y, pauli_y)))

    hamiltonian = coefficient[0] * iiii + coefficient[1] * izii + coefficient[2] * ziii + coefficient[3] * zzii + \
        coefficient[4] * xiii + coefficient[5] * xzii + coefficient[6] * iiiz + coefficient[7] * iizi + \
        coefficient[8] * iizz + coefficient[9] * iixi + coefficient[10] * iixz + coefficient[11] * iziz + \
        coefficient[12] * izzi + coefficient[13] * izzz + coefficient[14] * ziiz + coefficient[15] * zizi + \
        coefficient[16] * zizz + coefficient[17] * zziz + coefficient[18] * zzzi + coefficient[19] * zzzz + \
        coefficient[20] * xiiz + coefficient[21] * xizi + coefficient[22] * xizz + coefficient[23] * xziz + \
        coefficient[24] * xzzi + coefficient[25] * xzzz + coefficient[26] * ixix + coefficient[27] * ixzx + \
        coefficient[28] * zxix + coefficient[29] * zxzx + coefficient[30] * xxix + coefficient[31] * xxzx + \
        coefficient[32] * yyix + coefficient[33] * yyzx + coefficient[34] * izxi + coefficient[35] * izxz + \
        coefficient[36] * zixi + coefficient[37] * zixz + coefficient[38] * zzxi + coefficient[39] * zzxz + \
        coefficient[40] * xixi + coefficient[41] * xixz + coefficient[42] * xzxi + coefficient[43] * xzxz + \
        coefficient[44] * ixxx + coefficient[45] * ixyy + coefficient[46] * zxxx + coefficient[47] * zxyy + \
        coefficient[48] * xxxx + coefficient[49] * xxyy + coefficient[50] * yyxx + coefficient[51] * yyyy
    return hamiltonian


def hydroxide_hamiltonian():
    # OH at an inter-atomic distance of 0.964 angstrom, sto-3g basis
    i = [[1, 0], [0, 1]]
    x = [[0, 1], [1, 0]]
    y = [[0, -1j], [1j, 0]]
    z = [[1, 0], [0, -1]]
    coefficient = [-69.450312, 1.440827, 0.036733, -0.036733, 1.440827, -0.036733, 0.036733, 1.078773, 1.078773,
                   1.097665, 1.097665, 1.097665, 1.097665, 0.188447, -0.001082, -0.001082, 0.001082, -0.001082,
                   0.035778, 0.035778, 0.035778, 0.035778, 0.037926, 0.037926, 0.037926, 0.037926, 0.037926,
                   0.037926, 0.037926, 0.037926, 0.133454, 0.169232, -0.013167, -0.013167, -0.011614, -0.011614,
                   0.011614, -0.011614, -0.011614, -0.011614, 0.011614, -0.011614, 0.152838, 0.006517, -0.006517,
                   0.190764, 0.018131, -0.018131, 0.152838, 0.006517, -0.006517, 0.190764, 0.018131, -0.018131,
                   0.169232, -0.013167, 0.013167, 0.011614, -0.011614, 0.011614, 0.011614, 0.011614, -0.011614,
                   0.011614, 0.011614, 0.133454, 0.190764, -0.018131, 0.018131, 0.152838, -0.006517, 0.006517,
                   0.190764, -0.018131, 0.018131, 0.152838, -0.006517, 0.006517, 0.179377, 0.012408, 0.012408,
                   0.012408, 0.012408, 0.012408, 0.012408, 0.012408, 0.012408, 0.159809, 0.172217, 0.159809,
                   0.172217, 0.172217, 0.159809, 0.172217, 0.159809, 0.220040, 0.011861, 0.011861, 0.011861,
                   0.011861, 0.184456, 0.196318, 0.196318, 0.184456, 0.220040]
    operator = []
    iiiiiiii = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(iiiiiiii)
    iiiiiizi = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(iiiiiizi)
    iiiiizii = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(i, i)))))))
    operator.append(iiiiizii)
    iiiixzxi = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(x, np.kron(z, np.kron(x, i)))))))
    operator.append(iiiixzxi)
    iiiiyzyi = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(y, np.kron(z, np.kron(y, i)))))))
    operator.append(iiiiyzyi)
    iiiiziii = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(iiiiziii)
    iiiizizi = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, i)))))))
    operator.append(iiiizizi)
    iiiizzii = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(iiiizzii)
    iiiizzzi = np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(z, np.kron(z, i)))))))
    operator.append(iiiizzzi)
    iiiziziz = np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(i, z)))))))
    operator.append(iiiziziz)
    iiizizzz = np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(iiizizzz)
    iiizxzxz = np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(x, np.kron(z, np.kron(x, z)))))))
    operator.append(iiizxzxz)
    iiizyzyz = np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(y, np.kron(z, np.kron(y, z)))))))
    operator.append(iiizyzyz)
    iiizzizz = np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(z, np.kron(i, np.kron(z, z)))))))
    operator.append(iiizzizz)
    iiizzzzz = np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(z, z)))))))
    operator.append(iiizzzzz)
    iixixzii = np.kron(i, np.kron(i, np.kron(x, np.kron(i, np.kron(x, np.kron(z, np.kron(i, i)))))))
    operator.append(iixixzii)
    iixzizxz = np.kron(i, np.kron(i, np.kron(x, np.kron(z, np.kron(i, np.kron(z, np.kron(x, z)))))))
    operator.append(iixzizxz)
    iiyiyzii = np.kron(i, np.kron(i, np.kron(y, np.kron(i, np.kron(y, np.kron(z, np.kron(i, i)))))))
    operator.append(iiyiyzii)
    iiyzizyz = np.kron(i, np.kron(i, np.kron(y, np.kron(z, np.kron(i, np.kron(z, np.kron(y, z)))))))
    operator.append(iiyzizyz)
    iiziiiii = np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(iiziiiii)
    iiziiizi = np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(iiziiizi)
    iiziziii = np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(iiziziii)
    iizizzii = np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(iizizzii)
    iizzizzz = np.kron(i, np.kron(i, np.kron(z, np.kron(z, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(iizzizzz)
    ixiiiiii = np.kron(i, np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(ixiiiiii)
    ixiziiii = np.kron(i, np.kron(x, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(ixiziiii)
    ixxiiixi = np.kron(i, np.kron(x, np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(x, i)))))))
    operator.append(ixxiiixi)
    ixxixiii = np.kron(i, np.kron(x, np.kron(x, np.kron(i, np.kron(x, np.kron(i, np.kron(i, i)))))))
    operator.append(ixxixiii)
    ixyiiiyi = np.kron(i, np.kron(x, np.kron(y, np.kron(i, np.kron(i, np.kron(i, np.kron(y, i)))))))
    operator.append(ixyiiiyi)
    ixyiyiii = np.kron(i, np.kron(x, np.kron(y, np.kron(i, np.kron(y, np.kron(i, np.kron(i, i)))))))
    operator.append(ixyiyiii)
    ixziiiii = np.kron(i, np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(ixziiiii)
    ixziiizi = np.kron(i, np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(ixziiizi)
    ixziziii = np.kron(i, np.kron(x, np.kron(z, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(ixziziii)
    ixzizzii = np.kron(i, np.kron(x, np.kron(z, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(ixzizzii)
    ixzzizzz = np.kron(i, np.kron(x, np.kron(z, np.kron(z, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(ixzzizzz)
    iziiiiii = np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(iziiiiii)
    iziziiii = np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(iziziiii)
    izxziixi = np.kron(i, np.kron(z, np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(x, i)))))))
    operator.append(izxziixi)
    izxzxiii = np.kron(i, np.kron(z, np.kron(x, np.kron(z, np.kron(x, np.kron(i, np.kron(i, i)))))))
    operator.append(izxzxiii)
    izyziiyi = np.kron(i, np.kron(z, np.kron(y, np.kron(z, np.kron(i, np.kron(i, np.kron(y, i)))))))
    operator.append(izyziiyi)
    izyzyiii = np.kron(i, np.kron(z, np.kron(y, np.kron(z, np.kron(y, np.kron(i, np.kron(i, i)))))))
    operator.append(izyzyiii)
    izziizzz = np.kron(i, np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(izziizzz)
    izzziiii = np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(izzziiii)
    izzziizi = np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(izzziizi)
    izzzziii = np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(izzzziii)
    izzzzzii = np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(izzzzzii)
    xiiixzii = np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(x, np.kron(z, np.kron(i, i)))))))
    operator.append(xiiixzii)
    xiizizxz = np.kron(x, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(x, z)))))))
    operator.append(xiizizxz)
    xxiziixi = np.kron(x, np.kron(x, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(x, i)))))))
    operator.append(xxiziixi)
    xxizxiii = np.kron(x, np.kron(x, np.kron(i, np.kron(z, np.kron(x, np.kron(i, np.kron(i, i)))))))
    operator.append(xxizxiii)
    xxxiiiii = np.kron(x, np.kron(x, np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(xxxiiiii)
    xxxziiii = np.kron(x, np.kron(x, np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(xxxziiii)
    xyyiiiii = np.kron(x, np.kron(y, np.kron(y, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(xyyiiiii)
    xyyiiizi = np.kron(x, np.kron(y, np.kron(y, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(xyyiiizi)
    xyyiziii = np.kron(x, np.kron(y, np.kron(y, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(xyyiziii)
    xyyizzii = np.kron(x, np.kron(y, np.kron(y, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(xyyizzii)
    xyyzizzz = np.kron(x, np.kron(y, np.kron(y, np.kron(z, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(xyyzizzz)
    xyziyzii = np.kron(x, np.kron(y, np.kron(z, np.kron(i, np.kron(y, np.kron(z, np.kron(i, i)))))))
    operator.append(xyziyzii)
    xyzzizyz = np.kron(x, np.kron(y, np.kron(z, np.kron(z, np.kron(i, np.kron(z, np.kron(y, z)))))))
    operator.append(xyzzizyz)
    xziiiixi = np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(x, i)))))))
    operator.append(xziiiixi)
    xziixiii = np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(x, np.kron(i, np.kron(i, i)))))))
    operator.append(xziixiii)
    xzxiiiii = np.kron(x, np.kron(z, np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(xzxiiiii)
    xzxziiii = np.kron(x, np.kron(z, np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(xzxziiii)
    yiiiyzii = np.kron(y, np.kron(i, np.kron(i, np.kron(i, np.kron(y, np.kron(z, np.kron(i, i)))))))
    operator.append(yiiiyzii)
    yiizizyz = np.kron(y, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(y, z)))))))
    operator.append(yiizizyz)
    yxiziiyi = np.kron(y, np.kron(x, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(y, i)))))))
    operator.append(yxiziiyi)
    yxizyiii = np.kron(y, np.kron(x, np.kron(i, np.kron(z, np.kron(y, np.kron(i, np.kron(i, i)))))))
    operator.append(yxizyiii)
    yxyiiiii = np.kron(y, np.kron(x, np.kron(y, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(yxyiiiii)
    yxyziiii = np.kron(y, np.kron(x, np.kron(y, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(yxyziiii)
    yyxiiiii = np.kron(y, np.kron(y, np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(yyxiiiii)
    yyxiiizi = np.kron(y, np.kron(y, np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(yyxiiizi)
    yyxiziii = np.kron(y, np.kron(y, np.kron(x, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(yyxiziii)
    yyxizzii = np.kron(y, np.kron(y, np.kron(x, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(yyxizzii)
    yyxzizzz = np.kron(y, np.kron(y, np.kron(x, np.kron(z, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(yyxzizzz)
    yyzixzii = np.kron(y, np.kron(y, np.kron(z, np.kron(i, np.kron(x, np.kron(z, np.kron(i, i)))))))
    operator.append(yyzixzii)
    yyzzizxz = np.kron(y, np.kron(y, np.kron(z, np.kron(z, np.kron(i, np.kron(z, np.kron(x, z)))))))
    operator.append(yyzzizxz)
    yziiiiyi = np.kron(y, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(y, i)))))))
    operator.append(yziiiiyi)
    yziiyiii = np.kron(y, np.kron(z, np.kron(i, np.kron(i, np.kron(y, np.kron(i, np.kron(i, i)))))))
    operator.append(yziiyiii)
    yzyiiiii = np.kron(y, np.kron(z, np.kron(y, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(yzyiiiii)
    yzyziiii = np.kron(y, np.kron(z, np.kron(y, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(yzyziiii)
    ziiiiiii = np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(ziiiiiii)
    ziiiiizi = np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(ziiiiizi)
    ziiiziii = np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(ziiiziii)
    ziiizzii = np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(ziiizzii)
    ziizizzz = np.kron(z, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(ziizizzz)
    ziziiiii = np.kron(z, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(ziziiiii)
    zizziiii = np.kron(z, np.kron(i, np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(zizziiii)
    zxiiizzz = np.kron(z, np.kron(x, np.kron(i, np.kron(i, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(zxiiizzz)
    zxiziiii = np.kron(z, np.kron(x, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(zxiziiii)
    zxiziizi = np.kron(z, np.kron(x, np.kron(i, np.kron(z, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(zxiziizi)
    zxizziii = np.kron(z, np.kron(x, np.kron(i, np.kron(z, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(zxizziii)
    zxizzzii = np.kron(z, np.kron(x, np.kron(i, np.kron(z, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(zxizzzii)
    zxziiiii = np.kron(z, np.kron(x, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(zxziiiii)
    zxzziiii = np.kron(z, np.kron(x, np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(zxzziiii)
    zyxiyzii = np.kron(z, np.kron(y, np.kron(x, np.kron(i, np.kron(y, np.kron(z, np.kron(i, i)))))))
    operator.append(zyxiyzii)
    zyxzizyz = np.kron(z, np.kron(y, np.kron(x, np.kron(z, np.kron(i, np.kron(z, np.kron(y, z)))))))
    operator.append(zyxzizyz)
    zyyixzii = np.kron(z, np.kron(y, np.kron(y, np.kron(i, np.kron(x, np.kron(z, np.kron(i, i)))))))
    operator.append(zyyixzii)
    zyyzizxz = np.kron(z, np.kron(y, np.kron(y, np.kron(z, np.kron(i, np.kron(z, np.kron(x, z)))))))
    operator.append(zyyzizxz)
    zziiiiii = np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(zziiiiii)
    zziiiizi = np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, np.kron(z, i)))))))
    operator.append(zziiiizi)
    zziiziii = np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(z, np.kron(i, np.kron(i, i)))))))
    operator.append(zziiziii)
    zziizzii = np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(z, np.kron(z, np.kron(i, i)))))))
    operator.append(zziizzii)
    zzizizzz = np.kron(z, np.kron(z, np.kron(i, np.kron(z, np.kron(i, np.kron(z, np.kron(z, z)))))))
    operator.append(zzizizzz)
    zzziiiii = np.kron(z, np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(zzziiiii)
    zzzziiii = np.kron(z, np.kron(z, np.kron(z, np.kron(z, np.kron(i, np.kron(i, np.kron(i, i)))))))
    operator.append(zzzziiii)

    hamiltonian = np.zeros((256, 256)) + 1j * np.zeros((256, 256))
    for j in range(len(coefficient)):
        hamiltonian += coefficient[j] * operator[j]
    return hamiltonian


def lithium_hydride_hamiltonian():
    # LiH at bond length 1.595 angstrom, sto-3g basis
    identity = [[1, 0], [0, 1]]
    pauli_x = [[0, 1], [1, 0]]
    pauli_y = [[0, -1j], [1j, 0]]
    pauli_z = [[1, 0], [0, -1]]
    coefficient = [-7.508666, -0.013941, 0.013941, 0.122001, -0.012103, 0.003241, 0.052733, 0.001838, -0.001838,
                   0.156354, 0.156354, -0.014942, 0.012103, 0.012103, 0.003241, 0.055974, 0.055974, 0.052733,
                   0.013941, -0.013941, -0.014942, 0.012103, 0.003241, 0.003241, 0.001838, 0.001838, 0.084497]
    iiii = np.kron(identity, np.kron(identity, np.kron(identity, identity)))
    ixiz = np.kron(identity, np.kron(pauli_x, np.kron(identity, pauli_z)))
    iziz = np.kron(identity, np.kron(pauli_z, np.kron(identity, pauli_z)))
    xxxz = np.kron(pauli_x, np.kron(pauli_x, np.kron(pauli_x, pauli_z)))
    xzxz = np.kron(pauli_x, np.kron(pauli_z, np.kron(pauli_x, pauli_z)))
    yyxi = np.kron(pauli_y, np.kron(pauli_y, np.kron(pauli_x, identity)))
    ziii = np.kron(pauli_z, np.kron(identity, np.kron(identity, identity)))
    zxiz = np.kron(pauli_z, np.kron(pauli_x, np.kron(identity, pauli_z)))
    zzii = np.kron(pauli_z, np.kron(pauli_z, np.kron(identity, identity)))
    iizi = np.kron(identity, np.kron(identity, np.kron(pauli_z, identity)))
    ixzi = np.kron(identity, np.kron(pauli_x, np.kron(pauli_z, identity)))
    izzz = np.kron(identity, np.kron(pauli_z, np.kron(pauli_z, pauli_z)))
    xyyi = np.kron(pauli_x, np.kron(pauli_y, np.kron(pauli_y, identity)))
    yxyi = np.kron(pauli_y, np.kron(pauli_x, np.kron(pauli_y, identity)))
    yzyi = np.kron(pauli_y, np.kron(pauli_z, np.kron(pauli_y, identity)))
    zizi = np.kron(pauli_z, np.kron(identity, np.kron(pauli_z, identity)))
    zxzi = np.kron(pauli_z, np.kron(pauli_x, np.kron(pauli_z, identity)))
    zzzi = np.kron(pauli_z, np.kron(pauli_z, np.kron(pauli_z, identity)))
    ixii = np.kron(identity, np.kron(pauli_x, np.kron(identity, identity)))
    izii = np.kron(identity, np.kron(pauli_z, np.kron(identity, identity)))
    xxxi = np.kron(pauli_x, np.kron(pauli_x, np.kron(pauli_x, identity)))
    xzxi = np.kron(pauli_x, np.kron(pauli_z, np.kron(pauli_x, identity)))
    yxyz = np.kron(pauli_y, np.kron(pauli_x, np.kron(pauli_y, pauli_z)))
    yzyz = np.kron(pauli_y, np.kron(pauli_z, np.kron(pauli_y, pauli_z)))
    zizz = np.kron(pauli_z, np.kron(identity, np.kron(pauli_z, pauli_z)))
    zxzz = np.kron(pauli_z, np.kron(pauli_x, np.kron(pauli_z, pauli_z)))
    zzzz = np.kron(pauli_z, np.kron(pauli_z, np.kron(pauli_z, pauli_z)))

    hamiltonian = coefficient[0] * iiii + coefficient[1] * ixiz + coefficient[2] * iziz + coefficient[3] * xxxz + \
        coefficient[4] * xzxz + coefficient[5] * yyxi + coefficient[6] * ziii + coefficient[7] * zxiz + \
        coefficient[8] * zzii + coefficient[9] * iizi + coefficient[10] * ixzi + coefficient[11] * izzz + \
        coefficient[12] * xyyi + coefficient[13] * yxyi + coefficient[14] * yzyi + coefficient[15] * zizi + \
        coefficient[16] * zxzi + coefficient[17] * zzzi + coefficient[18] * ixii + coefficient[19] * izii + \
        coefficient[20] * xxxi + coefficient[21] * xzxi + coefficient[22] * yxyz + coefficient[23] * yzyz + \
        coefficient[24] * zizz + coefficient[25] * zxzz + coefficient[26] * zzzz
    return hamiltonian.real


def molecular_hamiltonian_loader(mol_name):
    wb = load_workbook(f'/home/dksrhkd/vqe_bayesian/hamiltonians/{mol_name}_hamiltonian.xlsx')
    ws = wb['Sheet']
    ws_bondlength = wb['bondlength']
    mat_dim = ws['A1'].value
    
    hamiltonian = []
    for i in range(2, mat_dim+2):
        hamiltonian.append(
            real_vec_to_ket_vec([ws.cell(row=i, column=j+1).value for j in range(2 * mat_dim)])
            )
    return hamiltonian


def tetrahydrogen_hamiltonian():
    pauli_op = ['IIIIIIII', 'IIIIIIIZ', 'IIIIIIZI', 'IIIIIIZZ', 'IIIIIYYI', 'IIIIIYYZ', 'IIIIIXXI', 'IIIIIXXZ',
                'IIIIYZYI', 'IIIIYZYZ', 'IIIIXZXI', 'IIIIXZXZ', 'IIIIIZII', 'IIIIIZIZ', 'IIIIYYII', 'IIIIYYIZ',
                'IIIIXXII', 'IIIIXXIZ', 'IIIIZIII', 'IIIIZIIZ', 'IIIZIIII', 'IIIZIIIZ', 'IIYYIIII', 'IIYYIIIZ',
                'IIXXIIII', 'IIXXIIIZ', 'IYZYIIII', 'IYZYIIIZ', 'IXZXIIII', 'IXZXIIIZ', 'YZZYIIII', 'YZZYIIIZ',
                'XZZXIIII', 'XZZXIIIZ', 'IIZIIIII', 'IIZIIIIZ', 'IYYIIIII', 'IYYIIIIZ', 'IXXIIIII', 'IXXIIIIZ',
                'YZYIIIII', 'YZYIIIIZ', 'XZXIIIII', 'XZXIIIIZ', 'IZIIIIII', 'IZIIIIIZ', 'YYIIIIII', 'YYIIIIIZ',
                'XXIIIIII', 'XXIIIIIZ', 'ZIIIIIII', 'ZIIIIIIZ', 'IIIIIYZY', 'IIIIIYIY', 'IIIIIXZX', 'IIIIIXIX',
                'IIIIYZZY', 'IIIIYZIY', 'IIIIXZZX', 'IIIIXZIX', 'IIIIIIYY', 'IIIIIZYY', 'IIIIIIXX', 'IIIIIZXX',
                'IIIIYYYY', 'IIIIXXYY', 'IIIIYXXY', 'IIIIXYYX', 'IIIIYYXX', 'IIIIXXXX', 'IIIIZIYY', 'IIIIZIXX',
                'IIIZIIYY', 'IIIZIIXX', 'IIYYIIYY', 'IIXXIIYY', 'IIYYIIXX', 'IIXXIIXX', 'IYZYIIYY', 'IXZXIIYY',
                'IYZYIIXX', 'IXZXIIXX', 'YZZYIIYY', 'XZZXIIYY', 'YZZYIIXX', 'XZZXIIXX', 'IIZIIIYY', 'IIZIIIXX',
                'IYYIIIYY', 'IXXIIIYY', 'IYYIIIXX', 'IXXIIIXX', 'YZYIIIYY', 'XZXIIIYY', 'YZYIIIXX', 'XZXIIIXX',
                'IZIIIIYY', 'IZIIIIXX', 'YYIIIIYY', 'XXIIIIYY', 'YYIIIIXX', 'XXIIIIXX', 'ZIIIIIYY', 'ZIIIIIXX',
                'IIIIYIZY', 'IIIIXIZX', 'IIIIZYZY', 'IIIIZXZX', 'IIIZIYZY', 'IIIZIXZX', 'IIYYIYZY', 'IIXXIYZY',
                'IIYYIXZX', 'IIXXIXZX', 'IYZYIYZY', 'IXZXIYZY', 'IYZYIXZX', 'IXZXIXZX', 'YZZYIYZY', 'XZZXIYZY',
                'YZZYIXZX', 'XZZXIXZX', 'IIZIIYZY', 'IIZIIXZX', 'IYYIIYZY', 'IXXIIYZY', 'IYYIIXZX', 'IXXIIXZX',
                'YZYIIYZY', 'XZXIIYZY', 'YZYIIXZX', 'XZXIIXZX', 'IZIIIYZY', 'IZIIIXZX', 'YYIIIYZY', 'XXIIIYZY',
                'YYIIIXZX', 'XXIIIXZX', 'ZIIIIYZY', 'ZIIIIXZX', 'IIIZYZZY', 'IIIZXZZX', 'IIYYYZZY', 'IIXXYZZY',
                'IIYYXZZX', 'IIXXXZZX', 'IYZYYZZY', 'IXZXYZZY', 'IYZYXZZX', 'IXZXXZZX', 'YZZYYZZY', 'XZZXYZZY',
                'YZZYXZZX', 'XZZXXZZX', 'IIZIYZZY', 'IIZIXZZX', 'IYYIYZZY', 'IXXIYZZY', 'IYYIXZZX', 'IXXIXZZX',
                'YZYIYZZY', 'XZXIYZZY', 'YZYIXZZX', 'XZXIXZZX', 'IZIIYZZY', 'IZIIXZZX', 'YYIIYZZY', 'XXIIYZZY',
                'YYIIXZZX', 'XXIIXZZX', 'ZIIIYZZY', 'ZIIIXZZX', 'IIIIIZZI', 'IIIIYYZI', 'IIIIXXZI', 'IIIIZIZI',
                'IIIZIIZI', 'IIYYIIZI', 'IIXXIIZI', 'IYZYIIZI', 'IXZXIIZI', 'YZZYIIZI', 'XZZXIIZI', 'IIZIIIZI',
                'IYYIIIZI', 'IXXIIIZI', 'YZYIIIZI', 'XZXIIIZI', 'IZIIIIZI', 'YYIIIIZI', 'XXIIIIZI', 'ZIIIIIZI',
                'IIIIYIYI', 'IIIIXIXI', 'IIIIZYYI', 'IIIIZXXI', 'IIIZIYYI', 'IIIZIXXI', 'IIYYIYYI', 'IIXXIYYI',
                'IIYYIXXI', 'IIXXIXXI', 'IYZYIYYI', 'IXZXIYYI', 'IYZYIXXI', 'IXZXIXXI', 'YZZYIYYI', 'XZZXIYYI',
                'YZZYIXXI', 'XZZXIXXI', 'IIZIIYYI', 'IIZIIXXI', 'IYYIIYYI', 'IXXIIYYI', 'IYYIIXXI', 'IXXIIXXI',
                'YZYIIYYI', 'XZXIIYYI', 'YZYIIXXI', 'XZXIIXXI', 'IZIIIYYI', 'IZIIIXXI', 'YYIIIYYI', 'XXIIIYYI',
                'YYIIIXXI', 'XXIIIXXI', 'ZIIIIYYI', 'ZIIIIXXI', 'IIIZYZYI', 'IIIZXZXI', 'IIYYYZYI', 'IIXXYZYI',
                'IIYYXZXI', 'IIXXXZXI', 'IYZYYZYI', 'IXZXYZYI', 'IYZYXZXI', 'IXZXXZXI', 'YZZYYZYI', 'XZZXYZYI',
                'YZZYXZXI', 'XZZXXZXI', 'IIZIYZYI', 'IIZIXZXI', 'IYYIYZYI', 'IXXIYZYI', 'IYYIXZXI', 'IXXIXZXI',
                'YZYIYZYI', 'XZXIYZYI', 'YZYIXZXI', 'XZXIXZXI', 'IZIIYZYI', 'IZIIXZXI', 'YYIIYZYI', 'XXIIYZYI',
                'YYIIXZXI', 'XXIIXZXI', 'ZIIIYZYI', 'ZIIIXZXI', 'IIIIZZII', 'IIIZIZII', 'IIYYIZII', 'IIXXIZII',
                'IYZYIZII', 'IXZXIZII', 'YZZYIZII', 'XZZXIZII', 'IIZIIZII', 'IYYIIZII', 'IXXIIZII', 'YZYIIZII',
                'XZXIIZII', 'IZIIIZII', 'YYIIIZII', 'XXIIIZII', 'ZIIIIZII', 'IIIZYYII', 'IIIZXXII', 'IIYYYYII',
                'IIXXYYII', 'IIYYXXII', 'IIXXXXII', 'IYZYYYII', 'IXZXYYII', 'IYZYXXII', 'IXZXXXII', 'YZZYYYII',
                'XZZXYYII', 'YZZYXXII', 'XZZXXXII', 'IIZIYYII', 'IIZIXXII', 'IYYIYYII', 'IXXIYYII', 'IYYIXXII',
                'IXXIXXII', 'YZYIYYII', 'XZXIYYII', 'YZYIXXII', 'XZXIXXII', 'IZIIYYII', 'IZIIXXII', 'YYIIYYII',
                'XXIIYYII', 'YYIIXXII', 'XXIIXXII', 'ZIIIYYII', 'ZIIIXXII', 'IIIZZIII', 'IIYYZIII', 'IIXXZIII',
                'IYZYZIII', 'IXZXZIII', 'YZZYZIII', 'XZZXZIII', 'IIZIZIII', 'IYYIZIII', 'IXXIZIII', 'YZYIZIII',
                'XZXIZIII', 'IZIIZIII', 'YYIIZIII', 'XXIIZIII', 'ZIIIZIII', 'IIZZIIII', 'IYYZIIII', 'IXXZIIII',
                'YZYZIIII', 'XZXZIIII', 'IZIZIIII', 'YYIZIIII', 'XXIZIIII', 'ZIIZIIII', 'IYIYIIII', 'IXIXIIII',
                'YZIYIIII', 'XZIXIIII', 'IZYYIIII', 'IZXXIIII', 'YYYYIIII', 'XXYYIIII', 'YXXYIIII', 'XYYXIIII',
                'YYXXIIII', 'XXXXIIII', 'ZIYYIIII', 'ZIXXIIII', 'YIZYIIII', 'XIZXIIII', 'ZYZYIIII', 'ZXZXIIII',
                'IZZIIIII', 'YYZIIIII', 'XXZIIIII', 'ZIZIIIII', 'YIYIIIII', 'XIXIIIII', 'ZYYIIIII', 'ZXXIIIII', 'ZZIIIIII']
    coefficients = [-3.07556259e+00+0.j,  2.96508529e-01+0.j,  1.01851186e-03+0.j,
                  1.04325857e-01+0.j, -2.56999547e-04+0.j,  1.09426513e-04+0.j,
                 -2.56999547e-04+0.j,  1.09426513e-04+0.j,  1.46451969e-02+0.j,
                 -2.90301180e-03+0.j,  1.46451969e-02+0.j, -2.90301180e-03+0.j,
                 -9.76642938e-02+0.j,  1.12146465e-01+0.j, -4.59237438e-03+0.j,
                  3.00188464e-03+0.j, -4.59237438e-03+0.j,  3.00188464e-03+0.j,
                 -5.09183719e-01+0.j,  1.31086083e-01+0.j,  2.96508529e-01+0.j,
                  1.56368883e-01+0.j, -8.42832203e-03+0.j,  1.16489361e-03+0.j,
                 -8.42832203e-03+0.j,  1.16489361e-03+0.j,  1.44117336e-02+0.j,
                 -2.22158473e-03+0.j,  1.44117336e-02+0.j, -2.22158473e-03+0.j,
                  5.05755915e-03+0.j, -2.73007435e-02+0.j,  5.05755915e-03+0.j,
                 -2.73007435e-02+0.j,  1.01851186e-03+0.j,  1.31805979e-01+0.j,
                 -2.56999547e-04+0.j,  8.73105584e-05+0.j, -2.56999547e-04+0.j,
                  8.73105584e-05+0.j,  1.46451969e-02+0.j, -6.11410662e-03+0.j,
                  1.46451969e-02+0.j, -6.11410662e-03+0.j, -9.76642938e-02+0.j,
                  1.43997521e-01+0.j, -4.59237438e-03+0.j,  8.70763439e-03+0.j,
                 -4.59237438e-03+0.j,  8.70763439e-03+0.j, -5.09183719e-01+0.j,
                  1.60476296e-01+0.j,  1.44117336e-02+0.j, -3.11711738e-03+0.j,
                  1.44117336e-02+0.j, -3.11711738e-03+0.j,  5.05755915e-03+0.j,
                 -2.82572718e-02+0.j,  5.05755915e-03+0.j, -2.82572718e-02+0.j,
                 -8.42832203e-03+0.j,  1.08282603e-03+0.j, -8.42832203e-03+0.j,
                  1.08282603e-03+0.j, -5.57687353e-04+0.j,  9.99728436e-05+0.j,
                 -6.57660197e-04+0.j, -6.57660197e-04+0.j,  9.99728436e-05+0.j,
                 -5.57687353e-04+0.j, -2.66326173e-03+0.j, -2.66326173e-03+0.j,
                  1.16489361e-03+0.j,  1.16489361e-03+0.j,  2.74801226e-02+0.j,
                  2.74801226e-02+0.j,  2.74801226e-02+0.j,  2.74801226e-02+0.j,
                  2.21159543e-05+0.j,  2.21159543e-05+0.j,  2.21159543e-05+0.j,
                  2.21159543e-05+0.j,  3.21109482e-03+0.j,  3.21109482e-03+0.j,
                  3.21109482e-03+0.j,  3.21109482e-03+0.j, -7.67454889e-03+0.j,
                 -7.67454889e-03+0.j, -1.91174773e-02+0.j, -1.91174773e-02+0.j,
                 -1.91174773e-02+0.j, -1.91174773e-02+0.j, -2.36086909e-02+0.j,
                 -2.36086909e-02+0.j, -2.36086909e-02+0.j, -2.36086909e-02+0.j,
                  9.73171461e-03+0.j,  9.73171461e-03+0.j, -1.96248444e-03+0.j,
                 -1.96248444e-03+0.j, -1.96248444e-03+0.j, -1.96248444e-03+0.j,
                 -6.23271163e-03+0.j, -6.23271163e-03+0.j, -1.83156317e-02+0.j,
                 -1.83156317e-02+0.j,  4.63044592e-03+0.j,  4.63044592e-03+0.j,
                 -2.22158473e-03+0.j, -2.22158473e-03+0.j,  2.21159543e-05+0.j,
                  2.21159543e-05+0.j,  2.21159543e-05+0.j,  2.21159543e-05+0.j,
                  3.18510563e-02+0.j,  3.18510563e-02+0.j,  3.18510563e-02+0.j,
                  3.18510563e-02+0.j, -5.70574975e-03+0.j, -5.70574975e-03+0.j,
                 -5.70574975e-03+0.j, -5.70574975e-03+0.j,  1.60003599e-02+0.j,
                  1.60003599e-02+0.j, -8.64888858e-03+0.j, -8.64888858e-03+0.j,
                 -8.64888858e-03+0.j, -8.64888858e-03+0.j, -2.06245729e-03+0.j,
                 -2.06245729e-03+0.j, -2.06245729e-03+0.j, -2.06245729e-03+0.j,
                 -2.33611054e-02+0.j, -2.33611054e-02+0.j, -9.45987944e-03+0.j,
                 -9.45987944e-03+0.j, -9.45987944e-03+0.j, -9.45987944e-03+0.j,
                  1.49805120e-02+0.j,  1.49805120e-02+0.j, -2.73007435e-02+0.j,
                 -2.73007435e-02+0.j,  3.21109482e-03+0.j,  3.21109482e-03+0.j,
                  3.21109482e-03+0.j,  3.21109482e-03+0.j, -5.70574975e-03+0.j,
                 -5.70574975e-03+0.j, -5.70574975e-03+0.j, -5.70574975e-03+0.j,
                  2.93902122e-02+0.j,  2.93902122e-02+0.j,  2.93902122e-02+0.j,
                  2.93902122e-02+0.j, -4.64858094e-03+0.j, -4.64858094e-03+0.j,
                 -1.40479709e-03+0.j, -1.40479709e-03+0.j, -1.40479709e-03+0.j,
                 -1.40479709e-03+0.j,  3.56944990e-03+0.j,  3.56944990e-03+0.j,
                  3.56944990e-03+0.j,  3.56944990e-03+0.j, -8.85575222e-03+0.j,
                 -8.85575222e-03+0.j, -1.03500661e-02+0.j, -1.03500661e-02+0.j,
                 -1.03500661e-02+0.j, -1.03500661e-02+0.j, -3.80927733e-02+0.j,
                 -3.80927733e-02+0.j,  9.88714543e-02+0.j,  1.02314522e-02+0.j,
                  1.02314522e-02+0.j,  1.16637999e-01+0.j,  1.31805979e-01+0.j,
                 -7.67454889e-03+0.j, -7.67454889e-03+0.j,  1.60003599e-02+0.j,
                  1.60003599e-02+0.j, -4.64858094e-03+0.j, -4.64858094e-03+0.j,
                  1.49106773e-01+0.j,  1.05160996e-03+0.j,  1.05160996e-03+0.j,
                  6.82115450e-03+0.j,  6.82115450e-03+0.j,  1.17828729e-01+0.j,
                 -9.02805713e-03+0.j, -9.02805713e-03+0.j,  1.45995994e-01+0.j,
                 -4.94744314e-03+0.j, -4.94744314e-03+0.j,  1.02461888e-03+0.j,
                  1.02461888e-03+0.j,  8.73105584e-05+0.j,  8.73105584e-05+0.j,
                 -1.91174773e-02+0.j, -1.91174773e-02+0.j, -1.91174773e-02+0.j,
                 -1.91174773e-02+0.j, -8.64888858e-03+0.j, -8.64888858e-03+0.j,
                 -8.64888858e-03+0.j, -8.64888858e-03+0.j, -1.40479709e-03+0.j,
                 -1.40479709e-03+0.j, -1.40479709e-03+0.j, -1.40479709e-03+0.j,
                  1.05160996e-03+0.j,  1.05160996e-03+0.j,  1.89572745e-02+0.j,
                  1.89572745e-02+0.j,  1.89572745e-02+0.j,  1.89572745e-02+0.j,
                  1.92595093e-02+0.j,  1.92595093e-02+0.j,  1.92595093e-02+0.j,
                  1.92595093e-02+0.j, -5.69052697e-04+0.j, -5.69052697e-04+0.j,
                  5.40162507e-03+0.j,  5.40162507e-03+0.j,  5.40162507e-03+0.j,
                  5.40162507e-03+0.j,  1.04971013e-03+0.j,  1.04971013e-03+0.j,
                 -6.11410662e-03+0.j, -6.11410662e-03+0.j, -2.36086909e-02+0.j,
                 -2.36086909e-02+0.j, -2.36086909e-02+0.j, -2.36086909e-02+0.j,
                 -2.06245729e-03+0.j, -2.06245729e-03+0.j, -2.06245729e-03+0.j,
                 -2.06245729e-03+0.j,  3.56944990e-03+0.j,  3.56944990e-03+0.j,
                  3.56944990e-03+0.j,  3.56944990e-03+0.j,  6.82115450e-03+0.j,
                  6.82115450e-03+0.j,  1.92595093e-02+0.j,  1.92595093e-02+0.j,
                  1.92595093e-02+0.j,  1.92595093e-02+0.j,  2.93579954e-02+0.j,
                  2.93579954e-02+0.j,  2.93579954e-02+0.j,  2.93579954e-02+0.j,
                 -1.03490682e-02+0.j, -1.03490682e-02+0.j, -2.50912507e-05+0.j,
                 -2.50912507e-05+0.j, -2.50912507e-05+0.j, -2.50912507e-05+0.j,
                 -1.54462197e-03+0.j, -1.54462197e-03+0.j,  1.21439890e-01+0.j,
                  1.43997521e-01+0.j,  9.73171461e-03+0.j,  9.73171461e-03+0.j,
                 -2.33611054e-02+0.j, -2.33611054e-02+0.j, -8.85575222e-03+0.j,
                 -8.85575222e-03+0.j,  1.17828729e-01+0.j, -5.69052697e-04+0.j,
                 -5.69052697e-04+0.j, -1.03490682e-02+0.j, -1.03490682e-02+0.j,
                  1.63303769e-01+0.j,  1.13674949e-02+0.j,  1.13674949e-02+0.j,
                  1.33284073e-01+0.j,  8.70763439e-03+0.j,  8.70763439e-03+0.j,
                 -1.96248444e-03+0.j, -1.96248444e-03+0.j, -1.96248444e-03+0.j,
                 -1.96248444e-03+0.j, -9.45987944e-03+0.j, -9.45987944e-03+0.j,
                 -9.45987944e-03+0.j, -9.45987944e-03+0.j, -1.03500661e-02+0.j,
                 -1.03500661e-02+0.j, -1.03500661e-02+0.j, -1.03500661e-02+0.j,
                 -9.02805713e-03+0.j, -9.02805713e-03+0.j,  5.40162507e-03+0.j,
                  5.40162507e-03+0.j,  5.40162507e-03+0.j,  5.40162507e-03+0.j,
                 -2.50912507e-05+0.j, -2.50912507e-05+0.j, -2.50912507e-05+0.j,
                 -2.50912507e-05+0.j,  1.13674949e-02+0.j,  1.13674949e-02+0.j,
                  1.18441835e-02+0.j,  1.18441835e-02+0.j,  1.18441835e-02+0.j,
                  1.18441835e-02+0.j,  6.13776677e-03+0.j,  6.13776677e-03+0.j,
                  1.60476296e-01+0.j, -6.23271163e-03+0.j, -6.23271163e-03+0.j,
                  1.49805120e-02+0.j,  1.49805120e-02+0.j, -3.80927733e-02+0.j,
                 -3.80927733e-02+0.j,  1.45995994e-01+0.j,  1.04971013e-03+0.j,
                  1.04971013e-03+0.j, -1.54462197e-03+0.j, -1.54462197e-03+0.j,
                  1.33284073e-01+0.j,  6.13776677e-03+0.j,  6.13776677e-03+0.j,
                  1.89632430e-01+0.j,  1.04325857e-01+0.j,  1.09426513e-04+0.j,
                  1.09426513e-04+0.j, -2.90301180e-03+0.j, -2.90301180e-03+0.j,
                  1.12146465e-01+0.j,  3.00188464e-03+0.j,  3.00188464e-03+0.j,
                  1.31086083e-01+0.j, -3.11711738e-03+0.j, -3.11711738e-03+0.j,
                 -2.82572718e-02+0.j, -2.82572718e-02+0.j,  1.08282603e-03+0.j,
                  1.08282603e-03+0.j, -5.57687353e-04+0.j,  9.99728436e-05+0.j,
                 -6.57660197e-04+0.j, -6.57660197e-04+0.j,  9.99728436e-05+0.j,
                 -5.57687353e-04+0.j, -2.66326173e-03+0.j, -2.66326173e-03+0.j,
                 -1.83156317e-02+0.j, -1.83156317e-02+0.j,  4.63044592e-03+0.j,
                  4.63044592e-03+0.j,  9.88714543e-02+0.j,  1.02314522e-02+0.j,
                  1.02314522e-02+0.j,  1.16637999e-01+0.j, -4.94744314e-03+0.j,
                 -4.94744314e-03+0.j,  1.02461888e-03+0.j,  1.02461888e-03+0.j,
                  1.21439890e-01+0.j]
    hamiltonian = np.zeros((2**8, 2**8)) * (1+1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(0, 8):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def triatomic_hydrogen_hamiltonian():
    pauli_op = ['IIIIII', 'IIIIIZ', 'IIIIZI', 'IIIIZZ', 'IIIYYI', 'IIIYYZ', 'IIIXXI', 'IIIXXZ',
                'IIIZII', 'IIIZIZ', 'IIZIII', 'IIZIIZ', 'IYYIII', 'IYYIIZ', 'IXXIII', 'IXXIIZ',
                'YZYIII', 'YZYIIZ', 'XZXIII', 'XZXIIZ', 'IZIIII', 'IZIIIZ', 'YYIIII', 'YYIIIZ',
                'XXIIII', 'XXIIIZ', 'ZIIIII', 'ZIIIIZ', 'IIIYZY', 'IIIYIY', 'IIIXZX', 'IIIXIX',
                'IIIIYY', 'IIIZYY', 'IIIIXX', 'IIIZXX', 'IIZIYY', 'IIZIXX', 'IYYIYY', 'IXXIYY',
                'IYYIXX', 'IXXIXX', 'YZYIYY', 'XZXIYY', 'YZYIXX', 'XZXIXX', 'IZIIYY', 'IZIIXX',
                'YYIIYY', 'XXIIYY', 'YYIIXX', 'XXIIXX', 'ZIIIYY', 'ZIIIXX', 'IIZYZY', 'IIZXZX',
                'IYYYZY', 'IXXYZY', 'IYYXZX', 'IXXXZX', 'YZYYZY', 'XZXYZY', 'YZYXZX', 'XZXXZX',
                'IZIYZY', 'IZIXZX', 'YYIYZY', 'XXIYZY', 'YYIXZX', 'XXIXZX', 'ZIIYZY', 'ZIIXZX',
                'IIIZZI', 'IIZIZI', 'IYYIZI', 'IXXIZI', 'YZYIZI', 'XZXIZI', 'IZIIZI', 'YYIIZI',
                'XXIIZI', 'ZIIIZI', 'IIZYYI', 'IIZXXI', 'IYYYYI', 'IXXYYI', 'IYYXXI', 'IXXXXI',
                'YZYYYI', 'XZXYYI', 'YZYXXI', 'XZXXXI', 'IZIYYI', 'IZIXXI', 'YYIYYI', 'XXIYYI',
                'YYIXXI', 'XXIXXI', 'ZIIYYI', 'ZIIXXI', 'IIZZII', 'IYYZII', 'IXXZII', 'YZYZII',
                'XZXZII', 'IZIZII', 'YYIZII', 'XXIZII', 'ZIIZII', 'IZZIII', 'YYZIII', 'XXZIII',
                'ZIZIII', 'YIYIII', 'XIXIII', 'ZYYIII', 'ZXXIII', 'ZZIIII']
    coefficients = [-1.92879472e+00+0.j,  2.24126269e-01+0.j, -1.25856339e-01+0.j,
                    1.10435836e-01+0.j, -7.54857055e-07+0.j,  5.21222012e-08+0.j,
                   -7.54857055e-07+0.j,  5.21222012e-08+0.j, -1.30665122e-01+0.j,
                    1.10449283e-01+0.j,  2.24126269e-01+0.j,  1.52448203e-01+0.j,
                   -4.12930588e-02+0.j,  6.65706436e-03+0.j, -4.12930588e-02+0.j,
                    6.65706436e-03+0.j,  4.81361138e-07+0.j, -1.65188164e-07+0.j,
                    4.81361138e-07+0.j, -1.65188164e-07+0.j, -1.25856339e-01+0.j,
                    1.39656964e-01+0.j, -7.54857055e-07+0.j, -1.17353291e-07+0.j,
                   -7.54857055e-07+0.j, -1.17353291e-07+0.j, -1.30665122e-01+0.j,
                    1.51458873e-01+0.j,  4.81361138e-07+0.j, -1.12321097e-07+0.j,
                    4.81361138e-07+0.j, -1.12321097e-07+0.j, -4.12930588e-02+0.j,
                    1.13443421e-04+0.j, -4.12930588e-02+0.j,  1.13443421e-04+0.j,
                    6.65706436e-03+0.j,  6.65706436e-03+0.j,  2.92211283e-02+0.j,
                    2.92211283e-02+0.j,  2.92211283e-02+0.j,  2.92211283e-02+0.j,
                    1.69475492e-07+0.j,  1.69475492e-07+0.j,  1.69475492e-07+0.j,
                    1.69475492e-07+0.j, -2.72962043e-02+0.j, -2.72962043e-02+0.j,
                   -8.61869927e-07+0.j, -8.61869927e-07+0.j, -8.61869927e-07+0.j,
                   -8.61869927e-07+0.j,  2.05400888e-02+0.j,  2.05400888e-02+0.j,
                   -1.65188164e-07+0.j, -1.65188164e-07+0.j,  1.69475492e-07+0.j,
                    1.69475492e-07+0.j,  1.69475492e-07+0.j,  1.69475492e-07+0.j,
                    4.10095900e-02+0.j,  4.10095900e-02+0.j,  4.10095900e-02+0.j,
                    4.10095900e-02+0.j,  7.49548830e-07+0.j,  7.49548830e-07+0.j,
                   -2.04266454e-02+0.j, -2.04266454e-02+0.j, -2.04266454e-02+0.j,
                   -2.04266454e-02+0.j, -7.76770307e-07+0.j, -7.76770307e-07+0.j,
                    1.11409215e-01+0.j,  1.39656964e-01+0.j, -2.72962043e-02+0.j,
                   -2.72962043e-02+0.j,  7.49548830e-07+0.j,  7.49548830e-07+0.j,
                    1.78346805e-01+0.j,  3.93509403e-07+0.j,  3.93509403e-07+0.j,
                    1.24718006e-01+0.j, -1.17353291e-07+0.j, -1.17353291e-07+0.j,
                   -8.61869927e-07+0.j, -8.61869927e-07+0.j, -8.61869927e-07+0.j,
                   -8.61869927e-07+0.j, -2.04266454e-02+0.j, -2.04266454e-02+0.j,
                   -2.04266454e-02+0.j, -2.04266454e-02+0.j,  3.93509403e-07+0.j,
                    3.93509403e-07+0.j,  1.33087910e-02+0.j,  1.33087910e-02+0.j,
                    1.33087910e-02+0.j,  1.33087910e-02+0.j, -2.00223770e-07+0.j,
                   -2.00223770e-07+0.j,  1.51458873e-01+0.j,  2.05400888e-02+0.j,
                    2.05400888e-02+0.j, -7.76770307e-07+0.j, -7.76770307e-07+0.j,
                    1.24718006e-01+0.j, -2.00223770e-07+0.j, -2.00223770e-07+0.j,
                    1.66533741e-01+0.j,  1.10435836e-01+0.j,  5.21222012e-08+0.j,
                    5.21222012e-08+0.j,  1.10449283e-01+0.j, -1.12321097e-07+0.j,
                   -1.12321097e-07+0.j,  1.13443421e-04+0.j,  1.13443421e-04+0.j,
                    1.11409215e-01+0.j]
    hamiltonian = np.zeros((2**6, 2**6)) * (1+1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(0, 6):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def trihydrogen_cation():
    pauli_op = ['IIIIII', 'IIIIIZ', 'IIIIZI', 'IIIIZZ', 'IIIZII', 'IIIZIZ', 'IIZIII', 'IIZIIZ',
                'IYYIII', 'IYYIIZ', 'IXXIII', 'IXXIIZ', 'YZYIII', 'YZYIIZ', 'XZXIII', 'XZXIIZ',
                'IZIIII', 'IZIIIZ', 'ZIIIII', 'ZIIIIZ', 'IIIYZY', 'IIIYIY', 'IIIXZX', 'IIIXIX',
                'IIIIYY', 'IIIZYY', 'IIIIXX', 'IIIZXX', 'IIZIYY', 'IIZIXX', 'IYYIYY', 'IXXIYY',
                'IYYIXX', 'IXXIXX', 'IZIIYY', 'IZIIXX', 'YYIIYY', 'XXIIYY', 'YYIIXX', 'XXIIXX',
                'ZIIIYY', 'ZIIIXX', 'IIZYZY', 'IIZXZX', 'YZYYZY', 'XZXYZY', 'YZYXZX', 'XZXXZX',
                'IZIYZY', 'IZIXZX', 'YYIYZY', 'XXIYZY', 'YYIXZX', 'XXIXZX', 'ZIIYZY', 'ZIIXZX',
                'IIIZZI', 'IIZIZI', 'IYYIZI', 'IXXIZI', 'YZYIZI', 'XZXIZI', 'IZIIZI', 'YYIIZI',
                'XXIIZI', 'ZIIIZI', 'IYYYYI', 'IXXYYI', 'IYYXXI', 'IXXXXI', 'YZYYYI', 'XZXYYI',
                'YZYXXI', 'XZXXXI', 'IZIYYI', 'IZIXXI', 'YYIYYI', 'XXIYYI', 'YYIXXI', 'XXIXXI',
                'ZIIYYI', 'ZIIXXI', 'IIZZII', 'IYYZII', 'IXXZII', 'YZYZII', 'XZXZII', 'IZIZII',
                'YYIZII', 'XXIZII', 'ZIIZII', 'IZZIII', 'ZIZIII', 'YIYIII', 'XIXIII', 'ZYYIII',
                'ZXXIII', 'ZZIIII']
    coefficients = [-1.92879472e+00+0.j,  2.28932277e-01+0.j, -1.30662129e-01+0.j,
                    1.10435818e-01+0.j, -1.30665339e-01+0.j,  1.10436076e-01+0.j,
                    2.28932277e-01+0.j,  1.50807434e-01+0.j, -7.38588025e-08+0.j,
                    1.64296045e-07+0.j, -7.38588025e-08+0.j,  1.64296045e-07+0.j,
                    7.43599124e-08+0.j, -1.65406910e-07+0.j,  7.43599124e-08+0.j,
                   -1.65406910e-07+0.j, -1.30662129e-01+0.j,  1.46383919e-01+0.j,
                   -1.30665339e-01+0.j,  1.46384180e-01+0.j,  7.43599124e-08+0.j,
                   -1.47866242e-07+0.j,  7.43599124e-08+0.j, -1.47866242e-07+0.j,
                   -7.38588025e-08+0.j,  1.46872570e-07+0.j, -7.38588025e-08+0.j,
                    1.46872570e-07+0.j,  1.64296045e-07+0.j,  1.64296045e-07+0.j,
                    3.59481001e-02+0.j,  3.59481001e-02+0.j,  3.59481001e-02+0.j,
                    3.59481001e-02+0.j, -1.62520119e-02+0.j, -1.62520119e-02+0.j,
                   -1.63619422e-02+0.j, -1.63619422e-02+0.j, -1.63619422e-02+0.j,
                   -1.63619422e-02+0.j,  1.62521047e-02+0.j,  1.62521047e-02+0.j,
                   -1.65406910e-07+0.j, -1.65406910e-07+0.j,  3.59481036e-02+0.j,
                    3.59481036e-02+0.j,  3.59481036e-02+0.j,  3.59481036e-02+0.j,
                    1.63617943e-02+0.j,  1.63617943e-02+0.j, -1.62519578e-02+0.j,
                   -1.62519578e-02+0.j, -1.62519578e-02+0.j, -1.62519578e-02+0.j,
                   -1.63618878e-02+0.j, -1.63618878e-02+0.j,  1.11422439e-01+0.j,
                    1.46383919e-01+0.j, -1.62520119e-02+0.j, -1.62520119e-02+0.j,
                    1.63617943e-02+0.j,  1.63617943e-02+0.j,  1.66533518e-01+0.j,
                    1.19567452e-07+0.j,  1.19567452e-07+0.j,  1.29792821e-01+0.j,
                   -1.63619422e-02+0.j, -1.63619422e-02+0.j, -1.63619422e-02+0.j,
                   -1.63619422e-02+0.j, -1.62519578e-02+0.j, -1.62519578e-02+0.j,
                   -1.62519578e-02+0.j, -1.62519578e-02+0.j,  1.19567452e-07+0.j,
                    1.19567452e-07+0.j,  1.83703819e-02+0.j,  1.83703819e-02+0.j,
                    1.83703819e-02+0.j,  1.83703819e-02+0.j, -1.19567212e-07+0.j,
                   -1.19567212e-07+0.j,  1.46384180e-01+0.j,  1.62521047e-02+0.j,
                    1.62521047e-02+0.j, -1.63618878e-02+0.j, -1.63618878e-02+0.j,
                    1.29792821e-01+0.j, -1.19567212e-07+0.j, -1.19567212e-07+0.j,
                    1.66533645e-01+0.j,  1.10435818e-01+0.j,  1.10436076e-01+0.j,
                   -1.47866242e-07+0.j, -1.47866242e-07+0.j,  1.46872570e-07+0.j,
                    1.46872570e-07+0.j,  1.11422439e-01+0.j]
    hamiltonian = np.zeros((2**6, 2**6)) * (1+1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(0, 6):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def pauli_matrix_attach(sigma, matrix):
    if sigma.lower() == 'i':
        matrix = np.kron(matrix, np.eye(2))
    if sigma.lower() == 'x':
        matrix = np.kron(matrix, np.array([[0, 1], [1, 0]]))
    if sigma.lower() == 'y':
        matrix = np.kron(matrix, np.array([[0, -1j], [1j, 0]]))
    if sigma.lower() == 'z':
        matrix = np.kron(matrix, np.array([[1, 0], [0, -1]]))
    return matrix
