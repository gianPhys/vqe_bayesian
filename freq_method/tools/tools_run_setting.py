import numpy as np
from scipy.linalg import eig
from openpyxl import load_workbook
from tools import tools_several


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
    

# sub-function of 'find_operating_pauli_string' function
def hamiltonian_scaling(hamiltonian, upper_bound, lower_bound):
    scaled_hamiltonian = hamiltonian - lower_bound * np.eye(len(hamiltonian))
    scaled_hamiltonian = scaled_hamiltonian * np.pi / (upper_bound - lower_bound)
    return scaled_hamiltonian


# scale the eigenvalues of the Hamiltonian from 0 to pi
def ket_vec_to_real_vec(vec_input):
    ket_dim = len(vec_input)
    real_vec = []
    for i in range(ket_dim):
        real_vec.append(vec_input[i].real)
        real_vec.append(vec_input[i].imag)
    return real_vec


# function of getting components for the subspace
def select_components(hamiltonian, n_component):
    eigval, eigvec = eig(hamiltonian)
    eigval = eigval.real
    min_index = list(eigval).index(min(eigval))
    min_vec = eigvec[:, min_index]
    real_min_vec = tools_several.ket_vec_to_real_vec(min_vec)

    abs_min_vec = [abs(component) for component in real_min_vec]
    sorted_abs_min_vec = abs_min_vec.copy()
    sorted_abs_min_vec.sort(reverse=True)
    
    components = []
    for i in range(n_component):
        components.append(abs_min_vec.index(sorted_abs_min_vec[i]))
    return components

