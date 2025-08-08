import numpy as np
from scipy.linalg import eig
from scipy.special import iv


def a_p(kappa, dim):
    '''
    Return A_p(kappa), which appears in the equation of von Mises-Fisher distribution.

    Input:
        kappa: Concentration paramter
        dim: Dimension of the real vector

    Output:
        value: A_p(kappa)
    '''
    return iv(dim/2, kappa) / iv(dim/2-1, kappa)


def find_ground_state(qubit_hamiltonian, form='real'):
    '''
    Return the ground state of given qubit Hamiltonian

    Input:
        qubit_hamiltonian: Hamiltonian matrix
        form: Form of the ground states, whether 'state' or 'real vector'
              It is a qubit state if 'form == state'.
              It is a real vector if 'form == real'.

    Output:
        ground_state: Ground state of given Hamiltonian
    '''
    
    eigval, eigvec = eig(qubit_hamiltonian)
    eigval = list(eigval.real)

    # Get the index of the minimal eigenvalue
    index = eigval.index(min(eigval))
    ground_state = eigvec[:, index]

    # Check whether 'ground_vec' is true ground vector
    expectation = np.dot(np.conjugate(ground_state), np.dot(qubit_hamiltonian, ground_state))
    if abs(expectation - min(eigval)) > 10**(-8):
        print('This state is not the ground state.')
        raise ValueError

    ground_state = np.round(ground_state, 9)    # decimal
    # Transform 'ground_state' into the real vector form if it is required
    if form == 'real':
        ground_state = ket_vec_to_real_vec(ground_state)

    return ground_state   


# check whether the matrix input is hermitian
def is_hermitian(matrix):
    '''
    Check whether the given matrix is Hermitian.

    Input:
        matrix: Matrix that we want to check

    Output:
        No output. It just checks if the matrix is Hermitian.
    '''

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
