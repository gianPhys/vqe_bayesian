import numpy as np
from scipy.linalg import eig
from openpyxl import load_workbook
from tools import tools_several, molecular_info
import platform
import os


# create a random Hamiltonian
def create_hamiltonian(dim, seed):
    '''
    Return the random Hamiltonian given the dimension.

    Input:
        dim: The dimension of the Hamiltonian that is required
        seed: Seed for the random Hamiltonian

    Output:
        hamiltonian: Hamiltonian matrix that has a given dimension
    '''

    np.random.seed(seed)
    hamiltonian = np.random.randn(dim, dim) + np.random.randn(dim, dim) * 1j
    hamiltonian = np.round(hamiltonian, 9)    # decimal
    hamiltonian = (hamiltonian + np.transpose(np.conj(hamiltonian))) / 2
    hamiltonian = np.round(hamiltonian, 9)    # decimal
    return hamiltonian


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

    maximum, minimum = round(maximum, 9), round(minimum, 9)    # decimal
    return maximum - 200, minimum - 200


def generate_address(theme, file_params, update_n_sample, delta,
                     n_previous_iter=None, destination='algorithm'):
    '''
    Return the address for saving the data according to the platform, Windows or Linux.

    Input:
        theme: The concept of the data
        file_params: Components that composes the sub-address
                     The first component: Parameters
                     The second component: Name of the parameters
                     The third component: Name of the Hamiltonian
        update_n_sample: Option whether we use the adaptive value of the number of samples that are accepted
        delta: Delta, which is used when 'update_n_sample' is 'True'
                                
        n_previous_iter: The number of iterations that is run before.
                         It is not None if the data is recorded following previous data.
        destination: Location that the file will be saved.
                     It is 'algorithm' or 'estimation'.

    Output:
        total_address: Address that is required
    '''
    
    # When recording new data following previous data
    if n_previous_iter is not None:
        pass

    # Main algorithm
    main_address = f'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas\\{destination}' \
                   if platform.system() == 'Windows' else f'/home/dksrhkd/vqe_bayesian/datas/{destination}'
    sub_address = f'({theme})'
    for i in range(len(file_params[0])):
        sub_address = sub_address + str(file_params[0][i]) + file_params[1][i]
    if update_n_sample:
        sub_address = sub_address + f'{delta}delta_'

    sub_address = sub_address + file_params[2]
        
    total_address = f'{main_address}\\{sub_address}\\' if platform.system() == 'Windows' else f'{main_address}/{sub_address}/'
    if not os.path.exists(total_address):
        os.makedirs(total_address)
        
    return total_address


def generate_mu_kappa(dim, n_previous_iter):    #, theme, sub_address_components):
    '''
    Return the mean direction('mu' in the name of the function)
    and the concentration parameter('kappa' in the name of the function) according the parameter 'n_previous_iter'

    Input:
        dim: Dimension of the mean direction
        n_previous_iter: The number of iterations in the previous run. It is None if we don't use the continuous learning.
        theme: The concept of the data    (not using now)
        sub_address_components: Components that composes the sub-address    (not using now)
                                The first component: Parameters
                                The second component: Name of the parameters

    Output:
        mean_vector: Random unit vector if 'n_previous_iter == None', or the last mean_vector
        kappa: 0.01 if 'n_previous_iter == None', or the last concentration parameter
    '''

    if n_previous_iter is not None:
        pass
        '''
        # Load the previous data
        load_address = generate_address(theme, sub_address_components, n_previous_iter - sub_address_components[0][1])
            # 'n_previous_iter - sub_address_components[0][1]': Adjusted value to utilize existing algorithm
            # 'sub_address_components[0][1]': 'n_iter' of the current algorithm
        wb_load = load_workbook(load_address)
        ws_state = wb_load['state']
        ws_result = wb_load['result']
        
        # Load the last mean direction and the concentration parameter
        mean_vector = [ws_state.cell(row=1 + n_previous_iter, column=column).value for column in range(1, dim+1)]
        kappa = ws_result.cell(row=1 + n_previous_iter, column=1).value
        wb_load.close()
        del wb_load, ws_state, ws_result
        return mean_vector, kappa
        '''
    else:
        mean_vector = np.random.randn(dim)
        # mean_vector = np.round(mean_vector, 9)    # decimal
        mean_vector = mean_vector / np.linalg.norm(mean_vector)
        # mean_vector = np.round(mean_vector, 9)    # decimal
        kappa = 2
        return mean_vector, kappa


def set_hamiltonian(name_hamiltonian, n_qubit, seed, n_previous_iter):
    '''
    Return the Hamiltonian corresponding to 'name_hamiltonian',
    in addition to the upper bound and lower bound of it.

    Input:
        name_hamiltonian: Name of the Hamiltonian
        n_qubit: The number of qubits. It is used when we use the random Hamiltonian.
        seed: Seed for the random Hamiltonian
        n_previous_iter: The number of iterations in the previous run.
                         It is not None if the data is recorded following previous data.

    Output:
        hamiltonian: Hamiltonian corresponding to 'name_hamiltonian'
        upper: Upper bound of the Hamiltonian
        lower: Lower bound of the Hamiltonian
    '''

    # List of Hamiltonian that we are obsessing now
    molecular_hamiltonian = ['heh+', 'h2', 'lih', 'beh2', 'h3', 'h3+', 'oh']
    pauli_hamiltonian = ['sigma_x', 'sigma_y', 'sigma_z']    # Hamiltonian that we are frequently using now
    pauli_hamiltonian_with_bound_cal = ['sigma_x_bound_cal', 'sigma_y_bound_cal', 'sigma_z_bound_cal']

    if name_hamiltonian in molecular_hamiltonian:
        hamiltonian = molecular_info.molecular_hamiltonian_loader(name_hamiltonian, n_previous_iter)
        upper_bound, lower_bound = find_bounds(hamiltonian)
    elif (name_hamiltonian in pauli_hamiltonian) or (name_hamiltonian in pauli_hamiltonian_with_bound_cal):
        hamiltonian = molecular_info.frequently_used_hamiltonian_loader(name_hamiltonian, n_previous_iter)
        if name_hamiltonian in pauli_hamiltonian:
            upper_bound, lower_bound = np.pi, 0
        else:
            upper_bound, lower_bound = find_bounds(hamiltonian)
    elif name_hamiltonian == 'random':
        hamiltonian = create_hamiltonian(2**n_qubit, seed)
        upper_bound, lower_bound = find_bounds(hamiltonian)

    return hamiltonian, upper_bound, lower_bound
