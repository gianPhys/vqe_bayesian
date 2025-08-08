import numpy as np
from scipy.linalg import eig, expm
from openpyxl import Workbook
from .tools_several import ket_vec_to_real_vec, ket_vec_to_skewed_real_vec


def generate_sheets():
    wb = Workbook()
    ws_result = wb.active
    ws_result.title = 'result'
    data_list = ['kappa', 'r', 'exponent', 'elapsed time', 'calculated energy', 'fidelity',
                 'probability of state', 'measured energy']
    ws_result.append(data_list)
    ws_hamiltonian = wb.create_sheet('hamiltonian')
    ws_eigen_info = wb.create_sheet('eigen_s')
    ws_states = wb.create_sheet('state')
    ws_states_no_gp = wb.create_sheet('state_no_global_phase')
    ws_freq = wb.create_sheet('frequency')
    return wb, [ws_result, ws_hamiltonian, ws_eigen_info, ws_states, ws_states_no_gp, ws_freq]


# calculate exponent for the current mean vector
def get_exponent(r_hamiltonian, kappa, mean_vector):    
    calculated_exponent = 0    # this line has no meaning, but it exists just to remove the caution mark
    c = 0.5
    while True:
        # calculate success frequency for current mean vector
        mu_prob = (1 + np.matmul(mean_vector, np.matmul(r_hamiltonian, mean_vector))) * 0.5
        n_success = len(list(filter(lambda x: x <= mu_prob, np.random.rand(10 ** 5))))
        success_freq = n_success / 10 ** 5

        # prevent the situation where the success frequency of a mean vector is near half
        try:
            calculated_exponent = int(kappa * success_freq / (2 * success_freq - 1 + c))
            break
        except:
            continue
    if calculated_exponent < 1:
        calculated_exponent = 1

    return calculated_exponent


# scale the eigenvalues of the Hamiltonian from 0 to pi
def hamiltonian_scaling(hamiltonian, upper_bound, lower_bound):
    scaled_hamiltonian = hamiltonian - lower_bound * np.eye(len(hamiltonian))
    scaled_hamiltonian = scaled_hamiltonian * np.pi / (upper_bound - lower_bound)
    return scaled_hamiltonian


# convert original Hamiltonian to real-value Hamiltonian
def real_hamiltonian(hamiltonian, upper_bound, lower_bound, style='first'):
    # Hamiltonian scaling
    scaled_hamiltonian = hamiltonian_scaling(hamiltonian, upper_bound, lower_bound)
    # obtain real Hamiltonian
    if style == 'first':
        exp_hamiltonian = expm(-1j * scaled_hamiltonian)
        mat_real_part = exp_hamiltonian.real
        mat_imaginary_part = exp_hamiltonian.imag
        real_hamiltonian_mat = np.kron(mat_real_part, np.eye(2)) + \
            np.kron(mat_imaginary_part, np.array([[0, -1], [1, 0]]))
    elif style == 'second':
        eigen_val, eigen_vec = eig(scaled_hamiltonian)
        eigen_val = eigen_val.real

        # make a real Hamiltonian
        real_hamiltonian_mat = np.zeros((len(eigen_val) * 2, len(eigen_val) * 2))
        for i in range(len(eigen_val)):
            ith_eigen_vec = eigen_vec[:, i]
            ith_real_vec = np.array(ket_vec_to_real_vec(ith_eigen_vec)).reshape(-1, 1)
            ith_real_vec_dagger = np.transpose(ith_real_vec)
            ith_skewed_real_vec = np.array(ket_vec_to_skewed_real_vec(ith_eigen_vec)).reshape(-1, 1)
            ith_skewed_real_vec_dagger = np.transpose(ith_skewed_real_vec)
            real_hamiltonian_mat += np.cos(eigen_val[i]) * np.matmul(ith_real_vec, ith_real_vec_dagger)
            real_hamiltonian_mat += np.cos(eigen_val[i]) * np.matmul(ith_skewed_real_vec, ith_skewed_real_vec_dagger)
            
    return real_hamiltonian_mat


# save the data of hamiltonian and eigenvalues/eigenstates
def save_system_info(hamiltonian, ws_hamiltonian, ws_eigen_info):
    n_qubit = int(np.log2(len(hamiltonian[0])))

    # save hamiltonian
    for j in range(2 ** n_qubit):
        ws_hamiltonian.append(list(ket_vec_to_real_vec(hamiltonian[j])))

    # save eigenvalue/eigenstate
    eigenvalue, eigenstate = eig(hamiltonian)
    eigenvalue = list(eigenvalue.real)
    ground_state = eigenstate[:, np.argmin(eigenvalue)]
    expectation_check = np.dot(np.conjugate(np.transpose(ground_state)), np.dot(hamiltonian, ground_state))
    if abs(expectation_check - min(eigenvalue)) > 10 ** (-8):
        print('this is not a ground state')
        print(f'expectation: {expectation_check}, minimum: {min(eigenvalue)}')
        raise ValueError
    angle = np.arctan(ground_state[0].imag / ground_state[0].real)
    ground_state_no_global_phase = ground_state * np.exp(-1j * angle)

    ws_eigen_info.append(['eigenvalues (not sorted -> sorted)'])
    ws_eigen_info.append(eigenvalue)
    eigenvalue.sort()
    ws_eigen_info.append(eigenvalue)
    ws_eigen_info.append([''])
    ws_eigen_info.append(['ground state'])
    ws_eigen_info.append(list(ket_vec_to_real_vec(ground_state)))
    ws_eigen_info.append(['ground state with no global phase'])
    ws_eigen_info.append(list(ket_vec_to_real_vec(ground_state_no_global_phase)))

    return ground_state


# main function for updating mean vector, concentration, and r.
def update_params(sample_state_list, success_freq_list, dim, local_kappa, update_kappa):
    new_mean_vector = np.zeros_like(sample_state_list[0])
    n_sample = len(sample_state_list)

    # weighted sum of sampled states
    for i in range(n_sample):
        new_mean_vector += success_freq_list[i] * sample_state_list[i]
    # update r
    r = np.linalg.norm(new_mean_vector)
    # error check
    if r < new_mean_vector[0]:
        raise ValueError

    # update mean vector
    new_mean_vector = new_mean_vector / r
    # error check
    if abs(np.linalg.norm(new_mean_vector) - 1) > 10**(-6):
        raise ValueError

    # update concentration parameter
    if update_kappa:
        kappa = r*(dim - r**2) / (1.00000001 - r**2)
    else:
        kappa = local_kappa

    return kappa, new_mean_vector, r
