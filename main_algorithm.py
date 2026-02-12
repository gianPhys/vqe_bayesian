import numpy as np
from object import Vector, Matrix
from parameter import Parameter
from datafile import Excel

# Hyperparameters for algorithm
n_qubits = 2
infidelity = 0.01
delta = 0.5
initial_kappa = 5 # 1 + 10*n_qubits
bound_kappa = True
approx = {
    'iteration': False,
    'probability': False,
    'measure': False
}
hamiltonian_dict = {
    'name': 'heh+',
    'strings': ['i', 'x', 'y'],
    'coefficients': np.random.randn(3), # [np.pi/2, 1],
    'bond length': None,
    'reduce_to': 2,    # Qubit size when the Hamiltonian is reduced
    'processed': False
}
quantum = False
# Available choice: simulator, fake_backend, real_backend (real_backend will be added later)
device = 'simulator'

n_rep = 1
start = 1

# Hyperparameters for data saving
filename = 'heh+_fromHartree_0.01inf_5initKappa'
comment = f'''
This file is generated to obtain the theoretical data of current strategies.
Equations to determine the parameter are:
    infidelity = 0.01
    delta = 0.5
    m = kappa*(success prob.) * (sqrt(<W^2>)-<W>) / (<W^2>-<W>^2)
    n_iter = [log(infidelity) - log(epsilon_0^2)] / log(alpha^2)   (epsilon_0=(d-1)/d for random case)
    n_a = 4(d-1) / (kappa^2 * infidelity^2) * ln(1/delta)

Additionally, it starts from the Hartree-Fock approximation: |1010>. (in [alpha-block]-[beta-block] notation)
'''
# Modify the dictionary containing the information of our Hamiltonian in advance
hamiltonian_dict = Matrix(hamiltonian_dict, n_qubits=n_qubits).matrix_dict

hyperparameter_dict = {
    'n_qubits': n_qubits,
    'infidelity': infidelity,
    'delta': delta,
    'approx_iteration': approx['iteration'],
    'approx_probability': approx['probability'],
    'approx_measure': approx['measure'],
    'hamiltonian_name': hamiltonian_dict['name'],
    'hamiltonian_strings': hamiltonian_dict['strings'],
    'hamiltonian_coefficients': hamiltonian_dict['coefficients'],
}
overwrite = False

for rep in range(n_rep):
    # Initial setting
    kappa = initial_kappa
    mean_direction = 'hartree-fock'
    # mean_direction = Vector(1, 2 ** (n_qubits + 1)).from_uniform().to_list()
    parameters = Parameter(kappa, mean_direction, infidelity, delta, 0, hamiltonian_dict, approx,
                           quantum, device)
    mean_direction = parameters.mean_direction
    file = Excel(filename, comment=comment, parameter_class=parameters)
    file.generate_initial_file(hyperparameter_dict, rep, start, overwrite)
    parameters_theory = Parameter(kappa, mean_direction, infidelity, delta, None, hamiltonian_dict,
                                  approx, quantum, device)
    print(f'current iteration: {parameters.n_iteration()}')
    for iteration in range(parameters.n_iteration()):
        # Theoretical update
        k_matrix_theory = parameters_theory.k_matrix()
        if iteration == 0:
            mu_theory = np.dot(kappa * np.eye(len(k_matrix_theory)) + k_matrix_theory, mean_direction)
        else:
            mu_theory = np.dot(kappa_theory * np.eye(len(k_matrix_theory)) + k_matrix_theory, mu_theory)
        kappa_theory = np.linalg.norm(mu_theory)
        mu_theory = mu_theory / kappa_theory
        if abs(np.linalg.norm(mu_theory) - 1) > 1e-8:
            raise ValueError
        parameters_theory.kappa = kappa_theory
        parameters_theory.mean_direction = mu_theory

        # Algorithmic update
        parameters.current_iteration = iteration + 1
        while True:
            new_mean_direction, n_actually_accept = parameters.update_mean_direction()
            overlap = parameters.overlap(new_mean_direction)
            new_kappa = parameters.update_kappa(new_mean_direction, overlap, bound_kappa=bound_kappa)
            # Minimal safety to prevent algorithm to stop
            if new_kappa <= 10 * parameters.kappa:
                break
        file.save_subdata(rep, start, iteration, kappa_theory, mu_theory, new_kappa, new_mean_direction)

        parameters.mean_direction = new_mean_direction
        parameters.kappa = new_kappa
        file.save_data(rep, start, iteration, n_actually_accept, overlap, overwrite=overwrite)
        parameters.current_iteration = iteration + 1

        print(f'{iteration+1} iteration end')
    #print(f'{rep+1} repetition end')
