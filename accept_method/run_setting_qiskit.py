import os
import platform
import numpy as np
from main import data_collect, data_collect_continue
from main_qiskit import data_collect as data_collect_qiskit
from tools import tools_run_setting, molecular_info

from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator, noise
from qiskit.quantum_info.operators import Operator
from qiskit_ibm_runtime import QiskitRuntimeService


# Parameters in the algorithm (7 parameters + 1 boolean)
n_qubit = 2
n_component = 15
parameters = [2,  # n_qubit
              50,  # n_iter
              10,  # n_sample
              10,    # min_num_of_meas
              25,    # max_num_of_meas
              0,    # allowance
              10,  # n_repetition
              116,  # threshold of kappa to change to local search
              True,  # use of local search
              # 100    # n_additional_iter / when continuous learning is used
              ]
# Names of the parameters that are used in the filename
name_parameters = ['qubit_',
                   'iter_',
                   'sample_',
                   'min_meas_',
                   'max_meas'
                   ]

# set other parameters
use_random_hamiltonian = False
continuous_learning = False
subspace = False
first_index = 91
filename = 'dd'    # When we continue the algorithm 
theme = 'submit'

# if qiskit is needed
use_qiskit = False
add_error = False

# main algorithm
# generate addresses
save_address = tools_run_setting.generate_address(theme, [parameters[:len(name_parameters)], name_parameters])
parameters.append(save_address)

# make hamiltonian if we use random Hamiltonian
if use_random_hamiltonian:
    hamiltonian = tools_run_setting.create_hamiltonian(2**n_qubit)
else:
    hamiltonian = np.array([[-2, -1, -1, 0], [-1, 2, 0, -1], [-1, 0, 2, -1], [0, -1, -1, -2]])
    # hamiltonian = molecular_info.helium_hydride_hamiltonian()
    # hamiltonian = tools.molecular_hamiltonian_loader('h3+')
        
upper_bound, lower_bound = tools_run_setting.find_bounds(hamiltonian)
parameters.append(upper_bound)
parameters.append(lower_bound)

# for the subspace search
if subspace:
    components = tools_run_setting.select_components(hamiltonian, n_component)
    components.sort()
    parameters.append(components)
else:
    parameters.append(None)

if use_qiskit:  
    # set error
    if add_error:
        '''
        # depolarizing error
        p = 0.1
        error = noise.depolarizing_error(p, n_qubit)
        noise_model = noise.NoiseModel()
        noise_model.add_all_qubit_quantum_error(error, ['id'])
        '''
        service = QiskitRuntimeService(
            token='e53bf697ff9b571547da788df65d31e84f057ded1cacd5a321cae3992e449496e39665c0c1b87f3e9a471a1ef3c064b76c92627fb8b1e38fd2908a44682668e9')
        backend = service.get_backend('ibm_kyiv')
        noise_model = noise.NoiseModel.from_backend(backend)
        simulator = AerSimulator(noise_model=noise_model)
    else:
        simulator = AerSimulator()
    print(f'Current simulator: {simulator}')
    data_collect_qiskit(hamiltonian, parameters, first_index, simulator)

else:
    data_collect(hamiltonian, parameters, first_index)

