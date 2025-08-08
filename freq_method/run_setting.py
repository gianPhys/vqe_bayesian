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


# set algorithm parameters (6 parameters + 1 boolean)
n_qubit = 2
n_component = 15
parameters = [100,  # n_iter
              5000,  # n_sample
              10000,  # n_meas
              1,  # n_repetition
              700,  # threshold of kappa to change to local search
              True,  # use of local search
              # 100    # n_additional_iter / when continuous learning is used
              ]

# set other parameters
use_random_hamiltonian = False
continuous_learning = False
subspace = False
first_index = 10
theme = 'dd'    # When we continue the algorithm
name = '8qubit_h4_prob_0.5c'

# if qiskit is needed
use_qiskit = False
add_error = False

# main algorithm
# generate addresses
main_address = 'C:\\Users\\gwang\\OneDrive\\바탕 화면\\자료\\datas' if platform.system() == 'Windows' \
                   else '/home/dksrhkd/vqe_bayesian/datas'
sub_address = f'({name}){n_qubit}qubit_{parameters[0]}iter_{parameters[1]}sample_{parameters[2]}meas'
save_address = f'{main_address}\\{sub_address}\\' if platform.system() == 'Windows' else \
               f'{main_address}/{sub_address}/'
if not os.path.exists(save_address):
    os.makedirs(save_address)
parameters.append(save_address)

# continue the learning process based on the previous datas
if continuous_learning:
    '''
    In this case, the number of elements in 'parameters' is 11:
    [n_iter, n_sample, n_meas, n_rep, threshold, use of local search, n_additional_iter, save_address, new_save_address, n_qubit, subspace (boolean)].
    '''
    # check whether continuous_learning is really used
    if len(parameters) != 8:    # n_iter/sample/meas/rep, threshold, use of local search, n_additional_iter, save_address
        print('It seems that you don\'t use the continuous learning function')
        raise SystemExit

        # generate new address for saving the continuously learned datum
    new_sub_address = f'({name}){n_qubit}qubit_{parameters[0]+parameters[6]}iter_{parameters[1]}sample_{parameters[2]}meas'
    new_save_address = f'{main_address}\\{new_sub_address}\\' if platform.system() == 'Windows' else \
                       f'{main_address}/{new_sub_address}/'
    if not os.path.exists(new_save_address):
        os.makedirs(new_save_address)
    parameters.append(new_save_address)
    parameters.append(n_qubit)
    data_collect_continue(parameters, first_index)

else:
    '''
    In this case, the number of elements in 'parameters' is 10:
    [n_iter, n_sample, n_meas, n_rep, threshold, use of local search, save_address, upper bound, lower bound, components (for subspace search)].
    '''
    # check whether continuous_learning is really not used
    if len(parameters) != 7:    # n_iter/sample/meas/rep, threshold, use of local search, n_additional_iter, save_address
        print('It seems that you use the continuous learning function')
        raise SystemExit
    
    # make hamiltonian if we use random Hamiltonian
    if use_random_hamiltonian:
        hamiltonian = tools_run_setting.create_hamiltonian(2**n_qubit)
    else:
        # hamiltonian = molecular_info.hydrogen_molecule_hamiltonian()
        hamiltonian = molecular_info.tetrahydrogen_hamiltonian()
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

