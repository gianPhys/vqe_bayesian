import os
import platform
import numpy as np
from main import data_collect
from tools import tools_run_setting, molecular_info


# Parameters in the algorithm (7 parameters + 1 boolean)
parameters = [2,  # n_qubit
              500,  # n_iter
              100,  # n_sample
              5,    # min_num_of_meas
              20,    # max_num_of_meas
              0,    # allowance
              10,  # n_repetition
              116,  # threshold of the concentration parameter to change to local search. It is None if we don't use the local search.
              'generate'  # Option between fixing the number of 'samples we will accept' and 'samples we will generate'.
                        # It is 'accept' if we fix the number of samples we will accept.
                        # It is 'generate' if we fix the number of samples we will generate.
              ]
# Names of the parameters that are used in the filename
name_parameters = ['qubit_',
                   'iter_',
                   'sample_',
                   'min_meas_',
                   'max_meas'
                   ]
# Other parameters
use_random_hamiltonian = False
first_index = 91
theme = 'fix_generated_state'

# Option of whether we update the number of vectors that are generated during the algorithm
# It can be 'True' only when the option in 'parameters' is 'generate'.
update_n_sample = True
parameters.append(update_n_sample)

# For the continus data racording
n_previous_iter = None
parameters.append(n_previous_iter)

############################
#####  Algorithm part  #####
############################
# Set Hamiltonian
if use_random_hamiltonian:
    #Generate random Hamiltonian
    hamiltonian = tools_run_setting.create_hamiltonian(2**parameters[0])    # 'parameters[0]': the number of qubits
else:
    #hamiltonian = np.array([[1, 0], [0, -1]]) + np.pi / 2 * np.eye(2)
    hamiltonian = molecular_info.helium_hydride_hamiltonian()
    # hamiltonian = tools.molecular_hamiltonian_loader('h3+')
        
upper_bound, lower_bound = tools_run_setting.find_bounds(hamiltonian)
#upper_bound, lower_bound = np.pi, 0
parameters.append(upper_bound)
parameters.append(lower_bound)

# Set initial mean direction and concentration parameter
init_mean_vector, init_kappa = tools_run_setting.generate_mu_kappa(2**(parameters[0] + 1), n_previous_iter,    # 'parameters[0]': n_qubit
                                                                   theme, [parameters[:len(name_parameters)], name_parameters])
parameters.append(init_mean_vector)
parameters.append(init_kappa)

# Generate the address where the data will be saved
save_address = tools_run_setting.generate_address(theme, [parameters[:len(name_parameters)], name_parameters],
                                                  parameters[10])    # 'parameters[10]': the number of iteration in the previous run
                                                                     # It is None if we don't use the continuous learning.
parameters.append(save_address)

'''
So, the components in 'parameters' are:
[n_qubit, n_iter, n_sample, min_num_of_meas, max_num_of_meas, allowance, n_repetition, threshold of kappa,
 option of the number of samples, option of whether we update the number of samples, n_previous_iter, upper_bound, lower_bound,
 init_mean_vector, init_kappa, save_address]    (16 parameters in total)
'''
data_collect(hamiltonian, parameters, first_index)
