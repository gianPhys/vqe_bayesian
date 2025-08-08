from main import data_collect
from tools import tools_run_setting


# Parameters in the algorithm (3 parameters)
parameters = [
    1,  # n_qubit
    0,  # allowance
    50,  # n_repetition
    ]
name_hamiltonian = 'sigma_y'    # Keyword of the Hamiltonian
update_n_sample = True    # Option whether we update the number of accepted states
n_gen_option = 'approx'    # It is 'approx' or 'est'.
n_previous_iter = None    # The number of iterations that was used in the previous processes
                          # It is 'None' if we don't have the previous data
delta = 0.1    # It is used when 'update_n_sample' is 'True'
infidelity = 0.1    # It is used when 'update_n_sample' is 'True' / It corresponds to 'epsilon^2'

seed = 14326    # It is used when we use the random Hamiltonian
init_inner_prod = 0.7    # It is used as a threshold of whether we update 'kappa'

# Parameters related to the file
file_params = [
    [parameters[0]],
    ['qubit_'],
    name_hamiltonian
]
first_index = 1
theme = 'vary_accept_state_halfkappa_nonest'


# Option of whether we update the number of vectors that are accepted during the algorithm
parameters.append(update_n_sample)
parameters.append(delta)
parameters.append(infidelity)
parameters.append(n_gen_option)
parameters.append(n_previous_iter)

############################
#####  Algorithm part  #####
############################
n_qubit = parameters[0]
# Set Hamiltonian
hamiltonian, upper_bound, lower_bound = \
    tools_run_setting.set_hamiltonian(name_hamiltonian, n_qubit, seed, n_previous_iter)
parameters.append(upper_bound)
parameters.append(lower_bound)

# Set initial mean direction and concentration parameter
init_mean_vector, init_kappa = tools_run_setting.generate_mu_kappa(2**(n_qubit + 1), n_previous_iter)
parameters.append(init_mean_vector)
parameters.append(init_kappa)
parameters.append(init_inner_prod)

# Generate the address where the data will be saved
save_address = tools_run_setting.generate_address(theme, file_params, update_n_sample, delta, n_previous_iter)
parameters.append(save_address)

'''
So, the components in 'parameters' are:
[n_qubit, allowance, n_repetition, option of whether we update the number of samples, delta, infidelity,
 n_gen_option, n_previous_iter, upper_bound, lower_bound, init_mean_vector, init_kappa, init_inner_prod, save_address]
 (14 parameters total)
'''
data_collect(hamiltonian, parameters, first_index)
