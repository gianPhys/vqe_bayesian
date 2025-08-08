import numpy as np
from qiskit import QuantumCircuit, transpile
import circ_generation
from qiskit.visualization import circuit_drawer


# main function for measuring the sampled states
def measure_states(real_hamiltonian, sample_states, n_meas, allowance):
    '''
    Return the success frequencies of the generated vectors in the list 'sample_states' and
    the number of vectors that have the number of 'fail' events within the parameter 'allowance'.

    Input:
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        sample_states: List of the generated vectors
        n_meas: The number of measurements for each vector
        allowance: Allowed number of the 'fail' measurement events

    Output:
        frequency_list: List of the success frequencies corresponding to the generated vectors
        n_succeed_samples: The number of vectors that satisfy the requirement
    '''
    
    # Initialization
    frequency_list = []
    n_succeed_samples = 0

    # Main algorithm    
    success_prob_list = [(1 + np.matmul(sample_states[j],
                                        np.matmul(real_hamiltonian, sample_states[j]))) * 0.5
                         for j in range(len(sample_states))]
    for i in range(len(success_prob_list)):
        w = np.random.rand(n_meas)
        n_success = len(list(filter(lambda x: x <= success_prob_list[i], w)))
        # post-selection
        if n_success >= n_meas - allowance:
            # Bayesian weight
            frequency_list.append(n_success / n_meas)
            n_succeed_samples += 1
        else:
            frequency_list.append(0)

    return frequency_list, n_succeed_samples


def measure_states_qiskit(exp_hamiltonian, simulator, sample_state_list, n_meas, ws_freq, freq_exponent=1):
    success_freq_list = []
    for i in range(len(sample_state_list)):
        # make a circuit
        prep_circ = circ_generation.state_preparation_circ(sample_state_list[i])
        prep_circ = transpile(prep_circ, simulator)
        prep_circ.barrier()
        op_meas_circ = QuantumCircuit(prep_circ.num_qubits, 1)
        op_meas_circ = circ_generation.operation(op_meas_circ, exp_hamiltonian, simulator)
        op_meas_circ = transpile(op_meas_circ, simulator)

        algorithm_circ = prep_circ.compose(op_meas_circ)
        algorithm_circ.measure(0, 0)

        # run on a quantum simulator
        job = simulator.run(algorithm_circ, shots=n_meas)
        counts = job.result().get_counts()

        # store the success frequency
        success_freq_list.append(counts['0'] / n_meas)
        print(f'{i + 1}th state end')
    ws_freq.append(success_freq_list)

    success_freq_list = np.array([freq ** freq_exponent for freq in success_freq_list])
    success_freq_list = success_freq_list / np.sum(success_freq_list)
    if abs(np.sum(success_freq_list) - 1) > 10 ** (-8):
        print('Error has been occur')
        raise ValueError
    return success_freq_list

