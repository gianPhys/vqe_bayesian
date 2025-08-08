import numpy as np
from qiskit import QuantumCircuit, transpile
import circ_generation
from qiskit.visualization import circuit_drawer


# main function for measuring the sampled states
def measure_states(r_hamiltonian, sample_state_list, n_meas, ws_freq, freq_exponent=1):
    success_prob_list = [(1 + np.matmul(sample_state_list[j],
                                        np.matmul(r_hamiltonian, sample_state_list[j]))) * 0.5
                         for j in range(len(sample_state_list))]
    
    success_freq_list = [prob ** freq_exponent for prob in success_prob_list]    # for theoretical likelihood
    success_freq_list = success_freq_list / np.sum(success_freq_list)

    # success_freq_list = get_success_freq(success_prob_list, n_meas, freq_exponent, ws_freq)
    return success_freq_list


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


# obtain the frequencies of the sampled states
def get_success_freq(prob_list, n_meas, freq_exponent, ws):
    success_freq_list = []
    for i in prob_list:
        w = np.random.rand(n_meas)
        n_success = len(list(filter(lambda x: x <= i, w)))
        success_freq_list.append(n_success / n_meas)
    ws.append(success_freq_list)

    success_freq_list = np.array([freq ** freq_exponent for freq in success_freq_list])
    success_freq_list = success_freq_list / np.sum(success_freq_list)
    if abs(np.sum(success_freq_list) - 1) > 10 ** (-8):
        print('Error has been occur')
        raise ValueError
    if len(success_freq_list) != len(prob_list):
        print('Error!')
        raise ValueError
    return success_freq_list
