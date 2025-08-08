import numpy as np
'''--------------------'''
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import StatePreparation
from qiskit.quantum_info import Operator
from qiskit.visualization import circuit_drawer
from tools import tools_several


def combined_circ(state, simulator, hamiltonian, ancilla=False):
    # make a circuit
    n_ancilla = 1 if ancilla else 0
    prep_circ = state_preparation_circ(n_ancilla, state)
    prep_circ = transpile(prep_circ, simulator)
    prep_circ.barrier()
    prep_circ.id(range(1 + n_ancilla, prep_circ.num_qubits))
    prep_circ.barrier()

    op_circ = QuantumCircuit(prep_circ.num_qubits, 1)
    op_circ = operation(n_ancilla, op_circ, hamiltonian)
    op_circ = transpile(op_circ, simulator)
    return prep_circ.compose(op_circ)


# Do the controlled operation and measurement
def operation(circ, exp_hamiltonian, simulator):
    # controlled-U gate
    n_using_qubit = circ.num_qubits
    qc = QuantumCircuit(n_using_qubit, 1)
    u_gate = Operator(exp_hamiltonian).to_instruction()
    cu_gate = u_gate.control(1)
    qc.append(cu_gate, range(n_using_qubit))
    circ.compose(qc, inplace=True)
    circ = transpile(circ, simulator)
    # measurement part
    circ.barrier()
    qc = QuantumCircuit(n_using_qubit, 1)
    qc.h(0)
    qc = transpile(qc, simulator)
    circ.compose(qc, inplace=True)
    return circ


def state_preparation_circ(state):
    q_state = tools_several.real_vec_to_ket_vec(state)
    dim = int(np.log2(len(q_state)))

    # quantum circuit
    qc = QuantumCircuit(dim + 1, 1)
    # control qubit
    qc.h(0)
    # target qubit
    # ansatz = EfficientSU2(dim).decompose()
    ansatz = StatePreparation(q_state, label='Prep')
    qc.compose(ansatz, qubits=range(1, dim + 1), inplace=True)
    return qc
