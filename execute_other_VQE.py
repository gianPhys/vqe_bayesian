import numpy as np
from scipy.linalg import eigvals

from qiskit_aer import AerSimulator
from qiskit.quantum_info import Statevector
from qiskit_nature.second_q.circuit.library import HartreeFock

from other_VQE import PeruzzoVQE
from object import System
from datafile import save_parameter_data, save_averaged_data, save_mean_std_sem_ci
from molecule import Builder

# ======================================================================
# Keys
#   Scalar keys : stored as DataFrame columns in scalars/part-{rep}.parquet
#   Vector keys : stored as .npy arrays         in vectors/{name}_{rep}.npy
# ======================================================================

SCALAR_KEYS = ['energy', 'fidelity', 'num_generate', 'num_measure']
VECTOR_KEYS = ['parameters', 'iterated_parameters']


# ======================================================================
# Experiment settings
# ======================================================================

hamiltonian_dict = {
    'name': 'h2',
    'strings': ['II', 'XX'],
    'coefficients': [np.pi / 2, 1],
    'reduce': False,
    'distance': None,
}

n_rep   = 10
address = '/home/kwangil/data/'
theme   = 'peruzzo_h2_4000meas_cobyla'


# ======================================================================
# Build Hamiltonian
# ======================================================================

hamiltonian    = System(hamiltonian_dict).generate(quantum=True)
matrix         = hamiltonian.to_operator().to_matrix()
min_eigenvalue = min(eigvals(matrix).real)
builder = Builder(hamiltonian_dict)
problem, mapper = builder._problem_and_mapper(reduce=hamiltonian_dict['reduce'])
mean_direction_circ = hartree_fock_solution = HartreeFock(
    num_spatial_orbitals=problem.num_spatial_orbitals,
    num_particles=problem.num_particles,
    qubit_mapper=mapper,
)

num_particles, num_spatial_orbitals = builder._load_active_space_info()
additional_info = {
    'num_spatial_orbitals': num_spatial_orbitals,
    'num_particles': num_particles,
    'qubit_mapper': mapper,
    'initial_state': hartree_fock_solution,
}

# ======================================================================
# Run & save (one rep at a time — sequential, no parallelism needed here)
# ======================================================================

vqeClass = PeruzzoVQE(hamiltonian.pauli_operator, mean_direction_circ, style='uccsd',
                      additional_info=additional_info, n_iteration=2058)

for rep in range(1, n_rep + 1):
    _, parameters = vqeClass.ansatz()
    phi = np.zeros(len(parameters))
    #phi    = np.ones(len(parameters)) * np.pi #np.random.uniform(-np.pi, np.pi, 8)

    result = vqeClass.optimize(phi, check=Statevector.from_instruction(mean_direction_circ).data,
                               method='COBYLA')

    # result keys: 'energy', 'fidelity', 'parameters', 'iterated_parameters', 'counts'
    # Keep only the four keys we need; discard 'counts'.
    data = {k: result[k] for k in SCALAR_KEYS + VECTOR_KEYS}

    save_parameter_data(data, f'{address}{theme}', rep=rep)#, vector_keys=VECTOR_KEYS)
    print(f'rep {rep} saved.')

# ======================================================================
# Aggregate across reps (scalar keys only — vectors are not averaged)
# ======================================================================

save_mean_std_sem_ci(f'{address}{theme}', keys=SCALAR_KEYS, ci=0.95)
save_averaged_data(f'{address}{theme}', keys=SCALAR_KEYS)

print('All done.')
