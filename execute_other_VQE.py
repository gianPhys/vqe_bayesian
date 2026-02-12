import numpy as np
from scipy.linalg import eigvals
from openpyxl import Workbook

from qiskit_aer import AerSimulator

from other_VQE import PeruzzoVQE, IQPE_VQE, save_data
from object import Matrix


backend = AerSimulator()

hamiltonian_dict = {
    'name': 'heh+',
    'strings': ['II', 'XX'],
    'coefficients': [np.pi/2, 1],
    'bond length': None
}

hamiltonian = Matrix(hamiltonian_dict).generate(quantum=True)
#vqeClass = IQPE_VQE(hamiltonian.show())
matrix = hamiltonian.pauli_operator.to_matrix()
min_eigenvalue = min(eigvals(matrix).real)

wb = Workbook()
ws_energy = wb.active
ws_energy.title = 'energy'
ws_fidelity = wb.create_sheet('fidelity')
ws_parameters = wb.create_sheet('parameters')
ws_iterated_parameters = wb.create_sheet('iterated parameters')
'''
vqeClass = IQPE_VQE(hamiltonian.show(), t_evolution=1.0, T=1.0, n_particle=8, n_step=60)
best_parameters, history = vqeClass.run_swarm_optimization()

'''
###################### Peruzzo VQE ######################
vqeClass = PeruzzoVQE(hamiltonian.pauli_operator, shots=44867)
ansatz, params = vqeClass.ansatz
for rep in range(10):
    phi = np.random.uniform(-np.pi, np.pi, 8)

    result = vqeClass.optimize(phi)

    energy_data = result['energy']
    parameter_data = result['parameters']
    fidelity_data = result['fidelity']
    iterated_parameter_data = result['iterated_parameters']

    save_data(ws_energy, energy_data)
    save_data(ws_fidelity, fidelity_data)
    save_data(ws_parameters, parameter_data)
    save_data(ws_iterated_parameters, iterated_parameter_data)
    ws_iterated_parameters.append(['New'])

wb.save('data/peruzzo_400iter.xlsx')
wb.close()
