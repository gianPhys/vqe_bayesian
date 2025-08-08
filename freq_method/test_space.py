import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from scipy.linalg import expm, eig
import matplotlib.pyplot as plt
from openpyxl import Workbook

from qiskit import QuantumCircuit
from tools import tools_run_setting, tools_sampling, tools_several, molecular_info, tools_main


dim = 32
n_rep = 10
for i in range(n_rep):
    hamiltonian = tools_run_setting.create_hamiltonian(dim)
    eigval, eigvec = eig(hamiltonian)
    eigval = eigval.real
    '''
    ground_index = list(eigval).index(min(eigval))
    ground_vector = eigvec[:, ground_index]
    ground_vector_real = tools_several.ket_vec_to_real_vec(ground_vector)

    sorted_eigval = eigval.copy()
    sorted_eigval.sort()
    second_index = list(eigval).index(sorted_eigval[1])
    second_vector = eigvec[:, second_index]
    second_vector_real = tools_several.ket_vec_to_real_vec(second_vector)
    '''
    upper, lower = tools_run_setting.find_bounds(hamiltonian)
    real_1 = tools_main.real_hamiltonian(hamiltonian, upper, lower)
    real_2 = tools_main.real_hamiltonian(hamiltonian, upper, lower, style='second')
    
    for j in range(len(hamiltonian)):
        jth_vector = tools_several.ket_vec_to_real_vec(eigvec[:, j])
        inner_1 = np.dot(jth_vector, np.dot(real_1, jth_vector))
        inner_2 = np.dot(jth_vector, np.dot(real_2, jth_vector))
        print('==================')
        print(inner_1)
        print(inner_2)
        print('==================')
    print('#########################################')
