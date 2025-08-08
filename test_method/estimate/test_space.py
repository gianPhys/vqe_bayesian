import numpy as np
from scipy.linalg import expm, eig, eigvals
from scipy.special import iv
from math import floor
from openpyxl import load_workbook, Workbook
import os
import platform
from tools.tools_several import ket_vec_to_real_vec, ket_vec_to_skewed_real_vec, find_ground_state
from tools.tools_estimate import value_estimate, real_hamiltonian, sample_states, estimate_prob
import matplotlib.pyplot as plt


hamiltonian = np.array([[1, 0], [0, -1]]) + np.pi/2 * np.eye(2)
upper, lower = np.pi, 0
ground_state = find_ground_state(hamiltonian)
real_hamiltonian = real_hamiltonian(hamiltonian, upper, lower, style='second')

dim = len(real_hamiltonian)
n_sample = 2700000
n_trial = 20

upper_bounds = []
lower_bounds = []
estimated_values = []
n_meass = []
inner_prod_list = []
kappas = np.linspace(1, 100, n_trial)

for i in range(n_trial):
    kappa = kappas[i]
    mean_vector = np.random.randn(dim)
    mean_vector /= np.linalg.norm(mean_vector)
    samples = sample_states(kappa, mean_vector, dim, n_sample)

    n_meas = np.ceil((np.random.rand()+0.000001) * 50)
    n_meass.append(n_meas)
    
    estimated_prob = estimate_prob(real_hamiltonian, samples, 20, n_meas)
    inner_prod_list.append(np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector)))

    expected_val_of_expec = iv(dim/2, kappa) / (kappa * iv(dim/2-1, kappa)) * np.trace(real_hamiltonian)
    expected_val_of_expec += iv(dim/2+1, kappa) / iv(dim/2-1, kappa) * np.dot(mean_vector, np.dot(real_hamiltonian, mean_vector))

    lower_bound = (1 + n_meas * expected_val_of_expec) / 2**n_meas
    upper_bound = (1 + (2**n_meas - 1) * expected_val_of_expec) / 2**n_meas

    upper_bounds.append(upper_bound)
    lower_bounds.append(lower_bound)
    estimated_values.append(estimated_prob)
    print(i)
    

plt.figure(figsize=(16, 9))
plt.plot(np.arange(n_trial)+1, estimated_values, lw=4, label='estimation')
plt.plot(np.arange(n_trial)+1, upper_bounds, lw=4, label='upper bound')
plt.plot(np.arange(n_trial)+1, lower_bounds, lw=4, label='lower bound')

plt.xlabel('Trials')
plt.ylabel('Accepting probability')
plt.legend()
plt.grid()
plt.savefig('/home/dksrhkd/vqe_bayesian/datas/fig1.png')


plt.figure(figsize=(16, 9))
plt.plot(np.arange(n_trial)+1, n_meass, lw=4)

plt.xlabel('Trials')
plt.ylabel('Number of measurements')
plt.grid()
plt.savefig('/home/dksrhkd/vqe_bayesian/datas/fig2.png')

plt.figure(figsize=(16, 9))
plt.plot(np.arange(n_trial)+1, (np.array(upper_bound) - np.array(estimated_values))*1000, lw=4)#, label='estimation')
#plt.plot(np.arange(n_trial)+1, upper_bounds, lw=4, label='upper bound')

plt.xlabel('Trials')
plt.ylabel('Difference')
#plt.legend()
plt.grid()
plt.savefig('/home/dksrhkd/vqe_bayesian/datas/fig3.png')
plt.figure(figsize=(16, 9))
plt.plot(np.arange(n_trial)+1, (np.array(estimated_values) - np.array(lower_bounds))*1000, lw=4, label='estimation')

plt.xlabel('Trials')
plt.ylabel('Difference')
plt.grid()
plt.savefig('/home/dksrhkd/vqe_bayesian/datas/fig4.png')
