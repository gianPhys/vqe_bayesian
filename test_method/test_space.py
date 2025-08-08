import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from scipy.linalg import expm, eig, eigvals
from scipy.special import iv
import matplotlib.pyplot as plt
from openpyxl import Workbook, load_workbook
import platform
import time
import os

from qiskit import QuantumCircuit
import data_info
from tools import tools_run_setting, tools_sampling, tools_several, molecular_info, tools_main


kappa = np.linspace(0.1, 700, 1000)
dim = (np.arange(10)+1) * 4

plt.figure(figsize=(16, 9))
for i in range(len(dim)):
    a = tools_several.a_p(kappa, dim[i])
    plt.plot(kappa, a, lw=2, label=f'dim: {int(dim[i])}')

plt.xlim(0, 701)
plt.ylim(0.9, 1)
plt.grid()
plt.legend()
plt.savefig('/home/dksrhkd/vqe_bayesian/datas/figure.png')
