import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from scipy.linalg import expm, eig, eigvals
import matplotlib.pyplot as plt
from openpyxl import Workbook, load_workbook
import time
import os

from qiskit import QuantumCircuit
from tools import tools_run_setting, tools_sampling, tools_several, molecular_info, tools_main

def save_data(lists):
    for i in range(len(lists)):
        lists[i].append(2)


lists = [[1]]
save_data(lists)
print(lists)
