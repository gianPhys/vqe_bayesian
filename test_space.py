from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from qiskit.quantum_info import SparsePauliOp
from qiskit.circuit.library import PauliEvolutionGate, Initialize
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2 as Sampler, EstimatorV2 as Estimator, Session
from qiskit_ibm_runtime.fake_provider import FakeBrisbane
from qiskit.visualization import circuit_drawer, plot_histogram

import numpy as np
import matplotlib.pyplot as plt
from object import Matrix
import molecule
from pyscf import gto, scf, mcscf, ao2mo

print(type(False+False), False+True, True+False, True+True)
raise ValueError

distance = 0.735
b = distance / 2
mol = gto.Mole()
mol.build(
    verbose=0,
    atom=[
        ['H', (0, 0, -b)],
        ['H', (0, 0, b)],
    ],
    basis="sto-6g",
    spin=0,
    charge=0,
    symmetry='Dooh',
)
mf = scf.RHF(mol)
mf.scf()
active_space = range(mol.nelectron // 2 - 1, mol.nelectron // 2 + 1)

E1 = mf.kernel()
mx = mcscf.CASCI(mf, ncas=2, nelecas=(1, 1))
mo = mx.sort_mo(active_space, base=0)
E2 = mx.kernel(mo)[:2]

h1e, ecore = mx.get_h1eff()
h2e = ao2mo.restore(1, mx.get_h2eff(), mx.ncas)

builder = molecule.Builder('h2')
H = builder.qubit_hamiltonian_builder(basis='sto-6g')
print(H)
