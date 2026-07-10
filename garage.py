# Comment on the approximated data
'''
260207
This file is generated to obtain the theoretical data of current strategies.
Equations to determine the parameter are:
    infidelity = 0.1
    delta = 0.1
    m = kappa / 4
    n_iter = log(dim) * (dim/2 - 1)**2 / infidelity
    n_a = 5(d-1) / (kappa^2 * infidelity^2) * ln(1/delta)
'''
'''
260209
This file is generated to obtain the theoretical data of current strategies.
Equations to determine the parameter are:
    infidelity = 0.1
    delta = 0.1
    m = kappa*(success prob.) * (sqrt(<W^2>)-<W>) / (<W^2>-<W>^2)
    n_iter = [log(infidelity) - log(epsilon_0^2)] / log(alpha^2)   (epsilon_0=(d-1)/d for random case)
    n_a = 4(d-1) / (kappa^2 * infidelity^2) * ln(1/delta)
    
Additionally, it will be used to compare to the strategy:
    n_a = (n_i-n_f)/(kappa_i-kappa_f) kappa + (kappa_i*n_f - kappa_f*n_i)/(kappa_i-kappa_f).
'''
'''
260209-2
This file is generated to compare the new strategy for n_a to the existing strategy:
    n_a = (n_i-n_f)/(kappa_i-kappa_f) kappa + (kappa_i*n_f - kappa_f*n_i)/(kappa_i-kappa_f)
    
Equations to determine the parameter are:
    kappa_init = 5
    infidelity = 0.1
    delta = 0.1
    m = kappa*(success prob.) * (sqrt(<W^2>)-<W>) / (<W^2>-<W>^2)
    n_iter = [log(infidelity) - log(epsilon_0^2)] / log(alpha^2)   (epsilon_0=(d-1)/d for random case)
'''
'''
Code for checking whether the changed '_find_w_list' is really a function that generates w's 
according to the vMF distribution
import time
kappa = 2000
n_sample = 100000
dim = 1023

w_list = object_re.Sample(dim, n_sample)._find_w_list(kappa)
w_list = [round(w_list[i], 2) for i in range(len(w_list))]
count_num = -1
count_list = []
while abs(count_num - 1.01) > 1e-6:
    count_list.append(w_list.count(count_num))
    count_num += 0.01
    count_num = round(count_num, 2)
count_list = np.array(count_list) / n_sample
x_list = np.linspace(-1, 1, 201)
theory_list = (1 - x_list**2)**((dim-3)/2) * np.exp(kappa * x_list - 1400)
theory_list = theory_list / np.sum(theory_list)
plt.plot(x_list, theory_list, c='b', lw=3)
plt.plot(x_list, count_list, c='r', lw=1.5)
plt.xlim(0.625, 0.875)
plt.show()
'''
'''
Code for checking whether the changed '_rotation_matrix_transpose' is faster than the existing method
import time
kappa = 2000
n_sample = 100000
dim = 2000
mean_direction = np.random.randn(dim)
mean_direction = mean_direction / np.linalg.norm(mean_direction)

start = time.time()
rot_matrix = object.Vector(n_sample, dim)._rotation_matrix_transpose(mean_direction)
elapsed_time = time.time() - start

start2 = time.time()
rot_matrix2 = object_re.Sample(dim, n_sample)._rotation_matrix_transpose(mean_direction)
elapsed_time2 = time.time() - start2
print(rot_matrix.shape, rot_matrix2.shape)

for i in range(len(rot_matrix)):
    for j in range(len(rot_matrix)):
        if abs(rot_matrix[i][j] - rot_matrix2[i][j]) > 1e-8:
            raise ValueError('The values are different')
    print(f'{i} done')

print(f'elapsed time:')
print(f'Existing: {elapsed_time}, New: {elapsed_time2}')
if elapsed_time > elapsed_time2:
    print(f'New function is faster')
else:
    print(f'New function is slow')
'''
'''
260313-Check the assumption for the number of sample (related document: sample_bound by prof.Kim)
kappa = 5
dim = 32
a_value = a_d(kappa, dim)

infidelity_list = [0.001]
delta_list = [0.1, 0.01, 0.001]

n_rep = 500
for i in range(len(infidelity_list)):
    infidelity = infidelity_list[i]
    for j in range(len(delta_list)):
        delta = delta_list[j]
        norms = []
        for _ in range(n_rep):
            mean = Sample(dim, 1).from_uniform().to_array()[0]
            n_gen = int(np.ceil((
                2 * (1 - a_value**2) / (a_value**2 * infidelity) + 4 / (3 * a_value * np.sqrt(infidelity))
            ) * np.log(2 / delta)))

            samples = Sample(dim, n_gen).from_vMF(kappa, mean).to_array()

            estimator = np.average(samples, axis=0)
            if len(estimator) != len(mean):
                raise ValueError("Mismatch")

            difference = estimator - a_value * mean
            norms.append(np.linalg.norm(difference))
        plt.figure(figsize=(16, 9))
        plt.plot(np.arange(n_rep), norms, lw=4, label=r'$||\Delta||$', c='b')
        plt.plot(np.arange(n_rep), np.ones(n_rep) * a_value * np.sqrt(infidelity), lw=4, c='r', label='threshold')

        plt.title(rf'$\varepsilon^2={infidelity}$, $\delta={delta}$', fontsize=30, pad=30)
        plt.xlabel('Trial', fontsize=28)
        plt.ylim(0, a_value * np.sqrt(infidelity) * 8)
        plt.ylabel(r'Norm of the difference $\Delta$', fontsize=24)
        plt.xticks(fontsize=24)
        plt.yticks([a_value * np.sqrt(infidelity)], fontsize=24)

        ax = plt.gca()
        ax.spines['right'].set_color(None)
        ax.spines['top'].set_color(None)
        plt.legend(fontsize=20)
        plt.savefig(f'/home/kwangil/figures/{kappa}kappa_{dim}dim_{infidelity}inf_{delta}delta.png')
        plt.show()
'''
'''
260313-Check whether the new N_g is less than the existing N_g
kappa_list = np.linspace(1, 501, 51)
dims = list(map(int, 2 ** (np.arange(5) * 2 + 2)))
infidelity = 0.1
delta = 0.1

n_gen1_list =[]
n_gen2_list = []
for dim in dims:
    n_gen1_one = []
    n_gen2_one = []
    for kappa in kappa_list:
        a_value = a_d(kappa, dim)
        n_gen1 = int(np.ceil(-4 * (dim-1) / (infidelity**2 * kappa**2) * np.log(delta)))
        n_gen2 = int(np.ceil(
            (2 * (1 - a_value**2) / (a_value**2 * infidelity) + 4 / (3 * a_value * np.sqrt(infidelity))) * np.log(2 / delta)))
        n_gen1_one.append(n_gen1)
        n_gen2_one.append(n_gen2)
    n_gen1_list.append(n_gen1_one)
    n_gen2_list.append(n_gen2_one)

plt.figure(figsize=(16, 9))
for i in range(len(n_gen1_list)):
    plt.plot(kappa_list, n_gen1_list[i], lw=4, label=f'dim={dims[i]}')

plt.title(rf'$\varepsilon^2={infidelity}$, $\delta={delta}$', fontsize=30, pad=30)
plt.xlabel(fr'$\kappa$', fontsize=28)
plt.ylim(0, None)
plt.ylabel(r'$N_g$', fontsize=28)
plt.xticks(fontsize=24)
plt.yticks(fontsize=24)

ax = plt.gca()
ax.spines['right'].set_color(None)
ax.spines['top'].set_color(None)
plt.legend(fontsize=20)
plt.savefig(f'/home/kwangil/figures/ratio/existing_Ng_{infidelity}inf_{delta}delta.png', bbox_inches='tight', transparent=True)
plt.show()
plt.close()

plt.figure(figsize=(16, 9))
for i in range(len(n_gen2_list)):
    plt.plot(kappa_list, n_gen2_list[i], lw=4, label=f'dim={dims[i]}')

plt.title(rf'$\varepsilon^2={infidelity}$, $\delta={delta}$', fontsize=30, pad=30)
plt.xlabel(fr'$\kappa$', fontsize=28)
plt.ylim(0, None)
plt.ylabel(r'$N_g$', fontsize=28)
plt.xticks(fontsize=24)
plt.yticks(fontsize=24)

ax = plt.gca()
ax.spines['right'].set_color(None)
ax.spines['top'].set_color(None)
plt.legend(fontsize=20)
plt.savefig(f'/home/kwangil/figures/ratio/new_Ng_{infidelity}inf_{delta}delta.png', bbox_inches='tight', transparent=True)
plt.show()
plt.close()

plt.figure(figsize=(16, 9))
plt.plot(kappa_list, np.ones(len(kappa_list)), c='k', lw=4)
for i in range(len(n_gen1_list)):
    plt.plot(kappa_list, [n_gen1_list[i][j] / n_gen2_list[i][j] for j in range(len(kappa_list))],
             lw=4, label=f'dim={dims[i]}')

plt.title(rf'$\varepsilon^2={infidelity}$, $\delta={delta}$', fontsize=30, pad=30)
plt.xlabel(fr'$\kappa$', fontsize=28)
plt.ylim(0, 5)
plt.ylabel(r'$N_g^{(exist)}$ / $N_g^{(new)}$', fontsize=28)
plt.xticks(fontsize=24)
plt.yticks(fontsize=24)

ax = plt.gca()
ax.spines['right'].set_color(None)
ax.spines['top'].set_color(None)
plt.legend(fontsize=20)
plt.savefig(f'/home/kwangil/figures/ratio/ratio_{infidelity}inf_{delta}delta.png', bbox_inches='tight', transparent=True)
plt.show()
plt.close()
'''
'''
260316-original code of 'visualize'
from datafile import plot_key_over_reps, plot_key_with_errorbar


# ======================================================================
# Basic settings
# ======================================================================

n_rep = 10
address = '/home/kwangil/data/'
theme = '260316_heh+_bond'

draw_type = 'average'    # 'individual' or 'average'
error_type = 'std'          # 'std', 'sem', 'ci95' (used only when draw_type == 'average')

directories = {
    'heh+_hartree_10initialK_0.3bond': r'$R=0.3$',
    'heh+_hartree_10initialK_0.6bond': r'$R=0.6$',
    'heh+_hartree_10initialK_0.9bond': r'$R=0.9$',
    'heh+_hartree_10initialK_1.2bond': r'$R=1.2$',
    'heh+_hartree_10initialK_1.5bond': r'$R=1.5$',
    'heh+_hartree_10initialK_1.8bond': r'$R=1.8$',
    'heh+_hartree_10initialK_2.1bond': r'$R=2.1$',
    'heh+_hartree_10initialK_2.4bond': r'$R=2.4$',
    'heh+_hartree_10initialK_2.7bond': r'$R=2.7$',
    'heh+_hartree_10initialK_3.0bond': r'$R=3.0$',
}

# Used for ground-energy reference lines in:
#   'energy', 'scaled energy', 'energy error'
hamiltonian_dict = {
    'name': 'heh+',
    'strings': ['i', 'x', 'y'],
    'coefficients': [1, 2, 3],
    'reduce': True,
    'interleave': False,
}


# ======================================================================
# Figure options
# Each entry: [x_lim, y_lim, x_ticks, y_ticks]
# ======================================================================

x_lim = (0, 40)
figure_dict = {
    'a-value': [x_lim, None, None, None],
    'kappa': [x_lim, None, None, None],
    'kappa, predict': [x_lim, None, None, None],
    'kappa, theory': [x_lim, None, None, None],
    'prob_success': [x_lim, None, None, None],
    'prob_accept': [x_lim, None, None, None],
    'num_accept': [x_lim, None, None, None],
    'num_generate': [x_lim, None, None, None],
    'num_measure': [x_lim, None, None, None],
    'num_actual_accept': [x_lim, None, None, None],
    'energy': [x_lim, None, None, None],
    'scaled energy': [x_lim, None, None, None],
    'fidelity': [x_lim, (0.99, 1), None, [0.99, 0.999, 1]],
    'overlap': [x_lim, None, None, None],
}

extra_figure_dict = {
    'energy error': [x_lim, (0, 0.01), None, None],
    'num_measure, cumulative': [x_lim, (0, 1e8), None, None],
    'num_generate, cumulative': [x_lim, (0, 3 * 1e7), None, None],
}


# ======================================================================
# Save location
# ======================================================================

save_root = f'{address}{theme}/'

# ======================================================================
# Plotting
# ======================================================================

if draw_type == 'individual':
    for key, graph_option in figure_dict.items():
        plot_key_over_reps(
            root=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            up_to=n_rep,
            show_mean=True,
            alpha=0.2,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
        )

    for key, graph_option in extra_figure_dict.items():
        plot_key_over_reps(
            root=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            up_to=n_rep,
            show_mean=True,
            alpha=0.2,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
            extra=True,
        )

elif draw_type == 'average':
    for key, graph_option in figure_dict.items():
        plot_key_with_errorbar(
            path=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            error_type=error_type,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
        )

    for key, graph_option in extra_figure_dict.items():
        plot_key_with_errorbar(
            path=address,
            directories=directories,
            key=key,
            graph_option=graph_option,
            error_type=error_type,
            hamiltonian_dict=hamiltonian_dict,
            save_path=save_root,
            extra=True,
        )

else:
    raise ValueError("draw_type must be either 'individual' or 'average'")
'''
'''
260323 - Code to check the system size
from molecule import Builder
    builder = Builder(hamiltonian_dict)
    print(builder.qubit_operator_builder(reduce=hamiltonian_dict['reduce']).num_qubits)
    raise InterruptedError
'''
'''
260323 - bondlength plotting
from object import System
from molecule import Builder

approx = {
    'iteration': False,
    'probability': False,
    'measure': False,
}
heh_bondlength = [0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3.0]
h2_bondlength = [0.135, 0.435, 0.735, 1.035, 1.335, 1.635, 1.935, 2.235, 2.535, 2.835]
bondlength_list = np.linspace(0.135, 2.835, 200)
electron_list = []
repulsion_list = []
ground_list = []
for bond in bondlength_list:
    hamiltonian_dict = {
        'name': 'h2',
        'strings': ['ii', 'xy', 'yz'],
        'coefficients': [1, 2, 3],
        'reduce': False,
        'distance': bond,
        'interleave': False,
    }

    builder = Builder(hamiltonian_dict)
    problem, mapper = builder._problem_and_mapper(reduce=hamiltonian_dict['reduce'])
    energy = System(hamiltonian_dict).generate().energy_gap(0, 0)
    electron_list.append(problem.reference_energy)
    repulsion_list.append(problem.nuclear_repulsion_energy)
    ground_list.append(energy)

# Reference energy, HeH+:
ref_heh = [np.float64(-1.7923407428468616), np.float64(-2.7603052611552186), np.float64(-2.8540437409721258), np.float64(-2.84109731919433), np.float64(-2.823449750033749), np.float64(-2.813782222911337), np.float64(-2.8098137598888626), np.float64(-2.8084193475693158), np.float64(-2.807969732102546), np.float64(-2.8078348804626074)]
# Ground energy, HeH+:
ground_heh = [np.float64(-5.326921140651153), np.float64(-4.533933414335122), np.float64(-4.0385669363977765), np.float64(-3.727387356062728), np.float64(-3.5302522907497993), np.float64(-3.401970713355323), np.float64(-3.313818221967015), np.float64(-3.249402923184109), np.float64(-3.199953063694687), np.float64(-3.1606197028184067)]
# Nuclear repulsion, HeH+:
nuclear_heh = [np.float64(3.5278480728000003), np.float64(1.7639240364000002), np.float64(1.1759493576), np.float64(0.8819620182000001), np.float64(0.70556961456), np.float64(0.5879746788), np.float64(0.5039782961142857), np.float64(0.44098100910000004), np.float64(0.39198311919999995), np.float64(0.35278480728)]
# Data, HeH+:
data_heh = [-5.326851821956145, -4.533875274971682, -4.038517176653661, -3.7273371469038943, -3.530162682086579, -3.401875469187589,
            -3.313747676703727, -3.249342929441206, -3.1998830357111534, -3.160542712979814]
std_heh = [4.3409167746616555e-05, 3.236315240152436e-05, 3.3941168338448953e-05, 4.4960109619395995e-05, 6.446666399275164e-05,
           5.205722139833128e-05, 3.1239626316696535e-05, 3.098992921811579e-05, 4.621327053100354e-05, 4.8169265745586085e-05]


# Reference energy, H2:
ref_h2 = [np.float64(1.3716478727826065), np.float64(-0.9659494032728109), np.float64(-1.116998996754004), np.float64(-1.0560728828592472), np.float64(-0.9619597408310354), np.float64(-0.8719352735468273), np.float64(-0.7975707409744965), np.float64(-0.7405940910919382), np.float64(-0.6987307120969546), np.float64(-0.6686670525854667)]
# Ground energy, H2:
ground_h2 = [np.float64(-2.5543196984111933), np.float64(-2.1930018519427104), np.float64(-1.8572750302023797), np.float64(-1.604914284898035), np.float64(-1.424427290218006), np.float64(-1.3026199965358158), np.float64(-1.2256370253237496), np.float64(-1.1771022851793138), np.float64(-1.144469319874763), np.float64(-1.1206904158799942)]
# Nuclear repulsion, H2:
nuclear_h2 = [np.float64(3.9198311920000006), np.float64(1.216499335448276), np.float64(0.7199689944489797), np.float64(0.5112823293913045), np.float64(0.3963874239101124), np.float64(0.3236557864954128), np.float64(0.2734765947906977), np.float64(0.23676832703355705), np.float64(0.20874840667455621), np.float64(0.1866586281904762)]
# Data, H2:
data_h2 = [-2.553596806730902, -2.192529490887819, -1.856970909867148, -1.604703155895314, -1.424224795836571, -1.3024686897088715,
           -1.225508320894721, -1.176990464038805, -1.1443637882433682, -1.1205866618532863]
std_h2 = [0.00020557486564197925, 0.00015679266723550914, 7.681384761762321e-05, 4.751532612461164e-05, 7.995196811545006e-05,
           4.377222946862753e-05, 3.275858684183343e-05, 2.533257702254415e-05, 2.602808198513363e-05, 2.2714112095602257e-05]

#plt.plot(np.arange(10)+1, np.array(ref_heh),
#         label=r'HF, $HeH^+$', c='r')
#plt.plot(np.arange(10)+1, np.array(ground_heh)+np.array(nuclear_heh),
#         label=r'Ground, $HeH^+$', c='orange')
plt.figure(figsize=(16, 9))
plt.plot(bondlength_list, np.array(electron_list),
         label=r'HF, $H_2$', c='r', lw=4, alpha=0.8)
plt.plot(bondlength_list, np.array(ground_list)+np.array(repulsion_list),
         label=r'Ground, $H_2$', c='g', lw=4, alpha=0.8)
plt.errorbar(h2_bondlength, np.array(data_h2)+np.array(nuclear_h2), yerr=std_h2, c='b',
             ecolor='b', elinewidth=4, marker='D', ms=12, linewidth=0, label='Algorithm', capsize=12, capthick=2)

plt.xlabel("Bond length", fontsize=28)
plt.ylabel('Energy', fontsize=28)
#plt.ylim(-2.87, -2.75)
plt.xticks(fontsize=24)
plt.yticks(fontsize=24)
plt.tick_params(direction='in')
#plt.grid()
ax = plt.gca()
ax.spines["top"].set_color(None)
ax.spines["right"].set_color(None)
plt.legend(fontsize=18)

plt.savefig('/home/kwangil/figures/energy curve_h2', bbox_inches='tight', transparent=True)
plt.show()
'''
'''
260330-revised 'other_VQE' code
import numpy as np
from dataclasses import dataclass
from scipy.optimize import minimize
from qiskit.circuit import QuantumCircuit, ParameterVector
from qiskit.quantum_info import SparsePauliOp
from qiskit_ibm_runtime import EstimatorV2 as Estimator
from qiskit_aer import AerSimulator

@dataclass
class PeruzzoVQE:
    hamiltonian: SparsePauliOp
    initial_state: QuantumCircuit
    shots: int = 4000
    n_iteration: int = 100

    def __post_init__(self):
        self.backend = AerSimulator()
        self.n_qubit = self.hamiltonian.num_qubits
        self.estimator = Estimator(mode=self.backend)
        self.estimator.options.default_shots = self.shots

    def hadamard_prime(self, qc, qubit):
        qc.s(qubit)
        qc.h(qubit)
        qc.s(qubit)

    def photonic_op(self, qc, qubit, theta, phi, reverse=False):
        """SU(2) unit mapping phase shifters to gates."""
        if not reverse:
            self.hadamard_prime(qc, qubit)
            qc.rz(theta, qubit)
            self.hadamard_prime(qc, qubit)
            qc.rz(phi, qubit)
        else:
            qc.rz(phi, qubit)
            self.hadamard_prime(qc, qubit)
            qc.rz(theta, qubit)
            self.hadamard_prime(qc, qubit)

    def get_measurement_offsets(self, pauli_str):
        """
        Returns fixed (theta, phi) offsets for Group 3 (Control)
        and the additive offset for Group 2 (Target).
        Values below are placeholders; actual offsets depend on
        the photonic chip's calibration for X, Y, Z.
        """
        offsets = {'X': (np.pi/2, 0), 'Y': (np.pi/2, np.pi/2), 'Z': (0, 0)}
        # Control qubit (Group 3: phi5, phi6) uses these directly
        control_offset = offsets.get(pauli_str[0], (0, 0))
        # Target qubit (Group 2: phi7, phi8) adds these to variational params
        target_offset = offsets.get(pauli_str[1], (0, 0))
        return control_offset, target_offset

    def build_ansatz(self, pauli_str):
        """Builds circuit combining 6 variational and 2 fixed parameters."""
        qc = QuantumCircuit(self.n_qubit)
        v = ParameterVector('v', length=6) # 6 Variational params

        c_off, t_off = self.get_measurement_offsets(pauli_str)

        # Group 1: Pure State Params (phi1, phi2, phi3, phi4)
        self.photonic_op(qc, 0, v[0], v[1], reverse=False)
        self.photonic_op(qc, 1, v[2], v[3], reverse=False)

        qc.cx(0, 1)

        # Group 3: Pure Measurement (Control qubit: phi5, phi6)
        self.photonic_op(qc, 0, c_off[0], c_off[1], reverse=True)

        # Group 2: Mixed State+Measurement (Target qubit: phi7, phi8)
        self.photonic_op(qc, 1, v[4] + t_off[0], v[5] + t_off[1], reverse=True)

        return self.initial_state.compose(qc)

    def cost_function(self, variational_params):
        total_energy = 0
        for pauli, coeff in self.hamiltonian.label_iter():
            # Generate a specific circuit for this Pauli measurement
            ansatz = self.build_ansatz(pauli)
            # Measure expectation value of the specific Pauli term
            pub = (ansatz, SparsePauliOp(pauli))
            job = self.estimator.run([pub], precision=0.01)
            result = job.result()[0].data.evs
            total_energy += coeff.real * result
        return float(total_energy)

    def optimize(self):
        # Optimizer only handles 6 parameters
        initial_guess = np.random.uniform(0, 2*np.pi, 6)
        res = minimize(self.cost_function, initial_guess, method='Nelder-Mead')
        return res
'''
'''
360331-renewed code of 'other_VQE'
import numpy as np
from dataclasses import dataclass
from functools import wraps
from scipy.optimize import minimize
from qiskit.circuit import QuantumCircuit, ParameterVector
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit_ibm_runtime import EstimatorV2 as Estimator
from qiskit_aer import AerSimulator

from object import Matrix

@dataclass
class PeruzzoVQE:
    hamiltonian: SparsePauliOp
    initial_state: QuantumCircuit
    shots: int = 4000
    n_iteration: int = 100

    def __post_init__(self):
        self.backend = AerSimulator()
        self.n_qubit = self.hamiltonian.num_qubits
        self.estimator = Estimator(mode=self.backend)
        self.estimator.options.default_shots = self.shots

        self.energy_values = []
        self.parameters = []
        self.iterated_parameters = []
        self.count = 0
        self.counts = []
        self.num_generate = []
        self.num_measure = []
        self.ground_state = Matrix(self.hamiltonian.to_matrix()).ground_state(quantum=True).to_array()
        self.fidelity = []

    # It is used as a decorator
    def reset(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            result = func(self, *args, **kwargs)
            self.energy_values = []
            self.parameters = []
            self.iterated_parameters = []
            self.count = 0
            self.counts = []
            self.fidelity = []
            self.num_generate = []
            self.num_measure = []
            return result
        return wrapper

    def hadamard_prime(self, qc, qubit):
        qc.s(qubit)
        qc.h(qubit)
        qc.s(qubit)

    def photonic_op(self, qc, qubit, theta, phi, reverse=False):
        """SU(2) unit mapping phase shifters to gates."""
        if not reverse:
            self.hadamard_prime(qc, qubit)
            qc.rz(theta, qubit)
            self.hadamard_prime(qc, qubit)
            qc.rz(phi, qubit)
        else:
            qc.rz(phi, qubit)
            self.hadamard_prime(qc, qubit)
            qc.rz(theta, qubit)
            self.hadamard_prime(qc, qubit)

    def get_measurement_offsets(self, pauli_str):
        """
        Returns fixed (theta, phi) offsets for Group 3 (Control)
        and the additive offset for Group 2 (Target).
        Values below are placeholders; actual offsets depend on
        the photonic chip's calibration for X, Y, Z.
        """
        offsets = {'X': (np.pi/2, 0), 'Y': (np.pi/2, np.pi/2), 'Z': (0, 0)}
        # Control qubit (Group 3: phi5, phi6) uses these directly
        control_offset = offsets.get(pauli_str[0], (0, 0))
        # Target qubit (Group 2: phi7, phi8) adds these to variational params
        target_offset = offsets.get(pauli_str[1], (0, 0))
        return control_offset, target_offset

    def build_ansatz(self, pauli_str, measure=True):
        """Builds circuit combining 6 variational and 2 fixed parameters."""
        qc = QuantumCircuit(self.n_qubit)
        v = ParameterVector('v', length=6) # 6 Variational params

        c_off, t_off = self.get_measurement_offsets(pauli_str)

        # Group 1: Pure State Params (phi1, phi2, phi3, phi4)
        self.photonic_op(qc, 0, v[0], v[1], reverse=False)
        self.photonic_op(qc, 1, v[2], v[3], reverse=False)

        qc.cx(0, 1)

        if measure:
            # Group 3: Pure Measurement (Control qubit: phi5, phi6)
            self.photonic_op(qc, 0, c_off[0], c_off[1], reverse=True)

            # Group 2: Mixed State+Measurement (Target qubit: phi7, phi8)
            self.photonic_op(qc, 1, v[4] + t_off[0], v[5] + t_off[1], reverse=True)
        else:
            # Group 3 remove: The measurement is not performed

            # Group 2: Only the parameters for generating the state
            self.photonic_op(qc, 1, v[4], v[5], reverse=True)

        return self.initial_state.compose(qc)

    def cost_function(self, variational_params):
        total_energy = 0
        for pauli, coeff in self.hamiltonian.label_iter():
            # Generate a specific circuit for this Pauli measurement
            ansatz = self.build_ansatz(pauli)
            # Measure expectation value of the specific Pauli term
            pub = (ansatz, SparsePauliOp(pauli), [variational_params])
            job = self.estimator.run([pub], precision=0.01)
            result = job.result()[0].data.evs
            total_energy += coeff.real * result

        self.energy_values.append(float(total_energy))
        self.parameters.append(variational_params)
        self.num_generate.append(4)
        self.num_measure.append(self.shots)

        substituted_qc = self.build_ansatz('XX', measure=False).assign_parameters(variational_params)
        generated_state = Statevector.from_circuit(substituted_qc)
        self.fidelity.append(float(abs(np.vdot(generated_state, self.ground_state)) ** 2))

        return float(total_energy)

    @reset
    def optimize(self, initial_guess, check=None):
        def monitoring_callback(input):
            print('called')
            self.iterated_parameters.append(list(input))

        # Check
        if check is not None:
            substituted_qc = self.build_ansatz('XX', measure=False).assign_parameters(initial_guess)
            generated_state = Statevector.from_circuit(substituted_qc).data
            # Fidelity between Hartree-Fock state and the generated state
            if abs(np.vdot(generated_state, check) ** 2 - 1) > 1e-10:
                raise ValueError("Please check whether the circuit generates the desired state.")

        # Optimizer only handles 6 parameters
        #initial_guess = np.random.uniform(0, 2*np.pi, 6)
        res = minimize(
            self.cost_function,
            initial_guess,
            method='Nelder-Mead',
            tol=1e-10,
            callback=monitoring_callback,
            options={'maxfev': self.n_iteration, 'disp': True}    # fev: function evaluation
        )
        print('======================')
        print(res.fun)
        data_dict = {
            'energy': self.energy_values,
            'parameters': self.parameters,
            'iterated_parameters': self.iterated_parameters,
            'fidelity': self.fidelity,
            'counts': self.counts,
            'num_generate': self.num_generate,
            'num_measure': self.num_measure,
        }
        return data_dict

'''
'''
260401-Energy spectrum of molecules
matrix = System(hamiltonian_dict).generate()
print(System(hamiltonian_dict).generate(quantum=True).to_operator().num_qubits)
matrix = matrix.as_scaled().matrix
eigvals = np.linalg.eigvals(matrix)
eigvals = eigvals.real
eigvals.sort()
eigvals = np.cos(eigvals)
print(eigvals[0] - eigvals[1])
color = np.arange(len(eigvals))


fig = plt.figure(figsize=(9, 16))
for i in range(len(eigvals)):
    plt.plot([0, 5], [eigvals[i], eigvals[i]])
plt.yticks(eigvals)
plt.ylim(1, 0)
plt.savefig('/home/kwangil/figures/scaled_cos_spectrum_o2.png')
plt.show()
'''

