import numpy as np
from scipy.special import lambertw
from dataclasses import dataclass
from typing import Any
from qiskit.quantum_info import Statevector
from object import Vector, Matrix
import operation


@dataclass
class Parameter:
    hamiltonian: Any
    kappa: float
    mean_direction: np.ndarray | list | Statevector
    infidelity: float
    delta: float
    approx: dict | bool
    device: Any

    current_iteration: int = 0

    def __post_init__(self):
        # Post-processing
        if type(self.mean_direction) == Statevector:
            self.mean_direction = self.mean_direction.data
        if self.hamiltonian.num_qubits == int(np.log2(len(self.mean_direction))):
            self.mean_direction = Vector(self.mean_direction).to_real().to_array()[0]
        if self.mean_direction[0].real < 0:
            self.mean_direction = -self.mean_direction.real
        else:
            self.mean_direction = self.mean_direction.real

        # Some parameter setting
        self.dim = len(self.mean_direction)
        self.n_qubit = int(np.log2(self.dim / 2))
        self._update_kappa = False
        self._is_unit_length()
        self.ground_state = Matrix(self.hamiltonian.to_matrix()).ground_state(quantum=True).to_array()
        self.total_n_iteration = self.n_iteration()

        self.qubit_matrix = self._to_matrix(real=False)
        self.real_matrix = self._to_matrix()

        ########## When we limit the number of vectors that are used ##########
        self.n_measure_for_n_gen = 4
        #a_th = operation.a_d(self.threshold_kappa(), self.dim)
        n_acc_th = \
            -4 * (self.dim - 1) / (self.infidelity**2 * self.kappa**2) * np.log(self.delta)
            #(2 * (1 - a_th**2) / (a_th**2 * self.infidelity) + 4 / (3 * a_th * np.sqrt(self.infidelity))) * np.log(2 / self.delta)
        while True:
            self.n_gen = int(
                n_acc_th * (2 ** self.n_measure_for_n_gen)
            )
            self.n_gen_perIter = int(np.ceil(self.n_gen / 150)) #self.n_iteration()))
            if self.n_gen_perIter > 2:
                break
            self.n_measure_for_n_gen += 1

        ########## When we limit the number of vectors that are used ##########
        self.num_actual_accept = 0
        self.data = {
            'a-value': [operation.a_d(self.kappa, self.dim)],
            'kappa': [self.kappa],
            'kappa, predict': [self.kappa],
            'kappa, theory': [self.kappa],
            'mean direction': [self.mean_direction],
            'mean direction, predict': [self.mean_direction],
            'mean direction, theory': [self.mean_direction],
            'prob_success': [self.probability_success(self.mean_direction)],
            'prob_accept': [self.probability_accept(self.mean_direction)],
            'num_accept': [self.n_accept()],
            'num_generate': [self.n_generate()],
            'num_measure': [self.n_measure()],
            'num_actual_accept': [0],
            'energy': [self.energy()],
            'scaled energy': [self.energy(scaled=True)],
            'fidelity': [self.fidelity(self.mean_direction)],
            'overlap': [0],
            'infidelity': [self.infidelity]
        }

    def energy(self, scaled=False):
        mean_direction_ket = Vector(self.mean_direction).to_ket().to_array()[0]
        if scaled:
            upper_bound, lower_bound = Matrix(self.hamiltonian).find_bounds()
            scaled_energy_value = (self.expectation_value(mean_direction_ket, real=False) - lower_bound) \
                                  * (np.pi/2) / (upper_bound - lower_bound)
            if abs(scaled_energy_value - scaled_energy_value.real) > 1e-10:
                raise ValueError('The energy value is not real')
            return scaled_energy_value.real
        energy_value = self.expectation_value(mean_direction_ket, real=False)
        if abs(energy_value - energy_value.real) > 1e-10:
            raise ValueError('The energy value is not real')
        return energy_value.real

    def expectation_value(self, vectors, real=True, power=1):
        matrix = self.real_matrix if real else self.qubit_matrix
        matrix = np.linalg.matrix_power(matrix, power)

        v = np.asarray(vectors)
        # Single vector (1-D): fall back to a scalar result
        if v.ndim == 1:
            return np.vdot(v, np.dot(matrix, v))

        # Batch of vectors (2-D, shape (n, dim)):
        # mv[i] = matrix @ v[i]  ->  expectation[i] = v[i]^† · mv[i]
        mv = v @ matrix.T                              # (n, dim)
        return np.einsum('ij,ij->i', v.conj(), mv)    # (n,)  — complex in general

    def fidelity(self, vector):
        if len(self.ground_state) != len(vector):
            vector = Vector(vector).to_ket().to_array()
        return abs(np.vdot(self.ground_state, vector)) ** 2

    def k_matrix(self):
        real_expectation = self.expectation_value(self.mean_direction)
        success_probability = 0.5 * (1 + real_expectation)
        num_meas = self.n_measure()
        return num_meas / success_probability * (self.real_matrix - real_expectation * np.eye(self.dim))

    def n_accept(self, allowed_n_vector=1e+7):
        # number = -4 * (self.dim - 1) / (self.infidelity**2 * self.kappa**2) * np.log(self.delta)
        number = -(self.dim-1) / (self.kappa * self.infidelity) \
                 * lambertw(-self.delta ** (2/self.dim-1) / np.log(1), -1)
        if number > allowed_n_vector:
            number = allowed_n_vector
        return number

    def n_generate(self, allowed_n_vector=1e+7):
        n_gen = int(np.ceil(self.n_accept() / self.probability_accept(self.mean_direction)))
        #n_gen = self.n_gen_perIter
        if n_gen > allowed_n_vector:
            n_gen = int(allowed_n_vector)
        return n_gen

    def n_iteration(self):
        if self.approx['iteration']:
            return int(5 * self.dim ** 2 * np.log(1 / self.infidelity))
        else:
            matrix = Matrix(self._to_matrix(real=False))
            energy_difference = matrix.energy_gap(0, 1, style='cos')
            ground_energy = matrix.energy_gap(0, 0, style='cos')

            alpha_square = 1 - energy_difference ** 2 / (ground_energy ** 2 + 0.25)
            return int(np.ceil((np.log(self.infidelity) - np.log((self.dim - 1) / self.dim)) / np.log(alpha_square)))

    def n_measure(self):
        approximate_n_meas = self.approx['measure']
        if approximate_n_meas:
            return int(np.floor(self.kappa / 4))#min(self.n_measure_for_n_gen, int(np.floor(self.kappa / 4)))
        else:
            expectation_w = self.expectation_value(self.mean_direction)
            expectation_w_square = self.expectation_value(self.mean_direction, power=2)
            prob_success = 0.5 * (1 + expectation_w)

            value = int(np.floor((self.kappa * prob_success) / (np.sqrt(expectation_w_square) + expectation_w)))
            if value < 2:
                value = 2
            # totest
            #if value > self.n_measure_for_n_gen:
            #    value = self.n_measure_for_n_gen
            return value

    def overlap(self, updated_mean_direction):
        mean_direction_ket = Vector(self.mean_direction).to_ket().to_array()
        updated_mean_direction_ket = Vector(updated_mean_direction).to_ket().to_array()
        value = abs(np.vdot(mean_direction_ket, updated_mean_direction_ket))
        self.data['overlap'].append(value)
        return value

    def probability_accept(self, vectors) -> float:
        success_probability = self.probability_success(vectors)   # 'approx' option was already applied
        n_meas = self.n_measure()
        return success_probability ** n_meas

    def probability_success(self, vectors):
        expectation = np.asarray(self.expectation_value(vectors))
        probability = 0.5 * (1 + expectation)
        '''
        try:
            for i in range(len(probability)):
                if probability[i] > 1:
                    print(f'probability: {probability[i]}')
                    print(f'expectation value: {self.expectation_value(vectors[i])}')
                    print(f'check: {np.linalg.norm(vectors[i])}')
                    raise ValueError('The probability cannot be over 1.')
        except:
            if probability > 1:
                print(f'probability: {probability}')
                print(f'expectation value: {self.expectation_value(vectors)}')
                print(f'check: {np.linalg.norm(vectors)}')
                raise ValueError('The probability cannot be over 1.')
        '''
        if not self.approx['probability']:
            return probability

        trials = np.random.rand(*probability.shape, 100)
        return (trials <= probability[..., None]).mean(axis=-1)

    def save_parameters(self, group):
        # Available option: 'predict', 'theory', 'end'
        if group == 'predict':
            kappa_predict, mean_direction_predict = self.update_kappa_mean_direction_theory()
            self.data['kappa, predict'].append(kappa_predict)
            self.data['mean direction, predict'].append(mean_direction_predict)
            del kappa_predict, mean_direction_predict
        elif group == 'theory':
            self.data['kappa, theory'].append(self.kappa)
            self.data['mean direction, theory'].append(self.mean_direction)
        elif group == 'end':
            self.data['a-value'].append(operation.a_d(self.kappa, self.dim))
            self.data['kappa'].append(self.kappa)
            self.data['mean direction'].append(self.mean_direction)
            self.data['prob_success'].append(self.probability_success(self.mean_direction))
            self.data['prob_accept'].append(self.probability_accept(self.mean_direction))
            self.data['num_accept'].append(self.n_accept())
            self.data['num_generate'].append(self.n_generate())
            self.data['num_measure'].append(self.n_measure())
            self.data['num_actual_accept'].append(self.num_actual_accept)
            self.data['energy'].append(self.energy())
            self.data['scaled energy'].append(self.energy(scaled=True))
            self.data['fidelity'].append(self.fidelity(self.mean_direction))
            self.data['infidelity'].append(self.infidelity)

            self.current_iteration += 1

    def update_kappa(self, updated_mean_direction):
        overlap = self.overlap(updated_mean_direction)
        if overlap >= 0.7:
            self._update_kappa = True

        if not self._update_kappa:
            return self.kappa

        denominator = max(abs(np.dot(self.mean_direction, updated_mean_direction)), 1e-8)
        updated_kappa = self.kappa / denominator
        return updated_kappa

    def update_kappa_mean_direction_theory(self):
        matrix_k = self.k_matrix()
        mean_direction = np.dot(self.kappa * np.eye(len(matrix_k)) + matrix_k, self.mean_direction)
        kappa = np.linalg.norm(mean_direction)
        mean_direction /= kappa
        if abs(np.linalg.norm(mean_direction) - 1) > 1e-8:
            raise ValueError
        if mean_direction[0].real < 0:
            mean_direction = -mean_direction

        return kappa, mean_direction

    def _is_unit_length(self):
        if abs(np.linalg.norm(self.mean_direction) - 1) > 1e-8:
            raise ValueError

    def _to_matrix(self, real=True):
        if real:
            return Matrix(self.hamiltonian.to_matrix()).as_real().to_array()
        else:
            return Matrix(self.hamiltonian.to_matrix()).to_array()

    ########## When we limit the number of vectors that are used ##########
    def threshold_kappa(self):
        kappa_dict = {
            4: 15,
            8: 34,
            16: 72,
            32: 148,
            64: 299,
            128: 603,
            256: 1209,
            512: 2422,
            1024: 4847,
            2048: 9697,
            4096: 19398,
            8192: 38800,
            16384: 77605,
            32768: 193306
        }
        return kappa_dict[self.dim]
    ########## When we limit the number of vectors that are used ##########
