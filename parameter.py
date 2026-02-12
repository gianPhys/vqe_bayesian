import numpy as np
from object import GeneratedVector, Matrix, Vector
import operation
import time


class Parameter:
    def __init__(
            self,
            kappa: float,
            mean_direction,
            infidelity: float,
            delta: float,
            current_iteration: int,
            matrix_dict: dict,
            approx: dict,
            quantum: bool,
            device: str    # It is meaningful when quantum is 'True'
    ):
        self.kappa = kappa
        self.infidelity = infidelity
        self.delta = delta
        self.current_iteration = current_iteration
        self.matrix_dict = matrix_dict
        self.approx = approx
        self.quantum = quantum
        self.device = device

        self.mean_direction = mean_direction if type(mean_direction) != str \
            else self._call_hartree_fock_state()
        self.dim = len(self.mean_direction)
        self.n_qubit = int(np.log2(self.dim/2))
        self._update_kappa = False
        self.current_iteration = 0

        #self.upper_bound_kappa = 0.5 * (self.dim-1) / self.infidelity
        self.init_kappa = self.kappa
        self.final_kappa = 2**self.n_qubit / self.infidelity
        self.init_n_accept = 10*self.n_qubit
        self.final_n_accept = 2
        # To calculate the number of acceptance vectors
        self.alpha = (self.init_n_accept - self.final_n_accept) / (self.init_kappa - self.final_kappa)
        self.beta = (self.init_kappa*self.final_n_accept - self.final_kappa*self.init_n_accept) \
                    / (self.kappa - self.final_kappa)

        ########## When we limit the number of vectors that are used ##########
        self.max_n_meas = 10
        self.n_gen = int(np.ceil(4 * (self.dim - 1) * np.log(1/self.delta) / (self.infidelity**2 * self._threshold_kappa()**2) * 2**self.max_n_meas))
        self.n_gen_perIter = int(np.ceil(self.n_gen / self.n_iteration()))
        ########## When we limit the number of vectors that are used ##########

        self._is_unit_length()


    def difference_with_error(self, kappa_est, mean_direction_est, style='norm'):
        mean_direction_est = np.array(mean_direction_est)

        kappa_theory, mean_direction_theory = self.update_kappa_mean_direction_theory()
        if style == 'norm':
            difference_vector = kappa_est * mean_direction_est - kappa_theory * mean_direction_theory
            # 'difference' is the norm
            difference = np.linalg.norm(difference_vector)
            error = np.sqrt((kappa_est - kappa_theory) ** 2 + 2 * kappa_est * kappa_theory * (1 + np.sqrt(1 - self.infidelity)))
        elif style == 'fidelity':
            # 'difference' is the fidelity
            difference = 1 - np.dot(mean_direction_est, mean_direction_theory)**2
            error = self.infidelity
        return difference, error


    def info(self, with_value=True):
        if with_value:
            return {
                'kappa': float(self.kappa),
                'mean direction': list(self.mean_direction),
                'n_accept': int(self.n_accept()),
                'prob_success': float(self.prob_accept() ** (1/self.n_measure())),
                'prob_accept': float(self.prob_accept()),
                'n_generate': int(self.n_generate()),
                'n_measure': int(self.n_measure())
            }
        else:
            return ['kappa', 'mean direction', 'n_accept', 'prob_success', 'prob_accept', 'n_generate', 'n_measure']


    def k_matrix(self):
        real_matrix = self._call_matrix().as_real().to_array()
        real_expectation = np.dot(self.mean_direction, np.dot(real_matrix, self.mean_direction))
        success_probability = operation.success_prob(
            self._call_matrix().as_real(), GeneratedVector(self.mean_direction), approx=False
        )
        num_meas = self.n_measure()
        return num_meas / success_probability * (real_matrix - real_expectation * np.eye(len(real_matrix)))


    def n_accept(self, allowed_n_vector=1e+4):
        #number = int(np.ceil(self.alpha * self.kappa + self.beta))
        number = int(np.ceil(-4 * (self.dim-1) / (self.infidelity**2 * self.kappa**2) * np.log(self.delta)))

        if number > allowed_n_vector:
            number = allowed_n_vector
        if number < self.final_n_accept:
            number = self.final_n_accept
        return number


    def n_generate(self, allowed_n_vector=1e+4):
        n_gen = int(np.ceil(self.n_accept() / self.prob_accept()))
        #n_gen = self.n_gen_perIter
        if n_gen > allowed_n_vector:
            n_gen = int(allowed_n_vector)
        return n_gen


    def n_iteration(self):
        if self.approx['iteration']:
            #return int(np.ceil(np.log(self.dim) * (self.dim/2 - 1)**2 / self.infidelity))
            #return min(int(4 * self.dim**2 * np.log(1/self.infidelity)), 400)
            return int(5 * self.dim**2 * np.log(1/self.infidelity))
        else:
            matrix = self._call_matrix()
            energy_difference = matrix.energy_gap(0, 1, style='cos')
            ground_energy = matrix.energy_gap(0, 0, style='cos')

            alpha_square = 1 - energy_difference**2 / (ground_energy**2 + 0.25)
            #return int(np.ceil(np.log(self.dim) / (self.infidelity * energy_difference)**2))
            return int(np.ceil((np.log(self.infidelity) - np.log((self.dim-1)/self.dim)) / np.log(alpha_square)))


    def n_measure(self):
        if self.approx['measure']:
            return min(self.max_n_meas, int(np.floor(self.kappa / 4)))    # 500: Maximum for the number of measurements
        else:
            real_matrix = self._call_matrix().as_real()
            prob_success = operation.success_prob(real_matrix, GeneratedVector(self.mean_direction),
                                                  self.approx['probability'])
            expectation_w = operation.expectation(real_matrix, GeneratedVector(self.mean_direction))[0]
            expectation_w_square = operation.expectation(real_matrix.power(2), GeneratedVector(self.mean_direction))[0]
            return min(self.max_n_meas, int(np.floor((self.kappa * prob_success) / (np.sqrt(expectation_w_square) + expectation_w))))


    def prob_accept(self) -> float:
        success_probability = operation.success_prob(
            self._call_matrix().as_real(), GeneratedVector(self.mean_direction)
        )
        ########## Modified part ##########
        
        #if (self.current_iteration is not None) and (self.current_iteration < 20):
        #    n_meas = 5
        #else:
        #    n_meas = self.n_measure()
        
        n_meas = self.n_measure()
        ###################################
        if self.approx['probability']:
            trials = np.random.rand(1000) if self.current_iteration <= 10 else np.random.rand(100)
            success_prob_approx = len(list(filter(lambda x: x <= success_probability, trials))) / 1000 if self.current_iteration <= 10 \
                else len(list(filter(lambda x: x <= success_probability, trials))) / 100
            return success_prob_approx ** n_meas
        else:
            return success_probability ** n_meas


    def update_kappa(self, updated_mean_direction, overlap, bound_kappa=False):
        if not self._update_kappa and overlap < 0.7:
            return self.kappa
        else:
            if overlap >= 0.7:
                self._update_kappa = True
            updated_kappa = self.kappa / abs(np.dot(self.mean_direction, updated_mean_direction))
            if bound_kappa and updated_kappa > self.final_kappa:
                updated_kappa = self.final_kappa
            return updated_kappa


    def update_mean_direction(self):
        # Initialization            
        n_gen = self.n_generate()
        generated_vectors = Vector(n_gen, len(self.mean_direction)).from_vMF(self.kappa, self.mean_direction)
        accepted_vectors = self._filter_vectors(generated_vectors)
        mean_direction = np.average(accepted_vectors, axis=0)
        return (mean_direction / np.linalg.norm(mean_direction)).tolist(), len(accepted_vectors)


    def update_kappa_mean_direction_theory(self):
        matrix_k = self.k_matrix()
        mean_direction = np.dot(self.kappa*np.eye(len(matrix_k)) + matrix_k, self.mean_direction)
        kappa = np.linalg.norm(mean_direction)
        mean_direction /= kappa
        if abs(np.linalg.norm(mean_direction) - 1) > 1e-8:
            raise ValueError
        return kappa, mean_direction


    def overlap(self, updated_mean_direction):
        return np.dot(self.mean_direction, updated_mean_direction)


    def _call_hartree_fock_state(self):
        return Vector(matrix_dict=self.matrix_dict).from_hartree_fock()


    def _call_matrix(self, quantum=False):
        n_qubits = int(np.log2(self.dim/2))
        return Matrix(self.matrix_dict, n_qubits=n_qubits).generate(quantum=quantum)


    def _filter_vectors(self, generated_vectors):
        # Initialization
        #print(generated_vectors.to_array())
        n_meas = self.n_measure()

        start_time = time.time()
        is_vector = False
        while not is_vector:
            filtered_vectors = []
            if not self.quantum:
                for vector in generated_vectors.to_array():
                    prob_success = operation.success_prob(self._call_matrix().as_real(), GeneratedVector(vector),
                                                          self.approx['probability'])
                    trials = np.random.rand(n_meas)
                    if len(list(filter(lambda x: x <= prob_success, trials))) == n_meas:
                        filtered_vectors.append(vector)
            else:
                time_evolution_operator = self._call_matrix(quantum=True)
                for state in generated_vectors.to_ket().to_array():
                    zero_counts = time_evolution_operator.run_circuit(state, n_measure=n_meas,
                                                                      device=self.device)
                    if zero_counts == n_meas:
                        filtered_vectors.append(state)
            if len(filtered_vectors) != 0:
                is_vector = True
                if self.quantum:
                    filtered_vectors = GeneratedVector(filtered_vectors).to_real().to_list()
            if time.time() - start_time > 1200:
                break
        return np.array(filtered_vectors)


    def _is_unit_length(self):
        if abs(np.linalg.norm(self.mean_direction) - 1) > 1e-8:
            raise ValueError


    ########## When we limit the number of vectors that are used ##########
    def _threshold_kappa(self):
        # The number of required generated samples is too low when kappa when infidelity is 0.01 is used.
        kappa_dict = {
            4: 15,
            8: 34,
            16: 72,
            32: 148,
            64: 299,
            128: 603
        }
        # threshold = 0.1    # [15, 34, 72, 148, 299, 603]
        # threshold = 0.01    # [150, 349, 747, 1543, 3135, 6319]
        # threshold = 0.001  # [[1500, 3499, 7497, 15493, 31485, 63469]
        return kappa_dict[self.dim]
    ########## When we limit the number of vectors that are used ##########
