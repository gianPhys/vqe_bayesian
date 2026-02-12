import numpy as np
from scipy.linalg import eig, eigvals
from functools import wraps
from molecule import Builder

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from qiskit.quantum_info import SparsePauliOp
from qiskit.circuit.library import PauliEvolutionGate, Initialize
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2 as Sampler, EstimatorV2 as Estimator, Session
from qiskit_ibm_runtime.fake_provider import FakeBrisbane


class Vector:
    def __init__(
            self,
            n_sample: int=1,
            dim: int=1,
            matrix_dict: dict=None
    ):
        self.n_sample = n_sample
        self.dim = dim
        self.matrix_dict = matrix_dict


    #@staticmethod
    def _uncover(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            vectors = func(self, *args, **kwargs)
            if self.n_sample == 1:
                vectors = vectors[0]
            return GeneratedVector(vectors)
        return wrapper


    @_uncover
    def from_uniform(self, dim=None):
        if dim is None:
            dim = self.dim
        vectors = [np.random.randn(dim) for _ in range(self.n_sample)]
        return [vectors[i] / np.linalg.norm(vectors[i]) for i in range(self.n_sample)]


    @_uncover
    def from_vMF(self, kappa: float, mean_direction: np.ndarray):
        w_list = self._find_w_list(kappa)
        v_list = self._cover(self.from_uniform(dim=len(mean_direction)-1).to_array())
        # Not rotated vectors
        vectors = []
        for i in range(len(w_list)):
            if w_list[i] < 0:
                vectors.append([-w_list[i], *(-np.sqrt(1 - w_list[i]**2) * v_list[i])])
            else:
                vectors.append([w_list[i], *(np.sqrt(1 - w_list[i]**2) * v_list[i])])
        return np.matmul(vectors, self._rotation_matrix_transpose(mean_direction))


    def from_hartree_fock(self):
        mode = 'cas' if self.matrix_dict['reduce_to'] is None else 'reduced'
        hartree_fock_string = Builder(self.matrix_dict['name']).hartree_fock_state(mode=mode)

        # Generate the state corresponding to the occupation
        state = np.zeros(2**len(hartree_fock_string))
        index = Builder(self.matrix_dict['name']).basis_index_from_occupation(hartree_fock_string)
        state[index] = 1

        # Change the state to a real vector
        state = GeneratedVector(state).to_real().to_array()
        return state[0]


    def _cover(self, vectors):
        if self.n_sample == 1:
            vectors = [vectors]
        return vectors


    def _find_w_list(self, kappa):
        '''
            Return the sequences of w that satisfies the relation F(w)=z
            for the randomly sampled z from the interval [0, 1].

            Input:
                kappa: The concentration parameter
                dim: Dimension of the samples that will be generated
                n_sample: Number of samples that will be generated

            Output:
                w_list: List of w that satisfies the relation F(w)=z
        '''

        # Initial setting
        w_list = []
        n_step = 10000
        delta_x = 2.0 / n_step
        f_values_vec = np.zeros(n_step + 1)
        f_current = 0.0
        z_k = 0
        z_num_vec = np.sort(np.random.rand(self.n_sample))
        finding = False
        exp_delta = np.exp(-kappa * delta_x)

        # Prevent the overflow by the high value of the concentration parameter
        factor = 701 * (np.floor(kappa // 701))

        # Find w that satisfies F(w)=z for the values of z in the list 'z_num_vec'
        for k in range(1, n_step + 1):
            x_k = -1.0 + k * delta_x
            exponent = kappa * x_k - factor
            exp_k = np.exp(exponent)
            f_current += ((1 - x_k ** 2) ** ((self.dim - 3) / 2.0) * exp_k +
                          (1 - (x_k - delta_x) ** 2) ** ((self.dim - 3) / 2.0) * exp_k * exp_delta) * delta_x / 2.0
            f_values_vec[k] = f_current
        norm_const = f_values_vec[-1]
        f_values_vec = f_values_vec / norm_const
        for j in range(len(f_values_vec)):
            f_j = f_values_vec[j]
            while z_num_vec[z_k] < f_j:
                w_list.append(-1.0 + j * delta_x)
                z_k += 1
                if z_k >= len(z_num_vec):
                    finding = True
                    break
            if finding:
                break
        return w_list


    def _rotation_matrix_transpose(self, mean_vector):
        '''
        Return the rotation matrix that transforms the initial vector [1, 0, ..., 0] into the mean direction
        of the current iteration, with transpose.
        The reason why the transpose of the rotation matrix is the output is, the matrix multiplication will be done
        like v'=vQ^T, where
        - Q: The rotation matrix that rotates the initial vector into the true mean direction
        - v: List of the row vectors, where each vector is sampled from vMF distribution
             centered on the initial vector
        - v': List of the row vectors, where each vector is equivalent to be sampled from vMF distribution
              centered on the true mean direction, from the relation above.
        That is, because the sampled vectors in v are the row vectors. For your information, the original equation is
            x'=Qx,
        where x and x' are the lists of column vectors.

        Input:
            mean_vector: The mean direction of current iteration

        Output:
            rot_matrix: The rotation matrix with transpose
        '''

        vec_b = mean_vector
        # Make initial vector a = [1, 0, 0, ...]
        vec_a = np.zeros_like(vec_b)
        vec_a[0] = 1
        # There appear a lot of errors when we assign the type of q_matrix
        dim = len(vec_a)
        rot_matrix = np.zeros((dim, dim))

        # Find the element of the rotation matrix
        for i in range(dim):
            for j in range(dim):
                kron_delta = 1 if i == j else 0
                sum_c = 0.0
                c_ij = vec_b[i] * vec_a[j] - vec_b[j] * vec_a[i]
                for k in range(dim):
                    c_ik = vec_b[i] * vec_a[k] - vec_b[k] * vec_a[i]
                    c_kj = vec_b[k] * vec_a[j] - vec_b[j] * vec_a[k]
                    sum_c += c_ik * c_kj
                # Here, the transpose is performed
                rot_matrix[j][i] = kron_delta + sum_c / (1 + vec_b[0]) + c_ij
        return rot_matrix


class GeneratedVector:
    def __init__(
            self,
            vectors    # np.ndarray or list
    ):
        self.vectors = vectors
        self.n_sample = self._decide_n_sample()
        #self.n_sample = 1 if type(vectors[0]) not in [np.ndarray, list] else len(vectors)


    def _decide_n_sample(self):
        try:
            if type(self.vectors[0]) not in [np.ndarray, list]:
                return 1
            else:
                return len(self.vectors)
        except:
            print(self.vectors)
            raise ValueError('what')


    def cover(self):
        if self.n_sample == 1:
            return GeneratedVector([self.vectors])
        else:
            return GeneratedVector(self.vectors)


    #@staticmethod
    def _cover_uncover(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            if self.n_sample == 1:
                self.vectors = [self.vectors]
            vectors = func(self, *args, **kwargs)
            if self.n_sample == 1:
                vectors = vectors[0]
            return GeneratedVector(vectors)
        return wrapper


    @_cover_uncover
    def to_ket(self):
        vectors = []
        for vector in self.vectors:
            ket_form = []
            for i in range(int(len(vector)/2)):
                ket_form.append(vector[2*i] + 1j*vector[2*i+1])
            vectors.append(ket_form)
        return vectors


    @_cover_uncover
    def to_real(self):
        vectors = []
        for vector in self.vectors:
            real_form = []
            for i in range(len(vector)):
                real_form.append(vector[i].real)
                real_form.append(vector[i].imag)
            vectors.append(real_form)
        return vectors


    @_cover_uncover
    def to_skewed_real(self):
        vectors = []
        for vector in self.vectors:
            real_form = []
            for i in range(len(vector)):
                real_form.append(-vector[i].imag)
                real_form.append(vector[i].real)
            vectors.append(real_form)
        return vectors


    def to_list(self):
        return np.array(self.vectors).tolist()


    def to_array(self):
        if type(self.vectors[0]) in [np.ndarray, list]:
            return np.array(self.vectors)
        else:
            return [np.array(self.vectors)]


class Matrix:
    def __init__(
            self,
            matrix_dict: dict,
            n_qubits: int=1,
            dtype=np.complex128,
            # For the random matrix
            seed: int=8040,
            # For the ising Hamiltonian
            interaction: float=-4,
            field: float=3,
            boundary: bool=True,
            # If we continue learning with the previous data
            load: bool=False
    ):
        self.n_qubits = n_qubits
        self.rng = np.random.default_rng(seed)
        self.dtype = dtype
        self.seed = seed
        self.interaction = interaction
        self.field = field
        self.boundary = boundary
        self.load = load

        self.matrix_dict = self._load_dictionary(matrix_dict)


    def generate(self, quantum=False):
        strings, coefficients = self.matrix_dict['strings'], self.matrix_dict['coefficients']
        if not quantum:
            matrix = np.zeros((2**(len(strings[0])), 2**(len(strings[0]))), dtype=self.dtype)
            for string, coefficient in zip(strings, coefficients):
                matrix += self._pauli_term_as_matrix(string, coefficient)
            return GeneratedMatrix(matrix)
        else:
            self.matrix_dict['strings'] = [self.matrix_dict['strings'][i].upper()
                                           for i in range(len(self.matrix_dict['strings']))]
            pauli_operator = SparsePauliOp(self.matrix_dict['strings'], self.matrix_dict['coefficients'])
            return GeneratedOperator(pauli_operator)


    def _load_dictionary(self, matrix_dict: dict) -> dict:
        # Load Pauli strings and corresponding coefficients
        if not self.load and not matrix_dict['processed']:
            if matrix_dict['name'] == 'random':
                matrix_dict['strings'], matrix_dict['coefficients'] = self._random_coefficients()
                matrix_dict['name'] = 'pauli'    # To not process more than once
            elif matrix_dict['name'] == 'ising':
                matrix_dict['strings'], matrix_dict['coefficients'] = self._ising_chain_coefficients()
                matrix_dict['name'] = 'pauli'    # To not process more than once
            elif matrix_dict['name'] != 'pauli':
                matrix_dict['strings'], matrix_dict['coefficients'] = self._molecular_info(matrix_dict['name'],
                                                                                           matrix_dict['bond length'],
                                                                                           matrix_dict['reduce_to'])
            matrix_dict['processed'] = True
        else:
            pass
        return matrix_dict


    def _ising_chain_coefficients(self):
        if self.n_qubits == 1:
            print('We cannot consider \'chain\' for 1 qubit.')
            raise ValueError

        positions = [[i, i+1] for i in range(self.n_qubits-1)]
        if self.boundary:
            positions += [[self.n_qubits-1, 0]]

        interaction_string = []
        for position in positions:
            string = ''
            for i in range(self.n_qubits):
                if i in position:
                    string += 'Z'
                else:
                    string += 'I'
            interaction_string.append(string)
        interaction_coefficient = np.array(np.ones(len(interaction_string))*self.interaction).tolist()

        field_string = []
        for i in range(self.n_qubits):
            string = ''
            for j in range(self.n_qubits):
                if j == i:
                    string += 'X'
                else:
                    string += 'I'
            field_string.append(string)
        field_coefficient = np.array(np.ones(len(field_string)) * self.field).tolist()
        return interaction_string+field_string, interaction_coefficient+field_coefficient


    def _molecular_info(self, name: str, bond_length, reduce_to) -> tuple:
        '''
        molecule_matrix = ['heh+', 'h2', 'lih', 'beh2', 'h3', 'h3+', 'oh']
        for index, molecule in enumerate(molecule_matrix):
            if name == molecule:
                return self._choose_from_molecule_dictionary(index)
        print('There is not the molecule you want. Please check the name of molecule again.')
        raise ValueError
        '''
        builder = Builder(name)
        sparse_pauli_matrix = builder.qubit_hamiltonian_builder(distance=bond_length)

        if reduce_to is not None:
            ncas, nelecas, _, _ = builder._load_additional_info_to_build_op()
            reduced_sparse_pauli_matrix = builder.reduce_to_qubit_hamiltonian_in_sector(
                sparse_pauli_matrix,
                ncas = ncas,
                nelecas = nelecas,
                target_qubits = reduce_to
            )[0]
            sparse_pauli_matrix = reduced_sparse_pauli_matrix
        return sparse_pauli_matrix.paulis.to_labels(), list(sparse_pauli_matrix.coeffs.real)


    def _pauli_term_as_matrix(self, string: str, coefficient: float) -> np.ndarray:
        pauli_matrices = {
            'I': np.eye(2),
            'X': np.array([[0, 1], [1, 0]]),
            'Y': np.array([[0, -1j], [1j, 0]]),
            'Z': np.array([[1, 0], [0, -1]])
        }
        pauli_term = pauli_matrices[string[0].upper()]
        for alphabet in string[1:]:
            pauli_term = np.kron(pauli_term, pauli_matrices[alphabet.upper()])
        return coefficient * pauli_term


    def _random_coefficients(self):
        pauli_strings = ['I', 'X', 'Y', 'Z']
        strings = pauli_strings.copy()
        for _ in range(self.n_qubits - 1):
            extended_strings = []
            for string in strings:
                extended_strings.extend([string + pauli_strings[i] for i in range(4)])
            strings = extended_strings
        return strings, self.rng.normal(size=len(strings))


    def _choose_from_molecule_dictionary(self, index: int) -> tuple:
        dictionary = [
            # 0: heh+ molecule, at an inter-atomic distance of 90pm, determined using the PSI3 computational package
            {'strings': ['II', 'IX', 'IZ', 'XI', 'XX', 'XZ', 'ZI', 'ZX', 'ZZ'],
             'coefficients': [-3.8505, -0.2288, -1.0466, -0.2288, 0.2613, 0.2288, -1.0466, 0.2288, 0.2356]},
            # 1: h2 molecule, at an inter-atomic distance of 0.745 angstrom, 6-31g basis
            {'strings': ['IIII', 'IZII', 'ZIII', 'ZZII', 'XIII', 'XZII', 'IIIZ', 'IIZI', 'IIZZ', 'IIXI', 'IIXZ', 'IZIZ',
                         'IZZI', 'IZZZ', 'ZIIZ', 'ZIZI', 'ZIZZ', 'ZZIZ', 'ZZZI', 'ZZZZ', 'XIIZ', 'XIZI', 'XIZZ', 'XZIZ',
                         'XZZI', 'XZZZ', 'IXIX', 'IXZX', 'ZXIX', 'ZXZX', 'XXIX', 'XXZX', 'YYIX', 'YYZX', 'IZXI', 'IZXZ',
                         'ZIXI', 'ZIXZ', 'ZZXI', 'ZZXZ', 'XIXI', 'XIXZ', 'XZXI', 'XZXZ', 'IXXX', 'IXYY', 'ZXXX', 'ZXYY',
                         'XXXX', 'XXYY', 'YYXX', 'YYYY'],
             'coefficients': [-0.363395, -0.260044, -0.482367, -0.007374, 0.029427, -0.061555, -0.260044, -0.482367,
                    -0.007374, 0.029427, -0.061555, 0.007946, -0.001401, 0.004264, -0.001401, 0.010898, -0.011880,
                    0.004264, -0.011880, 0.025182, 0.001979, -0.004488, 0.005020, 0.006781, -0.021515, 0.044350,
                    0.010276, -0.011928, -0.011928, 0.094119, 0.005441, -0.054641, -0.016451, 0.046704, 0.001979,
                    0.006781, -0.004488, -0.021515, 0.005020, 0.044350, 0.007491, 0.010322, 0.010322, 0.080979,
                    0.005441, -0.016451, -0.054641, 0.046704, 0.032133, -0.025336, -0.025336, 0.054367]},
            # 2: lih molecule, at bond length 1.595 angstrom, sto-3g basis
            {'strings': ['IIII', 'IXIZ', 'IZIZ', 'XXXZ', 'XZXZ', 'YYXI', 'ZIII', 'ZXIZ', 'ZZII', 'IIZI', 'IXZI', 'IZZZ',
                         'XYYI', 'YXYI', 'YZYI', 'ZIZI', 'ZXZI', 'ZZZI', 'IXII', 'IZII', 'XXXI', 'XZXI', 'YXYZ', 'YZYZ',
                         'ZIZZ', 'ZXZZ', 'ZZZZ'],
             'coefficients': [-7.508666, -0.013941, 0.013941, 0.122001, -0.012103, 0.003241, 0.052733, 0.001838,
                              -0.001838, 0.156354, 0.156354, -0.014942, 0.012103, 0.012103, 0.003241, 0.055974,
                              0.055974, 0.052733, 0.013941, -0.013941, -0.014942, 0.012103, 0.003241, 0.003241,
                              0.001838, 0.001838, 0.084497]},
            # 3: beh2 molecule, at bond length 1.334 angstrom, sto-3g basis
            {'strings': ['IIIIII', 'IIIIZZ', 'IIZIII', 'IZIIII', 'IZYZYI', 'IZZZZZ', 'XZXIII', 'YZIIYI', 'ZIIIII',
                         'ZIZIII', 'ZZIIZI', 'IIIIIZ', 'IIXIXZ', 'IIZIZI', 'IZIZII', 'IZZZII', 'XIIIXZ', 'XZXZII',
                         'YZYIII', 'ZIIIZI', 'ZIZZII', 'ZZIIZZ', 'IIIIZI', 'IIYIYZ', 'IIZIZZ', 'IZXZXI', 'IZZZZI',
                         'XZIIXI', 'YIIIYZ', 'YZYZII', 'ZIIIZZ', 'ZZIIII', 'ZZZIII'],
             'coefficients': [-14.512197, 0.309786, 0.128535, 0.041110, 0.012360, 0.012360, 0.079954, 0.061871,
                              0.108772, 0.003666, 0.089155, 0.321081, 0.309786, 0.099645, 0.041110, 0.012360, 0.061871,
                              0.092313, 0.092313, 0.003666, 0.003666, 0.089155, 0.321081, 0.128535, 0.041110, 0.041110,
                              0.012360, 0.102981, 0.102981, 0.079954, 0.003666, 0.085489, 0.085489]},
            # 4: h3 molecule
            {'strings': ['IIIIII', 'IIIIIZ', 'IIIIZI', 'IIIIZZ', 'IIIYYI', 'IIIYYZ', 'IIIXXI', 'IIIXXZ', 'IIIZII',
                         'IIIZIZ', 'IIZIII', 'IIZIIZ', 'IYYIII', 'IYYIIZ', 'IXXIII', 'IXXIIZ', 'YZYIII', 'YZYIIZ',
                         'XZXIII', 'XZXIIZ', 'IZIIII', 'IZIIIZ', 'YYIIII', 'YYIIIZ', 'XXIIII', 'XXIIIZ', 'ZIIIII',
                         'ZIIIIZ', 'IIIYZY', 'IIIYIY', 'IIIXZX', 'IIIXIX', 'IIIIYY', 'IIIZYY', 'IIIIXX', 'IIIZXX',
                         'IIZIYY', 'IIZIXX', 'IYYIYY', 'IXXIYY', 'IYYIXX', 'IXXIXX', 'YZYIYY', 'XZXIYY', 'YZYIXX',
                         'XZXIXX', 'IZIIYY', 'IZIIXX', 'YYIIYY', 'XXIIYY', 'YYIIXX', 'XXIIXX', 'ZIIIYY', 'ZIIIXX',
                         'IIZYZY', 'IIZXZX', 'IYYYZY', 'IXXYZY', 'IYYXZX', 'IXXXZX', 'YZYYZY', 'XZXYZY', 'YZYXZX',
                         'XZXXZX', 'IZIYZY', 'IZIXZX', 'YYIYZY', 'XXIYZY', 'YYIXZX', 'XXIXZX', 'ZIIYZY', 'ZIIXZX',
                         'IIIZZI', 'IIZIZI', 'IYYIZI', 'IXXIZI', 'YZYIZI', 'XZXIZI', 'IZIIZI', 'YYIIZI', 'XXIIZI',
                         'ZIIIZI', 'IIZYYI', 'IIZXXI', 'IYYYYI', 'IXXYYI', 'IYYXXI', 'IXXXXI', 'YZYYYI', 'XZXYYI',
                         'YZYXXI', 'XZXXXI', 'IZIYYI', 'IZIXXI', 'YYIYYI', 'XXIYYI', 'YYIXXI', 'XXIXXI', 'ZIIYYI',
                         'ZIIXXI', 'IIZZII', 'IYYZII', 'IXXZII', 'YZYZII', 'XZXZII', 'IZIZII', 'YYIZII', 'XXIZII',
                         'ZIIZII', 'IZZIII', 'YYZIII', 'XXZIII', 'ZIZIII', 'YIYIII', 'XIXIII', 'ZYYIII', 'ZXXIII',
                         'ZZIIII'],
             'coefficients': [-1.92879472e+00+0.j,  2.24126269e-01+0.j, -1.25856339e-01+0.j, 1.10435836e-01+0.j,
                            -7.54857055e-07+0.j,  5.21222012e-08+0.j, -7.54857055e-07+0.j,  5.21222012e-08+0.j,
                            -1.30665122e-01+0.j, 1.10449283e-01+0.j,  2.24126269e-01+0.j,  1.52448203e-01+0.j,
                            -4.12930588e-02+0.j,  6.65706436e-03+0.j, -4.12930588e-02+0.j, 6.65706436e-03+0.j,
                            4.81361138e-07+0.j, -1.65188164e-07+0.j, 4.81361138e-07+0.j, -1.65188164e-07+0.j,
                            -1.25856339e-01+0.j, 1.39656964e-01+0.j, -7.54857055e-07+0.j, -1.17353291e-07+0.j,
                            -7.54857055e-07+0.j, -1.17353291e-07+0.j, -1.30665122e-01+0.j, 1.51458873e-01+0.j,
                            4.81361138e-07+0.j, -1.12321097e-07+0.j, 4.81361138e-07+0.j, -1.12321097e-07+0.j,
                            -4.12930588e-02+0.j, 1.13443421e-04+0.j, -4.12930588e-02+0.j,  1.13443421e-04+0.j,
                            6.65706436e-03+0.j,  6.65706436e-03+0.j,  2.92211283e-02+0.j, 2.92211283e-02+0.j,
                            2.92211283e-02+0.j,  2.92211283e-02+0.j, 1.69475492e-07+0.j,  1.69475492e-07+0.j,
                            1.69475492e-07+0.j, 1.69475492e-07+0.j, -2.72962043e-02+0.j, -2.72962043e-02+0.j,
                            -8.61869927e-07+0.j, -8.61869927e-07+0.j, -8.61869927e-07+0.j, -8.61869927e-07+0.j,
                            2.05400888e-02+0.j,  2.05400888e-02+0.j, -1.65188164e-07+0.j, -1.65188164e-07+0.j,
                            1.69475492e-07+0.j, 1.69475492e-07+0.j,  1.69475492e-07+0.j,  1.69475492e-07+0.j,
                            4.10095900e-02+0.j,  4.10095900e-02+0.j,  4.10095900e-02+0.j, 4.10095900e-02+0.j,
                            7.49548830e-07+0.j,  7.49548830e-07+0.j, -2.04266454e-02+0.j, -2.04266454e-02+0.j,
                            -2.04266454e-02+0.j, -2.04266454e-02+0.j, -7.76770307e-07+0.j, -7.76770307e-07+0.j,
                            1.11409215e-01+0.j,  1.39656964e-01+0.j, -2.72962043e-02+0.j, -2.72962043e-02+0.j,
                            7.49548830e-07+0.j,  7.49548830e-07+0.j, 1.78346805e-01+0.j,  3.93509403e-07+0.j,
                            3.93509403e-07+0.j, 1.24718006e-01+0.j, -1.17353291e-07+0.j, -1.17353291e-07+0.j,
                            -8.61869927e-07+0.j, -8.61869927e-07+0.j, -8.61869927e-07+0.j, -8.61869927e-07+0.j,
                            -2.04266454e-02+0.j, -2.04266454e-02+0.j, -2.04266454e-02+0.j, -2.04266454e-02+0.j,
                            3.93509403e-07+0.j, 3.93509403e-07+0.j,  1.33087910e-02+0.j,  1.33087910e-02+0.j,
                            1.33087910e-02+0.j,  1.33087910e-02+0.j, -2.00223770e-07+0.j, -2.00223770e-07+0.j,
                            1.51458873e-01+0.j,  2.05400888e-02+0.j, 2.05400888e-02+0.j, -7.76770307e-07+0.j,
                            -7.76770307e-07+0.j, 1.24718006e-01+0.j, -2.00223770e-07+0.j, -2.00223770e-07+0.j,
                            1.66533741e-01+0.j,  1.10435836e-01+0.j,  5.21222012e-08+0.j, 5.21222012e-08+0.j,
                            1.10449283e-01+0.j, -1.12321097e-07+0.j, -1.12321097e-07+0.j,  1.13443421e-04+0.j,
                            1.13443421e-04+0.j, 1.11409215e-01+0.j]},
            # 5: h3+ molecule
            {'strings': ['IIIIII', 'IIIIIZ', 'IIIIZI', 'IIIIZZ', 'IIIZII', 'IIIZIZ', 'IIZIII', 'IIZIIZ', 'IYYIII',
                         'IYYIIZ', 'IXXIII', 'IXXIIZ', 'YZYIII', 'YZYIIZ', 'XZXIII', 'XZXIIZ', 'IZIIII', 'IZIIIZ',
                         'ZIIIII', 'ZIIIIZ', 'IIIYZY', 'IIIYIY', 'IIIXZX', 'IIIXIX', 'IIIIYY', 'IIIZYY', 'IIIIXX',
                         'IIIZXX', 'IIZIYY', 'IIZIXX', 'IYYIYY', 'IXXIYY', 'IYYIXX', 'IXXIXX', 'IZIIYY', 'IZIIXX',
                         'YYIIYY', 'XXIIYY', 'YYIIXX', 'XXIIXX', 'ZIIIYY', 'ZIIIXX', 'IIZYZY', 'IIZXZX', 'YZYYZY',
                         'XZXYZY', 'YZYXZX', 'XZXXZX', 'IZIYZY', 'IZIXZX', 'YYIYZY', 'XXIYZY', 'YYIXZX', 'XXIXZX',
                         'ZIIYZY', 'ZIIXZX', 'IIIZZI', 'IIZIZI', 'IYYIZI', 'IXXIZI', 'YZYIZI', 'XZXIZI', 'IZIIZI',
                         'YYIIZI', 'XXIIZI', 'ZIIIZI', 'IYYYYI', 'IXXYYI', 'IYYXXI', 'IXXXXI', 'YZYYYI', 'XZXYYI',
                         'YZYXXI', 'XZXXXI', 'IZIYYI', 'IZIXXI', 'YYIYYI', 'XXIYYI', 'YYIXXI', 'XXIXXI', 'ZIIYYI',
                         'ZIIXXI', 'IIZZII', 'IYYZII', 'IXXZII', 'YZYZII', 'XZXZII', 'IZIZII', 'YYIZII', 'XXIZII',
                         'ZIIZII', 'IZZIII', 'ZIZIII', 'YIYIII', 'XIXIII', 'ZYYIII', 'ZXXIII', 'ZZIIII'],
             'coefficients':[-1.92879472e+00+0.j,  2.28932277e-01+0.j, -1.30662129e-01+0.j, 1.10435818e-01+0.j,
                            -1.30665339e-01+0.j,  1.10436076e-01+0.j, 2.28932277e-01+0.j,  1.50807434e-01+0.j,
                            -7.38588025e-08+0.j, 1.64296045e-07+0.j, -7.38588025e-08+0.j,  1.64296045e-07+0.j,
                            7.43599124e-08+0.j, -1.65406910e-07+0.j,  7.43599124e-08+0.j, -1.65406910e-07+0.j,
                            -1.30662129e-01+0.j,  1.46383919e-01+0.j, -1.30665339e-01+0.j,  1.46384180e-01+0.j,
                            7.43599124e-08+0.j, -1.47866242e-07+0.j,  7.43599124e-08+0.j, -1.47866242e-07+0.j,
                            -7.38588025e-08+0.j,  1.46872570e-07+0.j, -7.38588025e-08+0.j, 1.46872570e-07+0.j,
                            1.64296045e-07+0.j,  1.64296045e-07+0.j, 3.59481001e-02+0.j,  3.59481001e-02+0.j,
                            3.59481001e-02+0.j, 3.59481001e-02+0.j, -1.62520119e-02+0.j, -1.62520119e-02+0.j,
                            -1.63619422e-02+0.j, -1.63619422e-02+0.j, -1.63619422e-02+0.j, -1.63619422e-02+0.j,
                            1.62521047e-02+0.j,  1.62521047e-02+0.j, -1.65406910e-07+0.j, -1.65406910e-07+0.j,
                            3.59481036e-02+0.j, 3.59481036e-02+0.j,  3.59481036e-02+0.j,  3.59481036e-02+0.j,
                            1.63617943e-02+0.j,  1.63617943e-02+0.j, -1.62519578e-02+0.j, -1.62519578e-02+0.j,
                            -1.62519578e-02+0.j, -1.62519578e-02+0.j, -1.63618878e-02+0.j, -1.63618878e-02+0.j,
                            1.11422439e-01+0.j, 1.46383919e-01+0.j, -1.62520119e-02+0.j, -1.62520119e-02+0.j,
                            1.63617943e-02+0.j,  1.63617943e-02+0.j,  1.66533518e-01+0.j, 1.19567452e-07+0.j,
                            1.19567452e-07+0.j,  1.29792821e-01+0.j, -1.63619422e-02+0.j, -1.63619422e-02+0.j,
                            -1.63619422e-02+0.j, -1.63619422e-02+0.j, -1.62519578e-02+0.j, -1.62519578e-02+0.j,
                            -1.62519578e-02+0.j, -1.62519578e-02+0.j,  1.19567452e-07+0.j, 1.19567452e-07+0.j,
                            1.83703819e-02+0.j,  1.83703819e-02+0.j, 1.83703819e-02+0.j,  1.83703819e-02+0.j,
                            -1.19567212e-07+0.j, -1.19567212e-07+0.j,  1.46384180e-01+0.j,  1.62521047e-02+0.j,
                            1.62521047e-02+0.j, -1.63618878e-02+0.j, -1.63618878e-02+0.j, 1.29792821e-01+0.j,
                            -1.19567212e-07+0.j, -1.19567212e-07+0.j, 1.66533645e-01+0.j,  1.10435818e-01+0.j,
                            1.10436076e-01+0.j, -1.47866242e-07+0.j, -1.47866242e-07+0.j,  1.46872570e-07+0.j,
                            1.46872570e-07+0.j,  1.11422439e-01+0.j]},
            # 6: oh molecule
            {'strings': ['IIIIIIII', 'IIIIIIZI', 'IIIIIZII', 'IIIIXZXI', 'IIIIYZYI', 'IIIIZIII', 'IIIIZIZI', 'IIIIZZII',
                         'IIIIZZZI', 'IIIZIZIZ', 'IIIZIZZZ', 'IIIZXZXZ', 'IIIZYZYZ', 'IIIZZIZZ', 'IIIZZZZZ', 'IIXIXZII',
                         'IIXZIZXZ', 'IIYIYZII', 'IIYZIZYZ', 'IIZIIIII', 'IIZIIIZI', 'IIZIZIII', 'IIZIZZII', 'IIZZIZZZ',
                         'IXIIIIII', 'IXIZIIII', 'IXXIIIXI', 'IXXIXIII', 'IXYIIIYI', 'IXYIYIII', 'IXZIIIII', 'IXZIIIZI',
                         'IXZIZIII', 'IXZIZZII', 'IXZZIZZZ', 'IZIIIIII', 'IZIZIIII', 'IZXZIIXI', 'IZXZXIII', 'IZYZIIYI',
                         'IZYZYIII', 'IZZIIZZZ', 'IZZZIIII', 'IZZZIIZI', 'IZZZZIII', 'IZZZZZII', 'XIIIXZII', 'XIIZIZXZ',
                         'XXIZIIXI', 'XXIZXIII', 'XXXIIIII', 'XXXZIIII', 'XYYIIIII', 'XYYIIIZI', 'XYYIZIII', 'XYYIZZII',
                         'XYYZIZZZ', 'XYZIYZII', 'XYZZIZYZ', 'XZIIIIXI', 'XZIIXIII', 'XZXIIIII', 'XZXZIIII', 'YIIIYZII',
                         'YIIZIZYZ', 'YXIZIIYI', 'YXIZYIII', 'YXYIIIII', 'YXYZIIII', 'YYXIIIII', 'YYXIIIZI', 'YYXIZIII',
                         'YYXIZZII', 'YYXZIZZZ', 'YYZIXZII', 'YYZZIZXZ', 'YZIIIIYI', 'YZIIYIII', 'YZYIIIII', 'YZYZIIII',
                         'ZIIIIIII', 'ZIIIIIZI', 'ZIIIZIII', 'ZIIIZZII', 'ZIIZIZZZ', 'ZIZIIIII', 'ZIZZIIII', 'ZXIIIZZZ',
                         'ZXIZIIII', 'ZXIZIIZI', 'ZXIZZIII', 'ZXIZZZII', 'ZXZIIIII', 'ZXZZIIII', 'ZYXIYZII', 'ZYXZIZYZ',
                         'ZYYIXZII', 'ZYYZIZXZ', 'ZZIIIIII', 'ZZIIIIZI', 'ZZIIZIII', 'ZZIIZZII', 'ZZIZIZZZ', 'ZZZIIIII',
                         'ZZZZIIII'],
             'coefficients': [-69.450312, 1.440827, 0.036733, -0.036733, 1.440827, -0.036733, 0.036733, 1.078773, 1.078773,
                            1.097665, 1.097665, 1.097665, 1.097665, 0.188447, -0.001082, -0.001082, 0.001082, -0.001082,
                            0.035778, 0.035778, 0.035778, 0.035778, 0.037926, 0.037926, 0.037926, 0.037926, 0.037926,
                            0.037926, 0.037926, 0.037926, 0.133454, 0.169232, -0.013167, -0.013167, -0.011614, -0.011614,
                            0.011614, -0.011614, -0.011614, -0.011614, 0.011614, -0.011614, 0.152838, 0.006517, -0.006517,
                            0.190764, 0.018131, -0.018131, 0.152838, 0.006517, -0.006517, 0.190764, 0.018131, -0.018131,
                            0.169232, -0.013167, 0.013167, 0.011614, -0.011614, 0.011614, 0.011614, 0.011614, -0.011614,
                            0.011614, 0.011614, 0.133454, 0.190764, -0.018131, 0.018131, 0.152838, -0.006517, 0.006517,
                            0.190764, -0.018131, 0.018131, 0.152838, -0.006517, 0.006517, 0.179377, 0.012408, 0.012408,
                            0.012408, 0.012408, 0.012408, 0.012408, 0.012408, 0.012408, 0.159809, 0.172217, 0.159809,
                            0.172217, 0.172217, 0.159809, 0.172217, 0.159809, 0.220040, 0.011861, 0.011861, 0.011861,
                            0.011861, 0.184456, 0.196318, 0.196318, 0.184456, 0.220040]},
            # 7: h4 molecule
            {'strings': ['IIIIIIII', 'IIIIIIIZ', 'IIIIIIZI', 'IIIIIIZZ', 'IIIIIYYI', 'IIIIIYYZ', 'IIIIIXXI', 'IIIIIXXZ',
                         'IIIIYZYI', 'IIIIYZYZ', 'IIIIXZXI', 'IIIIXZXZ', 'IIIIIZII', 'IIIIIZIZ', 'IIIIYYII', 'IIIIYYIZ',
                         'IIIIXXII', 'IIIIXXIZ', 'IIIIZIII', 'IIIIZIIZ', 'IIIZIIII', 'IIIZIIIZ', 'IIYYIIII', 'IIYYIIIZ',
                         'IIXXIIII', 'IIXXIIIZ', 'IYZYIIII', 'IYZYIIIZ', 'IXZXIIII', 'IXZXIIIZ', 'YZZYIIII', 'YZZYIIIZ',
                         'XZZXIIII', 'XZZXIIIZ', 'IIZIIIII', 'IIZIIIIZ', 'IYYIIIII', 'IYYIIIIZ', 'IXXIIIII', 'IXXIIIIZ',
                         'YZYIIIII', 'YZYIIIIZ', 'XZXIIIII', 'XZXIIIIZ', 'IZIIIIII', 'IZIIIIIZ', 'YYIIIIII', 'YYIIIIIZ',
                         'XXIIIIII', 'XXIIIIIZ', 'ZIIIIIII', 'ZIIIIIIZ', 'IIIIIYZY', 'IIIIIYIY', 'IIIIIXZX', 'IIIIIXIX',
                         'IIIIYZZY', 'IIIIYZIY', 'IIIIXZZX', 'IIIIXZIX', 'IIIIIIYY', 'IIIIIZYY', 'IIIIIIXX', 'IIIIIZXX',
                         'IIIIYYYY', 'IIIIXXYY', 'IIIIYXXY', 'IIIIXYYX', 'IIIIYYXX', 'IIIIXXXX', 'IIIIZIYY', 'IIIIZIXX',
                         'IIIZIIYY', 'IIIZIIXX', 'IIYYIIYY', 'IIXXIIYY', 'IIYYIIXX', 'IIXXIIXX', 'IYZYIIYY', 'IXZXIIYY',
                         'IYZYIIXX', 'IXZXIIXX', 'YZZYIIYY', 'XZZXIIYY', 'YZZYIIXX', 'XZZXIIXX', 'IIZIIIYY', 'IIZIIIXX',
                         'IYYIIIYY', 'IXXIIIYY', 'IYYIIIXX', 'IXXIIIXX', 'YZYIIIYY', 'XZXIIIYY', 'YZYIIIXX', 'XZXIIIXX',
                         'IZIIIIYY', 'IZIIIIXX', 'YYIIIIYY', 'XXIIIIYY', 'YYIIIIXX', 'XXIIIIXX', 'ZIIIIIYY', 'ZIIIIIXX',
                         'IIIIYIZY', 'IIIIXIZX', 'IIIIZYZY', 'IIIIZXZX', 'IIIZIYZY', 'IIIZIXZX', 'IIYYIYZY', 'IIXXIYZY',
                         'IIYYIXZX', 'IIXXIXZX', 'IYZYIYZY', 'IXZXIYZY', 'IYZYIXZX', 'IXZXIXZX', 'YZZYIYZY', 'XZZXIYZY',
                         'YZZYIXZX', 'XZZXIXZX', 'IIZIIYZY', 'IIZIIXZX', 'IYYIIYZY', 'IXXIIYZY', 'IYYIIXZX', 'IXXIIXZX',
                         'YZYIIYZY', 'XZXIIYZY', 'YZYIIXZX', 'XZXIIXZX', 'IZIIIYZY', 'IZIIIXZX', 'YYIIIYZY', 'XXIIIYZY',
                         'YYIIIXZX', 'XXIIIXZX', 'ZIIIIYZY', 'ZIIIIXZX', 'IIIZYZZY', 'IIIZXZZX', 'IIYYYZZY', 'IIXXYZZY',
                         'IIYYXZZX', 'IIXXXZZX', 'IYZYYZZY', 'IXZXYZZY', 'IYZYXZZX', 'IXZXXZZX', 'YZZYYZZY', 'XZZXYZZY',
                         'YZZYXZZX', 'XZZXXZZX', 'IIZIYZZY', 'IIZIXZZX', 'IYYIYZZY', 'IXXIYZZY', 'IYYIXZZX', 'IXXIXZZX',
                         'YZYIYZZY', 'XZXIYZZY', 'YZYIXZZX', 'XZXIXZZX', 'IZIIYZZY', 'IZIIXZZX', 'YYIIYZZY', 'XXIIYZZY',
                         'YYIIXZZX', 'XXIIXZZX', 'ZIIIYZZY', 'ZIIIXZZX', 'IIIIIZZI', 'IIIIYYZI', 'IIIIXXZI', 'IIIIZIZI',
                         'IIIZIIZI', 'IIYYIIZI', 'IIXXIIZI', 'IYZYIIZI', 'IXZXIIZI', 'YZZYIIZI', 'XZZXIIZI', 'IIZIIIZI',
                         'IYYIIIZI', 'IXXIIIZI', 'YZYIIIZI', 'XZXIIIZI', 'IZIIIIZI', 'YYIIIIZI', 'XXIIIIZI', 'ZIIIIIZI',
                         'IIIIYIYI', 'IIIIXIXI', 'IIIIZYYI', 'IIIIZXXI', 'IIIZIYYI', 'IIIZIXXI', 'IIYYIYYI', 'IIXXIYYI',
                         'IIYYIXXI', 'IIXXIXXI', 'IYZYIYYI', 'IXZXIYYI', 'IYZYIXXI', 'IXZXIXXI', 'YZZYIYYI', 'XZZXIYYI',
                         'YZZYIXXI', 'XZZXIXXI', 'IIZIIYYI', 'IIZIIXXI', 'IYYIIYYI', 'IXXIIYYI', 'IYYIIXXI', 'IXXIIXXI',
                         'YZYIIYYI', 'XZXIIYYI', 'YZYIIXXI', 'XZXIIXXI', 'IZIIIYYI', 'IZIIIXXI', 'YYIIIYYI', 'XXIIIYYI',
                         'YYIIIXXI', 'XXIIIXXI', 'ZIIIIYYI', 'ZIIIIXXI', 'IIIZYZYI', 'IIIZXZXI', 'IIYYYZYI', 'IIXXYZYI',
                         'IIYYXZXI', 'IIXXXZXI', 'IYZYYZYI', 'IXZXYZYI', 'IYZYXZXI', 'IXZXXZXI', 'YZZYYZYI', 'XZZXYZYI',
                         'YZZYXZXI', 'XZZXXZXI', 'IIZIYZYI', 'IIZIXZXI', 'IYYIYZYI', 'IXXIYZYI', 'IYYIXZXI', 'IXXIXZXI',
                         'YZYIYZYI', 'XZXIYZYI', 'YZYIXZXI', 'XZXIXZXI', 'IZIIYZYI', 'IZIIXZXI', 'YYIIYZYI', 'XXIIYZYI',
                         'YYIIXZXI', 'XXIIXZXI', 'ZIIIYZYI', 'ZIIIXZXI', 'IIIIZZII', 'IIIZIZII', 'IIYYIZII', 'IIXXIZII',
                         'IYZYIZII', 'IXZXIZII', 'YZZYIZII', 'XZZXIZII', 'IIZIIZII', 'IYYIIZII', 'IXXIIZII', 'YZYIIZII',
                         'XZXIIZII', 'IZIIIZII', 'YYIIIZII', 'XXIIIZII', 'ZIIIIZII', 'IIIZYYII', 'IIIZXXII', 'IIYYYYII',
                         'IIXXYYII', 'IIYYXXII', 'IIXXXXII', 'IYZYYYII', 'IXZXYYII', 'IYZYXXII', 'IXZXXXII', 'YZZYYYII',
                         'XZZXYYII', 'YZZYXXII', 'XZZXXXII', 'IIZIYYII', 'IIZIXXII', 'IYYIYYII', 'IXXIYYII', 'IYYIXXII',
                         'IXXIXXII', 'YZYIYYII', 'XZXIYYII', 'YZYIXXII', 'XZXIXXII', 'IZIIYYII', 'IZIIXXII', 'YYIIYYII',
                         'XXIIYYII', 'YYIIXXII', 'XXIIXXII', 'ZIIIYYII', 'ZIIIXXII', 'IIIZZIII', 'IIYYZIII', 'IIXXZIII',
                         'IYZYZIII', 'IXZXZIII', 'YZZYZIII', 'XZZXZIII', 'IIZIZIII', 'IYYIZIII', 'IXXIZIII', 'YZYIZIII',
                         'XZXIZIII', 'IZIIZIII', 'YYIIZIII', 'XXIIZIII', 'ZIIIZIII', 'IIZZIIII', 'IYYZIIII', 'IXXZIIII',
                         'YZYZIIII', 'XZXZIIII', 'IZIZIIII', 'YYIZIIII', 'XXIZIIII', 'ZIIZIIII', 'IYIYIIII', 'IXIXIIII',
                         'YZIYIIII', 'XZIXIIII', 'IZYYIIII', 'IZXXIIII', 'YYYYIIII', 'XXYYIIII', 'YXXYIIII', 'XYYXIIII',
                         'YYXXIIII', 'XXXXIIII', 'ZIYYIIII', 'ZIXXIIII', 'YIZYIIII', 'XIZXIIII', 'ZYZYIIII', 'ZXZXIIII',
                         'IZZIIIII', 'YYZIIIII', 'XXZIIIII', 'ZIZIIIII', 'YIYIIIII', 'XIXIIIII', 'ZYYIIIII', 'ZXXIIIII',
                         'ZZIIIIII'],
             'coefficients': [-3.07556259e+00+0.j,  2.96508529e-01+0.j,  1.01851186e-03+0.j, 1.04325857e-01+0.j,
                            -2.56999547e-04+0.j,  1.09426513e-04+0.j,  -2.56999547e-04+0.j,  1.09426513e-04+0.j,
                            1.46451969e-02+0.j, -2.90301180e-03+0.j,  1.46451969e-02+0.j, -2.90301180e-03+0.j,
                            -9.76642938e-02+0.j,  1.12146465e-01+0.j, -4.59237438e-03+0.j, 3.00188464e-03+0.j,
                            -4.59237438e-03+0.j,  3.00188464e-03+0.j, -5.09183719e-01+0.j,  1.31086083e-01+0.j,
                            2.96508529e-01+0.j, 1.56368883e-01+0.j, -8.42832203e-03+0.j,  1.16489361e-03+0.j,
                            -8.42832203e-03+0.j,  1.16489361e-03+0.j,  1.44117336e-02+0.j, -2.22158473e-03+0.j,
                            1.44117336e-02+0.j, -2.22158473e-03+0.j, 5.05755915e-03+0.j, -2.73007435e-02+0.j,
                            5.05755915e-03+0.j, -2.73007435e-02+0.j,  1.01851186e-03+0.j,  1.31805979e-01+0.j,
                            -2.56999547e-04+0.j,  8.73105584e-05+0.j, -2.56999547e-04+0.j, 8.73105584e-05+0.j,
                            1.46451969e-02+0.j, -6.11410662e-03+0.j, 1.46451969e-02+0.j, -6.11410662e-03+0.j,
                            -9.76642938e-02+0.j, 1.43997521e-01+0.j, -4.59237438e-03+0.j,  8.70763439e-03+0.j,
                            -4.59237438e-03+0.j,  8.70763439e-03+0.j, -5.09183719e-01+0.j, 1.60476296e-01+0.j,
                            1.44117336e-02+0.j, -3.11711738e-03+0.j, 1.44117336e-02+0.j, -3.11711738e-03+0.j,
                            5.05755915e-03+0.j, -2.82572718e-02+0.j,  5.05755915e-03+0.j, -2.82572718e-02+0.j,
                            -8.42832203e-03+0.j,  1.08282603e-03+0.j, -8.42832203e-03+0.j, 1.08282603e-03+0.j,
                            -5.57687353e-04+0.j,  9.99728436e-05+0.j, -6.57660197e-04+0.j, -6.57660197e-04+0.j,
                            9.99728436e-05+0.j, -5.57687353e-04+0.j, -2.66326173e-03+0.j, -2.66326173e-03+0.j,
                            1.16489361e-03+0.j,  1.16489361e-03+0.j,  2.74801226e-02+0.j, 2.74801226e-02+0.j,
                            2.74801226e-02+0.j,  2.74801226e-02+0.j, 2.21159543e-05+0.j,  2.21159543e-05+0.j,
                            2.21159543e-05+0.j, 2.21159543e-05+0.j,  3.21109482e-03+0.j,  3.21109482e-03+0.j,
                            3.21109482e-03+0.j,  3.21109482e-03+0.j, -7.67454889e-03+0.j, -7.67454889e-03+0.j,
                            -1.91174773e-02+0.j, -1.91174773e-02+0.j, -1.91174773e-02+0.j, -1.91174773e-02+0.j,
                            -2.36086909e-02+0.j, -2.36086909e-02+0.j, -2.36086909e-02+0.j, -2.36086909e-02+0.j,
                            9.73171461e-03+0.j,  9.73171461e-03+0.j, -1.96248444e-03+0.j, -1.96248444e-03+0.j,
                            -1.96248444e-03+0.j, -1.96248444e-03+0.j, -6.23271163e-03+0.j, -6.23271163e-03+0.j,
                            -1.83156317e-02+0.j, -1.83156317e-02+0.j,  4.63044592e-03+0.j,  4.63044592e-03+0.j,
                            -2.22158473e-03+0.j, -2.22158473e-03+0.j,  2.21159543e-05+0.j, 2.21159543e-05+0.j,
                            2.21159543e-05+0.j,  2.21159543e-05+0.j, 3.18510563e-02+0.j,  3.18510563e-02+0.j,
                            3.18510563e-02+0.j, 3.18510563e-02+0.j, -5.70574975e-03+0.j, -5.70574975e-03+0.j,
                            -5.70574975e-03+0.j, -5.70574975e-03+0.j,  1.60003599e-02+0.j, 1.60003599e-02+0.j,
                            -8.64888858e-03+0.j, -8.64888858e-03+0.j, -8.64888858e-03+0.j, -8.64888858e-03+0.j,
                            -2.06245729e-03+0.j, -2.06245729e-03+0.j, -2.06245729e-03+0.j, -2.06245729e-03+0.j,
                            -2.33611054e-02+0.j, -2.33611054e-02+0.j, -9.45987944e-03+0.j, -9.45987944e-03+0.j,
                            -9.45987944e-03+0.j, -9.45987944e-03+0.j, 1.49805120e-02+0.j,  1.49805120e-02+0.j,
                            -2.73007435e-02+0.j, -2.73007435e-02+0.j,  3.21109482e-03+0.j,  3.21109482e-03+0.j,
                            3.21109482e-03+0.j,  3.21109482e-03+0.j, -5.70574975e-03+0.j, -5.70574975e-03+0.j,
                            -5.70574975e-03+0.j, -5.70574975e-03+0.j, 2.93902122e-02+0.j,  2.93902122e-02+0.j,
                            2.93902122e-02+0.j, 2.93902122e-02+0.j, -4.64858094e-03+0.j, -4.64858094e-03+0.j,
                            -1.40479709e-03+0.j, -1.40479709e-03+0.j, -1.40479709e-03+0.j, -1.40479709e-03+0.j,
                            3.56944990e-03+0.j,  3.56944990e-03+0.j, 3.56944990e-03+0.j,  3.56944990e-03+0.j,
                            -8.85575222e-03+0.j, -8.85575222e-03+0.j, -1.03500661e-02+0.j, -1.03500661e-02+0.j,
                            -1.03500661e-02+0.j, -1.03500661e-02+0.j, -3.80927733e-02+0.j, -3.80927733e-02+0.j,
                            9.88714543e-02+0.j,  1.02314522e-02+0.j, 1.02314522e-02+0.j,  1.16637999e-01+0.j,
                            1.31805979e-01+0.j, -7.67454889e-03+0.j, -7.67454889e-03+0.j,  1.60003599e-02+0.j,
                            1.60003599e-02+0.j, -4.64858094e-03+0.j, -4.64858094e-03+0.j, 1.49106773e-01+0.j,
                            1.05160996e-03+0.j,  1.05160996e-03+0.j, 6.82115450e-03+0.j,  6.82115450e-03+0.j,
                            1.17828729e-01+0.j, -9.02805713e-03+0.j, -9.02805713e-03+0.j,  1.45995994e-01+0.j,
                            -4.94744314e-03+0.j, -4.94744314e-03+0.j,  1.02461888e-03+0.j, 1.02461888e-03+0.j,
                            8.73105584e-05+0.j,  8.73105584e-05+0.j, -1.91174773e-02+0.j, -1.91174773e-02+0.j,
                            -1.91174773e-02+0.j, -1.91174773e-02+0.j, -8.64888858e-03+0.j, -8.64888858e-03+0.j,
                            -8.64888858e-03+0.j, -8.64888858e-03+0.j, -1.40479709e-03+0.j, -1.40479709e-03+0.j,
                            -1.40479709e-03+0.j, -1.40479709e-03+0.j, 1.05160996e-03+0.j,  1.05160996e-03+0.j,
                            1.89572745e-02+0.j, 1.89572745e-02+0.j,  1.89572745e-02+0.j,  1.89572745e-02+0.j,
                            1.92595093e-02+0.j,  1.92595093e-02+0.j,  1.92595093e-02+0.j, 1.92595093e-02+0.j,
                            -5.69052697e-04+0.j, -5.69052697e-04+0.j, 5.40162507e-03+0.j,  5.40162507e-03+0.j,
                            5.40162507e-03+0.j, 5.40162507e-03+0.j,  1.04971013e-03+0.j,  1.04971013e-03+0.j,
                            -6.11410662e-03+0.j, -6.11410662e-03+0.j, -2.36086909e-02+0.j, -2.36086909e-02+0.j,
                            -2.36086909e-02+0.j, -2.36086909e-02+0.j, -2.06245729e-03+0.j, -2.06245729e-03+0.j,
                            -2.06245729e-03+0.j, -2.06245729e-03+0.j,  3.56944990e-03+0.j,  3.56944990e-03+0.j,
                            3.56944990e-03+0.j,  3.56944990e-03+0.j,  6.82115450e-03+0.j, 6.82115450e-03+0.j,
                            1.92595093e-02+0.j,  1.92595093e-02+0.j, 1.92595093e-02+0.j,  1.92595093e-02+0.j,
                            2.93579954e-02+0.j, 2.93579954e-02+0.j,  2.93579954e-02+0.j,  2.93579954e-02+0.j,
                            -1.03490682e-02+0.j, -1.03490682e-02+0.j, -2.50912507e-05+0.j, -2.50912507e-05+0.j,
                            -2.50912507e-05+0.j, -2.50912507e-05+0.j, -1.54462197e-03+0.j, -1.54462197e-03+0.j,
                            1.21439890e-01+0.j, 1.43997521e-01+0.j,  9.73171461e-03+0.j,  9.73171461e-03+0.j,
                            -2.33611054e-02+0.j, -2.33611054e-02+0.j, -8.85575222e-03+0.j, -8.85575222e-03+0.j,
                            1.17828729e-01+0.j, -5.69052697e-04+0.j, -5.69052697e-04+0.j, -1.03490682e-02+0.j,
                            -1.03490682e-02+0.j, 1.63303769e-01+0.j,  1.13674949e-02+0.j,  1.13674949e-02+0.j,
                            1.33284073e-01+0.j,  8.70763439e-03+0.j,  8.70763439e-03+0.j, -1.96248444e-03+0.j,
                            -1.96248444e-03+0.j, -1.96248444e-03+0.j, -1.96248444e-03+0.j, -9.45987944e-03+0.j,
                            -9.45987944e-03+0.j, -9.45987944e-03+0.j, -9.45987944e-03+0.j, -1.03500661e-02+0.j,
                            -1.03500661e-02+0.j, -1.03500661e-02+0.j, -1.03500661e-02+0.j, -9.02805713e-03+0.j,
                            -9.02805713e-03+0.j,  5.40162507e-03+0.j, 5.40162507e-03+0.j,  5.40162507e-03+0.j,
                            5.40162507e-03+0.j, -2.50912507e-05+0.j, -2.50912507e-05+0.j, -2.50912507e-05+0.j,
                            -2.50912507e-05+0.j,  1.13674949e-02+0.j,  1.13674949e-02+0.j, 1.18441835e-02+0.j,
                            1.18441835e-02+0.j,  1.18441835e-02+0.j, 1.18441835e-02+0.j,  6.13776677e-03+0.j,
                            6.13776677e-03+0.j, 1.60476296e-01+0.j, -6.23271163e-03+0.j, -6.23271163e-03+0.j,
                            1.49805120e-02+0.j,  1.49805120e-02+0.j, -3.80927733e-02+0.j, -3.80927733e-02+0.j,
                            1.45995994e-01+0.j,  1.04971013e-03+0.j, 1.04971013e-03+0.j, -1.54462197e-03+0.j,
                            -1.54462197e-03+0.j, 1.33284073e-01+0.j,  6.13776677e-03+0.j,  6.13776677e-03+0.j,
                            1.89632430e-01+0.j,  1.04325857e-01+0.j,  1.09426513e-04+0.j, 1.09426513e-04+0.j,
                            -2.90301180e-03+0.j, -2.90301180e-03+0.j, 1.12146465e-01+0.j,  3.00188464e-03+0.j,
                            3.00188464e-03+0.j, 1.31086083e-01+0.j, -3.11711738e-03+0.j, -3.11711738e-03+0.j,
                            -2.82572718e-02+0.j, -2.82572718e-02+0.j,  1.08282603e-03+0.j, 1.08282603e-03+0.j,
                            -5.57687353e-04+0.j,  9.99728436e-05+0.j, -6.57660197e-04+0.j, -6.57660197e-04+0.j,
                            9.99728436e-05+0.j, -5.57687353e-04+0.j, -2.66326173e-03+0.j, -2.66326173e-03+0.j,
                            -1.83156317e-02+0.j, -1.83156317e-02+0.j,  4.63044592e-03+0.j, 4.63044592e-03+0.j,
                            9.88714543e-02+0.j,  1.02314522e-02+0.j, 1.02314522e-02+0.j,  1.16637999e-01+0.j,
                            -4.94744314e-03+0.j, -4.94744314e-03+0.j,  1.02461888e-03+0.j,  1.02461888e-03+0.j,
                            1.21439890e-01+0.j]}
        ]
        return dictionary[index]['strings'], dictionary[index]['coefficients']


class GeneratedMatrix:
    def __init__(
            self,
            matrix
    ):
        self.matrix = matrix


    def as_scaled(self):
        upper_bound, lower_bound = self.find_bounds()
        #upper_bound, lower_bound = np.pi, 0
        scaled_matrix = (self.matrix - lower_bound * np.eye(len(self.matrix))) * (np.pi/2) / (upper_bound - lower_bound)
        return GeneratedMatrix(scaled_matrix)


    def as_real(self):
        scaled_matrix = self.as_scaled().to_array()
        eigen_values, eigen_vectors = eig(scaled_matrix)
        cos_eigen = np.cos(eigen_values.real)
        eigen_vectors = GeneratedVector([eigen_vectors[:, i] for i in range(len(eigen_vectors))])
        skewed_vectors = eigen_vectors.to_skewed_real()

        eigen_vectors = eigen_vectors.to_real().to_array()
        skewed_vectors = skewed_vectors.to_array()
        eigen_vectors = [eigen_vectors[i].reshape(-1, 1) for i in range(len(eigen_vectors))]
        skewed_vectors = [skewed_vectors[i].reshape(-1, 1) for i in range(len(skewed_vectors))]

        real_matrix = np.zeros((len(eigen_values)*2, len(eigen_values)*2))
        for i in range(len(eigen_values)):
            real_matrix += cos_eigen[i] * (np.matmul(eigen_vectors[i], eigen_vectors[i].T) +
                                           np.matmul(skewed_vectors[i], skewed_vectors[i].T))
        return GeneratedMatrix(real_matrix)


    def eigenvalues(self, scaled=False):
        if self.is_hermitian:
            if scaled:
                scaled_matrix = self.as_scaled().to_array()
                return np.sort(eigvals(scaled_matrix).real)
            else:
                return np.sort(eigvals(self.matrix).real)
        else:
            return eigvals(self.matrix)


    def energy_gap(self, a, b, style='normal'):
        matrix = self.matrix.copy()
        if style in ['scaled', 'cos']:
            matrix = self.as_scaled().to_array()
        eigen_values = eigvals(matrix)
        del matrix

        eigen_values = np.sort(eigen_values.real)
        if style == 'cos':
            eigen_values = np.cos(eigen_values)
        if a==b:
            return eigen_values[a]
        else:
            return abs(eigen_values[a] - eigen_values[b])


    def find_bounds(self):
        maximum = -100000
        minimum = 100000

        matrix = self.matrix.copy()
        matrix += 200 * np.eye(len(matrix))    # 'len(matrix)': dimension of the qubit Hamiltonian
        for i in range(len(matrix)):
            max_candidate = 0
            min_candidate = 0
            for j in range(len(matrix)):
                max_candidate += abs(matrix[i, j])
                min_candidate -= abs(matrix[i, j])
            min_candidate += 2 * abs(matrix[i, i])
            if max_candidate >= maximum:
                maximum = max_candidate
            if min_candidate <= minimum:
                minimum = min_candidate
        eigenvalues = np.linalg.eigvals(matrix)
        eigenvalues = eigenvalues.real

        # Check whether the error exists
        if abs(min(eigenvalues) - minimum) > 1e+8 or abs(max(eigenvalues) - maximum) > 1e+8:
            print(f'lower bound is calculated by {minimum}, but the minimum of eigenvalues was {min(eigenvalues)}.')
            print(f'upper bound is calculated by {maximum}, but the maximum of eigenvalues was {max(eigenvalues)}.')
            raise ValueError
        del matrix
        #return np.pi, 0
        return maximum - 200, minimum - 200


    def ground_state(self, quantum=False):
        eigen_values, eigen_vectors = eig(self.matrix)
        min_index = np.argmin(eigen_values.real)
        if quantum:
            return GeneratedVector(eigen_vectors[:, min_index])
        else:
            return GeneratedVector(eigen_vectors[:, min_index]).to_real()


    def is_hermitian(self):
        matrix_dagger = np.array(self.matrix.copy()).conj().T
        hermitian = True
        i = 0
        while i < len(matrix_dagger):
            for j in range(len(matrix_dagger)):
                if abs(matrix_dagger[i][j] - self.matrix[i][j]) >= 1e-8:
                    hermitian = False
                    break
            if not hermitian:
                break
            i += 1
        print(hermitian)


    def power(self, exponent):
        return GeneratedMatrix(np.linalg.matrix_power(self.matrix, exponent))


    def to_list(self):
        return np.array(self.matrix).tolist()


    def to_array(self):
        return np.array(self.matrix)


class GeneratedOperator:
    def __init__(
            self,
            pauli_operator
    ):
        self.pauli_operator = pauli_operator
        '''
        QiskitRuntimeService.save_account(
            channel="ibm_quantum_platform",
            token='your_api_key',
            instance='your_crn',
            name="qgss-2025",
            overwrite=True,
        )
        '''

    def run_circuit(self, state, n_measure, device='simulator'):
        passmanager, sampler = self._set_backend(device)
        job = sampler.run([passmanager.run(self._vqe_circuit(state))], shots=n_measure)
        result = job.result()
        try:
            zero_counts = result[0].data.ctrl_meas.get_counts()['0']
            return zero_counts
        except KeyError:
            return 0


    def show(self):
        return self.pauli_operator


    def _set_backend(self, device):
        if device == 'simulator':
            backend = AerSimulator()
        elif device == 'fake_backend':
            backend = FakeBrisbane()
        elif device == 'real_backend':
            backend = 'not yet'
        pm = generate_preset_pass_manager(backend=backend, optimization_level=3)
        sampler = Sampler(mode=backend)
        return pm, sampler


    def _vqe_circuit(self, state):
        # Generate registers
        qr_ctrl = QuantumRegister(1, name='ctrl')
        qr_main = QuantumRegister(self.pauli_operator.num_qubits, name='system')
        cr = ClassicalRegister(1, name='ctrl_meas')

        # Construct quantum circuit
        qc = QuantumCircuit(qr_ctrl, qr_main, cr)
        # Initial setting
        qc.h(qr_ctrl)
        qc.append(Initialize(state), qr_main)
        qc.barrier()
        # Conditional unitary operation
        cu_gate = PauliEvolutionGate(self.pauli_operator, time=1.0, label='cU').control()
        qc.append(cu_gate, qc.qubits)
        qc.barrier()
        # Measurement
        qc.h(qr_ctrl)
        qc.measure(qr_ctrl, cr)

        return qc
