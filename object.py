import numpy as np
from scipy.linalg import eig, eigvals, eigh
from functools import wraps, reduce
from dataclasses import dataclass
from itertools import product
from molecule import Builder

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.quantum_info import SparsePauliOp
from qiskit.circuit.library import PauliEvolutionGate, Initialize
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime import SamplerV2 as Sampler
from qiskit_ibm_runtime.fake_provider import FakeBrisbane


@dataclass
class Sample:
    dim: int
    n_sample: int

    def uncover(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            vectors = func(self, *args, **kwargs)
            if self.n_sample == 1:
                vectors = vectors[0]
            return Vector(vectors)
        return wrapper

    @uncover
    def from_uniform(self, dim=None, complex=False):    # A variable 'dim' is used because of the function 'from_vMF'
        dim = self.dim if dim is None else dim
        vectors = np.random.randn(self.n_sample, dim).astype(np.complex128)
        if complex:
            vectors += np.random.randn(self.n_sample, dim) * 1j
        norms = np.linalg.norm(vectors, axis=1, keepdims=True)
        return vectors / norms

    @uncover
    def from_vMF(self, kappa: float, mean_direction: np.ndarray, symmetry=True):
        w_list = self._find_w_list(kappa)
        v_list = self.from_uniform(dim=self.dim-1).to_array()

        # --- Vectorized construction (replaces the Python for-loop) ---
        w_arr = np.array(w_list)                                          # (n,)
        if symmetry:
            sign = np.where(w_arr < 0, -1.0, 1.0)                        # (n,)
            rest = sign[:, None] * np.sqrt(1 - w_arr ** 2)[:, None] * v_list  # (n, dim-1)
        else:
            rest = np.sqrt(1 - w_arr ** 2)[:, None] * v_list             # (n, dim-1)
        vectors = np.concatenate([np.abs(w_arr)[:, None], rest], axis=1) # (n, dim)

        return np.matmul(vectors, self._rotation_matrix_transpose(mean_direction))

    def _find_w_list(self, kappa: float):
        n_step = 10000
        dx = 2.0 / n_step
        p = (self.dim - 3) / 2.0

        z = np.sort(np.random.rand(self.n_sample))
        factor = 701 * (np.floor(kappa // 701))

        x = np.linspace(-1.0, 1.0, n_step + 1)
        # integrand up to global scale exp(-factor) which cancels in normalization
        y = (1 - x ** 2) ** p * np.exp(kappa * x - factor)

        # Trapezoidal cumulative integral: F[k] = integral from -1 to x_k of y dx
        F = np.empty_like(y)
        F[0] = 0.0
        F[1:] = np.cumsum((y[1:] + y[:-1]) * dx / 2.0)

        F /= F[-1]  # normalize to [0,1]
        idx = np.searchsorted(F, z, side="right")
        idx = np.clip(idx, 0, n_step)

        return x[idx].tolist()

    def _rotation_matrix_transpose(self, mean_vector: np.ndarray) -> np.ndarray:
        """
        Efficient, vectorized version.
        Returns Q^T where Q rotates e1 -> mean_vector (unit).
        """
        b = np.asarray(mean_vector, dtype=float)
        b_norm = np.linalg.norm(b)
        if b_norm == 0:
            raise ValueError("mean_vector must be non-zero.")
        b = b / b_norm

        dim = b.shape[0]
        a = np.zeros(dim, dtype=float)
        a[0] = 1.0

        denom = 1.0 + b[0]

        # If b is close to -e1, denom ~ 0 -> formula becomes numerically unstable.
        # Use Householder reflection as a stable fallback.
        if abs(denom) < 1e-12:
            # Householder that maps e1 -> b:
            # H = I - 2 vv^T with v = (e1 - b)/||e1 - b||
            v = a - b
            v_norm = np.linalg.norm(v)
            if v_norm == 0:
                # b == a, so rotation is identity
                return np.eye(dim)
            v = v / v_norm
            Q = np.eye(dim) - 2.0 * np.outer(v, v)
            return Q.T

        # C = b a^T - a b^T
        C = np.outer(b, a) - np.outer(a, b)
        # C^2
        C2 = C @ C

        Q = np.eye(dim) + C + (C2 / denom)
        return Q.T


@dataclass
class Vector:
    vectors: np.ndarray

    def __post_init__(self):
        self.vectors = [self.vectors] if type(self.vectors) not in [np.ndarray, list] else self.vectors

    def _uncover(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            vectors = func(self, *args, **kwargs)
            if len(vectors) == 1:
                vectors = vectors[0]
            return Vector(vectors)
        return wrapper

    @_uncover
    def to_ket(self):
        v = np.asarray(self.vectors)
        if v.ndim == 1:
            v = v[None, :]
        if v.shape[1] % 2 != 0:
            raise ValueError("Vector length must be even.")
        return v[:, 0::2] + 1j * v[:, 1::2]

    @_uncover
    def to_real(self):
        v = np.asarray(self.vectors, dtype=np.complex128)

        if v.ndim == 1:
            v = v[None, :]

        out = np.empty((v.shape[0], v.shape[1] * 2), dtype=float)
        out[:, 0::2] = v.real
        out[:, 1::2] = v.imag
        return out

    @_uncover
    def to_skewed_real(self):
        v = np.asarray(self.vectors, dtype=np.complex128)

        if v.ndim == 1:
            v = v[None, :]

        out = np.empty((v.shape[0], v.shape[1] * 2), dtype=float)
        out[:, 0::2] = -v.imag
        out[:, 1::2] = v.real

        return out

    def to_list(self):
        return np.array(self.vectors).tolist()

    def to_array(self):
        return self._cover(np.array(self.vectors))

    def _cover(self, vectors):
        return [vectors] if type(vectors[0]) not in [np.ndarray, list] else vectors


@dataclass
class System:
    matrix_dict: dict
    dtype: type=np.complex128
    seed: int=8040
    load: bool=False

    def __post_init__(self):
        self.rng = np.random.default_rng(self.seed)
        self.matrix_dict = self._load_dictionary(self.matrix_dict)

    def generate(self, quantum: bool = False):
        strings = self.matrix_dict["strings"]
        coeffs = self.matrix_dict["coefficients"]

        n = len(strings[0])    # Number of qubits
        if not quantum:
            dim = 1 << n    # Bit shift operation // 1 << n = 2^n
            matrix = np.zeros((dim, dim), dtype=self.dtype)

            term_as_mat = self._pauli_term_as_matrix
            add = matrix.__iadd__

            for s, c in zip(strings, coeffs):
                add(term_as_mat(s, c))
            return Matrix(matrix)

        upper_strings = [s.upper() for s in strings]
        pauli_operator = SparsePauliOp(upper_strings, coeffs)
        return Operator(pauli_operator)

    def _load_dictionary(self, matrix_dict: dict) -> dict:
        # Load Pauli strings and corresponding coefficients
        if not self.load:
            if matrix_dict['name'] == 'random':
                matrix_dict['strings'], matrix_dict['coefficients'] = self._random_coefficients()
            elif matrix_dict['name'] == 'ising':
                matrix_dict['strings'], matrix_dict['coefficients'] = self._ising_chain_coefficients()
            elif matrix_dict['name'] != 'pauli':
                matrix_dict['strings'], matrix_dict['coefficients'] = self._molecular_info()
            self.load = True
        else:
            pass
        return matrix_dict

    def _ising_chain_coefficients(self):
        n = self.matrix_dict['n_qubit']
        interaction = self.matrix_dict['interaction_strength']
        field = self.matrix_dict['field_strength']
        boundary = self.matrix_dict['boundary']
        if any(v is None for v in (n, interaction, field)):
            raise ValueError('Please check that all values (n_qubit, interaction_strength, field_strength) are provided.')
        if n == 1:
            raise ValueError("We cannot consider 'chain' for 1 qubit.")

        strings = []
        coeffs = []

        # --- ZZ interaction terms ---
        pairs = [(i, i + 1) for i in range(n - 1)]
        if boundary and (0, n - 1) not in pairs:
            pairs.append((n - 1, 0))

        for i, j in pairs:
            s = ["I"] * n
            s[i] = "Z"
            s[j] = "Z"
            strings.append("".join(s))
            coeffs.append(float(interaction))

        # --- X field terms ---
        for i in range(n):
            s = ["I"] * n
            s[i] = "X"
            strings.append("".join(s))
            coeffs.append(float(field))

        return strings, coeffs

    def _molecular_info(self) -> tuple:
        builder = Builder(self.matrix_dict)
        sparse_pauli_matrix = builder.qubit_operator_builder(reduce=self.matrix_dict['reduce'])
        return sparse_pauli_matrix.paulis.to_labels(), list(sparse_pauli_matrix.coeffs.real)

    _pauli_cache = {
        'I': np.eye(2),
        'X': np.array([[0, 1], [1, 0]]),
        'Y': np.array([[0, -1j], [1j, 0]]),
        'Z': np.array([[1, 0], [0, -1]])
    }
    def _pauli_term_as_matrix(self, string: str, coefficient: float) -> np.ndarray:
        mats = [type(self)._pauli_cache[ch] for ch in string.upper()]
        pauli_term = reduce(np.kron, mats)
        return coefficient * pauli_term

    def _random_coefficients(self):
        paulis = ('I', 'X', 'Y', 'Z')
        n_qubits = self.matrix_dict['n_qubit']
        n_terms = 4 ** n_qubits
        strings = [''.join(t) for t in product(paulis, repeat=n_qubits)]
        coeffs = self.rng.normal(size=n_terms)
        return strings, coeffs


@dataclass
class Matrix:
    matrix: np.ndarray

    def as_scaled(self):
        upper_bound, lower_bound = self.find_bounds()
        scaled_matrix = (self.matrix - lower_bound * np.eye(len(self.matrix))) * (np.pi/2) / (upper_bound - lower_bound)
        return Matrix(scaled_matrix)

    def as_real(self):
        scaled_matrix = self.as_scaled().to_array()

        eigen_values, eigen_vecs = np.linalg.eigh(scaled_matrix)
        cos_eigen = np.cos(eigen_values.real)    # (n,)

        vec_obj = Vector([eigen_vecs[:, i] for i in range(eigen_vecs.shape[1])])
        S = vec_obj.to_skewed_real().to_array()  # (n, n)
        V = vec_obj.to_real().to_array()         # (n, n)

        real_matrix = V.T @ (cos_eigen[:, None]*V) + S.T @ (cos_eigen[:, None]*S)    # (2n, 2n)

        return Matrix(real_matrix)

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
            if eigen_values[a] == eigen_values[b]:
                print('The eigenvalues are degenerated')
            return abs(eigen_values[a] - eigen_values[b])

    def find_bounds(self, check: bool = False):
        A = np.array(self.matrix, copy=True)
        n = A.shape[0]

        # shift: A + 200 I
        A[np.diag_indices(n)] += 200

        absA = np.abs(A)

        # Sum of absolute values of each column
        row_sum = absA.sum(axis=1)  # (n,)

        diag_abs = np.diag(absA)
        max_per_row = row_sum
        min_per_row = -row_sum + 2 * diag_abs

        maximum = max_per_row.max()
        minimum = min_per_row.min()


        if check:
            eigvals_arr = np.linalg.eigvals(A).real
            eig_min = eigvals_arr.min()
            eig_max = eigvals_arr.max()
            if abs(eig_min - minimum) > 1e8 or abs(eig_max - maximum) > 1e8:
                print(f'lower bound is calculated by {minimum}, but the minimum of eigenvalues was {eig_min}.')
                print(f'upper bound is calculated by {maximum}, but the maximum of eigenvalues was {eig_max}.')
                raise ValueError

        # Restore shift
        return maximum - 200 + 1e-8, minimum - 200 - 1e-8

    def ground_state(self, quantum=False):
        eigen_values, eigen_vectors = eig(self.matrix)
        min_index = np.argmin(eigen_values.real)
        if quantum:
            return Vector(eigen_vectors[:, min_index])
        else:
            return Vector(eigen_vectors[:, min_index]).to_real()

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
        return Matrix(np.linalg.matrix_power(self.matrix, exponent))

    def to_list(self):
        return np.array(self.matrix).tolist()

    def to_array(self):
        return np.array(self.matrix)


class Operator:
    def __init__(
            self,
            pauli_operator
    ):
        self.pauli_operator = pauli_operator

    def run_circuit(self, state, n_measure, device='simulator'):
        passmanager, sampler = self._set_backend(device)
        job = sampler.run([passmanager.run(self._vqe_circuit(state))], shots=n_measure)
        result = job.result()
        try:
            zero_counts = result[0].data.ctrl_meas.get_counts()['0']
            return zero_counts
        except KeyError:
            return 0

    def to_array(self):
        return self.pauli_operator.to_matrix()

    def to_operator(self):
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
