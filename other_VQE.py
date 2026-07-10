import numpy as np
from scipy.linalg import expm
from functools import wraps
from scipy.optimize import minimize
from dataclasses import dataclass
from qiskit.circuit import QuantumCircuit, ParameterVector
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit_ibm_runtime import EstimatorV2 as Estimator
from qiskit_aer import AerSimulator
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit.visualization import circuit_drawer
from qiskit_nature.second_q.circuit.library import UCCSD

from object import Matrix
from molecule import Builder


@dataclass
class PeruzzoVQE:
    hamiltonian: SparsePauliOp
    initial_state: np.ndarray | QuantumCircuit
    style: str = 'paper'
    shots: int = 4000
    n_iteration: int = 100
    seed: int = 8040
    additional_info: dict | None = None


    def __post_init__(self):
        self.backend = AerSimulator()
        self.n_qubit = len(self.hamiltonian.paulis[0])  # 버그 3 수정: 하드코딩 제거
        self.ansatz_circ = self.ansatz()

        # 버그 1 수정: PassManager, ISA 회로, Estimator를 한 번만 생성
        pm = generate_preset_pass_manager(backend=self.backend, optimization_level=0)
        self.isa_ansatz = pm.run(self.ansatz_circ[0])
        self.isa_observable = self.hamiltonian.apply_layout(self.isa_ansatz.layout)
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
            # 버그 2 수정: 실행 전에 리셋 (다음 rep을 위한 초기화 의도에 맞게)
            self.energy_values = []
            self.parameters = []
            self.iterated_parameters = []
            self.count = 0
            self.counts = []
            self.fidelity = []
            self.num_generate = []
            self.num_measure = []
            return func(self, *args, **kwargs)
        return wrapper


    def ansatz(self) -> QuantumCircuit:
        '''
        Generate ansatz circuit suggested by the reference.
        '''
        if self.style == 'paper':
            qc = QuantumCircuit(self.n_qubit)
            params = ParameterVector('θ', length=8)
            # Initial input: From outer
            self.one_qubit_operation(qc, 0, (params[0], params[1]))
            self.one_qubit_operation(qc, 1, (params[2], params[3]))
            qc.cx(0, 1)
            self.one_qubit_operation(qc, 0, (params[4], params[5]), reverse=True)
            self.one_qubit_operation(qc, 1, (params[6], params[7]), reverse=True)

            # Attach the ansatz behind the initial state circuit
            qc = self.initial_state.compose(qc)
        elif self.style == 'uccsd':
            num_spatial_orbitals = self.additional_info['num_spatial_orbitals']
            num_particles = self.additional_info['num_particles']
            qubit_mapper = self.additional_info['qubit_mapper']
            initial_state = self.additional_info['initial_state']
            qc = UCCSD(
                num_spatial_orbitals=num_spatial_orbitals,
                num_particles=num_particles,
                qubit_mapper=qubit_mapper,
                initial_state=initial_state,
                reps=3,
            )
            params = qc.parameters
            '''
            import matplotlib.pyplot as plt
            qc = qc.decompose().decompose()
            circuit_drawer(qc, output='mpl')
            plt.show()
            raise ValueError
            '''

        return qc, params


    def basis_rotation(self, pauli_op, qubit_position):
        # 버그 4 수정: upper는 메서드이므로 () 호출 필요
        if pauli_op.upper() == 'X':
            self.circuit.h(qubit_position)
        elif pauli_op.upper() == 'Y':
            self.circuit.sdg(qubit_position)
            self.circuit.h(qubit_position)


    def cost_function(self, params_values):
        self.count += 1
        self.counts.append(self.count)

        # 버그 1 수정: __post_init__에서 미리 컴파일한 객체 재사용
        pub = (self.isa_ansatz, self.isa_observable, [params_values])
        job = self.estimator.run([pub])
        result = job.result()
        energy = result[0].data.evs[0]
        self.energy_values.append(float(energy))
        self.parameters.append(list(params_values))
        self.num_generate.append(4)
        self.num_measure.append(self.shots)
        #print(f'current count/energy: {self.count, energy}')

        substituted_qc = self.ansatz_circ[0].assign_parameters(params_values)
        generated_state = Statevector.from_circuit(substituted_qc)
        self.fidelity.append(float(abs(np.vdot(generated_state, self.ground_state))**2))

        return energy


    def draw_circuit(self, filename='/home/kwangil/figures/circuit.png'):
        import matplotlib.pyplot as plt
        circuit_drawer(self.ansatz_circ[0].decompose().decompose(), output='mpl', filename=filename)
        plt.show()
        raise InterruptedError


    def hadamard_prime(self, q_circ: QuantumCircuit, qubit_position: int):
        q_circ.s(qubit_position)
        q_circ.h(qubit_position)
        q_circ.s(qubit_position)


    def one_qubit_operation(self, q_circ: QuantumCircuit, qubit_position: int,
                            parameters: tuple, reverse=False):
        if len(parameters) != 2:
            raise ValueError('parameters must be (2,)')

        if not reverse:
            self.hadamard_prime(q_circ, qubit_position)
            q_circ.rz(parameters[0], qubit_position)
            self.hadamard_prime(q_circ, qubit_position)
            q_circ.rz(parameters[1], qubit_position)
        else:
            q_circ.rz(parameters[0], qubit_position)
            self.hadamard_prime(q_circ, qubit_position)
            q_circ.rz(parameters[1], qubit_position)
            self.hadamard_prime(q_circ, qubit_position)


    @reset
    def optimize(self, params_values, check=None, method='Nelder-Mead'):
        def monitoring_callback(input):
            print('called')
            self.iterated_parameters.append(list(input))

        # Check
        if check is not None:
            qc, _ = self.ansatz()
            substituted_qc = qc.assign_parameters(params_values)
            generated_state = Statevector.from_circuit(substituted_qc).data
            # Fidelity between Hartree-Fock state and the generated state
            if abs(np.vdot(generated_state, check) ** 2 - 1) > 1e-10:
                raise ValueError("Please check whether the circuit generates the desired state.")

        res = minimize(
            self.cost_function,
            params_values,
            method=method,
            tol=1e-10,
            callback=monitoring_callback,
            options={'maxfev': self.n_iteration, 'disp': True} # fev: function evaluation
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


def save_data(worksheet, data):
    if type(data[0]) == float:
        worksheet.append(data)
    else:
        for i in range(len(data)):
            worksheet.append(data[i])


@dataclass
class IQPE_VQE:
    hamiltonian: SparsePauliOp
    t_evolution: float = 1.0
    T: float = 1.0
    n_particle: int = 8
    n_step: int = 50

    shots: int = 4000
    seed: int = 8040
    """
    WAVES 프로토콜 시뮬레이터
    :param hamiltonian: 시뮬레이션할 해밀토니안 행렬 (NumPy array)
    :param t_evo: 진화 시간 t (Lambda_M * t <= pi/2 조건 준수 권장)
    :param T_param: 목적 함수 내 가중치 파라미터 T (논문 실험치 1.0~1.25) 
    """

    def __post_init__(self):
        self.backend = AerSimulator()
        self.estimator = Estimator(mode=self.backend)
        self.n_qubit = len(self.hamiltonian.paulis[0])
        self.dim = 2 ** self.n_qubit
        self.S = int(np.ceil(np.sqrt(self.n_particle)))
        self.n_params = 10

        # 버그 7 수정: 매 cost_function 호출마다 변환하지 않도록 미리 계산
        self.hamiltonian_matrix = self.hamiltonian.to_matrix()

        self.energy_values = []
        self.parameters = []
        self.iterated_parameters = []
        self.count = 0
        self.counts = []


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
            return result
        return wrapper

    def ansatz_state(self, params):
        """
        단순화된 변분 ansatz (A(theta)|Phi>)
        실제 논문에서는 Parametrized Hamiltonian (PH) ansatz 사용
        """
        state = np.zeros(self.dim, dtype=complex)
        state[0] = 1.0  # 초기 상태 |00...0>

        # 간단한 유니터리 회전 시뮬레이션
        for i in range(self.n_params):
            angle = params[i]
            # 임의의 생성원(generator)을 사용한 회전
            gen = np.zeros((self.dim, self.dim), dtype=complex)
            idx = i % self.n_qubit
            gen[idx, (idx + 1) % self.dim] = 1.0
            gen[(idx + 1) % self.dim, idx] = -1.0
            U = expm(1j * angle * (gen + gen.conj().T))
            state = U @ state
        return state / np.linalg.norm(state)


    '''
    def basis_rotation(self, pauli_op, qubit_position):
        if pauli_op.upper == 'X':
            self.circuit.h(qubit_position)
        elif pauli_op.upper == 'Y':
            self.circuit.sdg(qubit_position)
            self.circuit.h(qubit_position)
    '''


    def cost_function(self, params_values):
        '''
        Objective function: E - T*P (E: energy estimator, P: purity)
        '''
        t = self.t_evolution

        psi = self.ansatz_state(params_values)
        print(f'state: {psi}')
        # 버그 7 수정: 미리 계산해둔 행렬 사용
        unitary = expm(-1j * self.hamiltonian_matrix * t)
        expectation_value = np.vdot(psi, unitary @ psi)

        # 1. Purity P = 0.5 * (1 + |<e^{-iHt}>|^2) (not sure about the equation)
        purity = 0.5 * (1 + np.abs(expectation_value) ** 2)

        # 2. Energy estimation E = -Arg(<e^{-iHt}>) / t
        energy_est = -np.angle(expectation_value) / t

        # F_obj = Energy - T * Purity (Purity 극대화 = -Purity 최소화)
        return energy_est - self.T * purity, energy_est, purity


    def run_swarm_optimization(self):
        """
        보충 자료의 Algorithm 1: Swarm Optimization 구현
        """
        particles = np.random.uniform(0, 2*np.pi, (self.n_particle, self.n_params))

        history = []
        best_params = None
        min_f_obj = float('inf')

        # 버그 6 수정: 이전 step의 best_subset과 비교하려면 루프 밖에서 초기화
        prev_best_subset = None

        for step in range(self.n_step):
            results = []
            for i in range(self.n_particle):
                f_val, energy_est, purity = self.cost_function(particles[i])
                print(f'particle: {particles[i]}')
                print(f'particle end: f_val: {f_val}, energy_est: {energy_est}, purity: {purity}')
                results.append((f_val, energy_est, purity, i))
            print('================================')
            # F_obj 기준 정렬하여 상위 S개 선택
            results.sort(key=lambda x: x[0])
            best_indices = [r[3] for r in results[:self.S]]
            best_subset = particles[best_indices]

            # 버그 6 수정: 이전 step의 best_subset과 비교
            if prev_best_subset is not None:
                print(np.allclose(prev_best_subset, best_subset))
            prev_best_subset = best_subset.copy()
            print('++++++++++++++++++++++++++')

            current_best_f = results[0][0]
            history.append(current_best_f)

            if current_best_f < min_f_obj:
                min_f_obj = current_best_f
                best_params = particles[best_indices[0]]

            # 가우시안 분포 업데이트 (Mean & Std)
            mu = np.mean(best_subset, axis=0)
            # 버그 8 수정: sigma=0 방지를 위한 floor 복원
            sigma = np.std(best_subset, axis=0) + 1e-6
            print(f'parameters: mu={mu},\nsigma={sigma}')

            # 새로운 입자 생성 (N-S개)
            new_particles = np.random.normal(mu, sigma,
                                             (self.n_particle - self.S, self.n_params))
            particles = np.vstack((best_subset, new_particles))

            if step % 3 == 0:
                print(f"Step {step}: Best F_obj = {current_best_f:.4f}, Purity = {results[0][2]:.4f}")
        return best_params, history
