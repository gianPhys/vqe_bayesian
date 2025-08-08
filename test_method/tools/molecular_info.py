import numpy as np
from scipy.linalg import expm
from openpyxl import load_workbook
from .tools_several import real_vec_to_ket_vec


def beryllium_hydride_hamiltonian():
    # BeH2 at bond length 1.334 angstrom, sto-3g basis
    pauli_op = ['IIIIII', 'IIIIZZ', 'IIZIII', 'IZIIII', 'IZYZYI', 'IZZZZZ', 'XZXIII', 'YZIIYI', 'ZIIIII', 'ZIZIII',
                'ZZIIZI', 'IIIIIZ', 'IIXIXZ', 'IIZIZI', 'IZIZII', 'IZZZII', 'XIIIXZ', 'XZXZII', 'YZYIII', 'ZIIIZI',
                'ZIZZII', 'ZZIIZZ', 'IIIIZI', 'IIYIYZ', 'IIZIZZ', 'IZXZXI', 'IZZZZI', 'XZIIXI', 'YIIIYZ', 'YZYZII',
                'ZIIIZZ', 'ZZIIII', 'ZZZIII']
    coefficients = [-14.512197, 0.309786, 0.128535, 0.041110, 0.012360, 0.012360, 0.079954, 0.061871, 0.108772,
                    0.003666, 0.089155, 0.321081, 0.309786, 0.099645, 0.041110, 0.012360, 0.061871, 0.092313,
                    0.092313, 0.003666, 0.003666, 0.089155, 0.321081, 0.128535, 0.041110, 0.041110, 0.012360,
                    0.102981, 0.102981, 0.079954, 0.003666, 0.085489, 0.085489]
    hamiltonian = np.zeros((2 ** 6, 2 ** 6)) * (1 + 1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(6):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def frequently_used_hamiltonian_loader(name_hamiltonian, n_previous_iter):
    '''
    Return the Hamiltonian corresponding to 'name_hamiltonian'.

    Input:
        name_hamiltonian: The name of the Hamiltonian.
        n_previous_iter: The number of iterations in the previous run.
                         It is not None if the data is recorded following previous data.

    Output:
        hamiltonian: Hamiltonian corresponding to 'name_hamiltonian'.
    '''

    if n_previous_iter is not None:
        pass
    else:
        '''
        Currently used Hamiltonian frequently:
            'sigma_x', 'sigma_y', 'sigma_z', 'sigma_x_bound_cal', 'sigma_y_bound_cal', 'sigma_z_bound_cal'
        '''
        if name_hamiltonian == 'sigma_x' or name_hamiltonian == 'sigma_x_bound_cal':
            return np.array([[0, 1], [1, 0]]) + np.eye(2) * np.pi / 2
        elif name_hamiltonian == 'sigma_y' or name_hamiltonian == 'sigma_y_bound_cal':
            return np.array([[0, -1j], [1j, 0]]) + np.eye(2) * np.pi / 2
        elif name_hamiltonian == 'sigma_z' or name_hamiltonian == 'sigma_z_bound_cal':
            return np.array([[1, 0], [0, -1]]) + np.eye(2) * np.pi / 2


def helium_hydride_hamiltonian():
    # HeH+ at an inter-atomic distance of 90pm, determined using the PSI3 compuational package (supplement of Peruzzo)
    pauli_op = ['II', 'IX', 'IZ', 'XI', 'XX', 'XZ', 'ZI', 'ZX', 'ZZ']
    coefficients = [-3.8505, -0.2288, -1.0466, -0.2288, 0.2613, 0.2288, -1.0466, 0.2288, 0.2356]
    hamiltonian = np.zeros((2 ** 2, 2 ** 2)) * (1 + 1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(2):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def hydrogen_molecule_hamiltonian():
    # H_2 at an inter-atomic distance of 0.745 angstrom, 6-31G basis
    pauli_op = ['IIII', 'IZII', 'ZIII', 'ZZII', 'XIII', 'XZII', 'IIIZ', 'IIZI', 'IIZZ', 'IIXI', 'IIXZ', 'IZIZ', 'IZZI',
                'IZZZ', 'ZIIZ', 'ZIZI', 'ZIZZ', 'ZZIZ', 'ZZZI', 'ZZZZ', 'XIIZ', 'XIZI', 'XIZZ', 'XZIZ', 'XZZI', 'XZZZ',
                'IXIX', 'IXZX', 'ZXIX', 'ZXZX', 'XXIX', 'XXZX', 'YYIX', 'YYZX', 'IZXI', 'IZXZ', 'ZIXI', 'ZIXZ', 'ZZXI',
                'ZZXZ', 'XIXI', 'XIXZ', 'XZXI', 'XZXZ', 'IXXX', 'IXYY', 'ZXXX', 'ZXYY', 'XXXX', 'XXYY', 'YYXX', 'YYYY']
    coefficients = [-0.363395, -0.260044, -0.482367, -0.007374, 0.029427, -0.061555, -0.260044, -0.482367,
                    -0.007374, 0.029427, -0.061555, 0.007946, -0.001401, 0.004264, -0.001401, 0.010898, -0.011880,
                    0.004264, -0.011880, 0.025182, 0.001979, -0.004488, 0.005020, 0.006781, -0.021515, 0.044350,
                    0.010276, -0.011928, -0.011928, 0.094119, 0.005441, -0.054641, -0.016451, 0.046704, 0.001979,
                    0.006781, -0.004488, -0.021515, 0.005020, 0.044350, 0.007491, 0.010322, 0.010322, 0.080979,
                    0.005441, -0.016451, -0.054641, 0.046704, 0.032133, -0.025336, -0.025336, 0.054367]
    hamiltonian = np.zeros((2 ** 4, 2 ** 4)) * (1 + 1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(4):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def hydroxide_hamiltonian():
    # OH at an inter-atomic distance of 0.964 angstrom, sto-3g basis
    pauli_op = ['IIIIIIII', 'IIIIIIZI', 'IIIIIZII', 'IIIIXZXI', 'IIIIYZYI', 'IIIIZIII', 'IIIIZIZI', 'IIIIZZII',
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
                'ZZZZIIII']
    coefficients = [-69.450312, 1.440827, 0.036733, -0.036733, 1.440827, -0.036733, 0.036733, 1.078773, 1.078773,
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
                    0.011861, 0.184456, 0.196318, 0.196318, 0.184456, 0.220040]
    hamiltonian = np.zeros((2 ** 8, 2 ** 8)) * (1 + 1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(8):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian.real


def lithium_hydride_hamiltonian():
    # LiH at bond length 1.595 angstrom, sto-3g basis
    pauli_op = ['IIII', 'IXIZ', 'IZIZ', 'XXXZ', 'XZXZ', 'YYXI', 'ZIII', 'ZXIZ', 'ZZII', 'IIZI', 'IXZI', 'IZZZ',
                'XYYI', 'YXYI', 'YZYI', 'ZIZI', 'ZXZI', 'ZZZI', 'IXII', 'IZII', 'XXXI', 'XZXI', 'YXYZ', 'YZYZ',
                'ZIZZ', 'ZXZZ', 'ZZZZ']
    coefficients = [-7.508666, -0.013941, 0.013941, 0.122001, -0.012103, 0.003241, 0.052733, 0.001838, -0.001838,
                    0.156354, 0.156354, -0.014942, 0.012103, 0.012103, 0.003241, 0.055974, 0.055974, 0.052733,
                    0.013941, -0.013941, -0.014942, 0.012103, 0.003241, 0.003241, 0.001838, 0.001838, 0.084497]
    hamiltonian = np.zeros((2 ** 4, 2 ** 4)) * (1 + 1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(4):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian.real


def molecular_hamiltonian_loader(name_molecule, n_previous_iter):
    '''
    Return the Hamiltonian corresponding to 'name_molecule'.

    Input:
        name_molecule: The name of the molecule.
                       Molecules that we have now:
                           'heh+', 'h2', 'lih', 'beh2', 'h3', 'h3+', 'oh'
        n_previous_iter: The number of iterations in the previous run.
                         It is not None if the data is recorded following previous data.

    Output:
        hamiltonian: Hamiltonian corresponding to 'name_molecule'.
    '''
    if n_previous_iter is not None:
        pass
    else:
        if name_molecule == 'heh+':
            return helium_hydride_hamiltonian()
        elif name_molecule == 'h2':
            return hydrogen_molecule_hamiltonian()
        elif name_molecule == 'lih':
            return lithium_hydride_hamiltonian()
        elif name_molecule == 'beh2':
            return beryllium_hydride_hamiltonian()
        elif name_molecule == 'h3':
            return triatomic_hydrogen_hamiltonian()
        elif name_molecule == 'h3+':
            return trihydrogen_cation_hamiltonian()
        elif name_molecule == 'oh':
            return hydroxide_hamiltonian()
        else:
            print('This molecule is not in the algorithm.')
            raise InterruptedError


def tetrahydrogen_hamiltonian():
    pauli_op = ['IIIIIIII', 'IIIIIIIZ', 'IIIIIIZI', 'IIIIIIZZ', 'IIIIIYYI', 'IIIIIYYZ', 'IIIIIXXI', 'IIIIIXXZ',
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
                'ZZIIIIII']
    coefficients = [-3.07556259e+00+0.j,  2.96508529e-01+0.j,  1.01851186e-03+0.j, 1.04325857e-01+0.j,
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
                    1.21439890e-01+0.j]
    hamiltonian = np.zeros((2**8, 2**8)) * (1+1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(8):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def triatomic_hydrogen_hamiltonian():
    pauli_op = ['IIIIII', 'IIIIIZ', 'IIIIZI', 'IIIIZZ', 'IIIYYI', 'IIIYYZ', 'IIIXXI', 'IIIXXZ',
                'IIIZII', 'IIIZIZ', 'IIZIII', 'IIZIIZ', 'IYYIII', 'IYYIIZ', 'IXXIII', 'IXXIIZ',
                'YZYIII', 'YZYIIZ', 'XZXIII', 'XZXIIZ', 'IZIIII', 'IZIIIZ', 'YYIIII', 'YYIIIZ',
                'XXIIII', 'XXIIIZ', 'ZIIIII', 'ZIIIIZ', 'IIIYZY', 'IIIYIY', 'IIIXZX', 'IIIXIX',
                'IIIIYY', 'IIIZYY', 'IIIIXX', 'IIIZXX', 'IIZIYY', 'IIZIXX', 'IYYIYY', 'IXXIYY',
                'IYYIXX', 'IXXIXX', 'YZYIYY', 'XZXIYY', 'YZYIXX', 'XZXIXX', 'IZIIYY', 'IZIIXX',
                'YYIIYY', 'XXIIYY', 'YYIIXX', 'XXIIXX', 'ZIIIYY', 'ZIIIXX', 'IIZYZY', 'IIZXZX',
                'IYYYZY', 'IXXYZY', 'IYYXZX', 'IXXXZX', 'YZYYZY', 'XZXYZY', 'YZYXZX', 'XZXXZX',
                'IZIYZY', 'IZIXZX', 'YYIYZY', 'XXIYZY', 'YYIXZX', 'XXIXZX', 'ZIIYZY', 'ZIIXZX',
                'IIIZZI', 'IIZIZI', 'IYYIZI', 'IXXIZI', 'YZYIZI', 'XZXIZI', 'IZIIZI', 'YYIIZI',
                'XXIIZI', 'ZIIIZI', 'IIZYYI', 'IIZXXI', 'IYYYYI', 'IXXYYI', 'IYYXXI', 'IXXXXI',
                'YZYYYI', 'XZXYYI', 'YZYXXI', 'XZXXXI', 'IZIYYI', 'IZIXXI', 'YYIYYI', 'XXIYYI',
                'YYIXXI', 'XXIXXI', 'ZIIYYI', 'ZIIXXI', 'IIZZII', 'IYYZII', 'IXXZII', 'YZYZII',
                'XZXZII', 'IZIZII', 'YYIZII', 'XXIZII', 'ZIIZII', 'IZZIII', 'YYZIII', 'XXZIII',
                'ZIZIII', 'YIYIII', 'XIXIII', 'ZYYIII', 'ZXXIII', 'ZZIIII']
    coefficients = [-1.92879472e+00+0.j,  2.24126269e-01+0.j, -1.25856339e-01+0.j, 1.10435836e-01+0.j,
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
                    1.13443421e-04+0.j, 1.11409215e-01+0.j]
    hamiltonian = np.zeros((2**6, 2**6)) * (1+1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(6):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def trihydrogen_cation_hamiltonian():
    pauli_op = ['IIIIII', 'IIIIIZ', 'IIIIZI', 'IIIIZZ', 'IIIZII', 'IIIZIZ', 'IIZIII', 'IIZIIZ',
                'IYYIII', 'IYYIIZ', 'IXXIII', 'IXXIIZ', 'YZYIII', 'YZYIIZ', 'XZXIII', 'XZXIIZ',
                'IZIIII', 'IZIIIZ', 'ZIIIII', 'ZIIIIZ', 'IIIYZY', 'IIIYIY', 'IIIXZX', 'IIIXIX',
                'IIIIYY', 'IIIZYY', 'IIIIXX', 'IIIZXX', 'IIZIYY', 'IIZIXX', 'IYYIYY', 'IXXIYY',
                'IYYIXX', 'IXXIXX', 'IZIIYY', 'IZIIXX', 'YYIIYY', 'XXIIYY', 'YYIIXX', 'XXIIXX',
                'ZIIIYY', 'ZIIIXX', 'IIZYZY', 'IIZXZX', 'YZYYZY', 'XZXYZY', 'YZYXZX', 'XZXXZX',
                'IZIYZY', 'IZIXZX', 'YYIYZY', 'XXIYZY', 'YYIXZX', 'XXIXZX', 'ZIIYZY', 'ZIIXZX',
                'IIIZZI', 'IIZIZI', 'IYYIZI', 'IXXIZI', 'YZYIZI', 'XZXIZI', 'IZIIZI', 'YYIIZI',
                'XXIIZI', 'ZIIIZI', 'IYYYYI', 'IXXYYI', 'IYYXXI', 'IXXXXI', 'YZYYYI', 'XZXYYI',
                'YZYXXI', 'XZXXXI', 'IZIYYI', 'IZIXXI', 'YYIYYI', 'XXIYYI', 'YYIXXI', 'XXIXXI',
                'ZIIYYI', 'ZIIXXI', 'IIZZII', 'IYYZII', 'IXXZII', 'YZYZII', 'XZXZII', 'IZIZII',
                'YYIZII', 'XXIZII', 'ZIIZII', 'IZZIII', 'ZIZIII', 'YIYIII', 'XIXIII', 'ZYYIII',
                'ZXXIII', 'ZZIIII']
    coefficients = [-1.92879472e+00+0.j,  2.28932277e-01+0.j, -1.30662129e-01+0.j, 1.10435818e-01+0.j,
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
                    1.46872570e-07+0.j,  1.11422439e-01+0.j]
    hamiltonian = np.zeros((2**6, 2**6)) * (1+1j)
    for i in range(len(pauli_op)):
        one_pauli = pauli_op[i]
        one_matrix = 1
        for j in range(6):
            one_matrix = pauli_matrix_attach(one_pauli[j], one_matrix)
        hamiltonian += one_matrix * coefficients[i]
    return hamiltonian


def pauli_matrix_attach(sigma, matrix):
    if sigma.lower() == 'i':
        matrix = np.kron(matrix, np.eye(2))
    if sigma.lower() == 'x':
        matrix = np.kron(matrix, np.array([[0, 1], [1, 0]]))
    if sigma.lower() == 'y':
        matrix = np.kron(matrix, np.array([[0, -1j], [1j, 0]]))
    if sigma.lower() == 'z':
        matrix = np.kron(matrix, np.array([[1, 0], [0, -1]]))
    return matrix
