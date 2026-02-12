import numpy as np
import pyscf
from pyscf import gto, scf, mcscf, ao2mo
from qiskit.quantum_info import SparsePauliOp


class Builder:
    def __init__(
            self,
            name
    ):
        self.name = name.lower()


    def creators_destructors(self, n, mapping='jordan_wigner'):
        c_list = []
        if mapping == 'jordan_wigner':
            for p in range(n):
                if p == 0:
                    ell, r = 'I' * (n-1), ''
                elif p == n-1:
                    ell, r = '', 'Z' * (n-1)
                else:
                    ell, r = 'I' * (n - p - 1), 'Z' * p
                cp = SparsePauliOp.from_list([(ell + 'X' + r, 0.5), (ell + 'Y' + r, -0.5j)])
                c_list.append(cp)
        else:
            raise ValueError('Unsupported mapping.')
        d_list = [cp.adjoint() for cp in c_list]
        return c_list, d_list


    def fermionic_operator_builder(self, **kwargs):
        mol = self.molecule_builder(**kwargs)
        mf = scf.RHF(mol)
        mf.verbose = 0
        mf.scf()
        #E1 = mf.kernel()

        ncas, nelecas, active_space, cas_space_symmetry = self._load_additional_info_to_build_op(mol=mol)
        # Generate fermionic Hamiltonian
        mx = mcscf.CASCI(mf, ncas=ncas, nelecas=nelecas)  # ncas: number of orbitals in the complete active space (CAS)
                                                          # nelecas: number of electrons in the complete active space
        if active_space is None:
            mo = mcscf.sort_mo_by_irrep(mx, mf.mo_coeff, cas_space_symmetry)
        else:
            mo = mx.sort_mo(active_space, base=0)
        #E2 = mx.kernel(mo)[:2]

        h1e, ecore = mx.get_h1eff()    # h1e/ecore: single-electron operators/energy of an electronic core
        h2e = ao2mo.restore(1, mx.get_h2eff(), mx.ncas)    # h2e: two-electron energies
        return ecore, h1e, h2e


    def identity(self, n):
        return SparsePauliOp.from_list([('I' * n, 1)])


    def molecule_builder(self, basis='sto-3g', distance=None, charge=None, spin=None, n_electron=None,
                         unit='Angstrom'):
        # Get information of a molecule
        molecule_info = Molecules(self.name)
        if molecule_info.name != 'non-registered':
            z_mat, mole_charge, mole_spin, mole_symmetry = \
                getattr(molecule_info, f'return_{molecule_info.name}')(distance, charge, spin)
        else:
            if any(map(lambda x: x is None, [distance, charge, spin])):
                print('\'distance\', \'charge\', or \'spin\' is not entered yet. Please enter the value.')
                raise ValueError

        # Build molecule
        mol = gto.Mole()
        mol.unit = unit
        mol.charge = mole_charge
        mol.spin = mole_spin
        mol.symmetry = mole_symmetry
        mol.build(
            atom=z_mat,
            basis=basis
        )
        return mol


    def qubit_hamiltonian_builder(self, **kwargs) -> SparsePauliOp:
        ecore, h1e, h2e = self.fermionic_operator_builder(**kwargs)
        ncas, _ = h1e.shape

        C, D = self.creators_destructors(2 * ncas)
        Exc = []
        for p in range(ncas):
            Excp = [C[p] @ D[p] + C[ncas + p] @ D[ncas + p]]
            for r in range(p + 1, ncas):
                Excp.append(
                    C[p] @ D[r]
                    + C[ncas + p] @ D[ncas + r]
                    + C[r] @ D[p]
                    + C[ncas + r] @ D[ncas + p]
                )
            Exc.append(Excp)

        # low-rank decomposition of the Hamiltonian
        Lop, ng = self._cholesky(h2e, 1e-6)
        t1e = h1e - 0.5 * np.einsum('pxxr->pr', h2e)

        H = ecore * self.identity(2 * ncas)
        # one-body term
        for p in range(ncas):
            for r in range(p, ncas):
                H += t1e[p, r] * Exc[p][r - p]
        # two-body term
        for g in range(ng):
            Lg = 0 * self.identity(2 * ncas)
            for p in range(ncas):
                for r in range(p, ncas):
                    Lg += Lop[p, r, g] * Exc[p][r - p]
            H += 0.5 * Lg @ Lg

        return H.chop().simplify()


    def _cholesky(self, V, eps):
        no = V.shape[0]
        chmax, ng = 20 * no, 0
        W = V.reshape(no**2, no**2)
        L = np.zeros((no**2, chmax))
        Dmax = np.diagonal(W).copy()
        nu_max = np.argmax(Dmax)
        vmax = Dmax[nu_max]
        while vmax > eps:
            L[:, ng] = W[:, nu_max]
            if ng > 0:
                L[:, ng] -= np.dot(L[:, 0:ng], (L.T)[0:ng, nu_max])
            L[:, ng] /= np.sqrt(vmax)
            Dmax[: no**2] -= L[: no**2, ng] ** 2
            ng += 1
            nu_max = np.argmax(Dmax)
            vmax = Dmax[nu_max]
        L = L[:, :ng].reshape((no, no, ng))
        #print(
        #    "accuracy of Cholesky decomposition ",
        #    np.abs(np.einsum("prg, qsg->prqs", L, L) - V).max()
        #)
        return L, ng


    def _load_additional_info_to_build_op(self, mol=None, **kwargs):
        if mol is None:
            mol = self.molecule_builder(**kwargs)

        dict_info = { # [ncas, nelecas, active_space, cas_space_symmetry]
            'heh+': [2, 2, None, {"A1": 2}], # It should be checked, because it came from ChatGPT.   /   nelecas = (2, 0) for 4 qubit
            'h2': [2, (1, 1), None, {"A1g": 1, "A1u": 1}],
            'lih': [5, (1, 1), None, {"A1": 3, "E1x": 1, "E1y": 1}],
            'h2o': [6, (4, 4), None, {"A1": 3, "B1": 1, "B2": 2}],
            'c2h6': [4, (2, 2), range(mol.nelectron // 2 - 2, mol.nelectron // 2 + 2), None],
            'o2': [4, (2, 2), range(mol.nelectron // 2 - 2, mol.nelectron // 2 + 2), None]
        }
        [ncas, nelecas, active_space, cas_space_symmetry] = dict_info[self.name]

        return ncas, nelecas, active_space, cas_space_symmetry


    ################################### from ChatGPT ###################################
    def hartree_fock_state(self, mode="cas", target_qubits=2, **kwargs):
        """
        VQE reference HF state consistent with your CAS Hamiltonian builder.

        mode:
          - "cas": return CAS HF occupation bitstring (length 2*ncas) in blocked ordering
          - "reduced": return HF state in the reduced k-qubit space after sector projection
                      (requires reduced dimension == 2^target_qubits)

        Returns:
          list[int] bitstring
        """
        ncas, nelecas, active_space, cas_space_symmetry = self._load_additional_info_to_build_op()

        # 1) CAS HF occupation (blocked ordering)
        hf_occ = self.hf_occupation_bitstring_cas_blocked(ncas, nelecas)

        if mode == "cas":
            return hf_occ

        if mode != "reduced":
            raise ValueError("mode must be 'cas' or 'reduced'.")

        # 2) reduced space basis ordering is the sorted list of valid_idx
        valid_idx = self.sector_indices(ncas, nelecas, ordering="blocked")

        # HF basis index in the FULL 2*ncas-qubit space
        hf_full_index = self.basis_index_from_occupation(hf_occ)

        if hf_full_index not in valid_idx:
            raise ValueError(
                "HF configuration is not inside the chosen (Nalpha,Nbeta) sector. "
                "This indicates an ordering mismatch or wrong nelecas."
            )

        # position in valid_idx defines the reduced basis index (0..dim-1)
        pos = valid_idx.index(hf_full_index)
        dim = len(valid_idx)

        if dim != 2 ** target_qubits:
            raise ValueError(
                f"Reduced sector dimension is {dim}, not 2^{target_qubits}={2 ** target_qubits}. "
                f"(ncas={ncas}, nelecas={nelecas})"
            )

        # reduced k-qubit computational basis bitstring (big-endian)
        hf_reduced_bits = self._int_to_bitstring_big_endian(pos, target_qubits)
        return hf_reduced_bits


    # (A) Standardization of nelecas into (nalpha, nbeta)
    def _as_alpha_beta(self, nelecas):
        if isinstance(nelecas, (tuple, list)):
            return int(nelecas[0]), int(nelecas[1])
        nelecas = int(nelecas)
        if nelecas % 2 != 0:
            raise ValueError("nelecas is odd. Provide nelecas as (nalpha, nbeta).")
        return nelecas // 2, nelecas // 2

    # (B) Automatic generation of the index list (valid_idx) corresponding to (Nα, Nβ)
    def sector_indices(self, ncas, nelecas, *, ordering="blocked"):
        """
        Return basis-state indices whose occupations satisfy (Nalpha, Nbeta)
        under the specified spin-orbital ordering.

        ordering:
          - "blocked": [α0..α(ncas-1), β0..β(ncas-1)]  (your Hamiltonian convention)
        """
        if ordering != "blocked":
            raise ValueError("Only 'blocked' ordering is supported in this codebase.")

        nalpha, nbeta = self._as_alpha_beta(nelecas)
        n_qubits = 2 * ncas
        idx = []

        # IMPORTANT: Qiskit SparsePauliOp.to_matrix() uses big-endian basis ordering.
        # So to test occupancy, we extract bitstrings in big-endian form.
        for s in range(2 ** n_qubits):
            bits = [(s >> (n_qubits - 1 - k)) & 1 for k in range(n_qubits)]  # q0 is leftmost char in Pauli string
            na = sum(bits[0:ncas])
            nb = sum(bits[ncas:2 * ncas])
            if na == nalpha and nb == nbeta:
                idx.append(s)
        return idx

    # (C) Reduce the matrix to the sector space
    def reduce_to_sector_space(self, operator, ncas, nelecas, *, ordering="blocked"):
        """
        Project operator onto the (Nalpha, Nbeta) sector, returning reduced matrix and valid_idx.
        """
        matrix = operator.to_matrix()
        valid_idx = self.sector_indices(ncas, nelecas, ordering=ordering)
        matrix_reduced = matrix[np.ix_(valid_idx, valid_idx)]
        return matrix_reduced, valid_idx

    # (D) Again represent as a k-qubit PauliOp when the dimension of th reduced matrix is 2^k
    def pauli_decomposition_kqubit(self, matrix_reduced, k, tol=1e-10):
        """
        Decompose a 2^k x 2^k matrix into k-qubit Pauli basis -> SparsePauliOp.
        """
        dim = 2 ** k
        if matrix_reduced.shape != (dim, dim):
            raise ValueError(f"matrix_reduced must be {dim}x{dim} for k={k} qubits.")

        paulis = [
            np.eye(2),
            np.array([[0, 1], [1, 0]]),
            np.array([[0, -1j], [1j, 0]]),
            np.array([[1, 0], [0, -1]]),
        ]
        pauli_labels = ['I', 'X', 'Y', 'Z']

        strings, coeffs = [], []
        for labels in np.ndindex(*(4,) * k):
            P = paulis[labels[0]]
            for t in labels[1:]:
                P = np.kron(P, paulis[t])
            c = np.trace(P @ matrix_reduced) / dim
            if abs(c) > tol:
                strings.append(''.join(pauli_labels[t] for t in labels))
                coeffs.append(float(np.real(c)))
        return SparsePauliOp(strings, coeffs)

    # (E) “One-stop option”: Reduce to sector, and return SparsePauliOp directly when 2-qubit
    def reduce_to_qubit_hamiltonian_in_sector(self, operator, ncas, nelecas, target_qubits=2, *,
                                              ordering="blocked"):
        """
        1) project to (Nalpha,Nbeta) sector
        2) require the reduced dimension == 2^target_qubits
        3) return SparsePauliOp on target_qubits
        """
        matrix_reduced, valid_idx = self.reduce_to_sector_space(operator, ncas, nelecas, ordering=ordering)
        dim = matrix_reduced.shape[0]
        if dim != 2 ** target_qubits:
            raise ValueError(
                f"Reduced sector dimension is {dim}, not 2^{target_qubits}={2 ** target_qubits}. "
                f"For general molecules/active spaces this dimension is combinatorial, not a power of two.\n"
                f"(ncas={ncas}, nelecas={nelecas}, valid states={len(valid_idx)})"
            )
        Hk = self.pauli_decomposition_kqubit(matrix_reduced, target_qubits)
        return Hk, valid_idx

    def _int_to_bitstring_big_endian(self, x, nbits):
        """Return length-nbits list, big-endian: most-significant bit first."""
        return [(x >> (nbits - 1 - k)) & 1 for k in range(nbits)]

    def hf_occupation_bitstring_cas_blocked(self, ncas, nelecas):
        """
        CAS HF occupation in spin-orbital basis, blocked ordering:
        [α0..α(ncas-1), β0..β(ncas-1)]
        Returns length 2*ncas bitstring with exactly (nalpha, nbeta) ones.
        """
        nalpha, nbeta = self._as_alpha_beta(nelecas)
        if nalpha > ncas or nbeta > ncas:
            raise ValueError(f"Invalid CAS occupation: ncas={ncas}, (nalpha,nbeta)=({nalpha},{nbeta})")

        bit = np.zeros(2 * ncas, dtype=int)
        bit[:nalpha] = 1
        bit[ncas:ncas + nbeta] = 1
        return bit.tolist()

    def basis_index_from_occupation(self, occ_bits):
        """
        Convert a big-endian bitstring (length n) into integer basis index.
        Example: bits [0,1,0,1] -> 5
        """
        s = 0
        for b in occ_bits:
            s = (s << 1) | int(b)
        return s


class Molecules:
    def __init__(
            self,
            name
    ):
        self.name = self.name_changer(name)


    def name_changer(self, name):
        formal_name = 'non-registered'    # Default

        list_saved_molecule = ['heh+', 'h2', 'lih', 'h2o', 'c2h6', 'o2']
        list_formal_name = ['helium_hydride', 'hydrogen_molecule', 'lithium_hydride', 'water_molecule',
                            'ethene_molecule', 'oxygen_molecule']
        for idx, saved_molecule in enumerate(list_saved_molecule):
            if name == saved_molecule:
                formal_name = list_formal_name[idx]
                break
        return formal_name


    def return_ethene_molecule(self, distance, charge, spin):
        if distance is None:
            # Default distance: 1330 pm = 1.33 Angstrom for C-C bond
            distance = 1.33
            distance1 = distance / 2
            distance2 = distance1 + 0.5626
            distance3 = 0.9289
        if charge is None:
            # Default charge: 0
            charge = 0
        if spin is None:
            # Default spin(=|#(alpha spin) - #(beta spin)|): 0
            spin = 0
        symmetry = 'd2h'

        z_matrix = [
            ['C', (0, 0, distance1)],
            ['C', (0, 0, -distance1)],
            ['H', (0, distance3, distance2)],
            ['H', (0, -distance3, distance2)],
            ['H', (0, distance3, -distance2)],
            ['H', (0, -distance3, -distance2)]
        ]
        return z_matrix, charge, spin, symmetry


    def return_helium_hydride(self, distance, charge, spin):
        if distance is None:
            # Default distance: 90 pm = 0.9 Angstrom
            distance = 0.9
        if charge is None:
            # Default charge: +1
            charge = +1
        if spin is None:
            # Default spin(=|#(alpha spin) - #(beta spin)|): 0
            spin = 0
        symmetry = 'Coov'

        z_matrix = f'''
        He
        H 1 {distance}
        '''
        return z_matrix, charge, spin, symmetry


    def return_hydrogen_molecule(self, distance, charge, spin):
        if distance is None:
            # Default distance: 73.5 pm = 0.735 Angstrom
            distance = 0.735
        if charge is None:
            # Default charge: 0
            charge = 0
        if spin is None:
            # Default spin(=|#(alpha spin) - #(beta spin)|): 0
            spin = 0
        symmetry = True

        z_matrix = f'''
        H
        H 1 {distance}
        '''
        return z_matrix, charge, spin, symmetry


    def return_lithium_hydride(self, distance, charge, spin):
        if distance is None:
            # Default distance: 1595 pm = 1.595 Angstrom
            distance = 1.595
        if charge is None:
            # Default charge: 0
            charge = 0
        if spin is None:
            # Default spin(=|#(alpha spin) - #(beta spin)|): 0
            spin = 0
        symmetry = 'Coov'

        z_matrix = f'''
        Li
        H 1 {distance}
        '''
        return z_matrix, charge, spin, symmetry


    def return_oxygen_molecule(self, distance, charge, spin):
        if distance is None:
            # Default distance: 1160 pm = 1.16 Angstrom
            distance = 1.16
        if charge is None:
            # Default charge: 0
            charge = 0
        if spin is None:
            # Default spin(=|#(alpha spin) - #(beta spin)|): 0
            spin = 0
        symmetry = 'd2h'

        z_matrix = f'''
        O
        O 1 {distance}
        '''
        return z_matrix, charge, spin, symmetry


    def return_water_molecule(self, distance, charge, spin):
        if distance is None:
            # Default distance: 957 pm = 0.957 Angstrom
            distance = 0.957
        if charge is None:
            # Default charge: 0
            charge = 0
        if spin is None:
            # Default spin(=|#(alpha spin) - #(beta spin)|): 0
            spin = 0
        symmetry = 'C2v'

        z_matrix = f'''
        O
        H 1 {distance} 
        H 1 {distance} 2 104.478
        '''
        return z_matrix, charge, spin, symmetry
