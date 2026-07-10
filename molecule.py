import numpy as np
from dataclasses import dataclass
from typing import Optional

from qiskit.quantum_info import Statevector
from qiskit_nature.second_q.circuit.library import HartreeFock
from qiskit_nature.units import DistanceUnit
from qiskit_nature.second_q.drivers import PySCFDriver
from qiskit_nature.second_q.mappers import JordanWignerMapper, InterleavedQubitMapper
from qiskit_nature.second_q.transformers import ActiveSpaceTransformer

@dataclass
class Builder:
    hamiltonian_dict: dict
    basis: str = 'sto3g'
    unit: DistanceUnit = DistanceUnit.ANGSTROM

    def __post_init__(self):
        for key in ['name', 'distance', 'charge', 'spin']:
            setattr(self, key, self.hamiltonian_dict.get(key))
        self.interleave = self.hamiltonian_dict.get('interleave', False)

    def qubit_operator_builder(self, reduce=False):
        problem, mapper = self._problem_and_mapper(reduce=reduce)

        qubit_jw_op = mapper.map(problem.hamiltonian.second_q_op())
        return qubit_jw_op

    def hartree_fock(self, reduce=False):
        problem, mapper = self._problem_and_mapper(reduce=reduce)

        hartree_fock_solution = HartreeFock(
            num_spatial_orbitals=problem.num_spatial_orbitals,
            num_particles=problem.num_particles,
            qubit_mapper=mapper,
        )
        return Statevector.from_instruction(hartree_fock_solution)


    def _load_active_space_info(self):
        numbers = { # num_electrons, num_spatial_orbitals
            'heh+': ((1, 1), 2),
            'h2': ((1, 1), 2),
            'lih': ((1, 1), 3),
            'beh2': ((2, 2), 4),
            'h2o': ((2, 2), 4),
            'o2': ((2, 2), 4),
            'c2h6': ((2, 2), 4),
            'n2': ((3, 3), 6),
            'h3+': ((1, 1), 3)
        }
        return numbers[self.name]


    def _problem_and_mapper(self, reduce=False):
        problem = self._run_driver()
        num_electrons, num_spatial_orbitals = self._load_active_space_info()
        problem = _transform(problem, num_electrons, num_spatial_orbitals=num_spatial_orbitals)

        # When interleave==True, the qubits corresponding to the alpha and beta spins locate alternatively.
        mapper = (
            InterleavedQubitMapper(JordanWignerMapper())
            if self.interleave
            else JordanWignerMapper()
        )
        mapper = problem.get_tapered_mapper(mapper) if reduce else mapper
        return problem, mapper


    def _run_driver(self):
        z_mat, charge, spin = Molecule(self.name).info(distance=self.distance, charge=self.charge, spin=self.spin)

        driver = PySCFDriver(
            atom=z_mat,
            basis=self.basis,
            charge=charge,
            spin=spin,
            unit=self.unit,
        )

        return driver.run()


def _transform(
        problem,
        active_electrons: tuple[int, int],
        num_spatial_orbitals: Optional[int]  = None,
) -> object:
    """Apply ActiveSpaceTransformer to problem and return the reduced problem.

    Exactly one of num_spatial_orbitals / active_orbitals should be non-None.
    When active_orbitals is given, num_spatial_orbitals is set to len(active_orbitals)
    to satisfy ActiveSpaceTransformer's requirement that both must match.
    """
    total = problem.num_spatial_orbitals

    ncas = num_spatial_orbitals if num_spatial_orbitals is not None else total
    if ncas > total:
        raise ValueError(
            f"num_spatial_orbitals ({ncas}) exceeds total orbitals ({total})."
        )
    transformer = ActiveSpaceTransformer(
        num_electrons=active_electrons,
        num_spatial_orbitals=ncas,
    )

    return transformer.transform(problem)


@dataclass
class Molecule:
    name: str

    def __post_init__(self):
        self.formal_name = self._name_changer(self.name)


    def info(self, **kwargs):
        if self.formal_name != 'non-registered':
            return getattr(self, f'_{self.formal_name}')(**kwargs)
        raise ValueError(f"This molecule ({self.formal_name}) is not registered yet.")


    def _name_changer(self, name):
        formal_name = 'non-registered'  # Default

        list_saved_molecule = ['heh+', 'h2', 'lih', 'beh2', 'h2o', 'o2', 'n2', 'c2h6', 'h3+']
        list_formal_name = ['helium_hydride', 'hydrogen_molecule', 'lithium_hydride', 'beryllium_hydride',
                            'water_molecule', 'oxygen_molecule', 'nitrogen_molecule', 'ethene_molecule',
                            'trihydrogen_cation']
        for idx, saved_molecule in enumerate(list_saved_molecule):
            if name == saved_molecule:
                formal_name = list_formal_name[idx]
                break
        return formal_name


    def _beryllium_hydride(self, distance, charge, spin):
        if distance is None: distance = 1.326    # Default distance: 132.6 pm = 1.326 Angstrom
        if charge is None: charge = 0    # Default charge: +1
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = 'Dooh'

        z_matrix = f'''
        Be
        H 1 {distance}
        H 1 {distance} 2 180.0
        '''
        return z_matrix, charge, spin  # , symmetry


    def _ethene_molecule(self, distance, charge, spin):
        if distance is None:
            distance = 1.33    # Default distance: 1330 pm = 1.33 Angstrom for C-C bond
            distance1 = distance / 2
            distance2 = distance1 + 0.5626
            distance3 = 0.9289
        if charge is None: charge = 0    # Default charge: 0
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = 'd2h'

        z_matrix = [
            ['C', (0, 0, distance1)],
            ['C', (0, 0, -distance1)],
            ['H', (0, distance3, distance2)],
            ['H', (0, -distance3, distance2)],
            ['H', (0, distance3, -distance2)],
            ['H', (0, -distance3, -distance2)]
        ]
        return z_matrix, charge, spin  # , symmetry


    def _helium_hydride(self, distance, charge, spin):
        if distance is None: distance = 0.9    # Default distance: 90 pm = 0.9 Angstrom
        if charge is None: charge = +1    # Default charge: +1
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = 'Coov'

        z_matrix = f'''
        He
        H 1 {distance}
        '''
        return z_matrix, charge, spin  # , symmetry


    def _hydrogen_molecule(self, distance, charge, spin):
        if distance is None: distance = 0.735    # Default distance: 73.5 pm = 0.735 Angstrom
        if charge is None: charge = 0    # Default charge: 0
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = True

        z_matrix = f'''
        H
        H 1 {distance}
        '''
        return z_matrix, charge, spin  # , symmetry


    def _lithium_hydride(self, distance, charge, spin):
        if distance is None: distance = 1.595    # Default distance: 1595 pm = 1.595 Angstrom
        if charge is None: charge = 0    # Default charge: 0
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = 'Coov'

        z_matrix = f'''
        Li
        H 1 {distance}
        '''
        return z_matrix, charge, spin  # , symmetry


    def _nitrogen_molecule(self, distance, charge, spin):
        if distance is None: distance = 1.2    # Default distance: 120 pm = 1.2 Angstrom
        if charge is None: charge = 0    # Default charge: 0
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = True

        z_matrix = f'''
        N
        N 1 {distance}
        '''
        return z_matrix, charge, spin  # , symmetry


    def _oxygen_molecule(self, distance, charge, spin):
        if distance is None: distance = 1.16    # Default distance: 1160 pm = 1.16 Angstrom
        if charge is None: charge = 0    # Default charge: 0
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = 'd2h'

        z_matrix = f'''
        O
        O 1 {distance}
        '''
        return z_matrix, charge, spin  # , symmetry


    def _trihydrogen_cation(self, distance, charge, spin):
        if distance is None: distance = 0.874    # Default distance: 87.4 pm = 0.874 Angstrom
        if charge is None: charge = 1    # Default charge: 1
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = True

        z_matrix = f'''
        H
        H 1 {distance}
        H 1 {distance} 2 60.0
        '''
        return z_matrix, charge, spin  # , symmetry


    def _water_molecule(self, distance, charge, spin):
        if distance is None: distance = 0.957    # Default distance: 957 pm = 0.957 Angstrom
        if charge is None: charge = 0    # Default charge: 0
        if spin is None: spin = 0    # Default spin(=|#(alpha spin) - #(beta spin)|): 0
        # symmetry = 'C2v'

        z_matrix = f'''
        O
        H 1 {distance} 
        H 1 {distance} 2 104.478
        '''
        return z_matrix, charge, spin  # , symmetry
