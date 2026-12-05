"""
This will read in the molecules and perform optimization using aimnet2 as an ASE calculator

We will generate 5 conformers for each molecule and optimize them, then select the lowest energy conformer


"""
from ase import Atoms
from ase.optimize import BFGS
from ase.io import write
from aimnet.calculators import AIMNet2ASE
import json

input_file  = "../dataset_parsing/smiles_output/smiles_not_in_mbis.json"

with open(input_file, "r") as f:
    smiles_list = json.load(f)


def smiles_to_ase_atoms(smiles):
    from openff.toolkit.topology import Molecule

    mol = Molecule.from_smiles(smiles)
    mol.generate_conformers(n_conformers=5)
    conformers_ASE = []
    for conformer in mol.conformers:
        atoms = Atoms(symbols=[atom.symbol for atom in mol.atoms], positions=conformer)
        conformers_ASE.append(atoms)
    return conformers_ASE

calc = AIMNet2ASE("aimnet2")


for smile in smiles_list[0:1]:
    print(smile)

    conformers_ASE = smiles_to_ase_atoms(smile)
    energy_old = None
    lowest_energy_conformer = None

    for molecule in conformers_ASE:
        molecule.calc = calc
        optimizer = BFGS(molecule)
        optimizer.run(fmax=0.05)

        energy = molecule.get_potential_energy()
        if energy_old is not None:
            if energy < energy_old:
                lowest_energy_conformer = molecule
        else:
            lowest_energy_conformer = molecule
            energy_old = energy

    # save the lowest energy conformer to a file
    write(f"optimized_{smile}.xyz", lowest_energy_conformer)
