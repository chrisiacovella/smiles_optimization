"""
This will read in the molecules and perform optimization using aimnet2 as an ASE calculator

We will generate 5 conformers for each molecule and optimize them, then select the lowest energy conformer


"""
from ase import Atoms
from ase.optimize import BFGS
from ase.io import write
from aimnet.calculators import AIMNet2ASE
import json

from modelforge.curate import Record, SourceDataset
from modelforge.curate.properties import *
from tqdm import tqdm
import numpy as np
import os

input_file  = "../dataset_parsing/smiles_output/smiles_training_validation.json"
output_dir = "./optimized_structures"
output_file = "optimized_structures_all.hdf5"

dataset = SourceDataset(name="opt_structures_all")
smiles_list = []
with open(input_file, "r") as f:
    smiles_list = json.load(f)


def smiles_to_ase_atoms(smiles, max_conformers=5):
    from openff.toolkit.topology import Molecule

    mol = Molecule.from_smiles(smiles)
    mol.generate_conformers(n_conformers=max_conformers)
    conformers_ASE = []
    for conformer in mol.conformers:
        atoms = Atoms(symbols=[atom.symbol for atom in mol.atoms], positions=conformer)
        conformers_ASE.append(atoms)
    return conformers_ASE

def create_record(smiles: str, ase_mol: Atoms)-> Record:
    record = Record(name=smiles)
    #extract atomic numbers from the atoms

    atomic_numbers = AtomicNumbers(value=ase_mol.numbers.reshape(-1,1))
    positions = Positions(value=ase_mol.positions.reshape(1,-1,3), units="angstroms")
    energies = Energies(value=np.array(ase_mol.get_potential_energy()).reshape(1,1)*96.485, units="kilojoules_per_mole")
    smiles_metadata = MetaData(name="smiles", value=smiles)

    record.add_properties([atomic_numbers, positions, energies, smiles_metadata])
    return record

calc = AIMNet2ASE("aimnet2")


for smiles in tqdm(smiles_list):

    conformers_ASE = smiles_to_ase_atoms(smiles, max_conformers=20)
    energy_old = None
    lowest_energy_conformer = None
    best_iteration = 0
    print("examining: ", smiles)
    for i, molecule in enumerate(conformers_ASE):
        print("iteration: ", i)
        molecule.calc = calc
        optimizer = BFGS(molecule)
        optimizer.run(fmax=0.05)
        energy = molecule.get_potential_energy()
        if energy_old is not None:
            if energy < energy_old:
                lowest_energy_conformer = molecule
                best_iteration = i
        else:
            lowest_energy_conformer = molecule
            energy_old = energy
    print("best iteration: ", best_iteration)

    record = create_record(smiles=smiles, ase_mol=lowest_energy_conformer)
    dataset.add_record(record)

    # save the lowest energy conformer to a file
    #write(f"optimized_{smile}.xyz", lowest_energy_conformer)

os.makedirs(output_dir, exist_ok=True)
dataset.to_hdf5(file_path=output_dir, file_name=output_file)

print("total_records: ", dataset.total_records())
dataset._remove_local_db()