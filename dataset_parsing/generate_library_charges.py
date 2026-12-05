import json
from loguru import logger
from tqdm import tqdm
import os
from rdkit import Chem
import re

output_dir = "./library_charges_output"
os.makedirs(output_dir, exist_ok=True)

# load up the aggregated dataset and the training/validation datasets
aggregated_dataset = "./qc_dataset/aggregated.json"
smiles_to_process = "./smiles_output/smiles_in_mbis.json"



def smiles_to_smirks(smiles_string: str) -> str:
    mol = Chem.MolFromSmiles(smiles_string, sanitize=False)

    # not sure we need to sanitize
    flags = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_ADJUSTHS
    # Chem.SanitizeMol(mol, flags)

    smarts = Chem.MolToSmarts(mol)
    return re.sub(r'\[H:(\d+)\]', r'[#1:\1]', smarts)


def parse_charges_to_xml(data, smirks, mixing=[0.5, 0.5]):
    vac_charge = data['wb97x-d/def2-tzvpp']['mbis_charges']
    sol_charge = data['wb97x-d/def2-tzvpp/ddx-water']['mbis_charges']

    n_atoms = len(vac_charge)
    assert n_atoms == len(sol_charge)
    assert len(mixing) == 2
    assert (mixing[0] + mixing[1]) == 1.0

    final_string = f"\t\t<LibraryCharge\n\t\t\tsmirks=\'{smirks}\'\n"

    for i in range(0, n_atoms):
        temp = vac_charge[i] * mixing[0] + sol_charge[i] * mixing[1]
        temp_string = f'\t\t\tcharge{int(i + 1)}="{temp}* elementary_charge"\n'
        final_string = final_string + temp_string

    final_string = final_string + "\t\t/>\n"

    return final_string

with open(aggregated_dataset, "r") as f:
    aggregated_mbis = json.load(f)

# Note this loads in a dictionary where the key is the smiles from the training/validation
# and the value is the key in the aggregated dataset; these may not be exactly the same
# even if the molecules are otherwise the same

with open(smiles_to_process, "r") as f:
    smiles_list = json.load(f)

# write out a file with the library charges
with open(f"{output_dir}/library_charges.xml", "w") as f:
    for smiles in smiles_list:

        key = smiles_list[smiles]
        if key in aggregated_mbis:
            test = aggregated_mbis[key]

            mapped = test['canonical_isomeric_explicit_hydrogen_mapped_smiles']
            smirks = smiles_to_smirks(mapped)

            output = parse_charges_to_xml(test, smirks)
            f.write(output)
        else:
            logger.warning(f"Smiles {smiles} not found in aggregated dataset.")

# let us write out a dummpy force field file to test that we can actually apply the library charges that were generated
with open("blank.offxml", "r") as f:
    template = f.read()

with open(f"{output_dir}/temp_with_library_charges.offxml", "w") as f:
    f.write(template.replace("{{ library_charges }}", open(f"{output_dir}/library_charges.xml", "r").read()))

from openff.toolkit.topology import Molecule
from openff.toolkit.typing.engines.smirnoff import ForceField
import numpy as np

for mol in tqdm(smiles_list):
    mol1 = Molecule.from_smiles(mol)
    mol1.generate_conformers(n_conformers=1)
    # print(mol)
    forcefield = f"{output_dir}/temp_with_library_charges.offxml"

    ff = ForceField(forcefield, allow_cosmetic_attributes=True)

    atomic_symbols = []
    interchange = ff.create_interchange(mol1.to_topology(), allow_nonintegral_charges=True)
    partial_charges = {key.atom_indices[0]: val for key, val in
                       interchange.collections["Electrostatics"].charges.items()}
    charges = []
    summed_q = 0
    for i, atom in enumerate(mol1.atoms):
        pc = partial_charges[i]
        atomic_symbols.append(atom.symbol)
        charges.append(pc.m)
        summed_q += pc.m

        # print(f"Atom {i} {atom.symbol} : {pc}")

    if not np.allclose(summed_q, 0.0, atol=1e-3):
        logger.warning(f"Charges for {mol} do not sum to zero: {summed_q}")
