"""
This will look at the parsed dataset and compare against the training/validation datasets
to identify which molecules we still need to compute MBIS charges for.

"""
import json
from loguru import logger
from tqdm import tqdm
import os
from openff.toolkit import Molecule, Topology

output_dir = "./smiles_output"
os.makedirs(output_dir, exist_ok=True)

# load up the aggregated dataset and the training/validation datasets
training_targets = "./targets_4Dec2026/training-set.json"
validation_targets = "./targets_4Dec2026/validation-set.json"
aggregated_dataset = "./qc_dataset/aggregated.json"

with open(aggregated_dataset, "r") as f:
    aggregated_mbis = json.load(f)

with open(training_targets, "r") as f:
    training_set = json.load(f)

with open(validation_targets, "r") as f:
    validation_set = json.load(f)

# Get a list of all the unique substances in the training/validations.
# Note, there may be some overlap in the training and validation sets, since the mixture may be unique,
# but the underlying components are not unique.
# This will also count up the number of times we see a system, although I don't use this for anything at the moment.

smiles_in_targets = {}
for i in tqdm(range(0, len(training_set['properties']))):
    for comp in training_set['properties'][i]['substance']['components']:
        smiles = comp['smiles']
        if smiles in smiles_in_targets:
            smiles_in_targets[smiles] += 1
        else:
            smiles_in_targets[smiles] = 1

for i in tqdm(range(0, len(validation_set['properties']))):
    for comp in validation_set['properties'][i]['substance']['components']:
        smiles = comp['smiles']
        if smiles in smiles_in_targets:
            smiles_in_targets[smiles] += 1
        else:
            smiles_in_targets[smiles] = 1

logger.info(f"Number of unique smiles in training/validation sets: {len(smiles_in_targets)}")

logger.info("Generating OpenFF molecules for the smiles in the training/validation sets and the aggregated dataset")
# Let us loop over all of the smiles and generate OpenFF molecules so we can compare.
targets_molecules = {}
for smiles in tqdm(smiles_in_targets.keys()):
    mol = Molecule.from_smiles(smiles, allow_undefined_stereo=True)
    targets_molecules[smiles] =  mol

# save all the molecules in the targets to file
with open(f"{output_dir}/smiles_training_validation.json", "w") as f:
    json.dump(smiles_in_targets, f, indent=4)

# Since we have the canonical_isomeric_explicit_hydrogen_mapped_smiles we will use those for the mbis charges
mbis_molecules = {}
# the keys are the canonical smiles
for smile in tqdm(aggregated_mbis.keys()):
    smiles = aggregated_mbis[smile]['canonical_isomeric_explicit_hydrogen_mapped_smiles']
    mol = Molecule.from_mapped_smiles(smiles, allow_undefined_stereo=True)
    mbis_molecules[smile] = mol

# Find the number of molecules we have mbis charges for and ones we still need to run
smiles_found = []
smiles_not_found = []
smiles_found_association = {}

logger.info("Comparing the molecules in the training/validation againsts available mbis systems.")
for smiles in tqdm(targets_molecules.keys()):
    # always skip water in these
    if not smiles == "O":
        mol_targets= targets_molecules[smiles]
        found = False
        for mbis_smiles in mbis_molecules.keys():
            mol_mbis = mbis_molecules[mbis_smiles]

            # since the smiles might not exactly be the same, we can just compare the molecules
            # although in this case it seems that just comparing the smiles strings would work for most
            # note that for a few molecules we have multiple entries for each; we will just take the first we encounter
            if mol_targets == mol_mbis and found == False:
                smiles_found_association[smiles] = mbis_smiles
                smiles_found.append(smiles)
                found = True
                continue
        if found == False:
            smiles_not_found.append(smiles)



logger.info(f"Number of smiles found in mbis dataset: {len(smiles_found)}")
logger.info(f"Number of smiles NOT found in mbis dataset: {len(smiles_not_found)}")

# save these to a json file for usage later
# we will save the smiles_found_association, in case there isn't an exact match
with open(f"{output_dir}/smiles_in_mbis.json", "w") as f:
    json.dump(smiles_found_association, f, indent=4)

with open(f"{output_dir}/smiles_not_in_mbis.json", "w") as f:
    json.dump(smiles_not_found, f, indent=4)
