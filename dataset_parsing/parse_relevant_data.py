"""
This script will look at the local sqlite database of the MLPepper RECAP Optimized Fragments v1.0 dataset
and extract the relevant information from it, exporting it to a JSON file for further analysis and usage.

"""
import numpy as np
from sqlitedict import SqliteDict
from tqdm import tqdm
import json
from loguru import logger
import os
dataset_file = "qc_dataset/qc_dataset.sqlite"

output_path = "qc_dataset"
os.makedirs(output_path, exist_ok=True)

# dictionary to hold the aggregated data
aggregated = {}

# first loop over the entry spec and get all the keys and create an empty dictionary  for each key

with SqliteDict(filename=dataset_file, tablename='entry', autocommit=True) as db:
    db_keys = set(db.keys())

    for name in db_keys:
        aggregated[name] = {}

# fetch the specs that are stores as separate tables in the sqlite database, and then loop over them and extract the relevant information for each entry.
specs = SqliteDict.get_tablenames(dataset_file)

for spec in specs:
    logger.info(f"Processing spec: {spec}")
    with SqliteDict(filename=dataset_file, tablename=spec, autocommit=True) as db:
        db_keys = set(db.keys())

        for name in tqdm(db_keys):
            if spec == 'entry':
                inchi_key = db[name].attributes['inchi_key']
                canonical_smiles = db[name].attributes['canonical_smiles']
                canonical_explicit_hydrogen_smiles = db[name].attributes['canonical_explicit_hydrogen_smiles']
                canonical_isomeric_explicit_hydrogen_smiles = db[name].attributes[
                    'canonical_isomeric_explicit_hydrogen_smiles']
                canonical_isomeric_explicit_hydrogen_mapped_smiles = db[name].attributes[
                    'canonical_isomeric_explicit_hydrogen_mapped_smiles']
                geometry = db[name].molecule.model_dump()['geometry']
                atomic_symbols = db[name].molecule.model_dump()['symbols']

                aggregated[name] = {"inchi_key": inchi_key, 'canonical_smiles': canonical_smiles,
                                    'canonical_explicit_hydrogen_smiles': canonical_explicit_hydrogen_smiles,
                                    'canonical_isomeric_explicit_hydrogen_smiles': canonical_isomeric_explicit_hydrogen_smiles,
                                    'canonical_isomeric_explicit_hydrogen_mapped_smiles': canonical_isomeric_explicit_hydrogen_mapped_smiles,
                                    'geometry': geometry,
                                    'atomic_symbols': atomic_symbols,
                                    'name': name,
                                    }

            else:
                mbis_charges = db[name]['properties']['mbis charges']
                dft_energy = db[name]['properties']['dft functional total energy']
                dispersion_correction_energy = db[name]['properties']['dispersion correction energy']
                dft_total_energy = dft_energy + dispersion_correction_energy

                aggregated[name][spec] = {'mbis_charges': mbis_charges, 'dft_energy': dft_energy,
                                          'dispersion_correction_energy': dispersion_correction_energy,
                                          'dft_total_energy': dft_total_energy}

# we need to add a custom encoder to handle the numpy arrays when dumping to json
class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return super().default(obj)


with open(f"{output_path}/aggregated.json", "w") as f:
    json.dump(aggregated, f, cls=NumpyEncoder)