"""
This script will fetch the MLPepper RECAP Optimized Fragments v1.0 dataset
from QCArchive and store it in a local SQLite database for further analysis.

Note, we check the entries in the slite dataset before fetching them from QCArchive,
so if you have already fetched some entries, they will not be fetched again.
"""

from qcportal import PortalClient
from sqlitedict import SqliteDict
from tqdm import tqdm
from loguru import logger
import os

# first create an output directory to store what we generate
output_dir = "qc_dataset"
os.makedirs(output_dir, exist_ok=True)

# connect to the QCArchive server
client = PortalClient('api.qcarchive.molssi.org')

# let us print out a bit of information about the dataset
for dataset in client.list_datasets():
    if 'MLPepper RECAP Optimized Fragments v1.0' == dataset['dataset_name']:
        for key in dataset.keys():
            logger.info(f"{key}: {dataset[key]}")


# initialize the dataset
ds = client.get_dataset(dataset_type='singlepoint', dataset_name='MLPepper RECAP Optimized Fragments v1.0')

# fetch all the dames from the dataset
ds.fetch_entry_names()
entry_names = ds.entry_names

# grab the two specs from the dataset
gas_spec, water_spec = ds.specification_names

logger.info(f"Gas spec: {gas_spec}")
logger.info(f"Water spec: {water_spec}")

specs = ["entry", gas_spec, water_spec]


# loop over the specs and fetch the data for each spec, storing it in a local SQLite database
for spec in specs:
    with SqliteDict(f"{output_dir}/qc_dataset.sqlite", tablename=spec, autocommit=True) as db:
        db_keys = set(db.keys())
        to_fetch = []
        for name in entry_names:
            if name not in db_keys:
                to_fetch.append(name)
        if len(to_fetch) > 0:
            if spec == "entry":
                logger.info(f"Fetching {len(to_fetch)} entries for {spec}")
                for entry in tqdm(ds.iterate_entries(to_fetch), total=len(to_fetch)):
                    db[entry.model_dump()["name"]] = entry
            else:
                logger.info(f"Fetching {len(to_fetch)} entries for {spec}")

                for record in tqdm(ds.iterate_records(to_fetch, specification_names=[spec]), total=len(to_fetch)):
                    db[record[0]] = record[2].model_dump()

