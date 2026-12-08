# Smiles Optimization

This repository contains scripts to download the `MLPepper RECAP Optimized Fragments v1.0` dataset, 
identify which molecules from the Sage training/validation sets are not present in the dataset, 
and then perform optimization of those molecules using Aimnet2 in preparation for DFT calculation 
to get MBIS charges. 

`MLPepper RECAP Optimized Fragments v1.0`
* https://github.com/openforcefield/qca-dataset-submission/tree/master/submissions/2024-07-26-MLPepper-RECAP-Optimized-Fragments-v1.0

The scripts are organized as follows:
## smiles_optimization/dataset_parsing
### fetch_qc_dataset.py
Script to download the `MLPepper RECAP Optimized Fragments v1.0` dataset and store it in a local sqlite database, 
by default saved to `./smiles_optimization/dataset_parsing/qc_dataset/qc_dataset.sqlite`.
The database has separate tables for the `entry`, `wb97x-d/def2-tzvpp`, and `wb97x-d/def2-tzvpp/ddx-water` 
data/specifications from qcarchive.

### parse_relevant_data.py
Script to parse the relevant data from the local sqlite database and store it in a .json file. 
By default, this file is saved to `./smiles_optimization/dataset_parsing/qc_dataset/aggregated.json`. 
The structure of this json file is as follows, for an example molecule 

```commandline
{
    "CCCC(C)c1c[nH]nn1-2": 
    {
        "inchi_key": "XQUFXNQQSDBZNI-ZCFIWIBFSA-N", 
        "canonical_smiles": "CCCC(C)c1c[nH]nn1", 
        "canonical_explicit_hydrogen_smiles": "[H][C]1=[C]([C]([H])([C]([H])([H])[H])[C]([H])([H])[C]([H])([H])[C]([H])([H])[H])[N]=[N][N]1[H]", 
        "canonical_isomeric_explicit_hydrogen_smiles": "[H][C]1=[C]([C]([H])([C]([H])([H])[H])[C]([H])([H])[C]([H])([H])[C]([H])([H])[H])[N]=[N][N]1[H]", 
        "canonical_isomeric_explicit_hydrogen_mapped_smiles": "[C:1]([C:2]([C:3]([C:4]([C:5]([H:19])([H:20])[H:21])([C:6]1=[C:7]([H:22])[N:8]([H:23])[N:9]=[N:10]1)[H:18])([H:16])[H:17])([H:14])[H:15])([H:11])([H:12])[H:13]", 
        "geometry": [[-1.37864077, -0.59842243, 3.30381986], 
                     [-4.16565279, -1.15885253, 2.83033565], 
                     [-4.57055665, -2.59510706, 0.36552296], 
                     [-7.3357514, -3.1661108, -0.29874354], 
                     [-8.59169331, -4.92922181, 1.6056853], 
                     [-8.80468677, -0.77553529, -0.64848555], 
                     [-10.74937386, 0.24268797, 0.72075993], 
                     [-11.28031771, 2.43094492, -0.48847645], 
                     [-9.77654323, 2.7717438, -2.48271722], 
                     [-8.27638977, 0.84457454, -2.5848656], 
                     [-1.11635134, 0.46438997, 5.04600368], 
                     [-0.28254829, -2.33587785, 3.45681989], 
                     [-0.58556707, 0.51314971, 1.76274851], 
                     [-4.93148047, -2.22819911, 4.41847884], 
                     [-5.20935983, 0.61714823, 2.7609331], 
                     [-3.76883036, -1.49576093, -1.18165649], 
                     [-3.54123822, -4.38312338, 0.42840966], 
                     [-7.31728687, -4.10316932, -2.13505598], 
                     [-10.49358595, -5.43733014, 1.00631286], 
                     [-7.5065069, -6.66572262, 1.7970284], 
                     [-8.71999084, -4.0609955, 3.46838552], 
                     [-11.74696953, -0.38196677, 2.37052105], 
                     [-12.59704174, 3.7322596, -0.07848095]], 
        "atomic_symbols": ["C", "C", "C", "C", "C", "C", "C", "N", "N", "N", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H", "H"], 
        "name": "CCCC(C)c1c[nH]nn1-2", 
        "wb97x-d/def2-tzvpp": 
        {
            "mbis_charges": [-0.4185004714169297, 
                             -0.1592143024278736, 
                             -0.23762574756446753, 
                             -0.08013427816307829, 
                             -0.4284799323404399, 
                             0.1987515247923267, 
                             -0.2082063016711249, 
                             -0.16362982774767568, 
                             -0.12268669203902414, 
                             -0.278588037089115, 
                             0.1272433322604614, 
                             0.12575580094508515, 
                             0.13207432365577507, 
                             0.09792837450631094, 
                             0.11146977211159133, 
                             0.13101780622922346, 
                             0.10983816008080213, 
                             0.12953801422704922, 
                             0.1336305698389782, 
                             0.13804310612605122, 
                             0.1287297492389987, 
                             0.18040589156044798, 
                             0.3526012984964976], 
            "dft_energy": -438.81335153490545, 
            "dispersion_correction_energy": -0.015366890281894665, 
            "dft_total_energy": -438.82871842518733
        }, 
        "wb97x-d/def2-tzvpp/ddx-water": 
        {
            "mbis_charges": [-0.42594701386683204, 
                             -0.15971257115033147, 
                             -0.23557637051004218, 
                             -0.0835300635356176, 
                             -0.4334376592101583, 
                             0.20627062344611583, 
                             -0.17934045762614453, 
                             -0.1377200769890932, 
                             -0.17554514989743863, 
                             -0.3449689043251763, 
                             0.1306149370198514, 
                             0.1291809531684014, 
                             0.12945504569451194, 
                             0.10632045444490014, 
                             0.10945737910880401, 
                             0.11693844554141573, 
                             0.11687148878052649, 
                             0.12817809676676648, 
                             0.13923997870189586, 
                             0.14132530343697833, 
                             0.1372977154719197, 
                             0.20277102582470954, 
                             0.3818203841114678], 
            "dft_energy": -438.81009215815544, 
            "dispersion_correction_energy": -0.015366890281894665, 
            "dft_total_energy": -438.8254590484373
        }
    },
}
```

### identify_molecules_to_calculate.py
Script to identify which molecules from the Sage training/validation sets are not present in the 
`MLPepper RECAP Optimized Fragments v1.0` dataset. 
This script generates several .json files to the directory 
`smiles_optimization/dataset_parsing/smiles_output`. 
these files include: 
*  `smiles_training_Validation.json`:  identifies all the unique smiles 
in the Sage training and validation sets; this file's basic structure is `smiles: number_of_times_found`. 
* `smiles_in_mbis.json`: identifies all the unique smiles in the `MLPepper RECAP Optimized Fragments v1.0` dataset; 
this file's basic structure is `smiles_in_validation_training: name_in_MLPepper` 
(note, this is done as the key in the `MLPepper RECAP Optimized Fragments v1.0` dataset may have integers appended to them, 
e.g., `CCCCCCC-1`).
* `smiles_not_in_mbis.json`: identifies all the unique smiles in the Sage training and validation sets that are not 
present in the `MLPepper RECAP Optimized Fragments v1.0` dataset with the same structure as `smiles_in_mbis.json`.

### generate_library_charges.py
This script will generate an xml file with LibraryCharge entries for each molecule found in the training/validation 
found in the MLPepper dataset. The script will generate a file called `library_charges.xml` in the 
`smiles_optimization/dataset_parsing/library_charges_output` directory. This also will also insert these library charge 
definitions within a offxml forcefield file, and ensure that the library charges are valid and can  
be successfully applied to the molecules defined by the smiles.

### targets_4Dec2026
This directory contains the training and validation .json files, where the data in the directory is simply
the date that they were added to the repository. 

## optimization
### optimize_structures.py 
This script will optimize all the molecules in the `smiles_not_in_mbis.json` file using Aimnet2, generating 
a modelforge formatted hdf5 file for the molecules as `optimization/optimized_structures/optimized_structures.hdf5`. 

### optimize_all_structures.py
This script will do the same as `optimize_structures.py` but will use all of unique smiles from in training and validation. 
This will be saved as `optimization/optimized_structures/optimized_structures_all.hdf5`.
