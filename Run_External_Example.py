#%%
import os
import subprocess
import shutil
import json
from pathlib import Path
from typing import List, Tuple, Optional, Dict, Union, Literal

import pandas as pd
from rdkit import Chem
from rdkit.Chem import PandasTools
import datamol as dm
import mols2grid

from pymol_fitter_server.pymol_fitter_src.tools.Ligand_Preparation import LigandPreparator
from pymol_fitter_server.pymol_fitter_src.tools.Protein_Preparation import ProteinPreparation_PDBFixer, ProteinPreparation_Protoss, ProteinPreparation_Meeko
from pymol_fitter_server.pymol_fitter_src.Docking_Pipelines import Gnina_Docking, AutodockGPU_Docking

#%%
# Input/Output Directory Configuration
EXAMPLE_DIR = Path("./examples")
OUTPUT_DIR = Path("./examples/output_dir")
if OUTPUT_DIR.exists():
    OUTPUT_DIR.rmdir()  # Remove the file
OUTPUT_DIR.mkdir(exist_ok=True, parents=True)

# Input Files
INPUT_PROTEIN = EXAMPLE_DIR / "GLPR.pdb"
INPUT_CRYSTAL = EXAMPLE_DIR / "GLPR_Crystal.sdf"
INPUT_LIGAND = EXAMPLE_DIR / "GLPR_Ligand.sdf"

# Validate input files exist
assert INPUT_PROTEIN.exists()
assert INPUT_CRYSTAL.exists()
assert INPUT_LIGAND.exists()
#%%
# Protein Preparation
preparator_pipelines = {
    "PDBFixer": ProteinPreparation_PDBFixer(),
    "Protoss": ProteinPreparation_Protoss(),
    "Meeko": ProteinPreparation_Meeko(),
}
#%% md
# ## GNINA
#%%
OUTPUT_PROTEIN_PREP = OUTPUT_DIR / "protein_prep.pdb"
#%%
preparator = preparator_pipelines["PDBFixer"]
normal_output = preparator(INPUT_PROTEIN, OUTPUT_PROTEIN_PREP)
#%%
# Ligand Preparation
preparator = LigandPreparator(
    protonation_method="scrubber",
    enumerate_stereo=True,
    get_tautomer=True,
    generate_3d=True,
    protonation_reference={
        "GBB": "C1N2C(NC)=CN=C2C=CC=1"
    }
)

mols = preparator.prepare_from_sdf(INPUT_LIGAND)
#%%
# Create docking instance
docker = Gnina_Docking(
    n_confs=10,
    n_cpus=4,
    mode="smina_like"  # or "smina_like"
)

# Perform docking
docked_files = docker(
    molecules=mols,
    protein_pdb=OUTPUT_PROTEIN_PREP,
    crystal_ligand=INPUT_CRYSTAL,
    output_dir=OUTPUT_DIR
)
#%% md
# ## ADGPU
#%%
OUTPUT_DIR_ADGPU = OUTPUT_DIR / "AD_GPU"
OUTPUT_DIR_ADGPU.mkdir(exist_ok=True, parents=True)
OUTPUT_PROTEIN_MEEKO = OUTPUT_DIR_ADGPU / "protein_meeko.pdb"

preparator = preparator_pipelines["Meeko"]
meeko_output = preparator(INPUT_PROTEIN, OUTPUT_PROTEIN_MEEKO, INPUT_CRYSTAL)
#%%
# Ligand Preparation
preparator = LigandPreparator(
    protonation_method="scrubber",
    enumerate_stereo=True,
    get_tautomer=True,
    generate_3d=True,
    protonation_reference={
        "GBB": "C1N2C(NC)=CN=C2C=CC=1"
    }
)

mols = preparator.prepare_from_sdf(INPUT_LIGAND)
#%%
docker = AutodockGPU_Docking(n_runs=100, rmstol=1.2, autostop=0)
#%%
results = docker(molecules=mols, meeko_output=meeko_output, output_dir=OUTPUT_DIR_ADGPU)
#%%
