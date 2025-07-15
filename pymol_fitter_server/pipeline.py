import os
import subprocess
from pathlib import Path
from typing import List, Tuple, Optional, Dict, Union, Literal

from rdkit import Chem
import datamol as dm
import mols2grid

from pymol_fitter_src.tools.Ligand_Preparation import LigandPreparator
from pymol_fitter_src.tools.Protein_Preparation import ProteinPreparation_PDBFixer, ProteinPreparation_Protoss, ProteinPreparation_Meeko

from pymol_fitter_server.pymol_fitter_src.Gnina_Pipeline import Gnina_Docking

# Input/Output Directory Configuration
EXAMPLE_DIR = Path("../examples").resolve()
OUTPUT_DIR = Path("../examples/output").resolve()

# Input Files
INPUT_PROTEIN = EXAMPLE_DIR / "GLPR.pdb"
INPUT_CRYSTAL = EXAMPLE_DIR / "GLPR_Crystal.sdf"
INPUT_LIGAND = EXAMPLE_DIR / "GLPR_Ligand.sdf"

# Validate input files exist
assert INPUT_PROTEIN.exists()
assert INPUT_CRYSTAL.exists()
assert INPUT_LIGAND.exists()

# Output Files
OUTPUT_PROTEIN_PREP = OUTPUT_DIR / "protein_prep.pdb"
OUTPUT_PROTEIN_MEEKO = OUTPUT_DIR / "protein_meeko.pdb"

# Protein Preparation

preparator_pipelines = {
    "PDBFixer": ProteinPreparation_PDBFixer(),
    "Protoss": ProteinPreparation_Protoss(),
    "Meeko": ProteinPreparation_Meeko(),
}

preparator = preparator_pipelines["PDBFixer"]
preparator(INPUT_PROTEIN, OUTPUT_PROTEIN_PREP)

preparator = preparator_pipelines["Meeko"]
meeko_output = preparator(INPUT_PROTEIN, OUTPUT_PROTEIN_MEEKO, INPUT_CRYSTAL)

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

class Gnina_Docking:
    """
    Gnina docking class with configurable scoring modes
    """
    
    def __init__(self, 
                 n_confs: int = 10,
                 n_cpus: int = 4,
                 mode: Literal["gnina_gpu", "smina_like"] = "gnina_gpu"):
        """
        Initialize Gnina docking
        
        Args:
            n_confs: Number of conformations to generate
            n_cpus: Number of CPU cores to use
            mode: Docking mode - "gnina_gpu" or "smina_like"
        """
        self.n_confs = n_confs
        self.n_cpus = n_cpus
        self.mode = mode
        
        # Validate mode
        if mode not in ["gnina_gpu", "smina_like"]:
            raise ValueError(f"Invalid mode: {mode}. Must be 'gnina_gpu' or 'smina_like'")
    
    def __call__(self, 
                 molecules: List[Chem.Mol],
                 protein_pdb: Path,
                 crystal_ligand: Path,
                 output_dir: Path) -> List[Path]:
        """
        Dock RDKit molecules using Gnina
        
        Args:
            molecules: List of RDKit molecule objects
            protein_pdb: Path to prepared protein PDB file
            crystal_ligand: Path to crystal ligand SDF (defines binding site)
            output_dir: Directory to save docked results
            
        Returns:
            List of paths to docked SDF files
        """
        output_dir.mkdir(exist_ok=True)
        docked_files = []
        
        for i, mol in enumerate(molecules):
            if mol is None:
                continue
            
            # Save individual molecule to SDF
            mol_name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{i}"
            ligand_file = output_dir / f"{mol_name}.sdf"
            output_file = output_dir / f"{mol_name}_docked.sdf"
            
            # Write molecule to file
            writer = Chem.SDWriter(str(ligand_file))
            writer.write(mol)
            writer.close()
            
            # Prepare Gnina command
            cmd = [
                "gnina",
                "--receptor", str(protein_pdb),
                "--ligand", str(ligand_file),
                "--autobox_ligand", str(crystal_ligand),
                "--out", str(output_file),
                "--cpu", str(self.n_cpus),
                "--num_modes", str(self.n_confs),
            ]
            
            # Add mode-specific flags
            if self.mode == "smina_like":
                cmd.extend(["--cnn_scoring", "none", "--no_gpu"])
            elif self.mode == "gnina_gpu":
                # GPU is used by default, no additional flags needed
                pass
            
            # Run docking
            env = os.environ.copy()
            env["PATH"] = "/home/hitesit/Software/gnina:" + env.get("PATH", "")
            subprocess.run(cmd, check=True, env=env)
            
            # Add pose numbering
            self._add_pose_numbers(output_file)
            docked_files.append(output_file)
            
            # Clean up temporary ligand file
            ligand_file.unlink()
        
        return docked_files
    
    def _add_pose_numbers(self, sdf_file: Path):
        """Add pose numbers to docked molecules"""
        supplier = Chem.SDMolSupplier(str(sdf_file))
        molecules = list(supplier)
        
        writer = Chem.SDWriter(str(sdf_file))
        for i, mol in enumerate(molecules):
            if mol is None:
                continue
            name = mol.GetProp("_Name")
            if name.startswith("_"):
                name = name[1:]
            new_name = f"{name}_Gnina-P{i+1}"
            mol.SetProp("_Name", new_name)
            writer.write(mol)
        writer.close()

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