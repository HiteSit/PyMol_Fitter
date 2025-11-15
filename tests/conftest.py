"""
Global pytest configuration file for PyMol Fitter tests.
"""
import os
import sys
import tempfile
import subprocess
import pytest
import shutil
import base64
from pathlib import Path
from typing import Dict, List, Optional

# Add the project root to the Python path
sys.path.insert(0, str(Path(__file__).parent.parent))

# Import required modules for testing
from rdkit import Chem
import datamol as dm

# Import preparation modules
from pymol_fitter_server.pymol_fitter_src.tools.Ligand_Preparation import LigandPreparator
from pymol_fitter_server.pymol_fitter_src.tools.Protein_Preparation import (
    ProteinPreparation_PDBFixer,
    ProteinPreparation_Meeko
)
from pymol_fitter_server.pymol_fitter_src.Docking_Pipelines import (
    Gnina_Docking,
    AutodockGPU_Docking
)

# Test data directory
@pytest.fixture(scope="session")
def data_dir() -> Path:
    """Return the path to the test data directory."""
    return Path(__file__).parent / "data"

@pytest.fixture(scope="session")
def example_dir() -> Path:
    """Return the path to the examples directory."""
    return Path(__file__).parent.parent / "examples"

@pytest.fixture(scope="function")
def tmp_workdir():
    """
    Create a temporary working directory with organized subdirectories.
    
    Structure:
    - {tmp_dir}/
      - gnina_results/
      - autodock_results/
    """
    with tempfile.TemporaryDirectory(prefix="test_pyfitter") as tmp_dir:
        workdir = Path(tmp_dir)
        
        # Create organized subdirectories
        gnina_dir = workdir / "gnina_results"
        gnina_dir.mkdir(exist_ok=True)
        
        autodock_dir = workdir / "autodock_results"
        autodock_dir.mkdir(exist_ok=True)
        
        yield workdir

# === Docking Pipeline Test Fixtures ===

@pytest.fixture(scope="session", params=[
    {
        "protein": "GLPR.pdb",
        "crystal": "GLPR_Crystal.sdf",
        "ligands": "GLPR_Ligand.sdf",
        "description": "Glucagon-like peptide receptor"
    },
    {
        "protein": "8gcy.pdb",
        "crystal": "8gcy_Crystal.sdf",
        "ligands": "8gcy_Ligand.sdf",
        "description": "8GCY protein structure"
    },
])
def protein_ligand_pair(request, example_dir):
    """Provides protein-ligand pairs for parameterized testing.

    Tests will run with both GLPR and 8GCY datasets to ensure robustness
    across different protein families and binding sites.
    """
    pair = request.param
    pair["protein_path"] = example_dir / pair["protein"]
    pair["crystal_path"] = example_dir / pair["crystal"]
    pair["ligands_path"] = example_dir / pair["ligands"]
    return pair


@pytest.fixture(scope="session")
def multi_ligand_file(example_dir):
    """Provides path to multi-ligand SDF file for batch testing."""
    return example_dir / "Ligands_To_Dock.sdf"

# === Test Utility Functions ===

def prepare_ligands_for_testing(ligand_file: Path) -> List[Chem.Mol]:
    """
    Prepare ligands using LigandPreparator exactly like Example_Run.py.
    
    Args:
        ligand_file: Path to input SDF file
        
    Returns:
        List of prepared RDKit molecules with explicit hydrogens
    """
    if not ligand_file.exists():
        pytest.skip(f"Ligand file {ligand_file} not found")
    
    # Use the same parameters as Example_Run.py (lines 52-60)
    preparator = LigandPreparator(
        protonation_method="scrubber",
        enumerate_stereo=True,
        get_tautomer=True,
        generate_3d=True,
        protonation_reference={
            "GBB": "C1N2C(NC)=CN=C2C=CC=1"
        }
    )
    
    # Prepare from SDF - this returns molecules WITH explicit hydrogens
    mols = preparator.prepare_from_sdf(ligand_file)
    
    if not mols:
        pytest.skip(f"No molecules prepared from {ligand_file}")
    
    return mols

def setup_autodock_env_if_missing():
    """Set AutodockGPU environment variables only if not already set."""
    env_vars = {
        "HYPERDOCK_AUTODOCK_GPU_BIN": "/home/hitesit/Software/AutoDock_Commons/adgpu-v1.6_linux_x64_cuda12_128wi",
        "HYPERDOCK_AUTOGRID_BIN": "/home/hitesit/Software/AutoDock_Commons/AutoGrid/Linux/autogrid4", 
        "HYPERDOCK_AD4_PARAMETERS": "/home/hitesit/Software/AutoDock_Commons/AutoGrid/ad4_shared/AD4.1_bound.dat",
        "GNINA_BIN": "/home/hitesit/Software/gnina/gnina"
    }
    
    for key, value in env_vars.items():
        if key not in os.environ:
            os.environ[key] = value

def test_binary_works(binary_path: str, test_args: List[str] = None) -> bool:
    """Test if binary actually works by executing it."""
    if test_args is None:
        test_args = ["--help"]
    
    if not os.path.exists(binary_path):
        return False
    
    try:
        result = subprocess.run([binary_path] + test_args, 
                              capture_output=True, text=True, timeout=10)
        # Binary works if it returns 0 or if help text is in output
        return (result.returncode == 0 or 
                "usage" in result.stderr.lower() or 
                "help" in result.stderr.lower() or
                "version" in result.stderr.lower())
    except Exception:
        return False

def copy_test_file_to_tmp(source_file: Path, tmp_path: Path) -> Optional[Path]:
    """Copy a test file from examples to tmp_path if it exists."""
    if source_file.exists():
        dest_file = tmp_path / source_file.name
        shutil.copy2(source_file, dest_file)
        return dest_file
    return None

def is_file_not_empty(file_path: Path) -> bool:
    """Check if file exists and is not empty."""
    return file_path.exists() and file_path.stat().st_size > 0

def run_gnina_pipeline(protein_file: Path, crystal_file: Path, ligand_file: Path, 
                      output_dir: Path, n_confs: int = 10, mode: str = "smina_like") -> List[Path]:
    """
    Run the complete Gnina pipeline following Example_Run.py pattern.
    
    Args:
        protein_file: Path to protein PDB file
        crystal_file: Path to crystal ligand SDF file
        ligand_file: Path to ligands SDF file
        output_dir: Directory to save outputs
        n_confs: Number of conformations (default: 10)
        mode: Docking mode - "gnina_gpu" or "smina_like" (default: "smina_like")
        
    Returns:
        List of docked SDF file paths
    """
    # Step 1: Protein preparation with PDBFixer (Example_Run.py lines 48-49)
    protein_prep = ProteinPreparation_PDBFixer()
    prepared_protein = output_dir / "protein_prep.pdb"
    protein_prep(protein_file, prepared_protein)
    
    # Step 2: Ligand preparation (Example_Run.py lines 52-62)
    ligands = prepare_ligands_for_testing(ligand_file)
    
    # Step 3: Run Gnina docking (Example_Run.py lines 65-77)
    docker = Gnina_Docking(n_confs=n_confs, n_cpus=4, mode=mode)
    docked_files = docker(
        molecules=ligands,
        protein_pdb=prepared_protein,
        crystal_ligand=crystal_file,
        output_dir=output_dir
    )
    
    return docked_files


def run_autodockgpu_pipeline(protein_file: Path, crystal_file: Path, ligand_file: Path,
                            output_dir: Path, n_runs: int = 100) -> List[Path]:
    """
    Run the complete AutodockGPU pipeline following Example_Run.py pattern.
    
    Args:
        protein_file: Path to protein PDB file
        crystal_file: Path to crystal ligand SDF file
        ligand_file: Path to ligands SDF file
        output_dir: Directory to save outputs
        n_runs: Number of docking runs (default: 100)
        
    Returns:
        List of docked SDF file paths
    """
    # Step 1: Protein preparation with Meeko (Example_Run.py lines 83-86)
    protein_prep = ProteinPreparation_Meeko()
    meeko_protein_output = output_dir / "protein_meeko.pdb"
    meeko_output = protein_prep(protein_file, meeko_protein_output, crystal_file)
    
    # Step 2: Ligand preparation (Example_Run.py lines 89-99)
    ligands = prepare_ligands_for_testing(ligand_file)
    
    # Step 3: Run AutodockGPU docking (Example_Run.py lines 101-103)
    docker = AutodockGPU_Docking(n_runs=n_runs, rmstol=1.2, autostop=0)
    results = docker(molecules=ligands, meeko_output=meeko_output, output_dir=output_dir)
    
    return results


def skip_if_binaries_missing(*binaries) -> pytest.MarkDecorator:
    """Skip test if required binaries are not available and working."""
    missing_binaries = []
    
    for binary in binaries:
        # First check if binary is in PATH
        if shutil.which(binary):
            continue
        # Then check if it's in environment variables
        elif binary == "gnina":
            setup_autodock_env_if_missing()  # Set up environment variables first
            if "GNINA_BIN" in os.environ:
                if not test_binary_works(os.environ["GNINA_BIN"]):
                    missing_binaries.append(binary)
            else:
                missing_binaries.append(binary)
        elif binary == "autogrid4":
            setup_autodock_env_if_missing()
            if not test_binary_works(os.environ.get("HYPERDOCK_AUTOGRID_BIN", "")):
                missing_binaries.append(binary)
        else:
            missing_binaries.append(binary)
    
    if missing_binaries:
        return pytest.mark.skip(reason=f"Missing or non-working binaries: {', '.join(missing_binaries)}")
    return pytest.mark.usefixtures("tmp_workdir")