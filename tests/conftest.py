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
    """Create a temporary working directory for each test."""
    with tempfile.TemporaryDirectory(prefix="test_pyfitter") as tmp_dir:
        workdir = Path(tmp_dir)
        yield workdir

# === Docking Pipeline Test Fixtures ===

@pytest.fixture(scope="session", params=[
    {
        "protein": "GLPR.pdb",
        "crystal": "GLPR_Crystal.sdf", 
        "ligands": "GLPR_Ligand.sdf",
        "description": "Glucagon-like peptide receptor"
    },
])
def protein_ligand_pair(request, example_dir):
    """Provides a single protein-ligand pair for parameterization."""
    pair = request.param
    pair["protein_path"] = example_dir / pair["protein"]
    pair["crystal_path"] = example_dir / pair["crystal"]
    pair["ligands_path"] = example_dir / pair["ligands"]
    return pair

# === Test Utility Functions ===

def load_ligands_from_pair(pair: Dict[str, str]) -> List[Chem.Mol]:
    """Load actual ligands from the SDF file specified in the pair."""
    ligand_file = pair["ligands_path"]
    if not ligand_file.exists():
        pytest.skip(f"Ligand file {pair['ligands']} not found")
    
    mols = dm.read_sdf(str(ligand_file), sanitize=True, remove_hs=False)
    if not mols:
        pytest.skip(f"No molecules found in {pair['ligands']}")
    
    # Ensure all molecules have names
    for i, mol in enumerate(mols):
        if mol and not mol.HasProp("_Name"):
            mol.SetProp("_Name", f"ligand_{i}")
    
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