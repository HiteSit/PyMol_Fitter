from fastapi import FastAPI, HTTPException
from pydantic import BaseModel, Field
import base64
import tempfile
from pathlib import Path
from typing import List, Optional, Literal
from rdkit import Chem
import datamol as dm

# Import necessary classes from the project
from .pymol_fitter_src.tools.Protein_Preparation import (
    ProteinPreparation_PDBFixer,
    ProteinPreparation_Protoss,
    ProteinPreparation_Meeko,
)
from .pymol_fitter_src.tools.Ligand_Preparation import LigandPreparator
from .pymol_fitter_src.Gnina_Pipeline import Gnina_Docking

app = FastAPI(
    title="PyMol Fitter API",
    description="An API for molecular docking and preparation.",
    version="2.0",
)

# --- Helper Functions ---

def _decode_and_save(base64_data: str, suffix: str, directory: Path) -> Path:
    """Decodes a base64 string and saves it to a temporary file."""
    file_path = directory / f"input{suffix}"
    file_path.write_bytes(base64.b64decode(base64_data))
    return file_path

def _encode_file(file_path: Path) -> str:
    """Encodes a file to a base64 string."""
    return base64.b64encode(file_path.read_bytes()).decode("utf-8")

# --- Pydantic Models for API Requests ---

class ProteinPrepRequest(BaseModel):
    protein_b64: str = Field(..., description="Base64 encoded protein PDB file.")
    preparator: Literal["PDBFixer", "Protoss", "Meeko"] = Field(
        "PDBFixer", description="The preparation tool to use."
    )
    crystal_ligand_b64: Optional[str] = Field(
        None, description="Base64 encoded crystal ligand SDF file (required for Meeko)."
    )

class LigandPrepRequest(BaseModel):
    ligand_sdf_b64: str = Field(..., description="Base64 encoded ligand SDF file.")
    protonation_method: Literal["scrubber", "cdp", "oe"] = Field(
        "scrubber", description="Method for protonation."
    )
    enumerate_stereo: bool = Field(True, description="Enumerate stereoisomers.")
    get_tautomer: bool = Field(True, description="Generate tautomers.")
    generate_3d: bool = Field(True, description="Generate 3D coordinates.")
    protonation_reference: Optional[List] = Field(
        None, description="List of enforcing SMARTS"
    )

class DockingRequest(BaseModel):
    protein_b64: str = Field(..., description="Base64 encoded protein PDB file.")
    ligand_sdf_b64: str = Field(..., description="Base64 encoded ligand SDF file.")
    crystal_ligand_b64: str = Field(
        ..., description="Base64 encoded crystal ligand SDF file for defining the binding box."
    )
    protein_preparator: Literal["PDBFixer", "Protoss", "Meeko"] = Field(
        "PDBFixer", description="The protein preparation tool to use."
    )
    n_confs: int = Field(10, description="Number of conformations to generate per ligand.")
    n_cpus: int = Field(4, description="Number of CPU cores to use for docking.")
    mode: Literal["gnina_gpu", "smina_like"] = Field(
        "gnina_gpu", description="Docking mode."
    )

# --- API Endpoints ---

@app.post("/prepare_protein", tags=["Preparation"])
async def prepare_protein(request: ProteinPrepRequest):
    """
    Prepares a protein structure using the specified method.
    """
    preparator_pipelines = {
        "PDBFixer": ProteinPreparation_PDBFixer(),
        "Protoss": ProteinPreparation_Protoss(),
        "Meeko": ProteinPreparation_Meeko(),
    }
    preparator = preparator_pipelines.get(request.preparator)
    if not preparator:
        raise HTTPException(status_code=400, detail="Invalid preparator selected.")

    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = Path(temp_dir)
        protein_path = _decode_and_save(request.protein_b64, ".pdb", temp_path)
        output_protein_path = temp_path / "protein_prepared.pdb"

        try:
            if request.preparator == "Meeko":
                if not request.crystal_ligand_b64:
                    raise HTTPException(
                        status_code=400, detail="Crystal ligand is required for Meeko."
                    )
                crystal_path = _decode_and_save(
                    request.crystal_ligand_b64, ".sdf", temp_path
                )
                preparator(protein_path, output_protein_path, crystal_path)
            else:
                preparator(protein_path, output_protein_path)

            if not output_protein_path.exists() or output_protein_path.stat().st_size == 0:
                raise HTTPException(
                    status_code=500, detail="Protein preparation failed, output file is empty."
                )

            prepared_protein_b64 = _encode_file(output_protein_path)
            return {"prepared_protein_b64": prepared_protein_b64}

        except Exception as e:
            raise HTTPException(status_code=500, detail=f"An error occurred: {e}")


@app.post("/prepare_ligand", tags=["Preparation"])
async def prepare_ligand(request: LigandPrepRequest):
    """
    Prepares a ligand from an SDF file.
    """
    smarts_dict = {}
    try:
        preparator = LigandPreparator(
            protonation_method=request.protonation_method,
            enumerate_stereo=request.enumerate_stereo,
            get_tautomer=request.get_tautomer,
            generate_3d=request.generate_3d,
        )
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            ligand_path = _decode_and_save(request.ligand_sdf_b64, ".sdf", temp_path)
            
            prepared_mols = preparator.prepare_from_sdf(ligand_path)

            if not prepared_mols:
                raise HTTPException(status_code=500, detail="Ligand preparation resulted in no molecules.")

            # Combine into a single multi-molecule SDF file
            output_sdf_path = temp_path / "ligands_prepared.sdf"
            dm.to_sdf(prepared_mols, output_sdf_path)
            
            prepared_ligand_b64 = _encode_file(output_sdf_path)
            return {"prepared_ligand_b64": prepared_ligand_b64}

    except Exception as e:
        raise HTTPException(status_code=500, detail=f"An error occurred: {e}")


@app.post("/gnina_docking", tags=["Docking"])
async def gnina_docking(request: DockingRequest):
    """
    Runs the full Gnina docking pipeline: protein prep, ligand prep, and docking.
    """
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = Path(temp_dir)
        
        try:
            # --- 1. Prepare Protein ---
            protein_path = _decode_and_save(request.protein_b64, ".pdb", temp_path)
            crystal_ligand_path = _decode_and_save(request.crystal_ligand_b64, ".sdf", temp_path)
            prepared_protein_path = temp_path / "protein_prepared.pdb"
            
            protein_preparator = {
                "PDBFixer": ProteinPreparation_PDBFixer(),
                "Protoss": ProteinPreparation_Protoss(),
                "Meeko": ProteinPreparation_Meeko(),
            }.get(request.protein_preparator)

            if request.protein_preparator == "Meeko":
                protein_preparator(protein_path, prepared_protein_path, crystal_ligand_path)
            else:
                protein_preparator(protein_path, prepared_protein_path)

            if not prepared_protein_path.exists() or prepared_protein_path.stat().st_size == 0:
                raise HTTPException(status_code=500, detail="Internal protein preparation failed.")

            # --- 2. Prepare Ligand ---
            ligand_path = _decode_and_save(request.ligand_sdf_b64, ".sdf", temp_path)
            ligand_preparator = LigandPreparator(generate_3d=True) # Use default settings for pipeline
            prepared_mols = ligand_preparator.prepare_from_sdf(ligand_path)

            if not prepared_mols:
                raise HTTPException(status_code=500, detail="Internal ligand preparation failed.")

            # --- 3. Run Docking ---
            docker = Gnina_Docking(
                n_confs=request.n_confs,
                n_cpus=request.n_cpus,
                mode=request.mode,
            )
            
            docking_output_dir = temp_path / "docking_results"
            docked_files = docker(
                molecules=prepared_mols,
                protein_pdb=prepared_protein_path,
                crystal_ligand=crystal_ligand_path,
                output_dir=docking_output_dir,
            )

            # --- 4. Encode and Return Results ---
            encoded_docked_files = [_encode_file(p) for p in docked_files]
            
            return {
                "message": "Docking completed successfully.",
                "docked_ligands_b64": encoded_docked_files,
            }

        except Exception as e:
            raise HTTPException(status_code=500, detail=f"An error occurred during docking pipeline: {e}")

@app.get("/", include_in_schema=False)
async def root():
    return {"message": "Welcome to the PyMol Fitter API. See /docs for documentation."}
