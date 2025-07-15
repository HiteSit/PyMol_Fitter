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
from .pymol_fitter_src.Docking_Pipelines import Gnina_Docking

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
    tautomer_score_threshold: Optional[float] = Field(
        None,
        description="Score threshold for tautomer selection. If None, only the best is returned. If a value, all tautomers within that score difference from the best are returned."
    )
    generate_3d: bool = Field(True, description="Generate 3D coordinates.")
    protonation_reference_smarts: Optional[List[str]] = Field(
        None, description="A list of reference SMARTS/SMILES strings for validating protonation states."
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
    # Ligand preparation parameters
    protonation_method: Literal["scrubber", "cdp", "oe"] = Field(
        "scrubber", description="Method for protonation."
    )
    enumerate_stereo: bool = Field(True, description="Enumerate stereoisomers.")
    get_tautomer: bool = Field(True, description="Generate tautomers.")
    tautomer_score_threshold: Optional[float] = Field(
        None,
        description="Score threshold for tautomer selection."
    )
    protonation_reference_smarts: Optional[List[str]] = Field(
        None, description="A list of reference SMARTS/SMILES strings for validating protonation states."
    )
    # Docking parameters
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
    Returns a consistent schema including the raw text content of the prepared protein.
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
        
        prepared_protein_content = None
        box_pdb = None
        box_txt = None

        try:
            if request.preparator == "Meeko":
                output_meeko_base = temp_path / "protein_prepared"
                crystal_path = _decode_and_save(request.crystal_ligand_b64, ".sdf", temp_path) if request.crystal_ligand_b64 else None
                
                meeko_result = preparator(protein_path, output_meeko_base, crystal_path)

                pdbqt_path = None
                if isinstance(meeko_result, dict):
                    pdbqt_path = Path(meeko_result.get("pdbqt_path")) if meeko_result.get("pdbqt_path") else None
                    box_pdb = meeko_result.get("box_pdb")
                    box_txt = meeko_result.get("box_txt")
                elif isinstance(meeko_result, Path):
                    pdbqt_path = meeko_result

                if not pdbqt_path or not pdbqt_path.exists():
                    raise HTTPException(status_code=500, detail="Meeko preparation failed, no PDBQT file generated.")

                prepared_protein_content = pdbqt_path.read_text()

                if box_pdb is None:
                    box_pdb_path = pdbqt_path.with_suffix('.box.pdb')
                    if box_pdb_path.exists():
                        box_pdb = box_pdb_path.read_text()
                if box_txt is None:
                    box_txt_path = pdbqt_path.with_suffix('.box.txt')
                    if box_txt_path.exists():
                        box_txt = box_txt_path.read_text()

            else:  # PDBFixer or Protoss
                output_protein_path = temp_path / "protein_prepared.pdb"
                preparator(protein_path, output_protein_path)
                if not output_protein_path.exists() or output_protein_path.stat().st_size == 0:
                    raise HTTPException(
                        status_code=500, detail=f"{request.preparator} preparation failed, output file is empty."
                    )
                prepared_protein_content = output_protein_path.read_text()

            return {
                "prepared_protein_content": prepared_protein_content,
                "box_pdb": box_pdb,
                "box_txt": box_txt,
            }

        except Exception as e:
            import traceback
            raise HTTPException(status_code=500, detail=f"An error occurred during {request.preparator} preparation: {e}\n{traceback.format_exc()}")


@app.post("/prepare_ligand", tags=["Preparation"])
async def prepare_ligand(request: LigandPrepRequest):
    """
    Prepares a ligand from an SDF file.
    """
    try:
        # Convert the list of SMARTS to the dictionary format required by the preparator
        ref_dict = {f"ref_{i}": smarts for i, smarts in enumerate(request.protonation_reference_smarts)} if request.protonation_reference_smarts else None

        preparator = LigandPreparator(
            protonation_method=request.protonation_method,
            enumerate_stereo=request.enumerate_stereo,
            get_tautomer=request.get_tautomer,
            tautomer_score_threshold=request.tautomer_score_threshold,
            generate_3d=request.generate_3d,
            protonation_reference=ref_dict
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
            
            prepared_ligand_content = output_sdf_path.read_text()
            return {"prepared_ligand_content": prepared_ligand_content}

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
            ref_dict = {f"ref_{i}": smarts for i, smarts in enumerate(request.protonation_reference_smarts)} if request.protonation_reference_smarts else None
            ligand_preparator = LigandPreparator(
                protonation_method=request.protonation_method,
                enumerate_stereo=request.enumerate_stereo,
                get_tautomer=request.get_tautomer,
                tautomer_score_threshold=request.tautomer_score_threshold,
                generate_3d=True, # Always generate 3D for docking
                protonation_reference=ref_dict
            )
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
