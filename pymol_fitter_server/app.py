from fastapi import FastAPI, HTTPException
from pydantic import BaseModel, Field
import base64
import tempfile
from pathlib import Path
from typing import List, Optional, Literal, Dict, Any
from rdkit import Chem
import datamol as dm

# Import necessary classes from the project
from .pymol_fitter_src.tools.Protein_Preparation import (
    ProteinPreparation_PDBFixer,
    ProteinPreparation_Protoss,
    ProteinPreparation_Meeko,
)
from .pymol_fitter_src.tools.Ligand_Preparation import LigandPreparator
from .pymol_fitter_src.tools.Protein_Minimization import minimize_complex
from .pymol_fitter_src.Docking_Pipelines import Gnina_Docking, AutodockGPU_Docking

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

class DockingRequest_Gnina(BaseModel):
    prepared_protein_content: str = Field(..., description="The raw string content of the prepared protein file (PDB or PDBQT format).")
    prepared_ligand_content: str = Field(..., description="The raw string content of the prepared ligand file (SDF format).")
    crystal_ligand_b64: str = Field(
        ..., description="Base64 encoded crystal ligand SDF file for defining the binding box."
    )
    # Docking parameters
    n_confs: int = Field(10, description="Number of conformations to generate per ligand.")
    n_cpus: int = Field(4, description="Number of CPU cores to use for docking.")
    mode: Literal["gnina_gpu", "smina_like"] = Field(
        "gnina_gpu", description="Docking mode."
    )

class DockingRequest_AutodockGPU(BaseModel):
    meeko_preparation: Dict[str, Any] = Field(
        ..., 
        description="Complete dictionary from Meeko protein preparation containing prepared_protein_content, box_pdb, box_txt, gpf_content, and dat_files"
    )
    prepared_ligand_content: str = Field(..., description="SDF content of prepared ligands")

    # Core AutodockGPU parameters
    n_runs: int = Field(100, description="Number of docking runs")
    rmstol: float = Field(1.2, description="RMSD tolerance for clustering")

    # Flexible parameter system
    additional_params: Optional[Dict[str, Any]] = Field(
        None, description="Additional AutodockGPU parameters (e.g., {'devnum': 1, 'autostop': 0})"
    )

class MinimizationRequest(BaseModel):
    protein_content: str = Field(..., description="Raw PDB content of the protein structure.")
    ligand_sdf_content: str = Field(..., description="Raw SDF content of a single ligand.")

# --- API Endpoints ---

@app.get("/health", tags=["Health"])
async def health_check():
    """
    Health check endpoint to confirm the server is running.
    """
    return {"status": "ok"}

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
        gpf_content = None
        dat_files = {}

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
                
                # Read GPF content for AutodockGPU
                gpf_path = pdbqt_path.with_suffix('.gpf')
                if gpf_path.exists():
                    gpf_content = gpf_path.read_text()
                
                # Read all .dat files in the directory
                dat_files = {}
                if gpf_path.exists():
                    for dat_file in gpf_path.parent.glob("*.dat"):
                        dat_files[dat_file.name] = dat_file.read_text()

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
                "gpf_content": gpf_content,
                "dat_files": dat_files,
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
async def gnina_docking(request: DockingRequest_Gnina):
    """
    Runs the Gnina docking pipeline on an already-prepared protein and ligand.
    """
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = Path(temp_dir)
        
        try:
            # --- 1. Save inputs from request to temporary files ---

            # The protein content can be PDB or PDBQT, save with a generic name and let Gnina handle it.
            prepared_protein_path = temp_path / "protein.pdbqt"
            prepared_protein_path.write_text(request.prepared_protein_content)

            # Save prepared ligands
            prepared_ligand_path = temp_path / "ligands.sdf"
            prepared_ligand_path.write_text(request.prepared_ligand_content)

            # Decode and save the crystal ligand needed for the autobox
            crystal_ligand_path = _decode_and_save(request.crystal_ligand_b64, ".sdf", temp_path)

            # --- 2. Parse Ligand molecules from SDF file ---
            prepared_mols = dm.read_sdf(str(prepared_ligand_path), sanitize=True, remove_hs=False)
            if not prepared_mols:
                raise HTTPException(status_code=400, detail="Could not parse any molecules from the prepared_ligand_content.")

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

            # --- 4. Read SDF Content and Return Results ---
            docked_ligands_content = [file_path.read_text() for file_path in docked_files]
            
            return {
                "message": "Docking completed successfully.",
                "docked_ligands_sdf": docked_ligands_content,
            }

        except Exception as e:
            raise HTTPException(status_code=500, detail=f"An error occurred during docking pipeline: {e}")

@app.post("/autodock_gpu_docking", tags=["Docking"])
async def autodock_gpu_docking(request: DockingRequest_AutodockGPU):
    """
    Runs AutodockGPU docking on Meeko-prepared protein and ligands.
    Requires protein to be prepared with Meeko (including GPF content).
    """
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = Path(temp_dir)
        
        try:
            # --- 1. Extract and save all files from Meeko preparation ---
            meeko_prep = request.meeko_preparation
            
            # Save PDBQT file
            pdbqt_path = temp_path / "protein.pdbqt"
            pdbqt_path.write_text(meeko_prep["prepared_protein_content"])
            
            # Save GPF file
            gpf_path = temp_path / "protein.gpf"
            if meeko_prep.get("gpf_content"):
                gpf_path.write_text(meeko_prep["gpf_content"])
            
            # Save box files if present
            if meeko_prep.get("box_pdb"):
                box_pdb_path = temp_path / "protein.box.pdb"
                box_pdb_path.write_text(meeko_prep["box_pdb"])
            
            if meeko_prep.get("box_txt"):
                box_txt_path = temp_path / "protein.box.txt"
                box_txt_path.write_text(meeko_prep["box_txt"])
            
            # Save all .dat files with their original names
            if meeko_prep.get("dat_files"):
                for filename, content in meeko_prep["dat_files"].items():
                    dat_path = temp_path / filename
                    dat_path.write_text(content)
            
            # --- 2. Save prepared ligands and parse molecules ---
            ligand_path = temp_path / "ligands.sdf"
            ligand_path.write_text(request.prepared_ligand_content)
            
            prepared_mols = dm.read_sdf(str(ligand_path), sanitize=True, remove_hs=False)
            if not prepared_mols:
                raise HTTPException(status_code=400, detail="Could not parse any molecules from the prepared_ligand_content.")
            
            # --- 3. Create AutodockGPU instance with flexible parameters ---
            docker_kwargs = request.additional_params or {}
            docker = AutodockGPU_Docking(
                n_runs=request.n_runs,
                rmstol=request.rmstol,
                **docker_kwargs
            )
            
            # --- 4. Run AutodockGPU docking ---
            docking_output_dir = temp_path / "docking_results"
            docking_output_dir.mkdir(exist_ok=True)
            
            # Copy all necessary files to docking output directory for grid generation
            docking_gpf_path = docking_output_dir / "protein.gpf"
            docking_pdbqt_path = docking_output_dir / "protein.pdbqt"
            
            # Fix GPF content to use correct filenames (replace protein_meeko with protein)
            fixed_gpf_content = meeko_prep["gpf_content"].replace("protein_meeko", "protein")
            fixed_gpf_content = fixed_gpf_content.replace("protein_prepared", "protein")
            
            docking_gpf_path.write_text(fixed_gpf_content)
            docking_pdbqt_path.write_text(meeko_prep["prepared_protein_content"])
            
            # Copy all .dat files to docking directory with their original names
            if meeko_prep.get("dat_files"):
                for filename, content in meeko_prep["dat_files"].items():
                    docking_dat_path = docking_output_dir / filename
                    docking_dat_path.write_text(content)
            
            # Update meeko_output to use docking directory paths
            meeko_output = {
                "gpf_path": str(docking_gpf_path),
                "pdbqt_path": str(docking_pdbqt_path)
            }
            
            docked_files = docker(
                molecules=prepared_mols,
                meeko_output=meeko_output,
                output_dir=docking_output_dir
            )
            
            # --- 5. Read SDF content and return results ---
            docked_ligands_content = [file_path.read_text() for file_path in docked_files]
            
            return {
                "message": "AutodockGPU docking completed successfully.",
                "docked_ligands_sdf": docked_ligands_content,
            }
            
        except Exception as e:
            import traceback
            raise HTTPException(status_code=500, detail=f"An error occurred during AutodockGPU docking: {e}\n{traceback.format_exc()}")

@app.post("/minimize_complex", tags=["Minimization"])
async def minimize_complex_endpoint(request: MinimizationRequest):
    """
    Minimize a protein-ligand complex using OpenMM.
    Takes protein PDB content and ligand SDF content as strings.
    """
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = Path(temp_dir)
        
        try:
            # Save protein content to temporary file
            protein_path = temp_path / "protein.pdb"
            protein_path.write_text(request.protein_content)
            
            # Parse ligand from SDF content using datamol
            ligand_path = temp_path / "ligand.sdf"
            ligand_path.write_text(request.ligand_sdf_content)
            
            ligand_mols = dm.read_sdf(str(ligand_path), sanitize=True)
            if not ligand_mols:
                raise HTTPException(status_code=400, detail="Could not parse ligand from SDF content.")
            
            # Take the first molecule if multiple are provided
            ligand_mol = ligand_mols[0]
            
            # Call the minimize_complex function
            result = minimize_complex(protein_path, ligand_mol)
            
            return {
                "pdb_before": result["PDB_BEFORE"],
                "pdb_after": result["PDB_AFTER"], 
                "delta_energy": result["delta_energy"]
            }
            
        except Exception as e:
            import traceback
            raise HTTPException(status_code=500, detail=f"An error occurred during minimization: {e}\n{traceback.format_exc()}")

@app.get("/", include_in_schema=False)
async def root():
    return {"message": "Welcome to the PyMol Fitter API. See /docs for documentation."}
