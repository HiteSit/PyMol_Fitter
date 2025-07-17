import os
from pathlib import Path
import requests
from typing import Optional, List, Dict, Union
from tempfile import gettempdir, NamedTemporaryFile
import re
import logging
from pymol import cmd
from pymol.Qt import QtWidgets
from pymol.Qt.utils import loadUi

# Set up logging
logger = logging.getLogger(__name__)
if not logger.handlers:
    handler = logging.StreamHandler()
    formatter = logging.Formatter('%(name)s - %(levelname)s - %(message)s')
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)

# End Points
SERVER_URL = "http://localhost:5000"
health_endpoint = f"{SERVER_URL}/health"

def check_server_health():
    """Check if the Docker server is running."""
    try:
        health_response = requests.get(health_endpoint)
        health_dict = health_response.json()
        if health_dict["status"] == "ok":
            logger.info("Docker server is running.")
            return True
        else:
            logger.critical("Docker server is not running.")
            return False
    except Exception as e:
        logger.error(f"Failed to check server health: {e}")
        return False

health = check_server_health()

@cmd.extend
def sdf_docking(protein_selection: str, ligand_smiles: str, outname: str) -> None:
    """
    Perform off-site docking using PyMOL protein selection and a SMILES string for the ligand.

    This function saves the protein selection to a temporary file, sends the data to the Docker
    server for docking, and loads the results back into PyMOL.

    Parameters:
        protein_selection: The PyMOL selection string for the protein.
        ligand_smiles: The SMILES string for the ligand.
        outname: The base name for the output file.

    Returns:
        None. The docked structure is loaded into PyMOL.
    """

    try:
        # Save the protein to a temporary file
        protein_name = cmd.get_object_list(protein_selection)[0]
        to_save_protein = Path(gettempdir()) / f"{protein_name}.pdb"
        cmd.save(to_save_protein.as_posix(), protein_selection)

        # Define crystal file path
        crystal_file = Path("./Crystal.sdf")
        if not crystal_file.exists():
            print(f"Warning: Crystal file not found at {crystal_file}. Docking may fail.")

        # Run the docking process
        print(f"Running docking with {protein_name} and SMILES: {ligand_smiles}")
        results = docker_client.dock_minimize(
            protein_file=to_save_protein,
            ligand=ligand_smiles,
            crystal_file=crystal_file,
            is_smiles=True,
            minimize=False,
            dock_mode="Dock",
            output_name=outname,
            output_dir="."
        )

        # Load the results into PyMOL
        cmd.load(str(results["docked_ligand"]), outname)
        # cmd.load(str(results["prepared_protein"]), f"{outname}_protein")
        print(f"Docking completed successfully! Results loaded as {outname} and {outname}_protein")

    except FileNotFoundError as e:
        print(f"Error: Required file not found - {e}")
    except AssertionError as e:
        print(f"Error: {e}")
    except Exception as e:
        print(f"Error during docking: {e}")
        logger.exception("Detailed docking error:")