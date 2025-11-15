from sys import stdout
import numpy as np
import io
import concurrent.futures
import copy
import cloudpickle
from tempfile import NamedTemporaryFile
from pdbfixer import PDBFixer
from typing import List, Dict, Any, Optional, Union, Tuple, TypeVar, IO, BinaryIO, TextIO
from pathlib import Path
import os
import tempfile

# ParmEd
import parmed as pmd
import pytraj as pt

# Biotite
import biotite.structure.io.pdb as pdb
from biotite.structure import AtomArray

# RDKit
from rdkit import Chem
from rdkit.Chem import AllChem
import datamol as dm

# OpenMM Application Layer
from openmm import app
from openmm import XmlSerializer
from openmm.app import (
    Modeller, Simulation, PDBFile, DCDReporter, 
    StateDataReporter, CheckpointReporter
)

# OpenMM Library Layer
from openmm import (
    Platform, LangevinIntegrator, MonteCarloBarostat,
    CustomExternalForce, State, System, Context
)
from rdkit.Chem import rdFMCS

# OpenMM Units
from openmm import unit
from openmm.unit import Quantity

# OPENFF
from openff.toolkit import Molecule
from openmmforcefields.generators import SystemGenerator

# Type for OpenMM unit quantities
UnitQuantity = Quantity


def detect_best_openmm_platform() -> Tuple[Platform, Dict[str, str]]:
    """
    Detect and return the best available OpenMM platform with appropriate properties.

    Priority order: CUDA > OpenCL > CPU > Reference

    Returns
    -------
    Tuple[Platform, Dict[str, str]]
        A tuple containing:
        - Platform object for the best available platform
        - Dictionary of platform properties (empty for CPU/Reference)

    Notes
    -----
    - CUDA is preferred for NVIDIA GPUs (fastest)
    - OpenCL is fallback for AMD/Intel GPUs or non-CUDA systems
    - CPU is used when no GPU is available
    - Reference is slowest but always available
    """
    # Get all available platforms
    num_platforms = Platform.getNumPlatforms()
    available_platforms = {
        Platform.getPlatform(i).getName(): Platform.getPlatform(i)
        for i in range(num_platforms)
    }

    print(f"Available OpenMM platforms: {list(available_platforms.keys())}")

    # Try CUDA first (fastest for NVIDIA GPUs)
    if 'CUDA' in available_platforms:
        try:
            platform = available_platforms['CUDA']
            properties = {
                'Precision': 'mixed',
                'CudaDeviceIndex': '0'
            }
            print(f"Using CUDA platform with mixed precision")
            return platform, properties
        except Exception as e:
            print(f"CUDA platform available but failed to initialize: {e}")

    # Try OpenCL (fallback for AMD/Intel GPUs)
    if 'OpenCL' in available_platforms:
        try:
            platform = available_platforms['OpenCL']
            properties = {
                'Precision': 'mixed',
                'OpenCLDeviceIndex': '0'
            }
            print(f"Using OpenCL platform with mixed precision")
            return platform, properties
        except Exception as e:
            print(f"OpenCL platform available but failed to initialize: {e}")

    # Fallback to CPU
    if 'CPU' in available_platforms:
        platform = available_platforms['CPU']
        print(f"Using CPU platform (no GPU available)")
        return platform, {}

    # Last resort: Reference platform (very slow)
    if 'Reference' in available_platforms:
        platform = available_platforms['Reference']
        print(f"WARNING: Using Reference platform (very slow, only for testing)")
        return platform, {}

    # This should never happen
    raise RuntimeError("No OpenMM platform available!")


def calc_rmsd_mcs_with_timeout(mol, ref, chirality=True, timeout=30):
    """
    Calculate RMSD between molecules with a timeout mechanism.

    This function computes the Root Mean Square Deviation (RMSD) between two molecules
    using either substructure matching or Maximum Common Substructure (MCS) approach.
    The calculation is wrapped in a timeout mechanism to prevent infinite loops.

    Parameters:
    -----------
    mol : rdkit.Chem.Mol
        The molecule to compare against the reference
    ref : rdkit.Chem.Mol
        The reference molecule
    chirality : bool, optional
        Whether to consider chirality in the comparison (default: True)
    timeout : int, optional
        Maximum time in seconds to wait for the calculation (default: 30)

    Returns:
    --------
    float or None
        The calculated RMSD value rounded to 3 decimal places, or None if:
        - The calculation times out
        - An error occurs during calculation
        - No valid MCS is found between the molecules
    """

    def worker():
        def get_coord(mol, indices=None):
            if indices is None:
                indices = tuple(range(mol.GetNumAtoms()))
            output = []
            conformer = mol.GetConformer()
            for atom_id in indices:
                pos = conformer.GetAtomPosition(atom_id)
                output.append((pos.x, pos.y, pos.z))
            return tuple(output)

        def rmsd_calc(r_coord, m_coord):
            s = 0
            for r, m in zip(r_coord, m_coord):
                s += (r[0] - m[0]) ** 2 + (r[1] - m[1]) ** 2 + (r[2] - m[2]) ** 2
            s = (s / len(r_coord)) ** 0.5
            return s

        try:
            match_indices = mol.GetSubstructMatches(ref, uniquify=False, useChirality=chirality, maxMatches=10000)
            min_rmsd = float('inf')
            if not match_indices:
                mcs = rdFMCS.FindMCS([mol, ref], threshold=1.0,
                                     ringMatchesRingOnly=False, completeRingsOnly=False,
                                     matchChiralTag=chirality)
                if not mcs:
                    return None
                patt = Chem.MolFromSmarts(mcs.smartsString)
                refMatch = ref.GetSubstructMatches(patt, uniquify=False)
                molMatch = mol.GetSubstructMatches(patt, uniquify=False)

                for ids_ref in refMatch:
                    ref_coord = get_coord(ref, ids_ref)
                    for ids_mol in molMatch:
                        mol_coord = get_coord(mol, ids_mol)
                        s = rmsd_calc(ref_coord, mol_coord)
                        if s < min_rmsd:
                            min_rmsd = s
                    del ref_coord  # Free memory
                del patt, refMatch, molMatch  # Free memory
            else:
                ref_coord = get_coord(ref)
                for ids in match_indices:
                    mol_coord = get_coord(mol, ids)
                    s = rmsd_calc(ref_coord, mol_coord)
                    if s < min_rmsd:
                        min_rmsd = s
                del ref_coord  # Free memory

            return round(min_rmsd, 3)
        except Exception as e:
            try:
                smiles1 = Chem.MolToSmiles(mol)
                smiles2 = Chem.MolToSmiles(ref)
            except:
                pass
            return None

    # Create a thread pool executor for this specific calculation
    with concurrent.futures.ThreadPoolExecutor(max_workers=1) as executor:
        future = executor.submit(worker)
        try:
            return future.result(timeout=timeout)
        except concurrent.futures.TimeoutError:
            mol_name = getattr(mol, "_Name", "unknown")
            ref_name = getattr(ref, "_Name", "unknown")
            print(f"RMSD calculation timed out after {timeout}s for {mol_name} vs {ref_name}")
            return None


def minimize_complex(prot_path: Union[str, Path], lig_mol: Chem.rdchem.Mol) -> Dict[str, Union[str, float]]:
    """
    Prepare and minimize a protein-ligand complex using OpenMM.
    
    This function:
    1. Processes the protein structure to fix missing atoms and add hydrogens
    2. Combines the protein with the provided ligand molecule
    3. Sets up a simulation system with appropriate forcefields
    4. Performs energy minimization on the complex
    5. Returns the minimized structure as a PDB string
    
    Parameters
    ----------
    prot_path : Union[str, Path]
        Path to the protein PDB file
    lig_mol : rdkit.Chem.rdchem.Mol
        RDKit molecule object representing the ligand
        
    Returns
    -------
    Dict[str, Union[str, float]]
        Dictionary containing:
        - "PDB_BEFORE": PDB string of the initial complex
        - "PDB_AFTER": PDB string of the minimized complex
        - "energy_before_min": Energy before minimization (kJ/mol)
        - "energy_after_min": Energy after minimization (kJ/mol)
    """
    # Fix the protein
    fixer: PDBFixer = PDBFixer(str(prot_path))
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()

    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    
    # Parse the ligand
    ligand_mol: Molecule = Molecule.from_rdkit(lig_mol)
    lig_top = ligand_mol.to_topology()
    
    # Merge the ligand into the protein
    modeller: Modeller = Modeller(fixer.topology, fixer.positions)
    modeller.add(lig_top.to_openmm(), lig_top.get_positions().to_openmm())
    
    # Create the forcefield
    forcefield_kwargs: Dict[str, Any] = { 
        'constraints': app.HBonds, 
        # 'rigidWater': True, 
        # 'removeCMMotion': False, 
        'hydrogenMass': 4*unit.amu 
    }
    
    system_generator: SystemGenerator = SystemGenerator(
        forcefields=['amber/ff14SB.xml', 'amber/tip3p_standard.xml'],
        small_molecule_forcefield='gaff-2.11',
        molecules=[ligand_mol],
        forcefield_kwargs=forcefield_kwargs
    )
    
    system: System = system_generator.create_system(modeller.topology)
    integrator: LangevinIntegrator = LangevinIntegrator(
        300 * unit.kelvin,
        1 / unit.picosecond,
        0.002 * unit.picoseconds,
    )
    
    # Detect best available platform (CUDA → OpenCL → CPU)
    platform, proprieties = detect_best_openmm_platform()

    simulation: Simulation = Simulation(
        modeller.topology, 
        system,
        integrator, 
        platform=platform, 
        platformProperties=proprieties
    )
    
    # Set context
    context: Context = simulation.context
    context.setPositions(modeller.positions)
    
    # Minimize
    min_state: State = simulation.context.getState(getEnergy=True, getPositions=True)
    energy_before_min: UnitQuantity = min_state.getPotentialEnergy()
    simulation.minimizeEnergy()
    min_state = simulation.context.getState(getEnergy=True, getPositions=True)
    energy_after_min: UnitQuantity = min_state.getPotentialEnergy()
    
    # with io.StringIO() as pdb_string:
    #     PDBFile.writeHeader(simulation.topology, pdb_string)
    #     PDBFile.writeModel(modeller.topology, modeller.positions, pdb_string, modelIndex=1)
    #     PDBFile.writeModel(simulation.topology, min_state.getPositions(), pdb_string, modelIndex=2)
    #     PDBFile.writeFooter(simulation.topology, pdb_string)
    #     PDB_MIN = pdb_string.getvalue()
        
    with io.StringIO() as PDB_before:
        PDBFile.writeFile(modeller.topology, modeller.positions, PDB_before)
        PDB_BEFORE: str = PDB_before.getvalue()
    
    with io.StringIO() as PDB_after:
        PDBFile.writeFile(simulation.topology, min_state.getPositions(), PDB_after)
        PDB_AFTER: str = PDB_after.getvalue()
    
    # Get the energies
    energy_before_min: float = energy_before_min.value_in_unit(unit.kilojoule_per_mole)
    energy_after_min: float = energy_after_min.value_in_unit(unit.kilojoule_per_mole)
    
    delta_energy = energy_after_min - energy_before_min
    
    return {
        "PDB_BEFORE": PDB_BEFORE,
        "PDB_AFTER": PDB_AFTER,
        "delta_energy": round(delta_energy, 2)
    }

def assign_bond_orders_from_smiles(
    pdb_input: Union[str, Path, io.StringIO], 
    smiles: str, 
    output_sdf: Optional[Union[str, Path]] = None
) -> Optional[Chem.rdchem.Mol]:
    """
    Assign bond orders to a 3D molecule using a SMILES string.
    
    Parameters:
    -----------
    pdb_input : Union[str, Path, io.StringIO]
        The PDB file as a path, PDB content as a string, or StringIO object
    smiles : str
        SMILES string of the ligand
    output_sdf : Optional[Union[str, Path]]
        Path to save the output SDF file. If None, will return the molecule object
    
    Returns:
    --------
    Optional[rdkit.Chem.rdchem.Mol]
        RDKit molecule with assigned bond orders if output_sdf is None, otherwise None
    """
    # Handle different input types for PDB
    temp_file: Optional[tempfile.NamedTemporaryFile] = None
    
    try:
        if isinstance(pdb_input, (str, Path)):
            # Check if it's a file path or PDB content string
            if os.path.exists(str(pdb_input)):
                # It's a file path
                pdb_file: str = str(pdb_input)
            else:
                # It's a PDB content string
                temp_file = tempfile.NamedTemporaryFile(delete=False, suffix='.pdb', mode='w')
                temp_file.write(pdb_input)
                temp_file.close()
                pdb_file = temp_file.name
        
        elif isinstance(pdb_input, io.StringIO):
            # It's a StringIO object
            temp_file = tempfile.NamedTemporaryFile(delete=False, suffix='.pdb', mode='w')
            temp_file.write(pdb_input.getvalue())
            temp_file.close()
            pdb_file = temp_file.name
            
        else:
            raise ValueError("pdb_input must be a string, Path, or StringIO object")
        
        # Read the PDB file
        mol_3d: Chem.rdchem.Mol = Chem.MolFromPDBFile(pdb_file, removeHs=False)
        if mol_3d is None:
            raise ValueError(f"Could not read PDB content")
        
        # Create molecule from SMILES
        mol_2d: Chem.rdchem.Mol = Chem.MolFromSmiles(smiles)
        if mol_2d is None:
            raise ValueError(f"Invalid SMILES string: {smiles}")
        
        # Get 3D coordinates from the PDB molecule
        conf: Chem.rdchem.Conformer = mol_3d.GetConformer()
        coords: np.ndarray = np.array([conf.GetAtomPosition(i) for i in range(mol_3d.GetNumAtoms())])
        
        # Prepare the template molecule from SMILES with hydrogen atoms
        mol_template: Chem.rdchem.Mol = Chem.AddHs(mol_2d)
        
        # Match atoms between the molecules
        num_atoms_3d: int = mol_3d.GetNumAtoms()
        num_atoms_template: int = mol_template.GetNumAtoms()
        
        if num_atoms_3d != num_atoms_template:
            print(f"Warning: Different number of atoms. PDB: {num_atoms_3d}, SMILES: {num_atoms_template}")
        
        # Create a new molecule with correct bond orders
        mol_result: Chem.rdchem.Mol = AllChem.AssignBondOrdersFromTemplate(mol_template, mol_3d)
        
        # If successful, save or return
        if mol_result is None:
            raise ValueError("Failed to assign bond orders. Molecules may not be compatible.")
        
        if output_sdf:
            # Write to SDF file
            writer: Chem.SDWriter = Chem.SDWriter(str(output_sdf))
            writer.write(mol_result)
            writer.close()
            print(f"Successfully saved molecule with bond orders to {output_sdf}")
            return None
        else:
            return mol_result
            
    finally:
        # Clean up temporary file if created
        if temp_file and os.path.exists(temp_file.name):
            os.unlink(temp_file.name)

def extract_unk_residue(pdb_str: str) -> Path:
    """
    Extract the UNK residue from a PDB string.
    
    Parameters
    ----------
    pdb_str : str
        PDB string containing the structure
        
    Returns
    -------
    biotite.structure.AtomArray
        Atom array containing only the UNK residue
    """
    pbd_io: io.StringIO = io.StringIO(pdb_str)
    pdb_struct: AtomArray = pdb.PDBFile.read(pbd_io).get_structure(model=1)
    unk_struct: AtomArray = pdb_struct[pdb_struct.res_name == "UNK"]
    
    unk_file: pdb.PDBFile = pdb.PDBFile()
    unk_file.set_structure(unk_struct)
    
    with NamedTemporaryFile(suffix=".pdb", delete=False) as tmp_file:
        unk_file.write(tmp_file.name)
        return Path(tmp_file.name)

class ProteinMinimizer:
    def __init__(self, df, docked_mol_col: str, pdb_path_col: str):
        """
        Initialize the protein minimizer.
        
        Parameters
        ----------
        df : pandas.DataFrame
            DataFrame containing molecules and paths
        docked_mol_col : str
            Column name containing RDKit molecules
        pdb_path_col : str
            Column name containing paths to PDB files
        """
        self.df = df.copy()
        self.docked_mol_col = docked_mol_col
        self.pdb_path_col = pdb_path_col
        
    def _apply_on_row(self, row):
        """
        Process a single row from the DataFrame.
        
        Parameters
        ----------
        row : pandas.Series
            A row from the DataFrame
            
        Returns
        -------
        dict
            Dictionary containing minimization results
        """
        try:
            # Extract the docked molecule and PDB path
            mol_docked = row[self.docked_mol_col]
            if mol_docked is None:
                return {'after_min': None, 'rmsd_val': None, 'delta_energy': None, 'error': 'No molecule found'}
                
            # Convert molecule to SMILES
            smiles_docked = dm.to_smiles(mol_docked, kekulize=True)
            if not smiles_docked:
                return {'after_min': None, 'rmsd_val': None, 'delta_energy': None, 'error': 'Failed to generate SMILES'}
                
            # Get PDB path
            pdb_path = Path(row[self.pdb_path_col])
            if not pdb_path.exists():
                return {'after_min': None, 'rmsd_val': None, 'delta_energy': None, 'error': f'PDB file not found: {pdb_path}'}
            
            # Perform minimization
            minimization_dict = minimize_complex(pdb_path, mol_docked)
            after_min = minimization_dict["PDB_AFTER"]
            delta_energy = minimization_dict["delta_energy"]
            
            # Extract UNK residue and assign bond orders
            after_unk = extract_unk_residue(after_min)
            after_mol = assign_bond_orders_from_smiles(after_unk, smiles_docked)
            
            # Remove the hydrogen
            mol_docked_noH = dm.remove_hs(mol_docked)
            after_mol_noH = dm.remove_hs(after_mol)
            
            # Calculate RMSD
            rmsd_val = calc_rmsd_mcs_with_timeout(mol_docked_noH, after_mol_noH)
            
            # Clean up temporary file
            if after_unk.exists():
                try:
                    after_unk.unlink()
                except:
                    pass
                
            return {
                'after_min': after_min,
                'rmsd_val': rmsd_val,
                'delta_energy': delta_energy,
                'after_mol': after_mol_noH,
                'error': None
            }
            
        except Exception as e:
            import traceback
            error_message = f"Error processing row: {str(e)}\n{traceback.format_exc()}"
            print(error_message)
            return {
                'after_min': None,
                'rmsd_val': None,
                'delta_energy': None,
                'after_mol': None,
                'error': str(e)
            }
    
    def __call__(self):
        """
        Process all rows in the DataFrame.
        
        Returns
        -------
        pandas.DataFrame
            DataFrame with added minimization results
        """
        from tqdm import tqdm
        
        # Create empty columns to store results
        self.df['PDB_Min'] = None
        self.df['Delta_RMSD'] = None
        self.df['Delta_Energy'] = None
        self.df['MOL_Min'] = None
        self.df['ERROR'] = None
        # Process each row
        tqdm.pandas(desc="Minimizing proteins")
        
        # Apply the function and create a list of dictionaries
        results = self.df.progress_apply(self._apply_on_row, axis=1)
        
        # Update the DataFrame with the results
        for idx, result in zip(self.df.index, results):
            if result:
                self.df.at[idx, 'PDB_Min'] = result.get('after_min')
                self.df.at[idx, 'MOL_Min'] = result.get('after_mol')
                self.df.at[idx, 'Delta_RMSD'] = result.get('rmsd_val')
                self.df.at[idx, 'Delta_Energy'] = result.get('delta_energy')
                self.df.at[idx, 'ERROR'] = result.get('error')
        
        return self.df