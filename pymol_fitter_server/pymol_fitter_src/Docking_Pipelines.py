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

from .tools.Ligand_Preparation import LigandPreparator
from .tools.Protein_Preparation import ProteinPreparation_PDBFixer, ProteinPreparation_Protoss, ProteinPreparation_Meeko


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
            new_name = f"{name}_Gnina-P{i + 1}"
            mol.SetProp("_Name", new_name)
            writer.write(mol)
        writer.close()


class AutodockGPU_Docking:
    """
    AutodockGPU docking class for GPU-accelerated molecular docking using AutodockGPU
    """

    def __init__(self, n_runs: int = 100, rmstol: float = 1.2, **kwargs):
        """
        Initialize AutodockGPU docking

        Args:
            n_runs: Number of docking runs to perform
            rmstol: RMSD tolerance for clustering
            **kwargs: Additional AutodockGPU parameters as key-value pairs
                     Example: max_evals=2500000, lsmet='ad', unbound_model='bound'
                     
        Common AutodockGPU parameters:
            max_evals: Maximum number of evaluations (default: 2500000)
            lsmet: Local search method ('ad', 'sw', 'none')
            unbound_model: Unbound model ('bound', 'extended', 'compact')
            devnum: GPU device number (default: 0)
            loadbalance: Enable load balancing (True/False)
            xmloutput: Enable XML output (True/False)
        """
        self.n_runs = n_runs
        self.rmstol = rmstol
        self.additional_params = kwargs
        
        # Validate common parameters
        self._validate_parameters()
        
        # Environment variables for AutodockGPU binaries (easily commentable for testing)
        os.environ["HYPERDOCK_AUTODOCK_GPU_BIN"] = "/home/hitesit/Software/AutoDock_Commons/adgpu-v1.6_linux_x64_cuda12_128wi"
        os.environ["HYPERDOCK_AUTOGRID_BIN"] = "/home/hitesit/Software/AutoDock_Commons/AutoGrid/Linux/autogrid4"
        os.environ["HYPERDOCK_AD4_PARAMETERS"] = "/home/hitesit/Software/AutoDock_Commons/AutoGrid/ad4_shared/AD4.1_bound.dat"

    def __call__(self,
                 molecules: List[Chem.Mol],
                 meeko_output: Dict,
                 output_dir: Path) -> List[Path]:
        """
        Dock RDKit molecules using AutodockGPU

        Args:
            molecules: List of RDKit molecule objects
            meeko_output: Dictionary containing gpf_path and pdbqt_path from protein preparation
            output_dir: Directory to save docked results

        Returns:
            List of paths to final docked SDF files
            
        Example:
            # Basic usage
            docker = AutodockGPU_Docking(n_runs=100, rmstol=1.2)
            results = docker(molecules, meeko_output, output_dir)
            
            # With additional parameters
            docker = AutodockGPU_Docking(
                n_runs=50, 
                rmstol=1.0,
                max_evals=2500000,
                lsmet='ad',
                unbound_model='bound',
                devnum=0,
                loadbalance=True
            )
            results = docker(molecules, meeko_output, output_dir)
        """
        # Create directory structure
        output_dir.mkdir(exist_ok=True)
        autodock_workdir = output_dir / "autodock_gpu_results"
        autodock_workdir.mkdir(exist_ok=True)
        adgpu_output_dir = output_dir / "adgpu_output"
        adgpu_output_dir.mkdir(exist_ok=True)
        
        # Step 1: Generate grids
        grid_files = self._generate_grids(meeko_output, output_dir)
        
        # Step 2: Process each ligand
        final_results = []
        
        for i, mol in enumerate(molecules):
            if mol is None:
                continue
                
            mol_name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{i}"
            result_path = self._process_single_ligand(
                mol, mol_name, autodock_workdir, adgpu_output_dir, grid_files
            )
            
            if result_path:
                final_results.append(result_path)
        
        return final_results

    def _generate_grids(self, meeko_output: Dict, output_dir: Path) -> Dict:
        """
        Generate AutoGrid4 grid files for docking

        Args:
            meeko_output: Dictionary containing gpf_path and pdbqt_path from protein preparation
            output_dir: Directory to save grid files

        Returns:
            Dictionary containing grid file paths and information
        """
        # Get the GPF file path from meeko output
        gpf_file = Path(meeko_output["gpf_path"])
        
        # Get AD4 parameters path
        ad4_params_path = os.environ.get("HYPERDOCK_AD4_PARAMETERS")
        if not ad4_params_path:
            raise ValueError("HYPERDOCK_AD4_PARAMETERS environment variable not set")
        
        # Read original GPF content
        with open(gpf_file, 'r') as f:
            original_content = f.read()
        
        # Write AD4 parameters path at the beginning, followed by original content
        with open(gpf_file, 'w') as f:
            f.write(f"parameter_file {ad4_params_path}\n")
            f.write(original_content)
        
        # # Copy the GPF file to the output directory
        # gpf_file_in_output_dir = output_dir / gpf_file.name
        # shutil.copy2(gpf_file, gpf_file_in_output_dir)
        #
        # # Copy the parameter file referenced in the GPF file
        # parameter_file_name = "boron-silicon-atom_par.dat"
        # original_param_file = gpf_file.parent / parameter_file_name
        # if original_param_file.exists():
        #     param_file_in_output_dir = output_dir / parameter_file_name
        #     shutil.copy2(original_param_file, param_file_in_output_dir)
        #
        # # Copy the PDBQT file referenced in the GPF file
        # pdbqt_file = Path(meeko_output["pdbqt_path"])
        # if pdbqt_file.exists():
        #     pdbqt_file_in_output_dir = output_dir / pdbqt_file.name
        #     shutil.copy2(pdbqt_file, pdbqt_file_in_output_dir)
        
        # Run autogrid4 to generate grid files
        autogrid_bin = os.environ.get("HYPERDOCK_AUTOGRID_BIN", "autogrid4")
        cmd = [autogrid_bin, "-p", gpf_file.name]
        
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(output_dir.resolve()))
        
        if result.returncode != 0:
            raise RuntimeError(f"autogrid4 failed with return code {result.returncode}: {result.stderr}")
        
        # Check that the main grid file was created
        maps_fld_file = output_dir / f"{gpf_file.stem}.maps.fld"
        if not maps_fld_file.exists():
            raise RuntimeError(f"Grid generation failed: {maps_fld_file} not found")
        
        # Get all grid files (.map files)
        map_files = list(output_dir.glob("*.map"))
        rigid_pdbqt = Path(meeko_output["pdbqt_path"])
        
        return {
            "maps_fld_file": maps_fld_file,
            "map_files": map_files,
            "rigid_pdbqt": rigid_pdbqt,
            "gpf_file": gpf_file
        }

    def _process_single_ligand(self, mol: Chem.Mol, mol_name: str, 
                             autodock_workdir: Path, adgpu_output_dir: Path, 
                             grid_files: Dict) -> Optional[Path]:
        """
        Process a single ligand through the complete AutodockGPU pipeline

        Args:
            mol: RDKit molecule object
            mol_name: Name of the molecule
            autodock_workdir: Working directory for autodock_gpu_results
            adgpu_output_dir: Directory for final output files
            grid_files: Dictionary containing grid file paths

        Returns:
            Path to final SDF file or None if processing failed
        """
        # Create individual ligand directory
        ligand_workdir = autodock_workdir / mol_name
        ligand_workdir.mkdir(exist_ok=True)
        
        # Copy grid files to ligand directory
        ligand_maps_fld = ligand_workdir / grid_files["maps_fld_file"].name
        ligand_rigid_pdbqt = ligand_workdir / grid_files["rigid_pdbqt"].name
        
        shutil.copy2(grid_files["maps_fld_file"], ligand_maps_fld)
        shutil.copy2(grid_files["rigid_pdbqt"], ligand_rigid_pdbqt)
        
        # Copy all grid map files (.map files)
        for map_file in grid_files["map_files"]:
            shutil.copy2(map_file, ligand_workdir / map_file.name)
        
        # Create ligand SDF for this individual molecule
        ligand_sdf = ligand_workdir / f"{mol_name}.sdf"
        writer = Chem.SDWriter(str(ligand_sdf))
        writer.write(mol)
        writer.close()
        
        # Step 1: Prepare ligand PDBQT
        ligand_pdbqt = ligand_workdir / "ligand.pdbqt"
        
        cmd = [
            "mk_prepare_ligand.py",
            "-i", str(ligand_sdf.resolve()),
            "-o", str(ligand_pdbqt.resolve()),
        ]
        
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=ligand_workdir)
        
        if result.returncode != 0:
            print(f"ERROR: mk_prepare_ligand failed for {mol_name}: {result.stderr}")
            return None
        
        # Step 2: Run AutoDock GPU
        dlg_file = ligand_workdir / "ligand.dlg"
        adgpu_bin = os.environ.get("HYPERDOCK_AUTODOCK_GPU_BIN")
        
        if not adgpu_bin:
            raise ValueError("HYPERDOCK_AUTODOCK_GPU_BIN environment variable not set")
        
        cmd = self._build_autodock_command(adgpu_bin, ligand_pdbqt, ligand_maps_fld, dlg_file)
        
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=ligand_workdir)
        
        if result.returncode != 0:
            print(f"ERROR: AutoDock GPU failed for {mol_name}: {result.stderr}")
            return None
        
        # Step 3: Convert DLG results to SDF
        output_sdf = ligand_workdir / f"{dlg_file.stem}_results.sdf"
        
        cmd = [
            "mk_export.py", 
            str(dlg_file.resolve()), 
            "-s", str(output_sdf.resolve()), 
            "-k"
        ]
        
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=ligand_workdir, env=os.environ.copy())
        
        if result.returncode != 0:
            print(f"ERROR: mk_export.py failed for {mol_name}: {result.stderr}")
            return None
        
        # Step 4: Process results and create final output
        if output_sdf.exists() and output_sdf.stat().st_size > 0:
            supplier = Chem.SDMolSupplier(str(output_sdf))
            ligand_results = []
            
            for pose_i, pose_mol in enumerate(supplier):
                if pose_mol is None:
                    continue
                
                pose_name = f"{mol_name}_AutodockGPU-P{pose_i+1}"
                pose_mol.SetProp("_Name", pose_name)
                
                # Extract meeko properties if available
                try:
                    meeko_dict = json.loads(pose_mol.GetProp("meeko"))
                except:
                    meeko_dict = {}
                
                result_entry = {
                    "LIGAND_ENTRY": pose_name,
                    "Molecule": pose_mol,
                    "Pose_Number": pose_i + 1
                }
                result_entry.update(meeko_dict)
                
                ligand_results.append(result_entry)
            
            if ligand_results:
                # Create DataFrame and save to final output directory
                ligand_df = pd.DataFrame(ligand_results)
                final_sdf = adgpu_output_dir / f"{mol_name}_AutodockGPU.sdf"
                PandasTools.WriteSDF(ligand_df, str(final_sdf),
                                   idName="LIGAND_ENTRY", molColName="Molecule",
                                   properties=list(ligand_df.columns))
                
                return final_sdf
            else:
                print(f"WARNING: No poses generated for {mol_name}")
                return None
        else:
            print(f"WARNING: No SDF output generated for {mol_name}")
            return None

    def _build_autodock_command(self, adgpu_bin: str, ligand_pdbqt: Path, 
                               ligand_maps_fld: Path, dlg_file: Path) -> List[str]:
        """
        Build AutodockGPU command with all parameters
        
        Args:
            adgpu_bin: Path to AutodockGPU binary
            ligand_pdbqt: Path to ligand PDBQT file
            ligand_maps_fld: Path to maps FLD file
            dlg_file: Path to output DLG file
            
        Returns:
            List of command arguments
        """
        # Core required parameters (cannot be overridden)
        cmd = [
            adgpu_bin,
            "--lfile", ligand_pdbqt.name,
            "--ffile", ligand_maps_fld.name,
            "--resnam", dlg_file.stem,
        ]
        
        # Default parameters (can be overridden by kwargs)
        cmd.extend(["--rmstol", str(self.rmstol)])
        cmd.extend(["--nrun", str(self.n_runs)])
        
        # Additional parameters from kwargs
        for param, value in self.additional_params.items():
            if value is None:
                continue
            elif isinstance(value, bool):
                if value:
                    cmd.append(f"--{param}")
            else:
                cmd.extend([f"--{param}", str(value)])
        
        return cmd

    def _validate_parameters(self):
        """Validate common AutodockGPU parameters"""
        # Protected parameters that cannot be overridden
        protected_params = {'lfile', 'ffile', 'resnam'}
        
        for param in protected_params:
            if param in self.additional_params:
                raise ValueError(f"Parameter '{param}' cannot be overridden as it's managed internally")
        
        # Validation for common parameters
        if 'devnum' in self.additional_params:
            if not isinstance(self.additional_params['devnum'], int) or self.additional_params['devnum'] < 0:
                raise ValueError("devnum must be a non-negative integer")
        
        if 'autostop' in self.additional_params:
            if not isinstance(self.additional_params['autostop'], int) or self.additional_params['autostop'] < 0:
                raise ValueError("autostop must be a non-negative integer")

    def _add_pose_numbers(self, sdf_file: Path, mol_name: str):
        """Add pose numbers to docked molecules"""
        supplier = Chem.SDMolSupplier(str(sdf_file))
        molecules = list(supplier)

        writer = Chem.SDWriter(str(sdf_file))
        for i, mol in enumerate(molecules):
            if mol is None:
                continue
            new_name = f"{mol_name}_AutodockGPU-P{i + 1}"
            mol.SetProp("_Name", new_name)
            writer.write(mol)
        writer.close()

    def _cleanup_temp_files(self, file_paths: List[Path]):
        """Clean up temporary files"""
        for file_path in file_paths:
            if file_path.exists():
                try:
                    file_path.unlink()
                except Exception as e:
                    print(f"Warning: Could not delete {file_path}: {e}")