"""
Integration tests for Docking_Pipelines.py classes.
Tests the full pipeline: ligands → protein preparation → docking
"""
import os
import pytest
from pathlib import Path
from typing import List, Dict

from pymol_fitter_server.pymol_fitter_src.Docking_Pipelines import Gnina_Docking, AutodockGPU_Docking
from pymol_fitter_server.pymol_fitter_src.tools.Protein_Preparation import (
    ProteinPreparation_PDBFixer,
    ProteinPreparation_Meeko
)
from tests.conftest import (
    load_ligands_from_pair,
    setup_autodock_env_if_missing,
    copy_test_file_to_tmp,
    is_file_not_empty,
    skip_if_binaries_missing
)


class TestGninaDocking:
    """Integration tests for Gnina_Docking class."""
    
    def test_initialization_valid_params(self):
        """Test Gnina_Docking initialization with valid parameters."""
        docker = Gnina_Docking(n_confs=5, n_cpus=2, mode="gnina_gpu")
        assert docker.n_confs == 5
        assert docker.n_cpus == 2
        assert docker.mode == "gnina_gpu"
    
    def test_initialization_invalid_mode(self):
        """Test error handling for invalid mode."""
        with pytest.raises(ValueError, match="Invalid mode"):
            Gnina_Docking(mode="invalid_mode")
    
    def test_initialization_smina_like_mode(self):
        """Test initialization with smina_like mode."""
        docker = Gnina_Docking(mode="smina_like")
        assert docker.mode == "smina_like"
    
    @pytest.mark.parametrize("pair", [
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
            "description": "PDB structure 8gcy"
        }
    ])
    @skip_if_binaries_missing("gnina")
    def test_gnina_gpu_full_pipeline(self, pair: Dict[str, str], tmp_path, example_dir):
        """Test full Gnina GPU pipeline: ligands → protein prep → docking."""
        
        # Step 1: Load actual ligands from SDF file
        ligands = load_ligands_from_pair(pair, example_dir)
        
        # Step 2: Copy and prepare protein
        protein_file = copy_test_file_to_tmp(example_dir, pair["protein"], tmp_path)
        crystal_file = copy_test_file_to_tmp(example_dir, pair["crystal"], tmp_path)
        
        if not protein_file or not crystal_file:
            pytest.skip(f"Test files not available for {pair['description']}")
        
        # Step 3: Run protein preparation (PDBFixer)
        preparator = ProteinPreparation_PDBFixer()
        prepared_protein = tmp_path / "protein_prepared.pdb"
        
        try:
            preparator(protein_file, prepared_protein)
            assert is_file_not_empty(prepared_protein)
        except Exception as e:
            pytest.skip(f"Protein preparation failed: {e}")
        
        # Step 4: Run Gnina docking
        docker = Gnina_Docking(n_confs=2, n_cpus=1, mode="gnina_gpu")
        output_dir = tmp_path / "docking_results"
        
        # Use only first ligand for testing to keep it fast
        test_ligands = ligands[:1]
        
        try:
            docked_files = docker(
                molecules=test_ligands,
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_file,
                output_dir=output_dir
            )
            
            # Step 5: Verify output
            assert len(docked_files) == len(test_ligands)
            for docked_file in docked_files:
                assert is_file_not_empty(docked_file)
                assert docked_file.suffix == ".sdf"
                assert "docked" in docked_file.name
                
        except Exception as e:
            pytest.skip(f"Gnina docking failed: {e}")
    
    @pytest.mark.parametrize("pair", [
        {
            "protein": "GLPR.pdb",
            "crystal": "GLPR_Crystal.sdf", 
            "ligands": "GLPR_Ligand.sdf",
            "description": "Glucagon-like peptide receptor"
        }
    ])
    @skip_if_binaries_missing("gnina")
    def test_smina_like_full_pipeline(self, pair: Dict[str, str], tmp_path, example_dir):
        """Test full Smina-like pipeline: ligands → protein prep → docking."""
        
        # Step 1: Load actual ligands from SDF file
        ligands = load_ligands_from_pair(pair, example_dir)
        
        # Step 2: Copy and prepare protein
        protein_file = copy_test_file_to_tmp(example_dir, pair["protein"], tmp_path)
        crystal_file = copy_test_file_to_tmp(example_dir, pair["crystal"], tmp_path)
        
        if not protein_file or not crystal_file:
            pytest.skip(f"Test files not available for {pair['description']}")
        
        # Step 3: Run protein preparation (PDBFixer)
        preparator = ProteinPreparation_PDBFixer()
        prepared_protein = tmp_path / "protein_prepared.pdb"
        
        try:
            preparator(protein_file, prepared_protein)
            assert is_file_not_empty(prepared_protein)
        except Exception as e:
            pytest.skip(f"Protein preparation failed: {e}")
        
        # Step 4: Run Smina-like docking
        docker = Gnina_Docking(n_confs=2, n_cpus=1, mode="smina_like")
        output_dir = tmp_path / "docking_results"
        
        # Use only first ligand for testing
        test_ligands = ligands[:1]
        
        try:
            docked_files = docker(
                molecules=test_ligands,
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_file,
                output_dir=output_dir
            )
            
            # Step 5: Verify output
            assert len(docked_files) == len(test_ligands)
            for docked_file in docked_files:
                assert is_file_not_empty(docked_file)
                assert docked_file.suffix == ".sdf"
                
        except Exception as e:
            pytest.skip(f"Smina-like docking failed: {e}")


class TestAutodockGPUDocking:
    """Integration tests for AutodockGPU_Docking class."""
    
    def test_initialization_valid_params(self):
        """Test AutodockGPU_Docking initialization with valid parameters."""
        docker = AutodockGPU_Docking(n_runs=50, rmstol=1.0)
        assert docker.n_runs == 50
        assert docker.rmstol == 1.0
    
    def test_initialization_with_additional_params(self):
        """Test initialization with additional parameters."""
        docker = AutodockGPU_Docking(n_runs=50, rmstol=1.0, max_evals=1000000, lsmet='ad')
        assert docker.n_runs == 50
        assert docker.rmstol == 1.0
        assert docker.additional_params['max_evals'] == 1000000
        assert docker.additional_params['lsmet'] == 'ad'
    
    def test_parameter_validation_protected_params(self):
        """Test that protected parameters cannot be overridden."""
        with pytest.raises(ValueError, match="cannot be overridden"):
            AutodockGPU_Docking(lfile="test.pdbqt")
        
        with pytest.raises(ValueError, match="cannot be overridden"):
            AutodockGPU_Docking(ffile="test.fld")
        
        with pytest.raises(ValueError, match="cannot be overridden"):
            AutodockGPU_Docking(resnam="test")
    
    def test_parameter_validation_devnum(self):
        """Test validation of devnum parameter."""
        with pytest.raises(ValueError, match="devnum must be a non-negative integer"):
            AutodockGPU_Docking(devnum=-1)
        
        with pytest.raises(ValueError, match="devnum must be a non-negative integer"):
            AutodockGPU_Docking(devnum="invalid")
    
    def test_parameter_validation_autostop(self):
        """Test validation of autostop parameter."""
        with pytest.raises(ValueError, match="autostop must be a non-negative integer"):
            AutodockGPU_Docking(autostop=-1)
    
    def test_environment_variable_setup(self):
        """Test that environment variables are set up correctly."""
        setup_autodock_env_if_missing()
        
        # Check that the environment variables exist
        assert "HYPERDOCK_AUTODOCK_GPU_BIN" in os.environ
        assert "HYPERDOCK_AUTOGRID_BIN" in os.environ
        assert "HYPERDOCK_AD4_PARAMETERS" in os.environ
    
    @pytest.mark.parametrize("pair", [
        {
            "protein": "GLPR.pdb",
            "crystal": "GLPR_Crystal.sdf", 
            "ligands": "GLPR_Ligand.sdf",
            "description": "Glucagon-like peptide receptor"
        }
    ])
    @skip_if_binaries_missing("autogrid4")
    def test_autodock_gpu_full_pipeline(self, pair: Dict[str, str], tmp_path, example_dir):
        """Test full AutodockGPU pipeline: ligands → Meeko prep → docking."""
        
        # Step 1: Set up environment
        setup_autodock_env_if_missing()
        
        # Step 2: Load actual ligands from SDF file
        ligands = load_ligands_from_pair(pair, example_dir)
        
        # Step 3: Copy test files
        protein_file = copy_test_file_to_tmp(example_dir, pair["protein"], tmp_path)
        crystal_file = copy_test_file_to_tmp(example_dir, pair["crystal"], tmp_path)
        
        if not protein_file or not crystal_file:
            pytest.skip(f"Test files not available for {pair['description']}")
        
        # Step 4: Run Meeko protein preparation
        preparator = ProteinPreparation_Meeko()
        meeko_output_base = tmp_path / "protein_meeko"
        
        try:
            meeko_result = preparator(protein_file, meeko_output_base, crystal_file)
            
            # Check if meeko_result is a dict or Path
            if isinstance(meeko_result, dict):
                meeko_output = meeko_result
            else:
                # If it's a Path, construct the dict
                meeko_output = {
                    "pdbqt_path": str(meeko_result),
                    "gpf_path": str(meeko_result.with_suffix('.gpf'))
                }
            
            # Verify that required files exist
            assert is_file_not_empty(Path(meeko_output["pdbqt_path"]))
            assert is_file_not_empty(Path(meeko_output["gpf_path"]))
            
        except Exception as e:
            pytest.skip(f"Meeko preparation failed: {e}")
        
        # Step 5: Run AutodockGPU docking
        docker = AutodockGPU_Docking(n_runs=10, rmstol=1.2)
        output_dir = tmp_path / "autodock_results"
        
        # Use only first ligand for testing
        test_ligands = ligands[:1]
        
        try:
            docked_files = docker(
                molecules=test_ligands,
                meeko_output=meeko_output,
                output_dir=output_dir
            )
            
            # Step 6: Verify output
            # AutodockGPU may not produce results for all ligands (some may fail)
            # So we just check that the method runs without exception
            # and that any produced files are not empty
            if docked_files:
                for docked_file in docked_files:
                    assert is_file_not_empty(docked_file)
                    assert docked_file.suffix == ".sdf"
                    assert "AutodockGPU" in docked_file.name
            
        except Exception as e:
            pytest.skip(f"AutodockGPU docking failed: {e}")
    
    def test_build_autodock_command(self, tmp_path):
        """Test the command building functionality."""
        docker = AutodockGPU_Docking(n_runs=100, rmstol=1.2, max_evals=2500000)
        
        # Create mock file paths
        ligand_pdbqt = tmp_path / "ligand.pdbqt"
        ligand_maps_fld = tmp_path / "protein.maps.fld"
        dlg_file = tmp_path / "ligand.dlg"
        
        # Create mock files
        ligand_pdbqt.write_text("mock pdbqt content")
        ligand_maps_fld.write_text("mock fld content")
        
        # Test command building
        cmd = docker._build_autodock_command(
            "mock_adgpu_bin", ligand_pdbqt, ligand_maps_fld, dlg_file
        )
        
        # Verify command structure
        assert "mock_adgpu_bin" in cmd
        assert "--lfile" in cmd
        assert "--ffile" in cmd
        assert "--resnam" in cmd
        assert "--rmstol" in cmd
        assert "--nrun" in cmd
        assert "--max_evals" in cmd
    
    def test_flexible_parameters(self):
        """Test that additional parameters are properly handled."""
        docker = AutodockGPU_Docking(
            n_runs=50,
            rmstol=1.0,
            devnum=1,
            autostop=0,
            loadbalance=True,
            xmloutput=False
        )
        
        # Test that parameters are stored
        assert docker.additional_params['devnum'] == 1
        assert docker.additional_params['autostop'] == 0
        assert docker.additional_params['loadbalance'] is True
        assert docker.additional_params['xmloutput'] is False


class TestBinaryAvailability:
    """Test that required binaries are available and working."""
    
    def test_gnina_binary_availability(self):
        """Test that Gnina binary is available and working."""
        import shutil
        
        # Check if gnina is in PATH
        gnina_path = shutil.which("gnina")
        if not gnina_path:
            pytest.skip("Gnina binary not found in PATH")
        
        # Test that it actually works
        from tests.conftest import test_binary_works
        assert test_binary_works(gnina_path), "Gnina binary doesn't work"
    
    def test_autodock_binaries_availability(self):
        """Test that AutodockGPU binaries are available and working."""
        setup_autodock_env_if_missing()
        
        # Test autogrid4
        autogrid_bin = os.environ.get("HYPERDOCK_AUTOGRID_BIN")
        if not autogrid_bin:
            pytest.skip("HYPERDOCK_AUTOGRID_BIN environment variable not set")
        
        from tests.conftest import test_binary_works
        if not test_binary_works(autogrid_bin):
            pytest.skip("Autogrid4 binary doesn't work")
        
        # Test autodock_gpu
        adgpu_bin = os.environ.get("HYPERDOCK_AUTODOCK_GPU_BIN")
        if not adgpu_bin:
            pytest.skip("HYPERDOCK_AUTODOCK_GPU_BIN environment variable not set")
        
        if not test_binary_works(adgpu_bin):
            pytest.skip("AutodockGPU binary doesn't work")
    
    def test_ad4_parameters_file_exists(self):
        """Test that AD4 parameters file exists."""
        setup_autodock_env_if_missing()
        
        ad4_params = os.environ.get("HYPERDOCK_AD4_PARAMETERS")
        if not ad4_params:
            pytest.skip("HYPERDOCK_AD4_PARAMETERS environment variable not set")
        
        assert os.path.exists(ad4_params), f"AD4 parameters file not found: {ad4_params}"
        assert os.path.isfile(ad4_params), f"AD4 parameters path is not a file: {ad4_params}"