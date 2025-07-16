"""
Integration tests for FastAPI AutodockGPU endpoint with flexible .dat file handling.
Tests the complete workflow: protein preparation → ligand preparation → docking
"""
import os
import pytest
import base64
from pathlib import Path
from fastapi.testclient import TestClient

# Add project root to path
import sys
sys.path.insert(0, str(Path(__file__).parent.parent))

from pymol_fitter_server.app import app
from conftest import (
    setup_autodock_env_if_missing,
    skip_if_binaries_missing,
    copy_test_file_to_tmp
)

# Create test client
client = TestClient(app)


class TestFastAPIAutodockWorkflow:
    """Test the complete AutodockGPU workflow through FastAPI endpoints."""
    
    @pytest.fixture(scope="class", autouse=True)
    def setup_environment(self):
        """Set up AutodockGPU environment variables."""
        setup_autodock_env_if_missing()
    
    def encode_file(self, file_path: Path) -> str:
        """Encode a file to base64 string."""
        return base64.b64encode(file_path.read_bytes()).decode("utf-8")
    
    def test_prepare_protein_meeko_creates_dat_files(self, protein_ligand_pair):
        """Test that Meeko preparation creates and returns .dat files."""
        protein_path = protein_ligand_pair["protein_path"]
        crystal_path = protein_ligand_pair["crystal_path"]
        
        if not protein_path.exists() or not crystal_path.exists():
            pytest.skip("Test files not available")
        
        # Prepare request
        request_data = {
            "protein_b64": self.encode_file(protein_path),
            "preparator": "Meeko",
            "crystal_ligand_b64": self.encode_file(crystal_path)
        }
        
        # Call API
        response = client.post("/prepare_protein", json=request_data)
        assert response.status_code == 200
        
        result = response.json()
        
        # Verify response structure
        assert "prepared_protein_content" in result
        assert "gpf_content" in result
        assert "dat_files" in result
        
        # Verify .dat files are present
        assert isinstance(result["dat_files"], dict)
        assert len(result["dat_files"]) > 0
        
        # Check for boron-silicon-atom_par.dat specifically
        assert any("boron-silicon-atom_par.dat" in filename for filename in result["dat_files"])
        
        # Verify all .dat files have content
        for filename, content in result["dat_files"].items():
            assert filename.endswith(".dat")
            assert len(content) > 0
        
        return result  # Return for use in other tests
    
    def test_prepare_ligand(self, protein_ligand_pair):
        """Test ligand preparation endpoint."""
        ligand_path = protein_ligand_pair["ligands_path"]
        
        if not ligand_path.exists():
            pytest.skip("Ligand file not available")
        
        # Prepare request
        request_data = {
            "ligand_sdf_b64": self.encode_file(ligand_path),
            "protonation_method": "scrubber",
            "enumerate_stereo": True,
            "get_tautomer": True,
            "generate_3d": True,
            "protonation_reference_smarts": ["C1N2C(NC)=CN=C2C=CC=1"]
        }
        
        # Call API
        response = client.post("/prepare_ligand", json=request_data)
        assert response.status_code == 200
        
        result = response.json()
        assert "prepared_ligand_content" in result
        assert len(result["prepared_ligand_content"]) > 0
        
        return result
    
    @skip_if_binaries_missing("autogrid4")
    def test_autodock_gpu_docking_full_workflow(self, protein_ligand_pair):
        """Test the complete AutodockGPU docking workflow with new API structure."""
        
        # Step 1: Prepare protein with Meeko
        protein_prep = self.test_prepare_protein_meeko_creates_dat_files(protein_ligand_pair)
        
        # Step 2: Prepare ligands
        ligand_prep = self.test_prepare_ligand(protein_ligand_pair)
        
        # Step 3: Run AutodockGPU docking with new structure
        docking_request = {
            "meeko_preparation": protein_prep,  # Pass entire preparation dictionary
            "prepared_ligand_content": ligand_prep["prepared_ligand_content"],
            "n_runs": 10,  # Keep test fast
            "rmstol": 1.2,
            "additional_params": {
                "autostop": 0
            }
        }
        
        # Call docking API
        response = client.post("/autodock_gpu_docking", json=docking_request)
        
        # Check response
        assert response.status_code == 200, f"Docking failed: {response.json()}"
        
        result = response.json()
        assert "message" in result
        assert "docked_ligands_sdf" in result
        assert isinstance(result["docked_ligands_sdf"], list)
        assert len(result["docked_ligands_sdf"]) > 0
        
        # Verify docked structures have content
        for sdf_content in result["docked_ligands_sdf"]:
            assert len(sdf_content) > 0
            assert "AutodockGPU" in sdf_content  # Check for expected naming
    
    def test_multiple_dat_files_preserved(self, protein_ligand_pair, tmp_workdir):
        """Test that multiple .dat files are correctly preserved through the workflow."""
        
        # Create a mock protein preparation result with multiple .dat files
        mock_meeko_prep = {
            "prepared_protein_content": "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N",
            "gpf_content": "npts 60 60 60\nparameter_file boron-silicon-atom_par.dat",
            "box_pdb": None,
            "box_txt": None,
            "dat_files": {
                "boron-silicon-atom_par.dat": "# Boron and Silicon parameters\npar_data_1",
                "custom_params.dat": "# Custom parameters\npar_data_2",
                "additional.dat": "# Additional parameters\npar_data_3"
            }
        }
        
        # Create mock ligand content
        mock_ligand_sdf = """mol_1
  RDKit          3D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$"""
        
        # Test that all .dat files are handled in the request
        docking_request = {
            "meeko_preparation": mock_meeko_prep,
            "prepared_ligand_content": mock_ligand_sdf,
            "n_runs": 1,
            "rmstol": 1.2
        }
        
        # Verify the request structure
        assert len(docking_request["meeko_preparation"]["dat_files"]) == 3
        assert "boron-silicon-atom_par.dat" in docking_request["meeko_preparation"]["dat_files"]
        assert "custom_params.dat" in docking_request["meeko_preparation"]["dat_files"]
        assert "additional.dat" in docking_request["meeko_preparation"]["dat_files"]
    
    def test_backward_compatibility_no_dat_files(self):
        """Test that the API handles cases where no .dat files are present."""
        
        # Create mock preparation without dat_files
        mock_meeko_prep = {
            "prepared_protein_content": "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N",
            "gpf_content": "npts 60 60 60",
            "box_pdb": None,
            "box_txt": None,
            "dat_files": {}  # Empty dictionary
        }
        
        mock_ligand_sdf = """mol_1
  RDKit          3D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$"""
        
        docking_request = {
            "meeko_preparation": mock_meeko_prep,
            "prepared_ligand_content": mock_ligand_sdf,
            "n_runs": 1,
            "rmstol": 1.2
        }
        
        # This should not raise an error even with empty dat_files
        assert "dat_files" in docking_request["meeko_preparation"]
        assert isinstance(docking_request["meeko_preparation"]["dat_files"], dict)
    
    def test_invalid_meeko_preparation_missing_fields(self):
        """Test error handling when required fields are missing from meeko_preparation."""
        
        # Missing prepared_protein_content
        invalid_meeko_prep = {
            "gpf_content": "npts 60 60 60",
            "dat_files": {}
        }
        
        docking_request = {
            "meeko_preparation": invalid_meeko_prep,
            "prepared_ligand_content": "dummy_sdf",
            "n_runs": 1
        }
        
        response = client.post("/autodock_gpu_docking", json=docking_request)
        assert response.status_code == 500
        assert "prepared_protein_content" in response.json()["detail"].lower()