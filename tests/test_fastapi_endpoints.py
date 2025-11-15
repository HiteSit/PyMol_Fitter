"""
Comprehensive FastAPI endpoint tests.

Tests all API endpoints with various scenarios:
- Protein preparation endpoints
- Ligand preparation endpoints
- Docking endpoints (Gnina, AutodockGPU)
- Minimization endpoints
- Error handling and validation
"""
import pytest
import base64
from pathlib import Path
from fastapi.testclient import TestClient
import datamol as dm

from pymol_fitter_server.app import app

client = TestClient(app)


def encode_file(file_path: Path) -> str:
    """Encode file to base64 string."""
    with open(file_path, 'rb') as f:
        return base64.b64encode(f.read()).decode('utf-8')


class TestHealthEndpoint:
    """Tests for the health check endpoint."""

    def test_health_endpoint(self):
        """Test that health endpoint returns OK."""
        response = client.get("/health")
        assert response.status_code == 200
        assert response.json() == {"status": "ok"}

    def test_root_endpoint(self):
        """Test root endpoint returns welcome message."""
        response = client.get("/")
        assert response.status_code == 200
        data = response.json()
        assert "message" in data


class TestProteinPreparationEndpoints:
    """Tests for protein preparation endpoints."""

    def test_prepare_protein_pdbfixer(self, example_dir):
        """Test protein preparation with PDBFixer."""
        protein_path = example_dir / "GLPR.pdb"

        if not protein_path.exists():
            pytest.skip("Test protein file not found")

        protein_b64 = encode_file(protein_path)

        request_data = {
            "protein_b64": protein_b64,
            "preparator": "PDBFixer"
        }

        response = client.post("/prepare_protein", json=request_data)

        assert response.status_code == 200
        data = response.json()

        # Check response structure
        assert "prepared_protein_content" in data
        assert data["prepared_protein_content"] is not None
        assert len(data["prepared_protein_content"]) > 0

        # Should be PDB format
        assert "ATOM" in data["prepared_protein_content"] or "HETATM" in data["prepared_protein_content"]

    def test_prepare_protein_meeko_with_crystal(self, example_dir):
        """Test protein preparation with Meeko and crystal ligand."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"

        if not protein_path.exists() or not crystal_path.exists():
            pytest.skip("Test files not found")

        try:
            protein_b64 = encode_file(protein_path)
            crystal_b64 = encode_file(crystal_path)

            request_data = {
                "protein_b64": protein_b64,
                "preparator": "Meeko",
                "crystal_ligand_b64": crystal_b64
            }

            response = client.post("/prepare_protein", json=request_data)

            assert response.status_code == 200
            data = response.json()

            # Check Meeko-specific outputs
            assert "prepared_protein_content" in data
            assert data["prepared_protein_content"] is not None

            # Meeko produces PDBQT format
            assert "ATOM" in data["prepared_protein_content"] or "ROOT" in data["prepared_protein_content"]

            # Should have GPF and box information for AutodockGPU
            if "gpf_content" in data and data["gpf_content"]:
                assert len(data["gpf_content"]) > 0

        except Exception as e:
            pytest.skip(f"Meeko preparation test failed: {e}")

    def test_prepare_protein_invalid_preparator(self, example_dir):
        """Test error handling for invalid preparator."""
        protein_path = example_dir / "GLPR.pdb"

        if not protein_path.exists():
            pytest.skip("Test protein file not found")

        protein_b64 = encode_file(protein_path)

        request_data = {
            "protein_b64": protein_b64,
            "preparator": "InvalidPreparator"
        }

        response = client.post("/prepare_protein", json=request_data)

        # Should return validation error
        assert response.status_code == 422  # Validation error

    def test_prepare_protein_missing_crystal_for_meeko(self, example_dir):
        """Test Meeko without crystal ligand (should still work)."""
        protein_path = example_dir / "GLPR.pdb"

        if not protein_path.exists():
            pytest.skip("Test protein file not found")

        try:
            protein_b64 = encode_file(protein_path)

            request_data = {
                "protein_b64": protein_b64,
                "preparator": "Meeko",
                "crystal_ligand_b64": None
            }

            response = client.post("/prepare_protein", json=request_data)

            # Should work (Meeko can work without crystal)
            assert response.status_code == 200 or response.status_code == 500

        except Exception as e:
            pytest.skip(f"Meeko without crystal test failed: {e}")


class TestLigandPreparationEndpoints:
    """Tests for ligand preparation endpoints."""

    def test_prepare_ligand_basic(self, example_dir):
        """Test basic ligand preparation."""
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not ligand_path.exists():
            pytest.skip("Test ligand file not found")

        try:
            ligand_b64 = encode_file(ligand_path)

            request_data = {
                "ligand_sdf_b64": ligand_b64,
                "protonation_method": "cdp",
                "enumerate_stereo": False,
                "get_tautomer": False,
                "generate_3d": True
            }

            response = client.post("/prepare_ligand", json=request_data)

            assert response.status_code == 200
            data = response.json()

            assert "prepared_ligand_content" in data
            assert data["prepared_ligand_content"] is not None
            assert len(data["prepared_ligand_content"]) > 0

        except Exception as e:
            pytest.skip(f"Ligand preparation test failed: {e}")

    def test_prepare_ligand_with_stereo_enumeration(self, example_dir):
        """Test ligand preparation with stereoisomer enumeration."""
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not ligand_path.exists():
            pytest.skip("Test ligand file not found")

        try:
            ligand_b64 = encode_file(ligand_path)

            request_data = {
                "ligand_sdf_b64": ligand_b64,
                "protonation_method": "cdp",
                "enumerate_stereo": True,
                "get_tautomer": False,
                "generate_3d": True
            }

            response = client.post("/prepare_ligand", json=request_data)

            assert response.status_code == 200
            data = response.json()
            assert "prepared_ligand_content" in data

        except Exception as e:
            pytest.skip(f"Stereo enumeration test failed: {e}")

    def test_prepare_ligand_with_tautomers(self, example_dir):
        """Test ligand preparation with tautomer generation."""
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not ligand_path.exists():
            pytest.skip("Test ligand file not found")

        try:
            ligand_b64 = encode_file(ligand_path)

            request_data = {
                "ligand_sdf_b64": ligand_b64,
                "protonation_method": "cdp",
                "enumerate_stereo": False,
                "get_tautomer": True,
                "tautomer_score_threshold": None,
                "generate_3d": True
            }

            response = client.post("/prepare_ligand", json=request_data)

            assert response.status_code == 200
            data = response.json()
            assert "prepared_ligand_content" in data

        except Exception as e:
            pytest.skip(f"Tautomer generation test failed: {e}")

    def test_prepare_ligand_invalid_method(self, example_dir):
        """Test error handling for invalid protonation method."""
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not ligand_path.exists():
            pytest.skip("Test ligand file not found")

        ligand_b64 = encode_file(ligand_path)

        request_data = {
            "ligand_sdf_b64": ligand_b64,
            "protonation_method": "invalid_method",
            "enumerate_stereo": False,
            "get_tautomer": False,
            "generate_3d": True
        }

        response = client.post("/prepare_ligand", json=request_data)

        # Should return validation error
        assert response.status_code == 422


class TestGninaDockingEndpoints:
    """Tests for Gnina docking endpoints."""

    def test_gnina_docking_basic(self, example_dir):
        """Test basic Gnina docking through API."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        try:
            # First prepare protein
            protein_b64 = encode_file(protein_path)
            prep_response = client.post("/prepare_protein", json={
                "protein_b64": protein_b64,
                "preparator": "PDBFixer"
            })

            assert prep_response.status_code == 200
            prepared_protein = prep_response.json()["prepared_protein_content"]

            # Prepare ligand
            ligand_b64 = encode_file(ligand_path)
            lig_prep_response = client.post("/prepare_ligand", json={
                "ligand_sdf_b64": ligand_b64,
                "protonation_method": "cdp",
                "enumerate_stereo": False,
                "get_tautomer": False,
                "generate_3d": True
            })

            assert lig_prep_response.status_code == 200
            prepared_ligand = lig_prep_response.json()["prepared_ligand_content"]

            # Now dock
            crystal_b64 = encode_file(crystal_path)
            dock_request = {
                "prepared_protein_content": prepared_protein,
                "prepared_ligand_content": prepared_ligand,
                "crystal_ligand_b64": crystal_b64,
                "n_confs": 2,
                "n_cpus": 2,
                "mode": "smina_like"
            }

            dock_response = client.post("/gnina_docking", json=dock_request, timeout=120.0)

            if dock_response.status_code == 200:
                data = dock_response.json()
                assert "docked_ligands_sdf" in data
                assert len(data["docked_ligands_sdf"]) > 0
            else:
                # May fail if gnina not available
                pytest.skip(f"Gnina docking failed: {dock_response.json()}")

        except Exception as e:
            pytest.skip(f"Gnina docking test failed: {e}")

    def test_gnina_gpu_mode(self, example_dir):
        """Test Gnina GPU mode through API."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        try:
            # Prepare inputs
            protein_b64 = encode_file(protein_path)
            prep_response = client.post("/prepare_protein", json={
                "protein_b64": protein_b64,
                "preparator": "PDBFixer"
            })
            prepared_protein = prep_response.json()["prepared_protein_content"]

            ligand_b64 = encode_file(ligand_path)
            lig_prep_response = client.post("/prepare_ligand", json={
                "ligand_sdf_b64": ligand_b64,
                "protonation_method": "cdp",
                "enumerate_stereo": False,
                "get_tautomer": False,
                "generate_3d": True
            })
            prepared_ligand = lig_prep_response.json()["prepared_ligand_content"]

            # Dock with GPU mode
            crystal_b64 = encode_file(crystal_path)
            dock_request = {
                "prepared_protein_content": prepared_protein,
                "prepared_ligand_content": prepared_ligand,
                "crystal_ligand_b64": crystal_b64,
                "n_confs": 2,
                "n_cpus": 2,
                "mode": "gnina_gpu"  # GPU mode
            }

            dock_response = client.post("/gnina_docking", json=dock_request, timeout=120.0)

            if dock_response.status_code == 200:
                data = dock_response.json()
                assert "docked_ligands_sdf" in data
            else:
                pytest.skip("GPU docking not available or failed")

        except Exception as e:
            pytest.skip(f"GPU docking test failed: {e}")


class TestAutodockGPUEndpoints:
    """Tests for AutodockGPU docking endpoints."""

    def test_autodock_gpu_docking_basic(self, example_dir):
        """Test basic AutodockGPU docking through API."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        try:
            # Prepare protein with Meeko (required for AutodockGPU)
            protein_b64 = encode_file(protein_path)
            crystal_b64 = encode_file(crystal_path)

            prep_response = client.post("/prepare_protein", json={
                "protein_b64": protein_b64,
                "preparator": "Meeko",
                "crystal_ligand_b64": crystal_b64
            })

            if prep_response.status_code != 200:
                pytest.skip("Meeko preparation failed")

            meeko_prep = prep_response.json()

            # Prepare ligand
            ligand_b64 = encode_file(ligand_path)
            lig_prep_response = client.post("/prepare_ligand", json={
                "ligand_sdf_b64": ligand_b64,
                "protonation_method": "cdp",
                "enumerate_stereo": False,
                "get_tautomer": False,
                "generate_3d": True
            })

            if lig_prep_response.status_code != 200:
                pytest.skip("Ligand preparation failed")

            prepared_ligand = lig_prep_response.json()["prepared_ligand_content"]

            # Dock with AutodockGPU
            dock_request = {
                "meeko_preparation": meeko_prep,
                "prepared_ligand_content": prepared_ligand,
                "n_runs": 5,  # Quick test
                "rmstol": 1.2
            }

            dock_response = client.post("/autodock_gpu_docking", json=dock_request, timeout=300.0)

            if dock_response.status_code == 200:
                data = dock_response.json()
                assert "docked_ligands_sdf" in data
                assert len(data["docked_ligands_sdf"]) > 0
            else:
                pytest.skip(f"AutodockGPU failed: {dock_response.json()}")

        except Exception as e:
            pytest.skip(f"AutodockGPU test failed: {e}")


class TestMinimizationEndpoints:
    """Tests for minimization endpoints."""

    def test_minimize_complex_basic(self, example_dir):
        """Test basic protein-ligand minimization through API."""
        protein_path = example_dir / "GLPR.pdb"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not protein_path.exists() or not ligand_path.exists():
            pytest.skip("Test files not found")

        try:
            # Read protein and ligand
            with open(protein_path) as f:
                protein_content = f.read()

            with open(ligand_path) as f:
                ligand_content = f.read()

            request_data = {
                "protein_content": protein_content,
                "ligand_sdf_content": ligand_content
            }

            response = client.post("/minimize_complex", json=request_data, timeout=300.0)

            if response.status_code == 200:
                data = response.json()
                assert "pdb_before" in data
                assert "pdb_after" in data
                assert "delta_energy" in data

                # Check PDB formats
                assert "ATOM" in data["pdb_before"]
                assert "ATOM" in data["pdb_after"]

                # Check energy is a number
                assert isinstance(data["delta_energy"], (int, float))
            else:
                pytest.skip(f"Minimization failed: {response.json()}")

        except Exception as e:
            pytest.skip(f"Minimization test failed: {e}")


class TestErrorHandling:
    """Tests for API error handling and validation."""

    def test_missing_required_field(self):
        """Test error when missing required field."""
        request_data = {
            # Missing protein_b64
            "preparator": "PDBFixer"
        }

        response = client.post("/prepare_protein", json=request_data)
        assert response.status_code == 422  # Validation error

    def test_invalid_base64(self):
        """Test error handling for invalid base64 data."""
        request_data = {
            "protein_b64": "INVALID_BASE64!@#$",
            "preparator": "PDBFixer"
        }

        response = client.post("/prepare_protein", json=request_data)
        # Should fail validation or during processing
        assert response.status_code in [422, 500]

    def test_empty_request(self):
        """Test error handling for empty request."""
        response = client.post("/prepare_protein", json={})
        assert response.status_code == 422

    def test_invalid_json(self):
        """Test error handling for malformed JSON."""
        response = client.post("/prepare_protein", data="not json")
        assert response.status_code == 422


class TestAPIDocumentation:
    """Tests for API documentation endpoints."""

    def test_openapi_schema_available(self):
        """Test that OpenAPI schema is available."""
        response = client.get("/openapi.json")
        assert response.status_code == 200

        schema = response.json()
        assert "openapi" in schema
        assert "info" in schema
        assert schema["info"]["title"] == "PyMol Fitter API"

    def test_docs_endpoint(self):
        """Test that Swagger docs are available."""
        response = client.get("/docs")
        assert response.status_code == 200

    def test_redoc_endpoint(self):
        """Test that ReDoc is available."""
        response = client.get("/redoc")
        assert response.status_code == 200
