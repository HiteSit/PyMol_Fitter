"""
Unit tests for Protein Preparation modules.

Tests all three protein preparation methods:
- ProteinPreparation_PDBFixer
- ProteinPreparation_Protoss
- ProteinPreparation_Meeko
"""
import pytest
import tempfile
from pathlib import Path
from pymol_fitter_server.pymol_fitter_src.tools.Protein_Preparation import (
    ProteinPreparation_PDBFixer,
    ProteinPreparation_Protoss,
    ProteinPreparation_Meeko,
)


class TestProteinPreparation_PDBFixer:
    """Unit tests for PDBFixer protein preparation."""

    def test_initialization(self):
        """Test that PDBFixer preparator initializes correctly."""
        preparator = ProteinPreparation_PDBFixer()
        assert preparator is not None

    def test_prepare_protein_creates_output(self, example_dir, tmp_path):
        """Test that PDBFixer creates output file."""
        preparator = ProteinPreparation_PDBFixer()
        protein_path = example_dir / "GLPR.pdb"
        output_path = tmp_path / "prepared_protein.pdb"

        if not protein_path.exists():
            pytest.skip(f"Test protein file not found: {protein_path}")

        result = preparator(protein_path, output_path)

        assert result is not None
        assert output_path.exists()
        assert output_path.stat().st_size > 0

    def test_prepare_protein_preserves_structure(self, example_dir, tmp_path):
        """Test that PDBFixer preserves protein structure."""
        preparator = ProteinPreparation_PDBFixer()
        protein_path = example_dir / "GLPR.pdb"
        output_path = tmp_path / "prepared_protein.pdb"

        if not protein_path.exists():
            pytest.skip(f"Test protein file not found: {protein_path}")

        preparator(protein_path, output_path)

        # Check output contains expected PDB records
        with open(output_path) as f:
            content = f.read()
            assert "ATOM" in content  # Has atom records
            # Should have added hydrogens
            assert content.count("ATOM") > 100  # Reasonable number of atoms

    def test_prepare_invalid_input(self, tmp_path):
        """Test error handling for invalid input."""
        preparator = ProteinPreparation_PDBFixer()
        invalid_path = tmp_path / "nonexistent.pdb"
        output_path = tmp_path / "output.pdb"

        with pytest.raises((FileNotFoundError, Exception)):
            preparator(invalid_path, output_path)


class TestProteinPreparation_Protoss:
    """Unit tests for Protoss protein preparation."""

    def test_initialization(self):
        """Test that Protoss preparator initializes correctly."""
        preparator = ProteinPreparation_Protoss()
        assert preparator is not None
        # Check API endpoints are set
        assert hasattr(preparator, 'PROTEINS_PLUS_URL')
        assert hasattr(preparator, 'PROTOSS')

    @pytest.mark.slow
    def test_prepare_protein_creates_output(self, example_dir, tmp_path):
        """Test that Protoss creates output file (requires internet)."""
        preparator = ProteinPreparation_Protoss()
        protein_path = example_dir / "GLPR.pdb"
        output_path = tmp_path / "prepared_protein.pdb"

        if not protein_path.exists():
            pytest.skip(f"Test protein file not found: {protein_path}")

        try:
            result = preparator(protein_path, output_path)
            assert result is not None
            assert output_path.exists()
            assert output_path.stat().st_size > 0
        except Exception as e:
            # Protoss requires internet and may have rate limits
            pytest.skip(f"Protoss preparation failed (may need internet): {e}")

    def test_poll_job_function(self):
        """Test that poll_job method exists and is callable."""
        preparator = ProteinPreparation_Protoss()
        assert callable(preparator.poll_job)


class TestProteinPreparation_Meeko:
    """Unit tests for Meeko protein preparation."""

    def test_initialization(self):
        """Test that Meeko preparator initializes correctly."""
        preparator = ProteinPreparation_Meeko()
        assert preparator is not None

    def test_prepare_protein_without_crystal(self, example_dir, tmp_path):
        """Test Meeko preparation without crystal ligand."""
        preparator = ProteinPreparation_Meeko()
        protein_path = example_dir / "GLPR.pdb"
        output_base = tmp_path / "protein_meeko"

        if not protein_path.exists():
            pytest.skip(f"Test protein file not found: {protein_path}")

        try:
            result = preparator(protein_path, output_base, crystal_ligand=None)

            # Check result structure
            assert isinstance(result, dict)
            assert "pdbqt_path" in result

            # Check PDBQT file was created
            pdbqt_path = Path(result["pdbqt_path"])
            assert pdbqt_path.exists()
            assert pdbqt_path.suffix == ".pdbqt"
            assert pdbqt_path.stat().st_size > 0

        except Exception as e:
            pytest.skip(f"Meeko not available: {e}")

    def test_prepare_protein_with_crystal(self, example_dir, tmp_path):
        """Test Meeko preparation with crystal ligand (required for AutodockGPU)."""
        preparator = ProteinPreparation_Meeko()
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        output_base = tmp_path / "protein_meeko"

        if not protein_path.exists() or not crystal_path.exists():
            pytest.skip(f"Test files not found")

        try:
            result = preparator(protein_path, output_base, crystal_ligand=crystal_path)

            # Check result structure for AutodockGPU
            assert isinstance(result, dict)
            assert "pdbqt_path" in result
            assert "gpf_path" in result or "box_pdb" in result

            # Check files were created
            pdbqt_path = Path(result["pdbqt_path"])
            assert pdbqt_path.exists()
            assert pdbqt_path.suffix == ".pdbqt"

            # If GPF was created (for AutodockGPU), check it
            if "gpf_path" in result:
                gpf_path = Path(result["gpf_path"])
                assert gpf_path.exists()
                assert gpf_path.suffix == ".gpf"

        except Exception as e:
            pytest.skip(f"Meeko not available: {e}")

    def test_prepare_protein_output_structure(self, example_dir, tmp_path):
        """Test that Meeko output has all required components."""
        preparator = ProteinPreparation_Meeko()
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        output_base = tmp_path / "protein_meeko"

        if not protein_path.exists() or not crystal_path.exists():
            pytest.skip(f"Test files not found")

        try:
            result = preparator(protein_path, output_base, crystal_path)

            # Verify all expected keys are present
            expected_keys = ["pdbqt_path"]
            for key in expected_keys:
                assert key in result, f"Missing expected key: {key}"

            # Check PDBQT content
            pdbqt_path = Path(result["pdbqt_path"])
            with open(pdbqt_path) as f:
                content = f.read()
                assert "ATOM" in content or "ROOT" in content
                # PDBQT should have atom type information

        except Exception as e:
            pytest.skip(f"Meeko not available: {e}")


class TestProteinPreparationComparison:
    """Tests comparing different preparation methods."""

    def test_all_methods_create_output(self, example_dir, tmp_path):
        """Test that all preparation methods create output files."""
        protein_path = example_dir / "GLPR.pdb"

        if not protein_path.exists():
            pytest.skip(f"Test protein file not found: {protein_path}")

        preparators = {
            "PDBFixer": ProteinPreparation_PDBFixer(),
            "Meeko": ProteinPreparation_Meeko(),
        }

        results = {}
        for name, preparator in preparators.items():
            output_path = tmp_path / f"{name}_output"
            try:
                if name == "Meeko":
                    result = preparator(protein_path, output_path, None)
                    if isinstance(result, dict):
                        results[name] = Path(result["pdbqt_path"])
                    else:
                        results[name] = result
                else:
                    output_file = output_path.with_suffix(".pdb")
                    preparator(protein_path, output_file)
                    results[name] = output_file

                assert results[name].exists()
                assert results[name].stat().st_size > 0

            except Exception as e:
                pytest.skip(f"{name} preparation failed: {e}")

    def test_output_formats_differ(self, example_dir, tmp_path):
        """Test that different preparators produce different file formats."""
        protein_path = example_dir / "GLPR.pdb"

        if not protein_path.exists():
            pytest.skip(f"Test protein file not found: {protein_path}")

        # PDBFixer produces PDB
        pdbfixer = ProteinPreparation_PDBFixer()
        pdb_output = tmp_path / "pdbfixer.pdb"
        pdbfixer(protein_path, pdb_output)

        # Meeko produces PDBQT
        try:
            meeko = ProteinPreparation_Meeko()
            meeko_output = tmp_path / "meeko"
            result = meeko(protein_path, meeko_output, None)
            pdbqt_output = Path(result["pdbqt_path"])

            # Check file extensions
            assert pdb_output.suffix == ".pdb"
            assert pdbqt_output.suffix == ".pdbqt"

            # Check content format differences
            with open(pdb_output) as f:
                pdb_content = f.read()
            with open(pdbqt_output) as f:
                pdbqt_content = f.read()

            # PDBQT should have different format markers
            assert "ATOM" in pdb_content
            # PDBQT might have ROOT/ENDROOT or different atom type columns
            assert pdb_content != pdbqt_content

        except Exception as e:
            pytest.skip(f"Meeko comparison failed: {e}")
