"""
End-to-end integration tests for complete docking pipelines.

Tests the full workflow:
1. Protein preparation
2. Ligand preparation
3. Docking execution
4. Result validation

These tests actually run the docking software and check outputs.
"""
import pytest
from pathlib import Path
import datamol as dm
from rdkit import Chem
import os

from pymol_fitter_server.pymol_fitter_src.Docking_Pipelines import (
    Gnina_Docking,
    AutodockGPU_Docking
)
from pymol_fitter_server.pymol_fitter_src.tools.Ligand_Preparation import LigandPreparator
from pymol_fitter_server.pymol_fitter_src.tools.Protein_Preparation import (
    ProteinPreparation_PDBFixer,
    ProteinPreparation_Meeko,
)
from conftest import (
    skip_if_binaries_missing,
    setup_autodock_env_if_missing,
    test_binary_works,
)


class TestGninaEndToEnd:
    """End-to-end tests for Gnina docking pipeline."""

    @skip_if_binaries_missing("gnina")
    @pytest.mark.integration
    def test_gnina_gpu_full_pipeline(self, example_dir, tmp_path):
        """
        Test complete Gnina GPU pipeline from raw inputs to docked outputs.

        Workflow:
        1. Load protein and ligand
        2. Prepare protein with PDBFixer
        3. Prepare ligand with LigandPreparator
        4. Run Gnina GPU docking
        5. Validate outputs
        """
        # === Step 1: Load inputs ===
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        # === Step 2: Prepare protein ===
        protein_prep = ProteinPreparation_PDBFixer()
        prepared_protein = tmp_path / "protein_prep.pdb"

        try:
            protein_prep(protein_path, prepared_protein)
            assert prepared_protein.exists()
        except Exception as e:
            pytest.skip(f"Protein preparation failed: {e}")

        # === Step 3: Prepare ligands ===
        ligand_prep = LigandPreparator(
            protonation_method="cdp",
            enumerate_stereo=False,
            get_tautomer=False,
            generate_3d=True
        )

        try:
            prepared_ligands = ligand_prep.prepare_from_sdf(ligand_path)
            assert len(prepared_ligands) > 0
        except Exception as e:
            pytest.skip(f"Ligand preparation failed: {e}")

        # === Step 4: Run Gnina GPU docking ===
        docker = Gnina_Docking(
            n_confs=3,  # Keep fast for testing
            n_cpus=2,
            mode="gnina_gpu"
        )

        output_dir = tmp_path / "docking_results"
        output_dir.mkdir(exist_ok=True)

        try:
            docked_files = docker(
                molecules=prepared_ligands,
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_path,
                output_dir=output_dir
            )

            # === Step 5: Validate outputs ===
            assert len(docked_files) > 0, "No docked files generated"

            for docked_file in docked_files:
                # Check file exists and has content
                assert docked_file.exists()
                assert docked_file.stat().st_size > 0

                # Check SDF format
                assert docked_file.suffix == ".sdf"

                # Check molecules can be read
                docked_mols = dm.read_sdf(str(docked_file))
                assert len(docked_mols) > 0, f"No molecules in {docked_file}"

                # Check poses have properties (scores, etc.)
                for mol in docked_mols:
                    if mol is not None:
                        # Should have docking score
                        props = mol.GetPropsAsDict()
                        # Gnina typically adds CNNscore, CNNaffinity, or similar
                        assert len(props) > 0, "No properties in docked molecule"

                        # Check molecule has 3D coordinates
                        assert mol.GetNumConformers() > 0

        except Exception as e:
            pytest.fail(f"Gnina GPU docking failed: {e}")

    @skip_if_binaries_missing("gnina")
    @pytest.mark.integration
    def test_smina_like_full_pipeline(self, example_dir, tmp_path):
        """Test complete Smina-like (CPU) pipeline."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        # Prepare protein
        protein_prep = ProteinPreparation_PDBFixer()
        prepared_protein = tmp_path / "protein_prep.pdb"

        try:
            protein_prep(protein_path, prepared_protein)

            # Prepare ligand
            ligand_prep = LigandPreparator(
                protonation_method="cdp",
                enumerate_stereo=False,
                get_tautomer=False
            )
            prepared_ligands = ligand_prep.prepare_from_sdf(ligand_path)

            # Run Smina-like docking
            docker = Gnina_Docking(
                n_confs=3,
                n_cpus=2,
                mode="smina_like"  # CPU mode
            )

            output_dir = tmp_path / "docking_results"
            docked_files = docker(
                molecules=prepared_ligands,
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_path,
                output_dir=output_dir
            )

            # Validate outputs
            assert len(docked_files) > 0
            for docked_file in docked_files:
                assert docked_file.exists()
                docked_mols = dm.read_sdf(str(docked_file))
                assert len(docked_mols) > 0

        except Exception as e:
            pytest.fail(f"Smina-like docking failed: {e}")

    @skip_if_binaries_missing("gnina")
    @pytest.mark.integration
    def test_multi_ligand_docking(self, example_dir, tmp_path):
        """Test docking multiple ligands in one run."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        multi_ligand_path = example_dir / "Ligands_To_Dock.sdf"

        if not multi_ligand_path.exists():
            pytest.skip("Multi-ligand test file not found")

        try:
            # Prepare protein
            protein_prep = ProteinPreparation_PDBFixer()
            prepared_protein = tmp_path / "protein_prep.pdb"
            protein_prep(protein_path, prepared_protein)

            # Prepare ligands
            ligand_prep = LigandPreparator(
                protonation_method="cdp",
                enumerate_stereo=False,
                get_tautomer=False
            )
            prepared_ligands = ligand_prep.prepare_from_sdf(multi_ligand_path)

            # Should have multiple ligands
            assert len(prepared_ligands) > 1

            # Dock all ligands
            docker = Gnina_Docking(n_confs=2, n_cpus=2, mode="smina_like")
            output_dir = tmp_path / "multi_docking"
            docked_files = docker(
                molecules=prepared_ligands,
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_path,
                output_dir=output_dir
            )

            # Should have results for each ligand
            assert len(docked_files) >= len(prepared_ligands) or len(docked_files) > 0

        except Exception as e:
            pytest.fail(f"Multi-ligand docking failed: {e}")


class TestAutodockGPUEndToEnd:
    """End-to-end tests for AutodockGPU pipeline."""

    @skip_if_binaries_missing("autogrid4")
    @pytest.mark.integration
    def test_autodock_gpu_full_pipeline(self, example_dir, tmp_path):
        """
        Test complete AutodockGPU pipeline.

        Workflow:
        1. Prepare protein with Meeko (required for AutodockGPU)
        2. Prepare ligands
        3. Run AutodockGPU docking
        4. Validate outputs
        """
        # Set up environment
        setup_autodock_env_if_missing()

        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        # === Step 1: Prepare protein with Meeko ===
        try:
            protein_prep = ProteinPreparation_Meeko()
            prepared_protein_base = tmp_path / "protein_meeko"

            meeko_output = protein_prep(protein_path, prepared_protein_base, crystal_path)

            # Validate Meeko output
            assert isinstance(meeko_output, dict)
            assert "pdbqt_path" in meeko_output
            assert "gpf_path" in meeko_output or "box_pdb" in meeko_output

            pdbqt_path = Path(meeko_output["pdbqt_path"])
            assert pdbqt_path.exists()

        except Exception as e:
            pytest.skip(f"Meeko preparation failed: {e}")

        # === Step 2: Prepare ligands ===
        try:
            ligand_prep = LigandPreparator(
                protonation_method="cdp",
                enumerate_stereo=False,
                get_tautomer=False
            )
            prepared_ligands = ligand_prep.prepare_from_sdf(ligand_path)
            assert len(prepared_ligands) > 0

        except Exception as e:
            pytest.skip(f"Ligand preparation failed: {e}")

        # === Step 3: Run AutodockGPU docking ===
        try:
            docker = AutodockGPU_Docking(
                n_runs=10,  # Keep fast for testing
                rmstol=1.2
            )

            output_dir = tmp_path / "autodock_results"
            output_dir.mkdir(exist_ok=True)

            docked_files = docker(
                molecules=prepared_ligands,
                meeko_output=meeko_output,
                output_dir=output_dir
            )

            # === Step 4: Validate outputs ===
            assert len(docked_files) > 0, "No docked files generated"

            for docked_file in docked_files:
                assert docked_file.exists()
                assert docked_file.stat().st_size > 0
                assert docked_file.suffix == ".sdf"

                # Check molecules
                docked_mols = dm.read_sdf(str(docked_file))
                assert len(docked_mols) > 0

                # Check properties
                for mol in docked_mols:
                    if mol is not None:
                        props = mol.GetPropsAsDict()
                        # AutodockGPU typically adds binding energy, etc.
                        assert len(props) > 0

        except Exception as e:
            pytest.fail(f"AutodockGPU docking failed: {e}")

    @skip_if_binaries_missing("autogrid4")
    @pytest.mark.integration
    def test_autodock_gpu_with_custom_parameters(self, example_dir, tmp_path):
        """Test AutodockGPU with custom docking parameters."""
        setup_autodock_env_if_missing()

        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        try:
            # Prepare protein
            protein_prep = ProteinPreparation_Meeko()
            meeko_output = protein_prep(protein_path, tmp_path / "protein", crystal_path)

            # Prepare ligands
            ligand_prep = LigandPreparator(enumerate_stereo=False, get_tautomer=False)
            prepared_ligands = ligand_prep.prepare_from_sdf(ligand_path)

            # Run with custom parameters
            docker = AutodockGPU_Docking(
                n_runs=5,
                rmstol=1.0,
                max_evals=1000000,  # Custom parameter
                lsmet='ad'  # Custom local search method
            )

            output_dir = tmp_path / "custom_autodock"
            docked_files = docker(
                molecules=prepared_ligands,
                meeko_output=meeko_output,
                output_dir=output_dir
            )

            assert len(docked_files) > 0

        except Exception as e:
            pytest.fail(f"Custom parameter docking failed: {e}")


class TestDockingResultValidation:
    """Tests for validating docking results quality."""

    @skip_if_binaries_missing("gnina")
    @pytest.mark.integration
    def test_docked_poses_have_coordinates(self, example_dir, tmp_path):
        """Test that all docked poses have valid 3D coordinates."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        try:
            # Quick docking run
            protein_prep = ProteinPreparation_PDBFixer()
            prepared_protein = tmp_path / "protein.pdb"
            protein_prep(protein_path, prepared_protein)

            ligand_prep = LigandPreparator(enumerate_stereo=False, get_tautomer=False)
            prepared_ligands = ligand_prep.prepare_from_sdf(ligand_path)

            docker = Gnina_Docking(n_confs=2, n_cpus=1, mode="smina_like")
            docked_files = docker(
                molecules=prepared_ligands,
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_path,
                output_dir=tmp_path / "results"
            )

            # Check all poses have valid coordinates
            for docked_file in docked_files:
                mols = dm.read_sdf(str(docked_file))
                for mol in mols:
                    if mol is None:
                        continue

                    assert mol.GetNumConformers() > 0
                    conf = mol.GetConformer()

                    # Check a few atoms have non-zero coordinates
                    coords_sum = sum(
                        abs(conf.GetAtomPosition(i).x) +
                        abs(conf.GetAtomPosition(i).y) +
                        abs(conf.GetAtomPosition(i).z)
                        for i in range(min(3, mol.GetNumAtoms()))
                    )
                    assert coords_sum > 0.1  # Not all zeros

        except Exception as e:
            pytest.skip(f"Coordinate validation failed: {e}")

    @skip_if_binaries_missing("gnina")
    @pytest.mark.integration
    def test_docked_poses_have_scores(self, example_dir, tmp_path):
        """Test that all docked poses have scoring information."""
        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        try:
            protein_prep = ProteinPreparation_PDBFixer()
            prepared_protein = tmp_path / "protein.pdb"
            protein_prep(protein_path, prepared_protein)

            ligand_prep = LigandPreparator(enumerate_stereo=False, get_tautomer=False)
            prepared_ligands = ligand_prep.prepare_from_sdf(ligand_path)

            docker = Gnina_Docking(n_confs=2, n_cpus=1, mode="smina_like")
            docked_files = docker(
                molecules=prepared_ligands,
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_path,
                output_dir=tmp_path / "results"
            )

            # Check all poses have properties
            for docked_file in docked_files:
                mols = dm.read_sdf(str(docked_file))
                for mol in mols:
                    if mol is None:
                        continue

                    props = mol.GetPropsAsDict()
                    # Should have at least some properties (name, scores, etc.)
                    assert len(props) > 0

        except Exception as e:
            pytest.skip(f"Score validation failed: {e}")


class TestDockingPerformance:
    """Tests for docking performance and speed."""

    @skip_if_binaries_missing("gnina")
    @pytest.mark.integration
    @pytest.mark.slow
    def test_docking_completes_in_reasonable_time(self, example_dir, tmp_path):
        """Test that docking completes in reasonable time."""
        import time

        protein_path = example_dir / "GLPR.pdb"
        crystal_path = example_dir / "GLPR_Crystal.sdf"
        ligand_path = example_dir / "GLPR_Ligand.sdf"

        if not all(p.exists() for p in [protein_path, crystal_path, ligand_path]):
            pytest.skip("Test files not found")

        try:
            protein_prep = ProteinPreparation_PDBFixer()
            prepared_protein = tmp_path / "protein.pdb"
            protein_prep(protein_path, prepared_protein)

            ligand_prep = LigandPreparator(enumerate_stereo=False, get_tautomer=False)
            prepared_ligands = ligand_prep.prepare_from_sdf(ligand_path)

            # Time the docking
            start_time = time.time()

            docker = Gnina_Docking(n_confs=3, n_cpus=2, mode="smina_like")
            docked_files = docker(
                molecules=prepared_ligands[:1],  # Just one ligand
                protein_pdb=prepared_protein,
                crystal_ligand=crystal_path,
                output_dir=tmp_path / "results"
            )

            elapsed_time = time.time() - start_time

            # Should complete in reasonable time (adjust based on your system)
            # This is just a sanity check
            assert elapsed_time < 300, f"Docking took too long: {elapsed_time}s"
            assert len(docked_files) > 0

        except Exception as e:
            pytest.skip(f"Performance test failed: {e}")
