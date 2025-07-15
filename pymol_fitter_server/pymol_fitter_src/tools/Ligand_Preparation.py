"""
Unified Ligand Preparation Module

This module provides a unified interface for ligand preparation across different
docking pipelines. It supports protonation, stereoisomer enumeration, tautomer
enumeration, and 3D conformation generation using either CDPKit or OpenEye toolkits.

The module standardizes ligand preparation across all docking pipelines to ensure
consistency and maintainability.
"""

import os
from pathlib import Path
from typing import List, Optional, Union, Dict, Tuple, Literal
import logging
import tempfile

# RDKit imports
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from rdkit.Chem import rdCIPLabeler
from rdkit.Chem import rdFMCS

# Datamol for utility functions
import datamol as dm

# OpenBabel for format conversions
from openbabel import pybel

# CDPK imports
import CDPL.Chem as CDPLChem
import CDPL.ConfGen as ConfGen

# Optional OpenEye imports
try:
    from openeye import oechem
    from openeye import oequacpac
    from openeye import oeomega
    OPENEYE_AVAILABLE = True
except ImportError:
    OPENEYE_AVAILABLE = False

# Optional scrubber imports for protonation
try:
    from scrubber import Scrub
    SCRUBBER_AVAILABLE = True
except ImportError:
    SCRUBBER_AVAILABLE = False



def validate_protonation_with_mcs(protonated_mol, reference_mol):
    """
    Validate protonation by comparing charges of MCS-mapped atoms.
    
    This function finds the Maximum Common Substructure (MCS) between a protonated
    molecule and a reference molecule, then compares the formal charges of mapped
    atoms to determine if the protonation state is correct.
    
    Args:
        protonated_mol: RDKit molecule from protonation algorithm
        reference_mol: RDKit molecule with correct protonation states
    
    Returns:
        bool: True if charges match for all mapped atoms, False otherwise
    """
    try:
        # Find maximum common substructure
        mcs = rdFMCS.FindMCS([protonated_mol, reference_mol])
        
        if mcs.numAtoms == 0:
            return False  # No common structure found
        
        # Convert MCS to queryable molecule
        mcs_mol = Chem.MolFromSmarts(mcs.smartsString)
        
        # Get atom mappings for both molecules
        match_protonated = protonated_mol.GetSubstructMatch(mcs_mol)
        match_reference = reference_mol.GetSubstructMatch(mcs_mol)
        
        if not match_protonated or not match_reference:
            return False
        
        # Compare formal charges of mapped atoms
        for i in range(len(match_protonated)):
            prot_atom_idx = match_protonated[i]
            ref_atom_idx = match_reference[i]
            
            prot_charge = protonated_mol.GetAtomWithIdx(prot_atom_idx).GetFormalCharge()
            ref_charge = reference_mol.GetAtomWithIdx(ref_atom_idx).GetFormalCharge()
            
            if prot_charge != ref_charge:
                return False
        
        return True
        
    except Exception as e:
        pass
        return False


class LigandPreparator:
    """
    Unified ligand preparation class that handles protonation, stereoisomer enumeration,
    tautomer enumeration, and 3D conformation generation.
    
    This class provides a consistent interface for ligand preparation across different
    docking pipelines, supporting both CDPKit and OpenEye toolkits.
    """
    
    def __init__(self, 
                 protonation_method: str = "cdp",
                 enumerate_stereo: bool = True,
                 get_tautomer: bool = True,
                 tautomer_score_threshold: Optional[float] = None,
                 generate_3d: bool = True,
                 protonation_reference: Optional[Dict[str, str]] = None):
        """
        Initialize the LigandPreparator.
        
        Args:
            protonation_method: Method for protonation ("cdp", "oe", or "scrubber")
            enumerate_stereo: Whether to enumerate stereoisomers
            get_tautomer: Whether to perform tautomer processing
            tautomer_score_threshold: Score threshold for tautomer selection (None = best only, value = list within threshold)
            generate_3d: Whether to generate 3D conformations
            protonation_reference: Optional dictionary mapping scaffold names to reference SMILES 
                                 for protonation validation. If provided, will try all protonation 
                                 methods and validate against references using MCS comparison.
        """
        self.protonation_method = protonation_method.lower()
        self.enumerate_stereo = enumerate_stereo
        self.get_tautomer = get_tautomer
        self.tautomer_score_threshold = tautomer_score_threshold
        self.generate_3d = generate_3d
        self.protonation_reference = protonation_reference
        
        # Convert reference SMILES to RDKit molecules for validation
        self._reference_molecules = {}
        if self.protonation_reference:
            for scaffold_name, smiles in self.protonation_reference.items():
                ref_mol = Chem.MolFromSmiles(smiles)
                if ref_mol is not None:
                    self._reference_molecules[scaffold_name] = ref_mol
                else:
                    pass
            pass
        
        # Validate protonation method
        if self.protonation_method not in ["cdp", "oe", "scrubber"]:
            raise ValueError(f"Invalid protonation method: {self.protonation_method}. Must be 'cdp', 'oe', or 'scrubber'")
        
        # Validate tautomer settings
        if not self.get_tautomer and self.tautomer_score_threshold is not None:
            raise ValueError("Invalid combination: get_tautomer=False and tautomer_score_threshold is set. "
                           "Cannot specify tautomer threshold when tautomer processing is disabled.")
        
        # Validate OpenEye compatibility with tautomer settings
        if self.protonation_method == "oe" and not self.get_tautomer:
            raise ValueError("Invalid combination: protonation_method='oe' and get_tautomer=False. "
                           "OpenEye's OEGetReasonableProtomer inherently performs tautomer selection as part of "
                           "protomer enumeration. Use protonation_method='cdp' or 'scrubber' if you want to "
                           "disable tautomer processing.")
        
        if self.protonation_method == "oe" and not OPENEYE_AVAILABLE:
            pass
            self.protonation_method = "cdp"
            
        if self.protonation_method == "scrubber" and not SCRUBBER_AVAILABLE:
            pass
            self.protonation_method = "cdp"
    
    def prepare_from_smiles(self, smiles_list: List[str], names: Optional[List[str]] = None) -> List[Chem.Mol]:
        """
        Prepare ligands from a list of SMILES strings.
        
        Args:
            smiles_list: List of SMILES strings
            names: Optional list of molecule names (must match length of smiles_list)
            
        Returns:
            List of prepared RDKit molecules
        """
        if names is not None and len(names) != len(smiles_list):
            raise ValueError("Length of names must match length of smiles_list")
        
        prepared_molecules = []
        
        for i, smiles in enumerate(smiles_list):
            mol_name = names[i] if names else f"mol_{i}"
            pass
            
            try:
                # Process single SMILES through the pipeline
                processed_mols = self._process_single_molecule(smiles, mol_name)
                prepared_molecules.extend(processed_mols)
            except Exception as e:
                pass
                continue
        
        return prepared_molecules
    
    def prepare_from_sdf(self, sdf_path: Path) -> List[Chem.Mol]:
        """
        Prepare ligands from an SDF file.
        
        Args:
            sdf_path: Path to the input SDF file
            
        Returns:
            List of prepared RDKit molecules
        """
        prepared_molecules = []
        
        # Read molecules from SDF
        supplier = Chem.SDMolSupplier(str(sdf_path))
        
        for i, mol in enumerate(supplier):
            if mol is None:
                pass
                continue
            
            mol_name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{i}"
            smiles = Chem.MolToSmiles(mol)
            pass
            
            try:
                # Process single molecule through the pipeline
                processed_mols = self._process_single_molecule(smiles, mol_name)
                prepared_molecules.extend(processed_mols)
            except Exception as e:
                pass
                continue
        
        return prepared_molecules
    
    def _process_single_molecule(self, smiles: str, base_name: str) -> List[Chem.Mol]:
        """
        Process a single molecule through the preparation pipeline.
        
        Args:
            smiles: SMILES string of the molecule
            base_name: Base name for the molecule
            
        Returns:
            List of prepared RDKit molecules
        """
        try:
            # Step 1: Protonation
            protonated_smiles = self._protonate_molecule(smiles)
            
            # Step 2: Stereoisomer enumeration
            if self.enumerate_stereo:
                stereo_mols = self._enumerate_stereoisomers(protonated_smiles, base_name)
            else:
                mol = Chem.MolFromSmiles(protonated_smiles)
                mol.SetProp("_Name", f"{base_name}_Iso0")
                stereo_mols = [mol]
            
            # Step 3: Tautomer enumeration or canonicalization
            final_molecules = []
            if self.get_tautomer and self.protonation_method != "oe":
                # Perform RDKit tautomer processing (OpenEye already handled tautomers in protonation step)
                for stereo_mol in stereo_mols:
                    stereo_name = stereo_mol.GetProp("_Name")
                    tautomer_result = self._get_best_tautomer(stereo_mol)
                    
                    if isinstance(tautomer_result, list):
                        # Multiple tautomers returned (when tautomer_score_threshold is provided)
                        for j, taut in enumerate(tautomer_result):
                            taut_name = f"{stereo_name}_Taut{j}"
                            taut.SetProp("_Name", taut_name)
                            final_molecules.append(taut)
                    else:
                        # Single tautomer returned (when tautomer_score_threshold is None)
                        if tautomer_result is not None:
                            tautomer_result.SetProp("_Name", stereo_name)
                            final_molecules.append(tautomer_result)
                        else:
                            final_molecules.append(stereo_mol)
            else:
                # Skip RDKit tautomer processing: either disabled OR OpenEye already handled it
                if self.protonation_method == "oe" and self.get_tautomer:
                    pass
                
                for stereo_mol in stereo_mols:
                    canon_mol = self._get_canonized_molecule(stereo_mol)
                    final_molecules.append(canon_mol)
            
            # Step 4: 3D conformation generation
            if self.generate_3d:
                molecules_3d = []
                for mol in final_molecules:
                    mol_3d = self._generate_3d_conformation(mol)
                    if mol_3d is not None:
                        molecules_3d.append(mol_3d)
                final_molecules = molecules_3d
            
        except Exception as e:
            final_molecules = []
            pass
        
        return final_molecules
    
    def _protonate_molecule(self, smiles: str) -> str:
        """
        Protonate a molecule at physiological pH.
        
        If protonation_reference is provided, tries all available methods
        and validates results against reference scaffolds using MCS comparison.
        
        Args:
            smiles: Input SMILES string
            
        Returns:
            Protonated SMILES string
        """
        # If no reference molecules provided, use standard single-method approach
        if not self._reference_molecules:
            return self._protonate_with_method(smiles, self.protonation_method)
        
        # Convert input SMILES to molecule for substructure matching
        input_mol = Chem.MolFromSmiles(smiles)
        if input_mol is None:
            pass
            return self._protonate_with_method(smiles, self.protonation_method)
        
        # Find which reference scaffolds are present in the input molecule
        # and select the one with the most atoms matching
        best_scaffold = None
        best_match_size = 0
        
        for scaffold_name, ref_mol in self._reference_molecules.items():
            # FIXME: Currently using SMILES as-is for substructure matching.
            # Consider converting to SMARTS for more flexible matching if needed.
            # To change: Convert ref_mol to SMARTS pattern before matching.
            match = input_mol.GetSubstructMatch(ref_mol)
            
            if match:
                match_size = len(match)
                pass
                
                if match_size > best_match_size:
                    best_match_size = match_size
                    best_scaffold = (scaffold_name, ref_mol)
            else:
                pass
        
        # If no scaffold matches, fall back to user's method
        if best_scaffold is None:
            pass
            return self._protonate_with_method(smiles, self.protonation_method)
        
        scaffold_name, ref_mol = best_scaffold
        pass
        
        # Try all protonation methods against the best matching scaffold
        methods_to_try = ["cdp", "scrubber", "oe"]  # OpenEye last as requested
        
        for method in methods_to_try:
            # Skip methods that aren't available
            if method == "oe" and not OPENEYE_AVAILABLE:
                pass
                continue
            if method == "scrubber" and not SCRUBBER_AVAILABLE:
                pass
                continue
                
            try:
                # Try protonation with this method
                protonated_smiles = self._protonate_with_method(smiles, method)
                protonated_mol = Chem.MolFromSmiles(protonated_smiles)
                
                if protonated_mol is None:
                    pass
                    continue
                
                # Check if this method works for the selected scaffold
                if validate_protonation_with_mcs(protonated_mol, ref_mol):
                    pass
                    return protonated_smiles
                    
                pass
                
            except Exception as e:
                pass
                continue
        
        # If no method validated successfully, fall back to user's original choice
        pass
        return self._protonate_with_method(smiles, self.protonation_method)
    
    def _protonate_with_method(self, smiles: str, method: str) -> str:
        """
        Protonate a molecule using a specific method.
        
        Args:
            smiles: Input SMILES string
            method: Protonation method ("cdp", "oe", or "scrubber")
            
        Returns:
            Protonated SMILES string
        """
        if method == "oe":
            return self._oe_protonate(smiles)
        elif method == "scrubber":
            return self._scrubber_protonate(smiles)
        else:  # cdp
            return self._cdp_protonate(smiles)
    
    def _cdp_protonate(self, smiles: str) -> str:
        """Protonate using CDPKit."""
        # Parse the SMILES string to create a molecule object
        mol = CDPLChem.parseSMILES(smiles)
        
        if mol is None:
            raise Exception(f"Failed to parse SMILES: {smiles}")
        
        # Create a BasicMolecule to store the result
        out_mol = CDPLChem.BasicMolecule(mol)
        
        # Prepare the molecule - calculate required properties
        CDPLChem.calcImplicitHydrogenCounts(out_mol, False)
        CDPLChem.perceiveHybridizationStates(out_mol, False)
        CDPLChem.perceiveSSSR(out_mol, False)
        CDPLChem.setRingFlags(out_mol, False)
        CDPLChem.setAromaticityFlags(out_mol, False)
        CDPLChem.perceiveComponents(out_mol, False)
        
        # Create and apply the protonation state standardizer
        prot_state_gen = CDPLChem.ProtonationStateStandardizer()
        
        # Apply physiological condition protonation
        prot_state_gen.standardize(out_mol, CDPLChem.ProtonationStateStandardizer.PHYSIOLOGICAL_CONDITION_STATE)
        
        # Update component perception as structure might have changed
        CDPLChem.perceiveComponents(out_mol, True)
        
        # Generate and return the SMILES string
        return CDPLChem.generateSMILES(out_mol, False, True)
    
    def _oe_protonate(self, smiles: str) -> str:
        """Protonate using OpenEye."""
        # Convert SMILES to OpenEye molecule
        oemol = oechem.OEMol()
        oechem.OESmilesToMol(oemol, smiles)

        # Strip Salt
        oechem.OEDeleteEverythingExceptTheFirstLargestComponent(oemol)

        oechem.OEFindRingAtomsAndBonds(oemol)
        oechem.OEAssignAromaticFlags(oemol, oechem.OEAroModel_OpenEye)
        
        oechem.OEAddExplicitHydrogens(oemol)
        oequacpac.OEGetReasonableProtomer(oemol)

        smiflag = oechem.OESMILESFlag_Canonical | oechem.OESMILESFlag_ISOMERIC
        return oechem.OECreateSmiString(oemol, smiflag)
    
    def _scrubber_protonate(self, smiles: str) -> str:
        """Protonate using Scrubber."""
        mol = dm.to_mol(smiles)

        scrub = Scrub(
            ph_low=7.4,
            ph_high=7.4,
        )

        with dm.without_rdkit_log():
            prot_mols = list(scrub(mol))
            if len(prot_mols) > 0:
                best_mol = prot_mols[0]
                best_mol_noH = dm.remove_hs(best_mol)

        return dm.to_smiles(best_mol_noH, explicit_hs=False)
    
    def _enumerate_stereoisomers(self, smiles: str, base_name: str) -> List[Chem.Mol]:
        """
        Enumerate stereoisomers for a molecule.
        
        Args:
            smiles: SMILES string
            base_name: Base name for naming molecules
            
        Returns:
            List of RDKit molecules with stereoisomer information
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            pass
            return []
        
        opts = StereoEnumerationOptions(tryEmbedding=False, unique=True, onlyUnassigned=True)
        
        # Enumerate stereoisomers
        isomers_tuple = EnumerateStereoisomers(mol, options=opts)
        isomers = list(isomers_tuple)
        
        # If no stereoisomers found, return the original molecule
        if not isomers:
            mol.SetProp("_Name", f"{base_name}_Iso0")
            mol.SetProp("STEREO", "No assignable chiral centers found or molecule is achiral.")
            return [mol]
        
        # Annotate each stereoisomer
        annotated_isomers = []
        for i, isomer in enumerate(isomers):
            # Assign stereochemistry
            Chem.AssignStereochemistry(isomer, cleanIt=True, force=True, flagPossibleStereoCenters=True)
            
            # Find chiral centers
            chiral_centers = Chem.FindMolChiralCenters(isomer, includeUnassigned=True)
            
            # Build stereochemistry info
            stereo_info_parts = []
            if chiral_centers:
                for atom_idx, chirality_tag in chiral_centers:
                    atom = isomer.GetAtomWithIdx(atom_idx)
                    atom_symbol = atom.GetSymbol()
                    stereo_info_parts.append(f"Atom {atom_idx} ({atom_symbol}): {chirality_tag}")
            
            # Set properties
            isomer.SetProp("_Name", f"{base_name}_Iso{i}")
            if stereo_info_parts:
                isomer.SetProp("STEREO", "; ".join(stereo_info_parts))
            else:
                isomer.SetProp("STEREO", "No assignable chiral centers found or molecule is achiral.")
            
            annotated_isomers.append(isomer)
        
        return annotated_isomers
    
    def _get_best_tautomer(self, mol: Chem.Mol) -> Union[Chem.Mol, List[Chem.Mol], None]:
        """
        Get the best tautomer(s) of a molecule based on score threshold.
        
        Args:
            mol: RDKit molecule
            
        Returns:
            If tautomer_score_threshold is None: Single best tautomer (Chem.Mol)
            If tautomer_score_threshold is provided: List of tautomers within threshold (List[Chem.Mol])
            Returns None (single mode) or empty list (list mode) if no tautomers are found.
        """
        params = rdMolStandardize.CleanupParameters()
        params.maxTautomers = 1000
        params.tautomerRemoveSp3Stereo = False
        params.tautomerRemoveBondStereo = False
        params.tautomerRemoveIsotopicHs = False

        enumerator = rdMolStandardize.TautomerEnumerator(params)
        tautomers = list(enumerator.Enumerate(mol))

        if len(tautomers) == 0:
            pass
            return [] if self.tautomer_score_threshold is not None else mol
        
        # Score all tautomers and find the best score
        scored_tautomers = []
        best_score = -float('inf')
        
        for taut in tautomers:
            score = enumerator.ScoreTautomer(taut)
            scored_tautomers.append((taut, score))
            if score > best_score:
                best_score = score
        
        if self.tautomer_score_threshold is None:
            # Return only the single best tautomer
            for taut, score in scored_tautomers:
                if score == best_score:
                    taut.SetProp("TautomerScore", str(score))
                    return taut
        else:
            # Return all tautomers within the threshold as a list
            selected_tautomers = []
            for taut, score in scored_tautomers:
                if abs(score - best_score) <= self.tautomer_score_threshold:
                    taut.SetProp("TautomerScore", str(score))
                    selected_tautomers.append(taut)
            
            return selected_tautomers if selected_tautomers else []
    
    def _get_canonized_molecule(self, mol: Chem.Mol) -> Chem.Mol:
        """
        Canonicalize a molecule when tautomer processing is skipped.
        
        This is a placeholder method that can be customized later for specific
        canonicalization needs. Currently performs basic RDKit sanitization.
        
        Args:
            mol: RDKit molecule
            
        Returns:
            Canonicalized RDKit molecule
        """
        try:
            # Make a copy to avoid modifying the input
            canon_mol = Chem.Mol(mol)
            
            # Basic sanitization
            Chem.SanitizeMol(canon_mol)
            
            # Preserve all properties from original molecule
            for prop_name in mol.GetPropNames():
                canon_mol.SetProp(prop_name, mol.GetProp(prop_name))
            
            return canon_mol
            
        except Exception as e:
            pass
            # Return original molecule if canonicalization fails
            return mol
    
    def _generate_3d_conformation(self, mol: Chem.Mol) -> Optional[Chem.Mol]:
        """
        Generate a single 3D conformation for a molecule.
        
        Args:
            mol: RDKit molecule
            
        Returns:
            Molecule with 3D coordinates or None if generation fails
        """
        try:
            # Make a copy to avoid modifying the original
            mol_3d = Chem.Mol(mol)
            
            # Add hydrogens
            mol_3d = Chem.AddHs(mol_3d)
            
            # Generate 3D coordinates
            result = AllChem.EmbedMolecule(mol_3d, randomSeed=42)
            
            if result != 0:
                pass
                return None
            
            # Optimize geometry
            AllChem.MMFFOptimizeMolecule(mol_3d, maxIters=200)
            
            # Remove hydrogens for cleaner output (optional)
            # mol_3d = Chem.RemoveHs(mol_3d)
            
            # Copy properties from original molecule
            for prop_name in mol.GetPropNames():
                mol_3d.SetProp(prop_name, mol.GetProp(prop_name))
            
            return mol_3d
            
        except Exception as e:
            pass
            return None
    
    def save_to_sdf(self, molecules: List[Chem.Mol], output_path: Path) -> None:
        """
        Save molecules to an SDF file.
        
        Args:
            molecules: List of RDKit molecules
            output_path: Path for output SDF file
        """
        writer = Chem.SDWriter(str(output_path))
        
        for mol in molecules:
            if mol is not None:
                writer.write(mol)
        
        writer.close()
        pass
    
    def save_to_mol2(self, molecules: List[Chem.Mol], output_dir: Path) -> List[Path]:
        """
        Save molecules to individual MOL2 files.
        
        Args:
            molecules: List of RDKit molecules
            output_dir: Directory to save MOL2 files
            
        Returns:
            List of paths to created MOL2 files
        """
        output_dir.mkdir(exist_ok=True, parents=True)
        output_paths = []
        
        for mol in molecules:
            if mol is None:
                continue
            
            mol_name = mol.GetProp("_Name")
            output_path = output_dir / f"{mol_name}.mol2"
            
            # Use OpenBabel for MOL2 conversion via temporary SDF
            with tempfile.NamedTemporaryFile(suffix='.sdf', delete=False) as tmp:
                writer = Chem.SDWriter(tmp.name)
                writer.write(mol)
                writer.close()
                
                # Convert using OpenBabel
                obmol = next(pybel.readfile("sdf", tmp.name))
                
                # Ensure proper atom typing for MOL2
                obmol.OBMol.PerceiveBondOrders()
                obmol.OBMol.SetHybridizationPerceived()
                obmol.OBMol.SetAromaticPerceived()
                
                # Write MOL2
                obmol.write("mol2", str(output_path), overwrite=True)
                
                # Clean up temp file
                os.unlink(tmp.name)
            
            output_paths.append(output_path)
        
        pass
        return output_paths