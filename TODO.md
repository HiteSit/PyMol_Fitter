# PyMol Fitter Project
A comprehensive protein-ligand docking and minimization toolkit with PyMOL integration

## Project Overview
This project provides a three-component architecture for molecular docking:
1. **PyMOL Plugin** - GUI interface integrated with PyMOL
2. **Server Code** - FastAPI-based computational backend
3. **Docker Environment** - Containerized scientific computing stack

---

### 🔧 In Progress

### 📋 To Do
- [ ] PyMOL Plugin GUI integration with new FastAPI endpoints #feature
- [ ] Add PoseBusters validation to docking results #enhancement
- [ ] Performance benchmarking across different platforms #testing
- [ ] CI/CD pipeline setup with automated testing #testing

### 🚀 Completed ✓
- [x] Initial TODO.md file setup with best practices format
- [x] Add platform flexibility to Protein_Minimization.py (CUDA → OpenCL → CPU fallback) #enhancement
  - Implemented `detect_best_openmm_platform()` function
  - Automatic platform detection with graceful fallback
  - Works on systems without GPU or with AMD/Intel GPUs
  - Location: `pymol_fitter_server/pymol_fitter_src/tools/Protein_Minimization.py:54-122`
- [x] Comprehensive test suite for all docking protocols #testing
  - 77+ tests across 8 test files
  - Unit tests for protein preparation (PDBFixer, Protoss, Meeko)
  - Unit tests for ligand preparation (CDPKit, Scrubber, OpenEye)
  - Unit tests for protein minimization (OpenMM)
  - End-to-end integration tests (Gnina GPU, Smina-like, AutodockGPU)
  - FastAPI endpoint tests for all API routes
  - Parameterized tests with both GLPR and 8GCY datasets
- [x] UV project setup with pyproject.toml #enhancement
  - Modern Python packaging with UV
  - Comprehensive dependency management
  - Development tools configured (pytest, black, ruff, mypy)

---

## Development Notes
- All OpenMM-related changes should maintain backward compatibility
- Platform detection should gracefully fallback: CUDA → OpenCL → CPU
- Consider adding platform performance benchmarking
- Document platform-specific limitations and requirements

## Priority Legend
- 🔥 High Priority
- 🔶 Medium Priority  
- 🔵 Low Priority

## Categories
- #enhancement - Improvements to existing features
- #bugfix - Bug fixes and stability improvements
- #feature - New functionality
- #testing - Test coverage and validation
- #docs - Documentation updates
- #refactor - Code structure improvements