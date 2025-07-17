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
- [ ] Add platform flexibility to Protein_Minimization.py to support both CUDA and OpenCL ~2d #enhancement @developer
  - Current implementation hardcodes CUDA platform selection
  - Need to implement fallback mechanism for OpenCL when CUDA unavailable
  - Location: `pymol_fitter_server/pymol_fitter_src/tools/Protein_Minimization.py:220-221`
  - Code snippet:
    ```python
    platform: Platform = Platform.getPlatformByName('CUDA')
    proprieties: Dict[str, str] = {'Precision': 'mixed', 'CudaDeviceIndex': "0"}
    ```

### 🚀 Completed ✓
- [x] Initial TODO.md file setup with best practices format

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