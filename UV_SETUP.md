# UV Project Setup Guide

## Overview

This project has been successfully converted to use **UV** (Astral's modern Python package manager) for dependency management. UV provides faster installations, better dependency resolution, and improved reproducibility compared to traditional pip.

## ✅ What Has Been Completed

### 1. Created `pyproject.toml`
- Modern Python project configuration following PEP 621 standards
- All pure-Python dependencies defined with version constraints
- Organized into core, dev, gpu, and enhanced-prep optional dependency groups
- Configured pytest, coverage, ruff, black, and mypy tools
- Set up proper package metadata and classifiers

### 2. Initialized UV Virtual Environment
- Created `.venv/` using Python 3.10.19
- Installed 149+ core packages successfully via UV
- All dev dependencies (pytest, black, ruff, mypy) installed

### 3. Successfully Installed Core Dependencies
✅ Working packages:
- `rdkit` - Chemical informatics (PyPI version 2025.9.1)
- `datamol` - Molecular data handling
- `pandas`, `numpy`, `scipy` - Scientific computing
- `biopython`, `biotite` - Bioinformatics
- `cdpkit` - Chemical structure processing
- `posebusters` - Pose validation
- `fastapi`, `uvicorn`, `gunicorn` - Web framework
- `pydantic` - Data validation
- `requests`, `flask` - HTTP and legacy API
- `openbabel-wheel` - Chemistry toolkit (manually added)
- `pytest`, `pytest-cov`, `pytest-xdist` - Testing framework
- `black`, `ruff`, `mypy` - Code quality tools
- `jupyter`, `notebook`, `ipython` - Interactive development

## ⚠️ Conda-Only Dependencies (Not in PyPI)

The following packages are **conda-specific** and cannot be installed via UV/pip. These are commented out in `pyproject.toml`:

### Critical for Full Functionality:
1. **pdbfixer** - Protein structure fixing (required for Protein_Preparation)
2. **meeko** - Protein/ligand preparation for AutoDock (required for AutodockGPU)
3. **openmm** - Molecular dynamics engine (required for minimization)
4. **openmmforcefields** - Force field parameters
5. **openff-toolkit** - Open Force Field toolkit

### External Binaries (Not Python packages):
6. **smina** - Docking software
7. **gnina** - Deep learning docking
8. **autodock-gpu** - GPU-accelerated AutoDock
9. **autogrid4** - Grid map generation for AutoDock
10. **ambertools** - Molecular simulation tools

### Optional Enhancements:
11. **molscrub** (scrubber) - Advanced ligand protonation
    - **Must be installed manually from GitHub**: https://github.com/forlilab/molscrub
    - Not available on PyPI or conda

## 🔧 Hybrid Setup Approach

Since some dependencies are conda-only, you have two options:

### Option 1: UV + Conda Hybrid (Recommended)
```bash
# 1. Create conda environment with conda-only packages
conda create -n pymol-fitter python=3.10
conda activate pymol-fitter

# 2. Install conda-only packages
conda install -c conda-forge \
    pdbfixer meeko openmm openmmforcefields openff-toolkit \
    smina cudatoolkit=11.8 cudnn ambertools

# 3. Use UV to install the rest
uv sync --extra dev

# 4. Install molscrubber manually
pip install git+https://github.com/forlilab/molscrub.git
```

### Option 2: Pure UV + Manual Binary Installation
```bash
# 1. Use UV for all Python packages
uv sync --extra dev

# 2. Manually install conda-only binaries
# Download and compile:
# - smina, gnina, autodock-gpu, autogrid4 from their respective sources
# - Set up environment variables pointing to binaries

# 3. Install molscrubber manually
source .venv/bin/activate
pip install git+https://github.com/forlilab/molscrub.git

# Note: pdbfixer, meeko, openmm still unavailable - functionality will be limited
```

## 🚀 Running Tests

### With Current UV Setup (Limited):
```bash
# Activate UV virtual environment
source .venv/bin/activate

# Run only initialization tests (don't require conda packages)
pytest tests/test_docking_pipelines.py::TestGninaDocking::test_initialization_valid_params -v
pytest tests/test_docking_pipelines.py::TestGninaDocking::test_initialization_invalid_mode -v

# These will fail due to missing pdbfixer:
# pytest tests/  # Full test suite
```

### With Hybrid Setup (Full):
```bash
# Activate conda environment with UV packages
conda activate pymol-fitter
source .venv/bin/activate

# Run full test suite
pytest tests/ -v

# Run specific test modules
pytest tests/test_docking_pipelines.py -v
pytest tests/test_fastapi_autodock.py -v
```

## 📊 Test Status

**16 tests collected** from `test_docking_pipelines.py`:
- ✅ 3 initialization tests (can run with UV-only)
- ⚠️ 2 full pipeline tests (require conda packages + binaries)
- ⚠️ 11 integration/binary tests (require conda packages + external software)

**test_fastapi_autodock.py**:
- ❌ Collection fails due to missing `pdbfixer` import

## 🔄 Daily Development Workflow

```bash
# Activate environment
source .venv/bin/activate  # or: conda activate pymol-fitter

# Add new dependency
uv add package-name

# Update dependencies
uv sync

# Run tests
pytest tests/ -v

# Code formatting
black pymol_fitter_server/ pymol_fitter_plugin/
ruff check pymol_fitter_server/ pymol_fitter_plugin/

# Type checking
mypy pymol_fitter_server/
```

## 📝 Project Structure

```
PyMol_Fitter/
├── pyproject.toml          # UV project configuration (NEW)
├── .venv/                  # UV virtual environment (NEW)
├── uv.lock                 # UV lockfile (auto-generated)
├── pymol_fitter_server/    # FastAPI server code
│   ├── app.py             # Main API endpoints
│   └── pymol_fitter_src/  # Core algorithms
│       ├── Docking_Pipelines.py
│       └── tools/
│           ├── Ligand_Preparation.py
│           ├── Protein_Preparation.py
│           └── Protein_Minimization.py
├── pymol_fitter_plugin/    # PyMOL plugin
│   └── __init__.py
├── tests/                  # Test suite
│   ├── conftest.py
│   ├── test_docking_pipelines.py
│   └── test_fastapi_autodock.py
├── examples/               # Example data
└── docker/                 # Docker configuration
    ├── Dockerfile.cpu
    ├── Dockerfile.gpu
    └── environment.yml     # Original conda env (reference)
```

## 🐳 Docker Alternative

For a complete environment without setup hassle, use Docker:

```bash
cd docker
docker-compose --profile cpu up -d  # CPU version
docker-compose --profile gpu up -d  # GPU version (requires NVIDIA GPU)
```

The Docker images include all conda packages, binaries, and dependencies pre-installed.

## 📚 Additional Resources

- **UV Documentation**: https://docs.astral.sh/uv/
- **PyProject.toml Guide**: https://packaging.python.org/en/latest/specifications/pyproject-toml/
- **Project README**: See CLAUDE.md for project-specific guidance

## 🔍 Next Steps

1. ✅ Decide on UV-only vs. hybrid approach based on your needs
2. ⚠️ Install molscrubber manually from GitHub if needed for enhanced ligand prep
3. ⚠️ Set up conda packages if you need full functionality (pdbfixer, meeko, openmm)
4. ✅ Run tests to verify your setup
5. ✅ Start development using `uv add` for new dependencies

---

**Created**: 2025-11-15
**UV Version**: 0.8.17
**Python Version**: 3.10.19
