# Changelog

All notable changes to pydca will be documented in this file.

## [Unreleased] - 2026-02-07

### Added
- `pyproject.toml` for modern Python packaging (PEP 517/518 compliant)
- Platform-aware OpenMP detection in `setup.py` for macOS compatibility
- Support for Homebrew's `libomp` on macOS for parallel plmDCA computation
- Documentation note explaining `<biomolecule>` parameter accepts `protein` or `rna` (case-insensitive)

### Changed
- **Python version requirement**: Now requires Python 3.9+ (previously 3.5+), tested up to Python 3.12
- **Dependencies updated**:
  - `numpy>=1.26.0` (compatible with Python 3.12)
  - `scipy>=1.11.0`
  - `biopython>=1.81`
  - `numba>=0.58.0` (for llvmlite compatibility)
  - `matplotlib>=3.8.0`

### Fixed
- **macOS OpenMP compilation**: Fixed `clang++: error: unsupported option '-fopenmp'` by using `-Xpreprocessor -fopenmp` with Homebrew's libomp, with graceful fallback to single-threaded mode
- **Biopython API deprecation**: Migrated from deprecated `Bio.pairwise2` and `Bio.SubsMat.MatrixInfo` to modern `Bio.Align.PairwiseAligner` and `Bio.Align.substitution_matrices` APIs in:
  - `pydca/sequence_backmapper/sequence_backmapper.py`
  - `pydca/contact_visualizer/contact_visualizer.py`
- **C++ backend crash on unknown characters**: Fixed `std::out_of_range` exception in `plmdca_numerics.cpp` when FASTA files contain non-standard residues (e.g., 'X', 'N' for ambiguous bases). Unknown characters are now treated as gaps
- **Multi-line FASTA parsing**: Fixed C++ FASTA parser to correctly handle sequences split across multiple lines (standard FASTA format with ~60-80 characters per line)

### Updated Documentation
- `README.md`: Updated Python version requirements and added `<biomolecule>` parameter explanation
- `install.sh`: Updated for Python 3.9+ with macOS OpenMP installation hints
- `how_to_docker.md`: Updated to use Python 3.12 base image
- `MANIFEST.in`: Now includes C++ source files and headers for source distributions

### Technical Details

#### OpenMP on macOS
The build system now automatically detects if Homebrew's libomp is installed:
```bash
brew install libomp
```
If not found, plmDCA compiles without OpenMP (single-threaded but still functional).

#### Biopython Migration
The deprecated pairwise alignment API:
```python
# Old (deprecated)
from Bio import pairwise2
from Bio.SubsMat.MatrixInfo import blosum62
alignments = pairwise2.align.localds(seq1, seq2, blosum62, -10, -0.5)
```
Was replaced with:
```python
# New
from Bio.Align import PairwiseAligner, substitution_matrices
aligner = PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
alignments = aligner.align(seq1, seq2)
```

#### C++ Robustness
The FASTA parser now handles:
- Non-standard residue characters (mapped to gap value)
- Multi-line sequences (concatenated before processing)
- Mixed line endings
