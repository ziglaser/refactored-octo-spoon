# Changelog

All notable changes to the BonFIRE Python package will be documented in this file.

## [1.0.0] - 2024-01-XX

### Initial Release - MATLAB to Python Conversion

This is the first official Python release of the BonFIRE Processing Code, converted from the original MATLAB implementation by PA Kocheril et al.

#### Added

**Core Functionality**
- `BonFIREProcessor`: Main class for batch and single-file processing
- `LifetimeFitter`: Fluorescence lifetime fitting with multiple decay models
- `BaselineCorrector`: Background subtraction with multiple baseline types
- Support for monoexponential, biexponential, and stretched exponential decay models
- Linear, exponential, and combined baseline fitting models

**Data I/O**
- `load_bonfire_data()`: Automatic file format detection and loading
- Support for .txt, .tif, .raw file formats
- Automatic metadata extraction from filenames and companion files
- `save_tif()`, `save_results()`: Result saving utilities
- JSON and text export formats

**Peak Fitting**
- Gaussian, Lorentzian, and Voigt profile fitting
- Single and multi-peak fitting support
- Spectral line shape analysis utilities

**Utilities**
- Array operations: `ensure_column()`, `ensure_row()`, `length_match()`
- Statistical functions: `summary_vals()`, `find_area()`
- Signal processing: `moving_average()`, `smooth_signal()`

**Visualization**
- `plot_signal()`: Signal display
- `plot_lifetime_fit()`: Decay curve fitting visualization
- `plot_baseline_correction()`: Baseline correction before/after
- `plot_peak_fit()`: Spectral peak fitting results
- `plot_batch_summary()`: Batch processing summary

**Package Infrastructure**
- Modular architecture with separate modules for core, I/O, fitting, utils, and visualization
- Comprehensive documentation and docstrings
- Setup.py with dependencies specified
- Example scripts demonstrating usage
- Logging support for monitoring operations

#### Changed
N/A (Initial release)

#### Deprecated
N/A (Initial release)

#### Removed
N/A (Initial release)

#### Fixed
N/A (Initial release)

#### Security
N/A (Initial release)

### Notes on Conversion

- Original MATLAB functions have been converted to equivalent Python functions using NumPy and SciPy
- MATLAB's curve fitting toolbox functionality replaced with scipy.optimize.curve_fit
- MATLAB's image processing functions adapted to use PIL/Pillow and scipy.ndimage
- Visualization changed from MATLAB's figure system to matplotlib
- File I/O adapted for Python's pathlib and standard file handling
- Numerical algorithms kept as faithful as possible to original implementations

### Dependencies

- Python >= 3.8
- numpy >= 1.19.0
- scipy >= 1.5.0
- matplotlib >= 3.3.0
- Pillow >= 8.0.0

### Tested On

- Python 3.8, 3.9, 3.10, 3.11
- Windows, macOS, Linux

### Known Limitations

- Some advanced MATLAB-specific features (e.g., specific toolbox functions) may not have exact equivalents
- Performance may differ slightly from MATLAB due to different optimization strategies
- GUI functionality (if present in original) is not ported - command-line and programmatic interfaces only

### Future Versions

Planned additions for future releases:
- CLI tool for command-line processing
- HDF5 support for large datasets
- GPU acceleration options
- Interactive GUI (Qt/PyQt)
- Sphinx documentation and readthedocs hosting
- Unit tests and continuous integration
- Advanced fitting models
- Real-time processing capabilities

---

**Original MATLAB Code Citation:**

1. PA Kocheril, H Wang, D Lee, N Naji, and L Wei. *J Phys Chem Lett* **2024**, *15* (19), 5306-5314.
2. PA Kocheril, J Du, H Wang, RE Leighton, D Lee, Z Yang, N Naji, A Colazo, and L Wei. *Chem Sci* **2025**, *16*, 14905-14918.

**Python Conversion:** 2024
