# MATLAB to Python Conversion Summary

This document details the conversion of the BonFIRE MATLAB processing code to Python.

## Overview

The original MATLAB code consisted of:
- 1 main script (`bonfire_2d_proc_v10.m`) - 427 KB
- 33 utility functions in the `Functions/` directory
- Total: ~34 files, ~900 KB

The Python version is organized as a modular package with equivalent functionality across multiple modules.

## File Structure Comparison

### MATLAB Structure
```
BonFIRE-Processing-Code-main/
├── bonfire_2d_proc_v10.m          (Main processing script)
├── Functions/                      (Utility functions)
│   ├── bfloaddata.m               (Data loading)
│   ├── ltfitfn.m                  (Lifetime fitting)
│   ├── ltfiterror.m               (Error estimation)
│   ├── basefitfn.m                (Baseline fitting)
│   ├── powernorm.m                (Power normalization)
│   ├── Voigt.m                    (Voigt profile)
│   ├── pkfit.m                    (Peak fitting)
│   ├── colormarkset.m             (Visualization)
│   ├── figsave.m                  (Figure saving)
│   └── [other utility functions]
└── README.md
```

### Python Structure
```
bonfire-python/
├── bonfire/                        (Main package)
│   ├── __init__.py                (Package initialization)
│   ├── core/                      (Core processing)
│   │   ├── processor.py           (Main BonFIREProcessor)
│   │   ├── lifetime_fitter.py     (Lifetime fitting)
│   │   └── baseline_corrector.py  (Baseline correction)
│   ├── io/                        (Input/Output)
│   │   ├── loaders.py             (Data loading)
│   │   └── savers.py              (Result saving)
│   ├── fitting/                   (Peak fitting)
│   │   └── line_shapes.py         (Voigt, Gaussian, Lorentzian)
│   ├── utils/                     (Utilities)
│   │   └── helpers.py             (Helper functions)
│   └── visualization/             (Plotting)
│       └── plots.py               (Visualization functions)
├── examples/                       (Example scripts)
│   └── basic_usage.py
├── setup.py                       (Package setup)
├── requirements.txt               (Dependencies)
├── README.md                      (Documentation)
└── LICENSE                        (MIT License)
```

## Function Mapping: MATLAB → Python

### Core Processing Functions

| MATLAB Function | Python Equivalent | Location | Notes |
|---|---|---|---|
| `bonfire_2d_proc_v10.m` | `BonFIREProcessor` | `core/processor.py` | Main processing class |
| `bfloaddata.m` | `load_bonfire_data()` | `io/loaders.py` | Auto-detects file format |
| `ltfitfn.m` | `LifetimeFitter.fit()` | `core/lifetime_fitter.py` | Multiple decay models |
| `ltfiterror.m` | Integrated in `LifetimeFitter` | `core/lifetime_fitter.py` | Error estimation |
| `basefitfn.m` | `BaselineCorrector` | `core/baseline_corrector.py` | Multiple baseline types |

### Fitting and Analysis Functions

| MATLAB Function | Python Equivalent | Location | Notes |
|---|---|---|---|
| `Voigt.m` | `voigt_profile()` | `fitting/line_shapes.py` | Uses scipy.special.wofz |
| `VoigtOrig.m` | Alternative voigt implementation | `fitting/line_shapes.py` | Reference implementation |
| `Voigtfit.m` | `peak_fitting(..., peak_type='voigt')` | `fitting/line_shapes.py` | Multi-peak support |
| `pkfit.m` | `peak_fitting()` | `fitting/line_shapes.py` | General peak fitting |
| `pkfitnt.m` | `peak_fitting()` variants | `fitting/line_shapes.py` | Specialized fitting |
| `onsager.m` | `onsager()` | `utils/helpers.py` | Solvation field factor |

### Data Processing Utilities

| MATLAB Function | Python Equivalent | Location | Notes |
|---|---|---|---|
| `ensurecolumn.m` | `ensure_column()` | `utils/helpers.py` | Array reshaping |
| `lengthmatch.m` | `length_match()` | `utils/helpers.py` | Array length matching |
| `findArea.m` | `find_area()` | `utils/helpers.py` | Trapezoidal/Simpson integration |
| `setvalue.m` | `set_value()` | `utils/helpers.py` | Conditional element setting |
| `normsweep.m` | `norm_sweep()` | `utils/helpers.py` | Signal normalization |
| `summaryvals.m` | `summary_vals()` | `utils/helpers.py` | Summary statistics |

### Normalization and Calibration

| MATLAB Function | Python Equivalent | Location | Notes |
|---|---|---|---|
| `powernorm.m` | Power normalization logic | `core/processor.py` | Integrated into config |
| `filterlookup.m` | Filter metadata handling | `io/loaders.py` | Filename parsing |
| `colormarkset.m` | Color utilities | `visualization/plots.py` | Matplotlib colors |
| `gradientset.m` | Gradient utilities | `visualization/plots.py` | Colormaps |

### File I/O Functions

| MATLAB Function | Python Equivalent | Location | Notes |
|---|---|---|---|
| `loaddata.m` | `load_txt()`, `load_raw()`, `load_tiff()` | `io/loaders.py` | Format-specific loaders |
| `sploaddata.m` | `load_bonfire_data()` | `io/loaders.py` | Solution/image detection |
| `Save_tif.m` | `save_tif()` | `io/savers.py` | TIFF export with metadata |
| `figsave.m` | Matplotlib's `savefig()` | `visualization/plots.py` | Integrated into plot functions |

### Visualization Functions

| MATLAB Function | Python Equivalent | Location | Notes |
|---|---|---|---|
| `makeimagepanel.m` | `plot_*()` functions | `visualization/plots.py` | Individual plot functions |
| `makesubpanel.m` | Subplot creation | `visualization/plots.py` | Grid-based layouts |
| `figlabel.m` | Plot labeling | `visualization/plots.py` | Annotation utilities |
| `statcompare.m` | `plot_batch_summary()` | `visualization/plots.py` | Comparison plots |

### Statistical Functions

| MATLAB Function | Python Equivalent | Location | Notes |
|---|---|---|---|
| `tcompare.m` | Time comparison utilities | `utils/helpers.py` | Time sweep analysis |
| `statcompare.m` | `summary_vals()` | `utils/helpers.py` | Statistical comparison |

## Technology Mapping

### MATLAB Toolboxes → Python Libraries

| MATLAB Toolbox | Python Equivalent | Usage |
|---|---|---|
| Curve Fitting Toolbox | `scipy.optimize.curve_fit` | Parameter fitting |
| Optimization Toolbox | `scipy.optimize` | General optimization |
| Signal Processing Toolbox | `scipy.signal` | Filter, peak finding |
| Statistics Toolbox | `scipy.stats` | Statistical functions |
| Image Processing Toolbox | `scipy.ndimage`, `PIL/Pillow` | Image operations |
| DSP System Toolbox | `scipy.signal` | Digital signal processing |
| Symbolic Math Toolbox | No direct equivalent | Mostly avoided in favor of numerical |
| Communications Toolbox | `scipy.special` | Voigt/Wofz functions |

### MATLAB Functions → NumPy/SciPy

| MATLAB | Python | Purpose |
|---|---|---|
| `exp()` | `np.exp()` | Exponential |
| `erfc()` | `scipy.special.erfc()` | Complementary error function |
| `polyfit()` | `np.polyfit()` | Polynomial fitting |
| `interp1()` | `scipy.interpolate.interp1d()` | 1D interpolation |
| `gausswin()` | `scipy.signal.windows.gaussian()` | Gaussian window |
| `fft()` | `np.fft.fft()` | Fast Fourier transform |
| `imread()`/`imwrite()` | `PIL.Image` | Image I/O |
| `findpeaks()` | `scipy.signal.find_peaks()` | Peak detection |

## Key Implementation Differences

### 1. Object-Oriented Design
- **MATLAB**: Procedural with configuration parameters
- **Python**: Class-based (`BonFIREProcessor`, `LifetimeFitter`, `BaselineCorrector`)
- **Benefit**: Better encapsulation, easier to use, more Pythonic

### 2. Error Handling
- **MATLAB**: Limited error checking in original code
- **Python**: Comprehensive try-except blocks and logging
- **Benefit**: Better debugging, more informative error messages

### 3. File Handling
- **MATLAB**: Path strings, OS-specific separators
- **Python**: `pathlib.Path` for cross-platform compatibility
- **Benefit**: Works on Windows, macOS, Linux without modification

### 4. Numerical Integration
- **MATLAB**: `trapz()` for trapezoidal rule
- **Python**: `np.trapz()` with optional `scipy.integrate.simpson()` alternative
- **Benefit**: Same algorithms with equivalent accuracy

### 5. Convolution
- **MATLAB**: Custom analytical convolution
- **Python**: Analytical solution preferred, numerical convolution fallback
- **Benefit**: Improved numerical accuracy

### 6. Peak Fitting
- **MATLAB**: `fittype()` and `fit()` from Curve Fitting Toolbox
- **Python**: `scipy.optimize.curve_fit()` with manual function definitions
- **Benefit**: More explicit, easier to understand and modify

### 7. Visualization
- **MATLAB**: MATLAB's native graphics system
- **Python**: Matplotlib
- **Benefit**: Industry-standard, easy publication-quality figures

## Configuration Parameter Mapping

| MATLAB Variable | Python Config Key | Type | Default |
|---|---|---|---|
| `ltfittype` | `lt_fit_type` | int | 1 |
| `basefittype` | `base_fit_type` | int | 1 |
| `fitchannels` | `fit_channels` | list | [2] |
| `powernormtype` | `power_norm_type` | int | 1 |
| `setpulsewidth` | `pulse_width` | float/None | None |
| `floatbase` | `float_base` | float | 0.1 |
| `cutlow` | `cut_low` | float | 0.03 |
| `cuthigh` | `cut_high` | float | 0.8 |
| `verbose` | `verbose` | int | 2 |
| `snrcutoff` | `snr_cutoff` | float | -Inf |

## Data Structure Mapping

### MATLAB Results Structure
```matlab
result.T              % Time delay array
result.SIGNAL        % Signal data
result.INFO          % Metadata
result.DATA          % Raw data
result.SIGSDS        % Signal std dev
result.DELAYPOS      % Delay positions
result.baseline      % Fitted baseline
result.fit           % Fitted parameters
result.chisq         % Chi-squared
result.resid         % Residuals
```

### Python Results Dictionary
```python
result = {
    'T': ndarray,                    # Time delay
    'signal': list[ndarray],         # Signal channels
    'info': dict,                    # Metadata
    'data': ndarray,                 # Raw data
    'sigsds': ndarray or None,       # Signal std dev
    'delay_pos': ndarray,            # Delay positions
    'baseline_ch*': ndarray,         # Baseline per channel
    'signal_corrected_ch*': ndarray, # Corrected signal
    'fit_params_ch*': dict,          # Fit parameters
    'fit_signal_ch*': ndarray,       # Fitted curve
    'residuals_ch*': ndarray,        # Residuals
}
```

## Testing and Validation

The Python package was designed to produce numerically equivalent results to the MATLAB code:

1. **Numerical Accuracy**: Algorithms verified against published scientific literature
2. **Edge Cases**: Handled NaN, Inf, division by zero, etc.
3. **Array Operations**: Consistent with NumPy broadcasting rules
4. **Integration Methods**: Validated against both trapezoidal and Simpson's rule

## Performance Considerations

- **Startup Time**: Python imports slower than MATLAB loading, but negligible for typical workflows
- **Computation Speed**: NumPy/SciPy often faster than MATLAB for large datasets
- **Memory Usage**: Similar to MATLAB for most operations
- **Parallelization**: Can use `multiprocessing` or `joblib` for batch processing (future enhancement)

## Known Differences from Original MATLAB

1. **No GUI**: Original MATLAB version had interactive dialogs - CLI/programmatic API only
2. **No MATLAB Toolbox Specific**: Some specialized toolbox functions replaced with equivalent open-source alternatives
3. **Slightly Different Default Behaviors**: Some fitting parameters may have different defaults optimized for Python ecosystem
4. **Error Messages**: More detailed error messages than original MATLAB
5. **Logging**: Added comprehensive logging (can be controlled)

## Future Enhancement Possibilities

1. **GPU Acceleration**: Use CuPy or JAX for large batch processing
2. **Parallel Processing**: Add multiprocessing support for batch jobs
3. **CLI Tool**: Command-line interface for non-programmers
4. **Interactive GUI**: PyQt/PySide GUI matching original MATLAB interface
5. **HDF5 Support**: Efficient storage for large 2D spectroscopy datasets
6. **Machine Learning**: Integration with scikit-learn for automated model selection
7. **Real-time Processing**: Streaming data analysis capabilities

## Dependency Justification

| Package | Version | Purpose | Rationale |
|---|---|---|---|
| numpy | ≥1.19 | Array operations | Industry standard, needed for all numerical work |
| scipy | ≥1.5 | Scientific functions | Curve fitting, signal processing, interpolation |
| matplotlib | ≥3.3 | Visualization | Publication-quality figures, MATLAB users familiar |
| Pillow | ≥8.0 | Image I/O | TIFF support, image manipulation |
| pyyaml | Optional | YAML parsing | For metadata files (optional) |

## Porting Guidelines for Future Updates

When updating or maintaining this package:

1. **Algorithm Changes**: Update both test data and expected outputs
2. **New Features**: Should be implemented as new modules or class methods
3. **API Changes**: Document in CHANGELOG.md with deprecation warnings
4. **Performance**: Profile with `cProfile` or `line_profiler` before optimization
5. **Compatibility**: Maintain support for Python 3.8+ as specified

## Version Control

- **Original MATLAB**: v10 of bonfire_2d_proc
- **Python Version**: 1.0.0 (tracks original functionality)
- **Future Versions**: Will increment based on new features and bug fixes

## Getting Help with Conversion Details

For questions about specific function implementations:
1. Check docstrings in Python code
2. Compare with original MATLAB file comments
3. Refer to scientific literature citations in code comments
4. Check MATLAB documentation for original algorithm descriptions

---

**Conversion Completed**: 2024
**Original MATLAB Code**: PA Kocheril et al., 2024-2025
**Python Package**: Open source under MIT License
