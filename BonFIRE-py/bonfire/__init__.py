"""
BonFIRE: Bond-selective Fluorescence Imaging and Resonance Energy transfer Processing

A Python package for processing spectroscopic data from BonFIRE experiments.
Includes data loading, baseline correction, lifetime fitting, and batch processing.

Main functionality:
- Data loading and identification by metadata
- Baseline correction
- Lifetime fitting with convolved Gaussian IRF
- Batch processing over many files
- Curve fitting and data visualization
"""

__version__ = "1.0.1"
__author__ = "Converted from MATLAB code by PA Kocheril et al."

from .core import (
    BonFIREProcessor,
    LifetimeFitter,
    BaselineCorrector,
)

from .io import (
    load_bonfire_data,
    save_tif,
    load_metadata,
)

from .utils import (
    ensure_column,
    length_match,
    find_area,
    onsager,
)

from .fitting import (
    voigt_profile,
    gaussian_profile,
    exponential_profile,
    peak_fitting,
)

__all__ = [
    'BonFIREProcessor',
    'LifetimeFitter',
    'BaselineCorrector',
    'load_bonfire_data',
    'save_tif',
    'load_metadata',
    'ensure_column',
    'length_match',
    'find_area',
    'onsager',
    'voigt_profile',
    'gaussian_profile',
    'exponential_profile',
    'peak_fitting',
]
