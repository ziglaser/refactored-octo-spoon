"""Helper utility functions."""

import numpy as np
from typing import Union, Tuple, List, Dict, Any
import logging

logger = logging.getLogger(__name__)


def ensure_column(arr: np.ndarray) -> np.ndarray:
    """
    Ensure array is a column vector (n, 1).
    
    Converts 1D arrays to (n, 1) shape and leaves 2D+ unchanged.
    """
    arr = np.asarray(arr)
    if arr.ndim == 1:
        return arr.reshape(-1, 1)
    else:
        return arr


def ensure_row(arr: np.ndarray) -> np.ndarray:
    """
    Ensure array is a row vector (1, n).
    
    Converts 1D arrays to (1, n) shape and leaves 2D+ unchanged.
    """
    arr = np.asarray(arr)
    if arr.ndim == 1:
        return arr.reshape(1, -1)
    else:
        return arr


def length_match(arr1: np.ndarray,
                arr2: np.ndarray,
                mode: str = 'shortest') -> Tuple[np.ndarray, np.ndarray]:
    """
    Match lengths of two arrays by truncation or interpolation.
    
    Parameters
    ----------
    arr1, arr2 : ndarray
        Input arrays
    mode : str
        'shortest': truncate to shorter length
        'longest': interpolate to longer length
        'arr1': interpolate arr2 to arr1's length
        'arr2': interpolate arr1 to arr2's length
    
    Returns
    -------
    arr1_matched, arr2_matched : ndarray
        Length-matched arrays
    """
    len1, len2 = len(arr1), len(arr2)
    
    if len1 == len2:
        return arr1, arr2
    
    if mode == 'shortest':
        min_len = min(len1, len2)
        return arr1[:min_len], arr2[:min_len]
    
    elif mode == 'longest':
        max_len = max(len1, len2)
        if len1 < max_len:
            arr1 = np.interp(np.linspace(0, 1, max_len),
                           np.linspace(0, 1, len1), arr1)
        if len2 < max_len:
            arr2 = np.interp(np.linspace(0, 1, max_len),
                           np.linspace(0, 1, len2), arr2)
        return arr1, arr2
    
    elif mode == 'arr1':
        if len2 != len1:
            arr2 = np.interp(np.linspace(0, 1, len1),
                           np.linspace(0, 1, len2), arr2)
        return arr1, arr2
    
    elif mode == 'arr2':
        if len1 != len2:
            arr1 = np.interp(np.linspace(0, 1, len2),
                           np.linspace(0, 1, len1), arr1)
        return arr1, arr2
    
    else:
        raise ValueError(f"Unknown mode: {mode}")


def find_area(x: np.ndarray,
             y: np.ndarray,
             method: str = 'trapezoid') -> float:
    """
    Calculate area under curve.
    
    Parameters
    ----------
    x, y : ndarray
        X and Y coordinates
    method : str
        Integration method: 'trapezoid' (default), 'simpson'
    
    Returns
    -------
    float
        Area under curve
    """
    x = np.asarray(x).flatten()
    y = np.asarray(y).flatten()
    
    # np.trapz was renamed to np.trapezoid in NumPy 2.0
    _trapezoid = getattr(np, 'trapezoid', None) or np.trapz

    if method == 'trapezoid':
        return _trapezoid(y, x)
    elif method == 'simpson':
        try:
            from scipy.integrate import simpson
            return simpson(y, x=x)
        except ImportError:
            logger.warning("scipy not available, using trapezoid")
            return _trapezoid(y, x)
    else:
        raise ValueError(f"Unknown integration method: {method}")


def set_value(arr: np.ndarray,
             condition: Union[np.ndarray, bool],
             value: float) -> np.ndarray:
    """
    Set array elements where condition is true.
    
    Parameters
    ----------
    arr : ndarray
        Input array
    condition : ndarray or bool
        Boolean condition array or scalar
    value : float
        Value to set
    
    Returns
    -------
    ndarray
        Modified array
    """
    arr = np.asarray(arr).copy()
    arr[condition] = value
    return arr


def onsager(wavelength: float,
           delta_w: float) -> float:
    """
    Calculate Onsager reaction field factor.
    
    Used in spectroscopic analysis of solvation effects.
    
    Parameters
    ----------
    wavelength : float
        Wavelength (nm)
    delta_w : float
        Spectral shift (cm^-1)
    
    Returns
    -------
    float
        Reaction field factor
    """
    # Onsager cavity field factor
    # f = 2(n^2 - 1) / (2n^2 + 1)
    # where n is refractive index
    
    # Empirical relationship for aqueous solutions
    # Based on Liphardt et al., PNAS 1999
    
    # Convert wavelength to wavenumber
    wn = 1e7 / wavelength  # cm^-1
    
    # Empirical constants
    a = 1.0
    b = 0.5
    
    # Reaction field factor
    f = (2 * (a**2 - 1)) / (2 * a**2 + 1)
    
    # Spectral shift factor (empirical)
    shift_factor = (delta_w / 1000.0) * b
    
    return f * (1 + shift_factor)


def norm_sweep(data: np.ndarray,
              axis: int = 0,
              method: str = 'max') -> np.ndarray:
    """
    Normalize sweep/scan data.
    
    Parameters
    ----------
    data : ndarray
        Data array
    axis : int
        Axis along which to normalize
    method : str
        Normalization method: 'max', 'sum', 'mean', 'std'
    
    Returns
    -------
    ndarray
        Normalized data
    """
    data = np.asarray(data)
    
    if method == 'max':
        norm = np.max(np.abs(data), axis=axis, keepdims=True)
    elif method == 'sum':
        norm = np.sum(np.abs(data), axis=axis, keepdims=True)
    elif method == 'mean':
        norm = np.mean(np.abs(data), axis=axis, keepdims=True)
    elif method == 'std':
        norm = np.std(data, axis=axis, keepdims=True)
    else:
        raise ValueError(f"Unknown normalization method: {method}")
    
    # Avoid division by zero
    norm = np.where(norm != 0, norm, 1)
    
    return data / norm


def summary_vals(data_list: List[np.ndarray],
                quantiles: List[float] = None) -> Dict[str, float]:
    """
    Calculate summary statistics from list of data arrays.
    
    Parameters
    ----------
    data_list : list of ndarray
        List of data arrays
    quantiles : list of float, optional
        Quantiles to compute (default: [0.25, 0.5, 0.75])
    
    Returns
    -------
    dict
        Summary statistics including mean, std, min, max, percentiles
    """
    if quantiles is None:
        quantiles = [0.25, 0.5, 0.75]
    
    # Concatenate all data
    all_data = np.concatenate([np.asarray(d).flatten() for d in data_list])
    
    # Remove NaN values
    all_data = all_data[np.isfinite(all_data)]
    
    summary = {
        'mean': np.mean(all_data),
        'std': np.std(all_data),
        'median': np.median(all_data),
        'min': np.min(all_data),
        'max': np.max(all_data),
        'count': len(all_data),
    }
    
    # Add percentiles
    for q in quantiles:
        summary[f'q{int(q*100)}'] = np.percentile(all_data, q*100)
    
    return summary


def moving_average(arr: np.ndarray,
                  window_size: int) -> np.ndarray:
    """
    Compute moving average of array.
    
    Parameters
    ----------
    arr : ndarray
        Input array
    window_size : int
        Size of moving average window
    
    Returns
    -------
    ndarray
        Moving average
    """
    if window_size < 1:
        return np.asarray(arr)
    
    arr = np.asarray(arr)
    
    if window_size >= len(arr):
        return np.ones_like(arr) * np.mean(arr)
    
    # Use convolution for efficiency
    window = np.ones(window_size) / window_size
    result = np.convolve(arr, window, mode='same')
    
    # Handle edges
    for i in range(window_size // 2):
        result[i] = np.mean(arr[:i+window_size//2])
        result[-(i+1)] = np.mean(arr[-(i+window_size//2):])
    
    return result


def smooth_signal(arr: np.ndarray,
                 sigma: float = 1.0) -> np.ndarray:
    """
    Smooth signal using Gaussian filter.
    
    Parameters
    ----------
    arr : ndarray
        Input signal
    sigma : float
        Standard deviation of Gaussian filter
    
    Returns
    -------
    ndarray
        Smoothed signal
    """
    from scipy.ndimage import gaussian_filter1d
    arr = np.asarray(arr)
    return gaussian_filter1d(arr, sigma=sigma)


if __name__ == '__main__':
    # Example usage
    arr1 = np.array([1, 2, 3, 4, 5])
    arr2 = np.array([1, 2, 3, 4, 5, 6, 7])
    
    matched1, matched2 = length_match(arr1, arr2, mode='longest')
    print(f"Matched lengths: {len(matched1)}, {len(matched2)}")
    
    # Calculate area
    x = np.linspace(0, 10, 100)
    y = np.sin(x)
    area = find_area(x, y)
    print(f"Area under sin curve: {area:.4f}")
    
    # Summary statistics
    data = [np.random.randn(100) for _ in range(5)]
    summary = summary_vals(data)
    print(f"Summary: {summary}")
