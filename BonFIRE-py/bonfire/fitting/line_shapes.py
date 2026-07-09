"""Spectral line shapes and peak fitting functions."""

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import wofz
from typing import Dict, Tuple, Optional, Callable
import logging

logger = logging.getLogger(__name__)


def gaussian_profile(x: np.ndarray,
                    amplitude: float,
                    center: float,
                    sigma: float,
                    offset: float = 0) -> np.ndarray:
    """
    Gaussian peak profile.
    
    Parameters
    ----------
    x : ndarray
        Independent variable
    amplitude : float
        Peak height
    center : float
        Peak center position
    sigma : float
        Standard deviation (related to FWHM by FWHM = 2.355*sigma)
    offset : float, optional
        Baseline offset
    
    Returns
    -------
    ndarray
        Gaussian profile
    """
    return amplitude * np.exp(-((x - center) ** 2) / (2 * sigma ** 2)) + offset


def lorentzian_profile(x: np.ndarray,
                       amplitude: float,
                       center: float,
                       gamma: float,
                       offset: float = 0) -> np.ndarray:
    """
    Lorentzian peak profile.
    
    Parameters
    ----------
    x : ndarray
        Independent variable
    amplitude : float
        Peak height
    center : float
        Peak center position
    gamma : float
        Half-width at half-maximum (HWHM)
    offset : float, optional
        Baseline offset
    
    Returns
    -------
    ndarray
        Lorentzian profile
    """
    return amplitude / (1 + ((x - center) / gamma) ** 2) + offset


def voigt_profile(x: np.ndarray,
                 amplitude: float,
                 center: float,
                 sigma: float,
                 gamma: float,
                 offset: float = 0) -> np.ndarray:
    """
    Voigt peak profile (convolution of Gaussian and Lorentzian).
    
    Particularly useful for molecular spectroscopy where both
    natural broadening (Lorentzian) and Doppler broadening (Gaussian) occur.
    
    Parameters
    ----------
    x : ndarray
        Independent variable
    amplitude : float
        Peak height
    center : float
        Peak center position
    sigma : float
        Gaussian standard deviation (Doppler width)
    gamma : float
        Lorentzian HWHM (natural width)
    offset : float, optional
        Baseline offset
    
    Returns
    -------
    ndarray
        Voigt profile
    
    Notes
    -----
    Uses the complex error function implementation from scipy.special.wofz
    for numerical efficiency and accuracy.
    """
    # Normalized detuning
    z = ((x - center) + 1j * gamma) / (sigma * np.sqrt(2))
    
    # Voigt line shape (normalized)
    voigt = np.real(wofz(z)) / (sigma * np.sqrt(2 * np.pi))
    
    # Scale by amplitude
    return amplitude * voigt + offset


def exponential_profile(x: np.ndarray,
                       amplitude: float,
                       center: float,
                       tau: float,
                       offset: float = 0,
                       decay_direction: str = 'right') -> np.ndarray:
    """
    Exponential decay profile.
    
    Parameters
    ----------
    x : ndarray
        Independent variable
    amplitude : float
        Amplitude
    center : float
        Position where exponential starts
    tau : float
        Decay time constant
    offset : float, optional
        Baseline offset
    decay_direction : str
        'right': decay from center to right (default)
        'left': decay from center to left
        'both': decay in both directions
    
    Returns
    -------
    ndarray
        Exponential profile
    """
    if decay_direction == 'right':
        profile = np.where(x >= center,
                         amplitude * np.exp(-(x - center) / tau),
                         0)
    elif decay_direction == 'left':
        profile = np.where(x <= center,
                         amplitude * np.exp((x - center) / tau),
                         0)
    elif decay_direction == 'both':
        profile = amplitude * np.exp(-np.abs(x - center) / tau)
    else:
        raise ValueError(f"Unknown decay_direction: {decay_direction}")
    
    return profile + offset


def peak_fitting(x: np.ndarray,
                y: np.ndarray,
                peak_type: str = 'gaussian',
                num_peaks: int = 1,
                initial_guess: Optional[Dict] = None,
                **kwargs) -> Dict:
    """
    Fit peaks to spectroscopic data.
    
    Parameters
    ----------
    x : ndarray
        Independent variable (wavenumber, wavelength, etc.)
    y : ndarray
        Signal/intensity
    peak_type : str
        Type of peak: 'gaussian', 'lorentzian', 'voigt'
    num_peaks : int, optional
        Number of peaks to fit (default: 1)
    initial_guess : dict, optional
        Initial parameter guesses
    **kwargs
        Additional parameters passed to curve_fit
    
    Returns
    -------
    dict
        Fitting results including:
        - parameters : fitted parameters
        - covariance : parameter covariance
        - fit_signal : fitted signal
        - residuals : fit residuals
        - r_squared : coefficient of determination
        - peak_info : information about each peak
    """
    x = np.asarray(x).flatten()
    y = np.asarray(y).flatten()
    
    if len(x) != len(y):
        raise ValueError("x and y must have same length")
    
    # Remove NaN values
    mask = np.isfinite(y) & np.isfinite(x)
    x_fit = x[mask]
    y_fit = y[mask]
    
    # Get baseline estimate
    baseline = np.percentile(y_fit, 5)
    y_baseline = y_fit - baseline
    
    # Find peaks
    peak_indices = _find_peaks(x_fit, y_baseline, num_peaks)
    
    # Build initial guess
    if initial_guess is None:
        initial_guess = {}
    
    initial_params = _build_initial_guess(x_fit, y_baseline, peak_indices,
                                          peak_type, initial_guess, baseline)
    
    # Fit peaks
    try:
        if peak_type == 'gaussian':
            fit_func = _multi_gaussian
            bounds = _get_gaussian_bounds(len(peak_indices), initial_params)
        elif peak_type == 'lorentzian':
            fit_func = _multi_lorentzian
            bounds = _get_lorentzian_bounds(len(peak_indices), initial_params)
        elif peak_type == 'voigt':
            fit_func = _multi_voigt
            bounds = _get_voigt_bounds(len(peak_indices), initial_params)
        else:
            raise ValueError(f"Unknown peak_type: {peak_type}")
        
        max_iter = kwargs.pop('maxfev', 5000)

        # Clip initial guesses into bounds so curve_fit never sees an infeasible x0
        initial_params = [min(max(p, lo), hi)
                          for p, lo, hi in zip(initial_params, bounds[0], bounds[1])]

        popt, pcov = curve_fit(fit_func, x_fit, y_fit,
                               p0=initial_params,
                               maxfev=max_iter,
                               bounds=bounds,
                               **kwargs)
        
        # Compute fit quality
        fit_signal = fit_func(x_fit, *popt)
        residuals = y_fit - fit_signal
        ss_res = np.sum(residuals ** 2)
        ss_tot = np.sum((y_fit - np.mean(y_fit)) ** 2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
        
        # Parse parameters into peak info
        peak_info = _parse_peak_params(popt, peak_type, num_peaks)
        
        return {
            'parameters': popt,
            'covariance': pcov,
            'fit_signal': fit_signal,
            'residuals': residuals,
            'r_squared': r_squared,
            'rmse': np.sqrt(np.mean(residuals ** 2)),
            'peak_info': peak_info,
            'peak_type': peak_type,
            'num_peaks': num_peaks,
            'status': 'success',
        }
    
    except Exception as e:
        logger.error(f"Peak fitting failed: {e}")
        return {
            'status': 'failed',
            'error': str(e),
            'peak_type': peak_type,
            'num_peaks': num_peaks,
        }


def _find_peaks(x: np.ndarray,
               y: np.ndarray,
               num_peaks: int) -> np.ndarray:
    """Find approximate peak locations."""
    from scipy.signal import find_peaks

    # Require some prominence and separation so noise spikes and multiple
    # local maxima on one broad peak don't crowd out real secondary peaks
    span = np.max(y) - np.min(y)
    min_distance = max(1, len(y) // 100)
    peaks, props = find_peaks(y, prominence=0.05 * span, distance=min_distance)

    if len(peaks) == 0:
        # No peaks found, use global maximum
        peaks = np.array([np.argmax(y)])
    elif len(peaks) > num_peaks:
        # Too many peaks, keep the most prominent
        prominences = props['prominences']
        peaks = peaks[np.argsort(prominences)[-num_peaks:]]

    if len(peaks) < num_peaks:
        # Too few peaks, pad with the global maximum
        while len(peaks) < num_peaks:
            peaks = np.append(peaks, np.argmax(y))

    return np.sort(peaks)


def _build_initial_guess(x: np.ndarray,
                        y: np.ndarray,
                        peak_indices: np.ndarray,
                        peak_type: str,
                        user_guess: Dict,
                        baseline: float) -> list:
    """Build initial parameter guess for fitting."""
    params = []
    
    for i, idx in enumerate(peak_indices):
        # Peak position
        center = x[idx]
        # Peak amplitude
        amplitude = y[idx]
        
        # Width estimate
        if peak_type == 'gaussian':
            # Estimate sigma from peak width
            left_idx = max(0, idx - 10)
            right_idx = min(len(x) - 1, idx + 10)
            fwhm = x[right_idx] - x[left_idx]
            sigma = fwhm / 2.355

            params.extend([amplitude, center, sigma])

        elif peak_type == 'lorentzian':
            # Estimate gamma
            left_idx = max(0, idx - 10)
            right_idx = min(len(x) - 1, idx + 10)
            fwhm = x[right_idx] - x[left_idx]
            gamma = fwhm / 2.0

            params.extend([amplitude, center, gamma])
        
        elif peak_type == 'voigt':
            # Gaussian component
            fwhm = (x[min(len(x)-1, idx+10)] - x[max(0, idx-10)]) / 2
            sigma = fwhm / 2.355
            gamma = fwhm / 2.0
            
            params.extend([amplitude, center, sigma, gamma])
    
    # Add offset
    params.append(baseline)
    
    return params


def _multi_gaussian(x: np.ndarray,
                   *params) -> np.ndarray:
    """Multiple Gaussian peaks."""
    n_peaks = (len(params) - 1) // 3
    result = np.zeros_like(x, dtype=float)
    
    for i in range(n_peaks):
        amplitude = params[3*i]
        center = params[3*i + 1]
        sigma = params[3*i + 2]
        
        result += gaussian_profile(x, amplitude, center, sigma)
    
    result += params[-1]  # offset
    return result


def _multi_lorentzian(x: np.ndarray,
                     *params) -> np.ndarray:
    """Multiple Lorentzian peaks."""
    n_peaks = (len(params) - 1) // 3
    result = np.zeros_like(x, dtype=float)
    
    for i in range(n_peaks):
        amplitude = params[3*i]
        center = params[3*i + 1]
        gamma = params[3*i + 2]
        
        result += lorentzian_profile(x, amplitude, center, gamma)
    
    result += params[-1]  # offset
    return result


def _multi_voigt(x: np.ndarray,
                *params) -> np.ndarray:
    """Multiple Voigt peaks."""
    n_peaks = (len(params) - 1) // 4
    result = np.zeros_like(x, dtype=float)
    
    for i in range(n_peaks):
        amplitude = params[4*i]
        center = params[4*i + 1]
        sigma = params[4*i + 2]
        gamma = params[4*i + 3]
        
        result += voigt_profile(x, amplitude, center, sigma, gamma)
    
    result += params[-1]  # offset
    return result


def _get_gaussian_bounds(n_peaks: int,
                         params: list) -> Tuple[list, list]:
    """Get parameter bounds for Gaussian fitting."""
    lower = []
    upper = []
    
    for i in range(n_peaks):
        # amplitude bounds (use |amplitude| so a negative guess can't invert the bounds)
        amp = max(abs(params[3*i]), 1e-9)
        lower.extend([0.001 * amp, params[3*i+1] - 100, 0.01])
        upper.extend([1000 * amp, params[3*i+1] + 100, 1000])

    # offset bounds
    lower.append(-1000)
    upper.append(1000)

    return lower, upper


def _get_lorentzian_bounds(n_peaks: int,
                           params: list) -> Tuple[list, list]:
    """Get parameter bounds for Lorentzian fitting."""
    lower = []
    upper = []

    for i in range(n_peaks):
        # amplitude, center, gamma bounds
        amp = max(abs(params[3*i]), 1e-9)
        lower.extend([0.001 * amp, params[3*i+1] - 100, 0.01])
        upper.extend([1000 * amp, params[3*i+1] + 100, 1000])

    # offset bounds
    lower.append(-1000)
    upper.append(1000)

    return lower, upper


def _get_voigt_bounds(n_peaks: int,
                      params: list) -> Tuple[list, list]:
    """Get parameter bounds for Voigt fitting."""
    lower = []
    upper = []

    for i in range(n_peaks):
        # amplitude, center, sigma, gamma bounds
        amp = max(abs(params[4*i]), 1e-9)
        lower.extend([0.001 * amp, params[4*i+1] - 100, 0.01, 0.01])
        upper.extend([1000 * amp, params[4*i+1] + 100, 1000, 1000])

    # offset bounds
    lower.append(-1000)
    upper.append(1000)

    return lower, upper


def _parse_peak_params(params: np.ndarray,
                      peak_type: str,
                      num_peaks: int) -> list:
    """Parse parameters into peak information."""
    peaks = []
    
    if peak_type == 'gaussian':
        params_per_peak = 3
    elif peak_type == 'lorentzian':
        params_per_peak = 3
    elif peak_type == 'voigt':
        params_per_peak = 4
    else:
        return []
    
    for i in range(num_peaks):
        peak_dict = {}
        
        if peak_type == 'gaussian':
            peak_dict['amplitude'] = params[3*i]
            peak_dict['center'] = params[3*i + 1]
            peak_dict['sigma'] = params[3*i + 2]
            peak_dict['fwhm'] = 2.355 * params[3*i + 2]
        
        elif peak_type == 'lorentzian':
            peak_dict['amplitude'] = params[3*i]
            peak_dict['center'] = params[3*i + 1]
            peak_dict['gamma'] = params[3*i + 2]
            peak_dict['fwhm'] = 2 * params[3*i + 2]
        
        elif peak_type == 'voigt':
            peak_dict['amplitude'] = params[4*i]
            peak_dict['center'] = params[4*i + 1]
            peak_dict['sigma'] = params[4*i + 2]
            peak_dict['gamma'] = params[4*i + 3]
            peak_dict['fwhm'] = 2.355 * params[4*i + 2]
        
        peaks.append(peak_dict)
    
    return peaks


if __name__ == '__main__':
    # Example usage
    import matplotlib.pyplot as plt
    
    # Generate test data
    x = np.linspace(0, 10, 1000)
    y = gaussian_profile(x, 1.0, 5.0, 0.5)
    y += np.random.normal(0, 0.05, len(x))
    
    # Fit
    result = peak_fitting(x, y, peak_type='gaussian')
    
    print(f"R²: {result['r_squared']:.4f}")
    print(f"Peak info: {result['peak_info']}")
