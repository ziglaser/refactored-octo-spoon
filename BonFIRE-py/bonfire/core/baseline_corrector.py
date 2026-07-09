"""
Baseline correction module for BonFIRE data.

Handles fitting and removal of baseline/background from spectroscopic signals.
"""

import numpy as np
from scipy.optimize import curve_fit
from scipy.interpolate import interp1d
from typing import Tuple, Optional, Dict, Any
import logging

logger = logging.getLogger(__name__)


class BaselineCorrector:
    """
    Fits and corrects baseline/background in spectroscopic data.
    
    Supports multiple baseline models:
    - No baseline (0)
    - Linear (1)
    - Exponential (2)
    - Linear + Exponential (3)
    
    Parameters
    ----------
    fit_type : int, optional
        Baseline model type (default: 1 for linear)
    float_fraction : float, optional
        Fraction to allow floating of baseline coefficients (default: 0.1 for ±10%)
    cut_low : float, optional
        Lower percentile cutoff for fitting region (default: 0.03 for 3rd percentile)
    cut_high : float, optional
        Upper percentile cutoff for fitting region (default: 0.8 for 80th percentile)
    """
    
    def __init__(self,
                 fit_type: int = 1,
                 float_fraction: float = 0.1,
                 cut_low: float = 0.03,
                 cut_high: float = 0.8):
        """Initialize the baseline corrector."""
        self.fit_type = fit_type
        self.float_fraction = float_fraction
        self.cut_low = cut_low
        self.cut_high = cut_high
    
    def linear_baseline(self, x: np.ndarray,
                       slope: float,
                       intercept: float) -> np.ndarray:
        """Linear baseline model: y = slope*x + intercept."""
        return slope * x + intercept
    
    def exponential_baseline(self, x: np.ndarray,
                            amplitude: float,
                            rate: float,
                            offset: float = 0) -> np.ndarray:
        """Exponential baseline model: y = A*exp(-rate*x) + offset."""
        # Constrain to prevent overflow
        rate = np.clip(rate, 1e-10, 1e10)
        try:
            result = amplitude * np.exp(-rate * x) + offset
            # Clip extreme values to avoid overflow
            result = np.clip(result, -1e10, 1e10)
            return result
        except:
            return np.ones_like(x) * offset
    
    def combined_baseline(self, x: np.ndarray,
                         slope: float,
                         intercept: float,
                         amplitude: float,
                         rate: float) -> np.ndarray:
        """Combined linear + exponential baseline."""
        linear = self.linear_baseline(x, slope, intercept)
        exponential = self.exponential_baseline(x, amplitude, rate)
        return linear + exponential
    
    def _get_fitting_points(self, signal: np.ndarray) -> np.ndarray:
        """
        Select the baseline fitting region.

        Following the original MATLAB code (basefitfn.m), cut_low and cut_high
        are fractions of the *scan* (index positions), not signal percentiles:
        the baseline is fit to the first cut_low fraction of points (before the
        decay transient) and the last (1 - cut_high) fraction (after it).

        Parameters
        ----------
        signal : ndarray
            Signal array (ordered along the scan axis)

        Returns
        -------
        ndarray
            Boolean mask of fitting points
        """
        n = len(signal)
        i_low = max(int(np.ceil(n * self.cut_low)), 1)
        i_high = min(int(np.ceil(n * self.cut_high)), n - 1)

        fit_mask = np.zeros(n, dtype=bool)
        fit_mask[:i_low] = True
        fit_mask[i_high:] = True

        return fit_mask
    
    def fit_baseline(self, x: np.ndarray,
                    signal: np.ndarray,
                    weights: Optional[np.ndarray] = None) -> Tuple[np.ndarray, np.ndarray]:
        """
        Fit baseline to signal data.
        
        Parameters
        ----------
        x : ndarray
            Independent variable (e.g., time, wavenumber)
        signal : ndarray
            Signal data
        weights : ndarray, optional
            Weights for fitting
        
        Returns
        -------
        baseline : ndarray
            Fitted baseline
        signal_corrected : ndarray
            Baseline-subtracted signal
        """
        x = np.asarray(x).flatten()
        signal = np.asarray(signal).flatten()
        
        if len(x) != len(signal):
            raise ValueError("x and signal must have same length")
        
        # Remove NaN values
        mask = np.isfinite(signal) & np.isfinite(x)
        x_fit = x[mask]
        signal_fit = signal[mask]
        
        if len(signal_fit) < 2:
            logger.warning("Insufficient data for baseline fitting")
            return np.zeros_like(signal), signal
        
        try:
            if self.fit_type == 0:
                # No baseline correction
                baseline = np.zeros_like(signal)
            
            elif self.fit_type == 1:
                # Linear baseline
                baseline = self._fit_linear(x_fit, signal_fit)
                # Interpolate back to original x
                baseline = self._interpolate_baseline(x_fit, baseline, x)
            
            elif self.fit_type == 2:
                # Exponential baseline
                baseline = self._fit_exponential(x_fit, signal_fit)
                baseline = self._interpolate_baseline(x_fit, baseline, x)
            
            elif self.fit_type == 3:
                # Combined linear + exponential
                baseline = self._fit_combined(x_fit, signal_fit)
                baseline = self._interpolate_baseline(x_fit, baseline, x)
            
            else:
                logger.warning(f"Unknown baseline type {self.fit_type}")
                baseline = np.zeros_like(signal)
            
            # Subtract baseline (keep negative residual noise - clamping the
            # baseline to the signal would bias subsequent fits)
            signal_corrected = signal - baseline
            
            return baseline, signal_corrected
        
        except Exception as e:
            logger.error(f"Baseline fitting failed: {e}")
            return np.zeros_like(signal), signal
    
    def _fit_linear(self, x: np.ndarray, signal: np.ndarray) -> np.ndarray:
        """Fit linear baseline."""
        # Get points in fitting region
        fit_mask = self._get_fitting_points(signal)
        
        if np.sum(fit_mask) < 2:
            # Not enough points, use simple average
            slope = 0
            intercept = np.mean(signal)
        else:
            x_fit = x[fit_mask]
            y_fit = signal[fit_mask]
            
            try:
                # Fit line to low/high regions
                coeffs = np.polyfit(x_fit, y_fit, deg=1)
                slope, intercept = coeffs[0], coeffs[1]
            except:
                slope = 0
                intercept = np.mean(signal)
        
        return self.linear_baseline(x, slope, intercept)
    
    def _fit_exponential(self, x: np.ndarray, signal: np.ndarray) -> np.ndarray:
        """Fit exponential baseline."""
        fit_mask = self._get_fitting_points(signal)
        
        if np.sum(fit_mask) < 3:
            # Not enough points, use constant
            offset = np.mean(signal)
            return np.ones_like(signal) * offset
        
        x_fit = x[fit_mask]
        y_fit = signal[fit_mask]
        
        try:
            # Initial guess
            offset = np.min(y_fit)
            amplitude = np.max(y_fit) - offset
            rate = 0.1
            
            popt, _ = curve_fit(
                self.exponential_baseline,
                x_fit, y_fit,
                p0=[amplitude, rate, offset],
                maxfev=1000,
                bounds=([0.01, 1e-10, -np.inf],
                       [np.inf, 100, np.inf])
            )
            
            return self.exponential_baseline(x, *popt)
        
        except:
            # Fallback to constant
            offset = np.mean(signal)
            return np.ones_like(signal) * offset
    
    def _fit_combined(self, x: np.ndarray, signal: np.ndarray) -> np.ndarray:
        """Fit combined linear + exponential baseline."""
        fit_mask = self._get_fitting_points(signal)
        
        if np.sum(fit_mask) < 4:
            # Not enough points, use linear
            return self._fit_linear(x, signal)
        
        x_fit = x[fit_mask]
        y_fit = signal[fit_mask]
        
        try:
            # Initial guess from linear component
            linear_coeffs = np.polyfit(x_fit, y_fit, deg=1)
            slope, intercept = linear_coeffs[0], linear_coeffs[1]
            
            # Exponential component guess
            amplitude = 0.1 * np.max(signal)
            rate = 0.1
            
            popt, _ = curve_fit(
                self.combined_baseline,
                x_fit, y_fit,
                p0=[slope, intercept, amplitude, rate],
                maxfev=1000,
                bounds=([-np.inf, -np.inf, 0, 1e-10],
                       [np.inf, np.inf, np.inf, 100])
            )
            
            return self.combined_baseline(x, *popt)
        
        except:
            # Fallback to linear
            return self._fit_linear(x, signal)
    
    def _interpolate_baseline(self, x_fit: np.ndarray,
                            baseline_fit: np.ndarray,
                            x_orig: np.ndarray) -> np.ndarray:
        """
        Interpolate baseline to original x coordinates.
        """
        if len(x_fit) == len(x_orig) and np.allclose(x_fit, x_orig):
            return baseline_fit
        
        try:
            # Linear interpolation
            f = interp1d(x_fit, baseline_fit, kind='linear',
                        bounds_error=False, fill_value='extrapolate')
            return f(x_orig)
        except:
            # Fallback to nearest neighbor
            return np.interp(x_orig, x_fit, baseline_fit)
    
    def estimate_snr(self, signal: np.ndarray,
                    baseline: np.ndarray) -> float:
        """
        Estimate signal-to-noise ratio.
        
        Parameters
        ----------
        signal : ndarray
            Original signal
        baseline : ndarray
            Fitted baseline (estimate of noise)
        
        Returns
        -------
        float
            SNR in decibels
        """
        signal_power = np.mean(signal ** 2)
        noise_power = np.mean(baseline ** 2)
        
        if noise_power < 1e-10:
            noise_power = np.std(baseline) ** 2
        
        if noise_power > 0:
            snr_db = 10 * np.log10(signal_power / noise_power)
        else:
            snr_db = np.inf
        
        return snr_db


if __name__ == '__main__':
    # Example usage
    logging.basicConfig(level=logging.INFO)
    
    # Create sample data
    x = np.linspace(0, 10, 100)
    baseline_true = 0.5 * x + 1.0
    signal = 100 * np.exp(-(x - 5)**2 / 2) + baseline_true
    
    corrector = BaselineCorrector(fit_type=1)
    baseline, signal_corrected = corrector.fit_baseline(x, signal)
    
    print(f"Original signal range: {signal.min():.2f} - {signal.max():.2f}")
    print(f"Corrected signal range: {signal_corrected.min():.2f} - {signal_corrected.max():.2f}")
    print(f"SNR: {corrector.estimate_snr(signal, baseline):.2f} dB")
