"""
Lifetime fitting module for BonFIRE data.

Handles fitting of fluorescence lifetime decay curves with various 
exponential models convolved with Gaussian instrument response function (IRF).
"""

import numpy as np
from scipy.optimize import curve_fit, minimize
from scipy.special import erfc, erfcx, gamma as gamma_func
from typing import Dict, Tuple, Optional, Callable, Any
import logging

logger = logging.getLogger(__name__)


class LifetimeFitter:
    """
    Fits fluorescence lifetime decay data.
    
    Supports various decay models convolved with Gaussian IRF:
    - Monoexponential decay
    - Biexponential decay
    - Stretched exponential decay
    - Stretched biexponential decay
    
    Parameters
    ----------
    fit_type : int, optional
        Fitting model:
        - 0: No fitting
        - 1: Gaussian * monoexponential (default)
        - 2: Gaussian * biexponential
        - 3: Gaussian * stretched exponential
        - 4: Gaussian * stretched biexponential
    pulse_width : float, optional
        Laser pulse width (FWHM in ps). If None, fit as parameter.
    """
    
    def __init__(self,
                 fit_type: int = 1,
                 pulse_width: Optional[float] = None,
                 max_iterations: int = 10000):
        """Initialize the lifetime fitter."""
        self.fit_type = fit_type
        self.pulse_width = pulse_width
        self.max_iterations = max_iterations
        self.last_params = {}
        
        # Standard pulse width to use if not specified (ps)
        self.default_pulse_width = 50.0
    
    def _gaussian_irresponse(self, t: np.ndarray, 
                            sigma: float) -> np.ndarray:
        """
        Compute Gaussian instrument response function.
        
        Parameters
        ----------
        t : ndarray
            Time points
        sigma : float
            Standard deviation of Gaussian (related to FWHM by FWHM = 2.355*sigma)
        
        Returns
        -------
        ndarray
            Gaussian IRF values normalized to unit integral
        """
        irf = np.exp(-0.5 * (t / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))
        return irf / np.max(irf)  # Normalize
    
    def _convolve_decay(self, t: np.ndarray,
                       decay_func: Callable,
                       irf: np.ndarray,
                       **kwargs) -> np.ndarray:
        """
        Convolve decay function with instrument response.
        
        Uses analytical solution when available, otherwise numerical convolution.
        """
        # Analytical convolution with Gaussian IRF for exponential decay
        sigma = kwargs.get('sigma', self.default_pulse_width / 2.355)
        
        if 'tau' in kwargs and 'amplitude' in kwargs:
            # Analytical convolution: Gaussian * exponential
            tau = kwargs['tau']
            amplitude = kwargs['amplitude']
            t0 = kwargs.get('t0', 0)
            
            # Shifted time
            t_shift = t - t0
            
            # Analytical solution for Gaussian * exp(-t/tau)
            exp_term = np.exp(sigma**2 / (2*tau**2) - t_shift/tau)
            erfc_term = erfc((sigma/tau - t_shift/sigma) / np.sqrt(2))
            
            result = 0.5 * amplitude * exp_term * erfc_term
            result[t < t0] = 0  # Causality: no signal before t0
            
            return result
        else:
            # Numerical convolution fallback
            dt = np.abs(np.mean(np.diff(t)))
            decay = decay_func(t, **kwargs)
            
            # Simple convolution via FFT
            result = np.convolve(decay, irf, mode='same') * dt
            return result
    
    def monoexponential(self, t: np.ndarray,
                       amplitude: float,
                       tau: float,
                       offset: float = 0,
                       t0: float = 0) -> np.ndarray:
        """
        Monoexponential decay convolved with Gaussian IRF.
        
        y(t) = A * Gaussian * exp(-(t-t0)/tau) + offset
        """
        sigma = self.pulse_width / 2.355 if self.pulse_width else self.default_pulse_width / 2.355

        t_shift = np.asarray(t, dtype=float) - t0
        tau = max(tau, 0.01)  # Prevent negative/zero lifetime

        # Analytical Gaussian * exponential convolution:
        #   0.5 * A * exp(x^2 - t'/tau) * erfc(x - t'/(sqrt(2)*sigma)),  x = sigma/(sqrt(2)*tau)
        # Evaluated piecewise for numerical stability: the naive form overflows
        # (exp -> inf, erfc -> 0) for t' << t0 or very small tau.
        x = sigma / (np.sqrt(2) * tau)
        u = x - t_shift / (np.sqrt(2) * sigma)

        decay = np.empty_like(t_shift)
        pos = u > 0
        # For u > 0 use erfc(u) = erfcx(u)*exp(-u^2); exponents combine to a pure Gaussian
        decay[pos] = erfcx(u[pos]) * np.exp(-0.5 * (t_shift[pos] / sigma) ** 2)
        decay[~pos] = np.exp(x**2 - t_shift[~pos] / tau) * erfc(u[~pos])

        return 0.5 * amplitude * decay + offset
    
    def biexponential(self, t: np.ndarray,
                     amp1: float,
                     tau1: float,
                     amp2: float,
                     tau2: float,
                     offset: float = 0,
                     t0: float = 0) -> np.ndarray:
        """
        Biexponential decay: sum of two monoexponential components.
        """
        result = (self.monoexponential(t, amp1, tau1, 0, t0) +
                 self.monoexponential(t, amp2, tau2, 0, t0) +
                 offset)
        return result
    
    def stretched_exponential(self, t: np.ndarray,
                            amplitude: float,
                            tau: float,
                            beta: float,
                            offset: float = 0,
                            t0: float = 0) -> np.ndarray:
        """
        Stretched exponential decay: exp(-(t/tau)^beta).
        
        Parameters
        ----------
        beta : float
            Stretching exponent (0 < beta <= 1)
        """
        sigma = self.pulse_width / 2.355 if self.pulse_width else self.default_pulse_width / 2.355

        t = np.asarray(t, dtype=float)
        t_shift = np.maximum(t - t0, 1e-10)  # Avoid 0**beta issues
        beta = np.clip(beta, 0.01, 2.0)  # Allow stretched and compressed decays

        # Simplified approximation for stretched exponential convolution
        decay = amplitude * np.exp(-(t_shift / tau) ** beta)
        decay[t - t0 < 0] = 0

        # Apply Gaussian smoothing to approximate the IRF convolution.
        # gaussian_filter1d takes sigma in samples, so convert from time units.
        dt = np.median(np.diff(t)) if len(t) > 1 else 1.0
        sigma_samples = sigma / dt if dt > 0 else 0
        if sigma_samples > 0.5:
            from scipy.ndimage import gaussian_filter1d
            decay = gaussian_filter1d(decay, sigma=sigma_samples)

        return decay + offset
    
    def fit(self, t: np.ndarray, 
           signal: np.ndarray,
           initial_guess: Optional[Dict[str, float]] = None) -> Dict[str, float]:
        """
        Fit decay curve to data.
        
        Parameters
        ----------
        t : ndarray
            Time points
        signal : ndarray
            Signal (counts)
        initial_guess : dict, optional
            Initial parameter guesses
        
        Returns
        -------
        dict
            Fitted parameters and quality metrics:
            - amplitude/amp1/amp2: peak amplitudes
            - tau/tau1/tau2: decay times
            - offset: background offset
            - t0: time zero
            - chisq: reduced chi-squared
            - residuals: fit residuals
            - r_squared: coefficient of determination
        """
        signal = np.asarray(signal).flatten()
        t = np.asarray(t).flatten()
        
        # Remove non-finite values (keep negatives: baseline-corrected
        # data legitimately contains negative noise)
        mask = np.isfinite(signal) & np.isfinite(t)
        t_fit = t[mask]
        signal_fit = signal[mask]
        
        if len(signal_fit) < 3:
            logger.warning("Insufficient valid data points for fitting")
            return {}
        
        # Set up initial guess
        if initial_guess is None:
            initial_guess = self._estimate_initial_params(t_fit, signal_fit)
        
        try:
            if self.fit_type == 0:
                # No fitting
                result = {'fit_type': 0, 'status': 'no fit'}
            
            elif self.fit_type == 1:
                # Monoexponential
                result = self._fit_monoexponential(t_fit, signal_fit, initial_guess)
            
            elif self.fit_type == 2:
                # Biexponential
                result = self._fit_biexponential(t_fit, signal_fit, initial_guess)
            
            elif self.fit_type == 3:
                # Stretched exponential
                result = self._fit_stretched_exponential(t_fit, signal_fit, initial_guess)
            
            elif self.fit_type == 4:
                # Stretched biexponential
                result = self._fit_stretched_biexponential(t_fit, signal_fit, initial_guess)
            
            else:
                result = {'fit_type': self.fit_type, 'status': 'unknown fit type'}
            
            # Compute quality metrics
            if 'fit' in result and result['fit'] is not None:
                fit_signal = result['fit']
                residuals = signal_fit - fit_signal
                ss_res = np.sum(residuals**2)
                ss_tot = np.sum((signal_fit - np.mean(signal_fit))**2)

                n_params = result.get('n_params', len(initial_guess))
                dof = max(len(signal_fit) - n_params, 1)
                result['chisq'] = ss_res / dof
                result['r_squared'] = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
                result['residuals'] = residuals
            
            return result
        
        except Exception as e:
            logger.error(f"Fitting error: {str(e)}")
            return {'status': 'fit failed', 'error': str(e)}
    
    def _estimate_initial_params(self, t: np.ndarray, 
                                signal: np.ndarray) -> Dict[str, float]:
        """Estimate initial parameters from data."""
        # Find peak and baseline
        peak_idx = np.argmax(signal)
        peak_val = signal[peak_idx]
        baseline = np.percentile(signal, 5)
        amplitude = peak_val - baseline
        
        # Estimate lifetime from slope after peak (per unit time, not per sample)
        dt = np.median(np.diff(t)) if len(t) > 1 else 1.0
        if peak_idx < len(signal) - 10 and dt > 0:
            tail = signal[peak_idx+5:peak_idx+10]
            if np.any(tail > 0):
                log_tail = np.log(np.maximum(tail, 1e-12))
                slope = np.mean(np.diff(log_tail)) / dt
                tau = -1.0 / slope if slope < 0 else 10.0
            else:
                tau = 10.0
        else:
            tau = 10.0
        
        t0 = t[peak_idx]
        
        return {
            'amplitude': amplitude,
            'tau': tau,
            'offset': baseline,
            't0': t0,
        }
    
    @staticmethod
    def _t0_bounds(t: np.ndarray) -> Tuple[float, float]:
        """Feasible bounds for the time-zero parameter: the full scan range."""
        t_lo, t_hi = float(np.min(t)), float(np.max(t))
        span = max(t_hi - t_lo, 1.0)
        return t_lo - 0.1 * span, t_hi

    @staticmethod
    def _signal_scale(signal: np.ndarray) -> float:
        """Characteristic amplitude scale of the signal."""
        scale = float(np.max(np.abs(signal)))
        return scale if scale > 0 else 1.0

    @staticmethod
    def _clip_p0(p0: list, lower: list, upper: list) -> list:
        """Clip initial guesses into the fit bounds so curve_fit never sees an infeasible x0."""
        return [min(max(p, lo), hi) for p, lo, hi in zip(p0, lower, upper)]

    def _fit_monoexponential(self, t: np.ndarray,
                            signal: np.ndarray,
                            initial_guess: Dict) -> Dict:
        """Fit monoexponential model."""
        try:
            t0_lo, t0_hi = self._t0_bounds(t)
            scale = self._signal_scale(signal)
            lower = [0, 0.1, -2 * scale, t0_lo]
            upper = [10 * scale, 1e4, 2 * scale, t0_hi]
            p0 = self._clip_p0(
                [initial_guess.get('amplitude', 100),
                 initial_guess.get('tau', 10),
                 initial_guess.get('offset', 0),
                 initial_guess.get('t0', t[0])],
                lower, upper)

            popt, pcov = curve_fit(
                self.monoexponential,
                t, signal,
                p0=p0,
                maxfev=self.max_iterations,
                bounds=(lower, upper),
            )

            fit = self.monoexponential(t, *popt)

            return {
                'amplitude': popt[0],
                'tau': popt[1],
                'lifetime': popt[1],  # Alias for convenience
                'offset': popt[2],
                't0': popt[3],
                'fit': fit,
                'fit_type': 1,
                'n_params': len(popt),
                'status': 'success',
            }
        except Exception as e:
            logger.error(f"Monoexponential fit failed: {e}")
            return {'status': 'failed', 'error': str(e)}
    
    def _fit_biexponential(self, t: np.ndarray,
                          signal: np.ndarray,
                          initial_guess: Dict) -> Dict:
        """Fit biexponential model."""
        try:
            amp = initial_guess.get('amplitude', 100)
            tau = initial_guess.get('tau', 10)
            t0_lo, t0_hi = self._t0_bounds(t)
            scale = self._signal_scale(signal)
            lower = [0, 0.1, 0, 0.1, -2 * scale, t0_lo]
            upper = [10 * scale, 100, 10 * scale, 1e4, 2 * scale, t0_hi]
            p0 = self._clip_p0(
                [amp*0.6, tau*0.5, amp*0.4, tau*2,
                 initial_guess.get('offset', 0),
                 initial_guess.get('t0', t[0])],
                lower, upper)

            popt, pcov = curve_fit(
                self.biexponential,
                t, signal,
                p0=p0,
                maxfev=self.max_iterations,
                bounds=(lower, upper),
            )

            fit = self.biexponential(t, *popt)

            return {
                'amp1': popt[0],
                'tau1': popt[1],
                'amp2': popt[2],
                'tau2': popt[3],
                'lifetime': (popt[0]*popt[1] + popt[2]*popt[3]) / (popt[0] + popt[2]),
                'offset': popt[4],
                't0': popt[5],
                'fit': fit,
                'fit_type': 2,
                'n_params': len(popt),
                'status': 'success',
            }
        except Exception as e:
            logger.error(f"Biexponential fit failed: {e}")
            return {'status': 'failed', 'error': str(e)}
    
    def _fit_stretched_exponential(self, t: np.ndarray,
                                  signal: np.ndarray,
                                  initial_guess: Dict) -> Dict:
        """Fit stretched exponential model."""
        try:
            t0_lo, t0_hi = self._t0_bounds(t)
            scale = self._signal_scale(signal)
            lower = [0, 0.1, 0.1, -2 * scale, t0_lo]
            upper = [10 * scale, 1e4, 1.8, 2 * scale, t0_hi]
            p0 = self._clip_p0(
                [initial_guess.get('amplitude', 100),
                 initial_guess.get('tau', 10),
                 0.8,  # beta
                 initial_guess.get('offset', 0),
                 initial_guess.get('t0', t[0])],
                lower, upper)

            popt, pcov = curve_fit(
                self.stretched_exponential,
                t, signal,
                p0=p0,
                maxfev=self.max_iterations,
                bounds=(lower, upper),
            )

            fit = self.stretched_exponential(t, *popt)

            return {
                'amplitude': popt[0],
                'tau': popt[1],
                'beta': popt[2],
                # Mean lifetime of a stretched exponential: tau * Gamma(1 + 1/beta)
                'lifetime': popt[1] * gamma_func(1.0 + 1.0 / popt[2]),
                'offset': popt[3],
                't0': popt[4],
                'fit': fit,
                'fit_type': 3,
                'n_params': len(popt),
                'status': 'success',
            }
        except Exception as e:
            logger.error(f"Stretched exponential fit failed: {e}")
            return {'status': 'failed', 'error': str(e)}
    
    def _fit_stretched_biexponential(self, t: np.ndarray,
                                    signal: np.ndarray,
                                    initial_guess: Dict) -> Dict:
        """Fit stretched biexponential model (simplified)."""
        # Use biexponential as approximation
        return self._fit_biexponential(t, signal, initial_guess)
    
    def model(self, t: np.ndarray, **params) -> np.ndarray:
        """
        Evaluate model with given parameters.
        
        Dispatches to appropriate model based on fit_type.
        Filters out non-parameter keys (status, fit, etc.).
        """
        # Filter out metadata keys that aren't actual parameters
        metadata_keys = {'fit', 'status', 'fit_type', 'chisq', 'r_squared', 'residuals',
                         'rmse', 'error', 'covariance', 'lifetime', 'n_params'}
        clean_params = {k: v for k, v in params.items() if k not in metadata_keys}

        if not clean_params:
            raise ValueError(
                "No model parameters available - the fit likely failed "
                f"(status: {params.get('status', 'unknown')}, "
                f"error: {params.get('error', 'none')})")

        if self.fit_type == 1:
            return self.monoexponential(t, **clean_params)
        elif self.fit_type in (2, 4):
            # Stretched biexponential (4) is fit with the biexponential model
            return self.biexponential(t, **clean_params)
        elif self.fit_type == 3:
            return self.stretched_exponential(t, **clean_params)
        else:
            return np.zeros_like(t)