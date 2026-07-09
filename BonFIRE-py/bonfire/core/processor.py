"""
Main BonFIRE data processor.

Handles batch processing of spectroscopic data, including loading, 
baseline correction, and lifetime fitting.
"""

import numpy as np
import warnings
from pathlib import Path
from typing import Optional, Dict, List, Tuple, Any
import logging

from .baseline_corrector import BaselineCorrector
from .lifetime_fitter import LifetimeFitter
from ..io import load_bonfire_data
from ..utils import ensure_column, length_match

logger = logging.getLogger(__name__)


class BonFIREProcessor:
    """
    Main class for processing BonFIRE spectroscopic data.
    
    Handles batch processing of multiple files, baseline correction,
    lifetime fitting, and data visualization.
    
    Parameters
    ----------
    config : dict, optional
        Configuration parameters including:
        - lt_fit_type : int, fitting model (0=none, 1=monoexp, 2=biexp, 3=stretchexp, 4=strbiexp)
        - base_fit_type : int, baseline model (0=none, 1=linear, 2=exponential, 3=both)
        - fit_channels : list, channels to fit
        - power_norm_type : int, normalization method
        - pulse_width : float, laser pulse width in ps
        - float_base : float, fraction to float baseline coefficients
        - cut_low : float, lower baseline fit percentile cutoff
        - cut_high : float, upper baseline fit percentile cutoff
        - snr_cutoff : float, minimum SNR for fitting
    """
    
    def __init__(self, config: Optional[Dict[str, Any]] = None):
        """Initialize the processor with configuration."""
        # Default configuration
        self.config = {
            'lt_fit_type': 1,  # Gaussian convolved with monoexponential
            'base_fit_type': 1,  # Linear baseline
            'fit_channels': [2],  # Channel to fit
            'power_norm_type': 1,  # Normalize by IR power
            'pulse_width': None,  # Float pulse width
            'float_base': 0.1,  # ±10% baseline float
            'cut_low': 0.03,  # 3rd percentile cutoff
            'cut_high': 0.8,  # 80th percentile cutoff
            'snr_cutoff': -np.inf,  # Fit all pixels
            'verbose': 2,  # Full annotation on figures
            'show_progress': True,
        }
        
        # Update with user config
        if config is not None:
            self.config.update(config)
        
        # Initialize component processors
        self.baseline_corrector = BaselineCorrector(
            fit_type=self.config['base_fit_type'],
            float_fraction=self.config['float_base'],
            cut_low=self.config['cut_low'],
            cut_high=self.config['cut_high'],
        )
        
        self.lifetime_fitter = LifetimeFitter(
            fit_type=self.config['lt_fit_type'],
            pulse_width=self.config['pulse_width'],
        )
        
        self.results = {}
        
    def process_file(self, filepath: str) -> Dict[str, Any]:
        """
        Process a single BonFIRE data file.
        
        Parameters
        ----------
        filepath : str
            Path to the BonFIRE data file (.txt, .tif, or .raw)
        
        Returns
        -------
        dict
            Processing results including:
            - T : time delay array
            - signal : processed signal
            - baseline : fitted baseline
            - lifetime : fitted lifetime
            - fit_params : fitting parameters
            - info : metadata
        """
        logger.info(f"Processing file: {filepath}")
        
        # Load data
        T, signal, info, data, sigsds, delay_pos = load_bonfire_data(filepath)
        
        result = {
            'filepath': filepath,
            'info': info,
            'T': T,
            'signal': signal,
            'data': data,
            'sigsds': sigsds,
            'delay_pos': delay_pos,
        }
        
        # Process each channel
        for ch in self.config['fit_channels']:
            if ch > len(signal):
                logger.warning(f"Channel {ch} not available")
                continue
            
            ch_signal = np.asarray(signal[ch-1]).flatten()

            # Baseline correction
            if self.config['base_fit_type'] > 0:
                baseline, baseline_corrected = self.baseline_corrector.fit_baseline(T, ch_signal)
                result[f'baseline_ch{ch}'] = baseline
                result[f'signal_corrected_ch{ch}'] = baseline_corrected
                fitting_signal = baseline_corrected
            else:
                result[f'baseline_ch{ch}'] = np.zeros_like(T)
                fitting_signal = ch_signal

            # Lifetime fitting
            if self.config['lt_fit_type'] > 0:
                fit_params = self.lifetime_fitter.fit(T, fitting_signal)
                result[f'fit_params_ch{ch}'] = fit_params
                if fit_params.get('status') == 'success':
                    fit_signal = self.lifetime_fitter.model(T, **fit_params)
                    result[f'fit_signal_ch{ch}'] = fit_signal
                    result[f'residuals_ch{ch}'] = fitting_signal - fit_signal
                else:
                    logger.warning(
                        f"Lifetime fit did not succeed for channel {ch} "
                        f"({fit_params.get('error', 'unknown error')})")
        
        return result
    
    def process_batch(self, directory: str, pattern: str = '*') -> Dict[str, Any]:
        """
        Process multiple files in a directory.
        
        Parameters
        ----------
        directory : str
            Root directory containing data files or subdirectories
        pattern : str, optional
            File pattern to match (e.g., '*.txt', '*.raw')
        
        Returns
        -------
        dict
            Summary of batch processing results
        """
        directory = Path(directory)
        
        # Find all files matching pattern
        files = sorted(directory.glob(f'**/{pattern}'))
        logger.info(f"Found {len(files)} files to process")
        
        batch_results = {
            'num_files': len(files),
            'files': [],
            'errors': [],
        }
        
        for i, filepath in enumerate(files):
            try:
                if self.config['show_progress']:
                    logger.info(f"Processing {i+1}/{len(files)}: {filepath.name}")
                
                result = self.process_file(str(filepath))
                batch_results['files'].append(result)
                
            except Exception as e:
                logger.error(f"Error processing {filepath}: {str(e)}")
                batch_results['errors'].append({
                    'file': str(filepath),
                    'error': str(e),
                })
        
        self.results = batch_results
        return batch_results
    
    def get_summary(self) -> Dict[str, Any]:
        """
        Generate summary statistics from batch processing.
        
        Returns
        -------
        dict
            Summary including file count, error count, and aggregate statistics
        """
        if not self.results:
            logger.warning("No results to summarize")
            return {}
        
        summary = {
            'total_files': self.results['num_files'],
            'successfully_processed': len(self.results['files']),
            'errors': len(self.results['errors']),
        }
        
        # Extract lifetimes if available
        lifetimes = []
        for result in self.results['files']:
            for ch in self.config['fit_channels']:
                key = f'fit_params_ch{ch}'
                if key in result and 'lifetime' in result[key]:
                    lifetimes.append(result[key]['lifetime'])
        
        if lifetimes:
            summary['lifetime_mean'] = np.mean(lifetimes)
            summary['lifetime_std'] = np.std(lifetimes)
            summary['lifetime_min'] = np.min(lifetimes)
            summary['lifetime_max'] = np.max(lifetimes)
        
        return summary


if __name__ == '__main__':
    # Example usage
    logging.basicConfig(level=logging.INFO)
    
    processor = BonFIREProcessor()
    results = processor.process_batch('/path/to/data')
    summary = processor.get_summary()
    print(summary)
