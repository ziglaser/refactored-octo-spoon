"""
Basic usage examples for BonFIRE Python package.

This script demonstrates:
1. Data loading
2. Baseline correction
3. Lifetime fitting
4. Results visualization
5. Batch processing
"""

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import logging

# Setup logging to see informational messages
logging.basicConfig(level=logging.INFO, format='%(name)s - %(levelname)s - %(message)s')

# Allow running this script directly from the repo without installing the package
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import bonfire
from bonfire.core import BaselineCorrector, LifetimeFitter
from bonfire.visualization import plot_lifetime_fit, plot_baseline_correction


def example_1_generate_synthetic_data():
    """Example 1: Generate synthetic BonFIRE-like data."""
    print("\n" + "="*60)
    print("Example 1: Generating Synthetic Data")
    print("="*60)
    
    # Create time delay array (ps)
    T = np.linspace(0, 500, 1000)

    # Create signal: exponential decay convolved with Gaussian IRF
    # This is a typical fluorescence lifetime decay
    tau = 50  # Lifetime in ps
    irf_width = 30  # IRF width (FWHM) in ps
    t0 = 50  # Time zero in ps

    # Analytical Gaussian-IRF x exponential convolution (what BonFIRE measures)
    from scipy.special import erfc
    sigma = irf_width / 2.355
    x = sigma / (np.sqrt(2) * tau)
    ts = T - t0
    signal = 100 * 0.5 * np.exp(x**2 - ts / tau) * erfc(x - ts / (np.sqrt(2) * sigma))

    # Add baseline
    baseline_true = 5 + 0.01 * T
    signal = signal + baseline_true

    # Add noise
    signal = signal + np.random.normal(0, 2, len(T))
    
    print(f"Time range: {T[0]:.1f} - {T[-1]:.1f} ps")
    print(f"True lifetime: {tau} ps")
    print(f"Signal range: {signal.min():.1f} - {signal.max():.1f}")
    
    return T, signal


def example_2_baseline_correction(T, signal):
    """Example 2: Baseline correction."""
    print("\n" + "="*60)
    print("Example 2: Baseline Correction")
    print("="*60)
    
    # Create corrector with linear baseline
    corrector = BaselineCorrector(fit_type=1)
    
    # Fit baseline
    baseline, corrected = corrector.fit_baseline(T, signal)
    
    print(f"Baseline range: {baseline.min():.2f} - {baseline.max():.2f}")
    print(f"Corrected signal range: {corrected.min():.2f} - {corrected.max():.2f}")
    print(f"SNR: {corrector.estimate_snr(signal, baseline):.2f} dB")
    
    # Visualize
    fig, axes = plot_baseline_correction(T, signal, baseline, corrected)
    fig.savefig('example_2_baseline_correction.png', dpi=100)
    print("Saved figure to: example_2_baseline_correction.png")
    plt.close(fig)
    
    return baseline, corrected


def example_3_lifetime_fitting(T, corrected_signal):
    """Example 3: Lifetime fitting."""
    print("\n" + "="*60)
    print("Example 3: Lifetime Fitting")
    print("="*60)
    
    # Create fitter for monoexponential decay
    fitter = LifetimeFitter(fit_type=1, pulse_width=30)
    
    # Fit the decay curve
    fit_params = fitter.fit(T, corrected_signal)
    
    print(f"Fit status: {fit_params.get('status', 'unknown')}")
    print(f"Fitted lifetime: {fit_params.get('lifetime', np.nan):.2f} ps")
    print(f"R²: {fit_params.get('r_squared', np.nan):.4f}")
    print(f"χ²: {fit_params.get('chisq', np.nan):.4f}")
    
    # Get fitted curve
    fitted_curve = fitter.model(T, **fit_params)
    
    # Visualize
    fig, axes = plot_lifetime_fit(T, corrected_signal, fitted_curve,
                                 residuals=fit_params.get('residuals'),
                                 fit_params=fit_params)
    fig.savefig('example_3_lifetime_fitting.png', dpi=100)
    print("Saved figure to: example_3_lifetime_fitting.png")
    plt.close(fig)
    
    return fit_params


def example_4_different_decay_models(T, corrected_signal):
    """Example 4: Compare different decay models."""
    print("\n" + "="*60)
    print("Example 4: Comparing Decay Models")
    print("="*60)
    
    models = [
        (1, "Monoexponential"),
        (2, "Biexponential"),
        (3, "Stretched Exponential"),
    ]
    
    results = {}
    
    fig, axes = plt.subplots(1, len(models), figsize=(15, 4))
    
    for (model_type, name), ax in zip(models, axes):
        print(f"\nFitting {name}...")
        
        fitter = LifetimeFitter(fit_type=model_type, pulse_width=30)
        fit_params = fitter.fit(T, corrected_signal)
        
        if fit_params.get('status') == 'success':
            fitted_curve = fitter.model(T, **fit_params)
            
            # Plot
            ax.semilogy(T, corrected_signal, 'o', label='Data', markersize=3, alpha=0.7)
            ax.semilogy(T, fitted_curve, 'r-', label='Fit', linewidth=2)
            ax.set_xlabel('Time (ps)')
            ax.set_ylabel('Intensity (a.u.)')
            ax.set_title(f"{name}\nR² = {fit_params['r_squared']:.4f}")
            ax.legend()
            ax.grid(True, alpha=0.3, which='both')
            
            # Extract main lifetime
            if 'lifetime' in fit_params:
                lifetime = fit_params['lifetime']
            elif 'tau' in fit_params:
                lifetime = fit_params['tau']
            else:
                lifetime = np.nan
            
            print(f"  Lifetime: {lifetime:.2f} ps")
            print(f"  R²: {fit_params['r_squared']:.4f}")
            
            results[name] = fit_params
    
    plt.tight_layout()
    plt.savefig('example_4_decay_models.png', dpi=100)
    print("\nSaved figure to: example_4_decay_models.png")
    plt.close(fig)
    
    return results


def example_5_peak_fitting(wavenumber=None, intensity=None):
    """Example 5: Peak fitting for spectral data."""
    print("\n" + "="*60)
    print("Example 5: Spectral Peak Fitting")
    print("="*60)
    
    # Generate synthetic spectral data: two resolvable peaks
    wavenumber = np.linspace(1500, 1700, 500)
    intensity = 100 * np.exp(-((wavenumber - 1600)**2) / (2*20**2))
    intensity += 40 * np.exp(-((wavenumber - 1660)**2) / (2*10**2))
    intensity += np.random.normal(0, 2, len(wavenumber))
    
    # Fit peaks
    from bonfire.fitting import peak_fitting
    
    result = peak_fitting(wavenumber, intensity, peak_type='gaussian', num_peaks=2)
    
    if result.get('status') == 'success':
        print(f"R²: {result['r_squared']:.4f}")
        print(f"Number of peaks: {len(result['peak_info'])}")
        
        for i, peak in enumerate(result['peak_info']):
            print(f"\nPeak {i+1}:")
            print(f"  Center: {peak['center']:.2f} cm⁻¹")
            print(f"  FWHM: {peak['fwhm']:.2f} cm⁻¹")
            print(f"  Amplitude: {peak['amplitude']:.2f}")
        
        # Visualize
        from bonfire.visualization import plot_peak_fit
        fig, ax = plot_peak_fit(wavenumber, intensity, result)
        fig.savefig('example_5_peak_fitting.png', dpi=100)
        print("\nSaved figure to: example_5_peak_fitting.png")
        plt.close(fig)
    else:
        print(f"Peak fitting failed: {result.get('error', 'unknown error')}")


def example_6_batch_processing():
    """Example 6: Batch processing multiple files."""
    print("\n" + "="*60)
    print("Example 6: Batch Processing")
    print("="*60)
    
    # Configure processor
    config = {
        'lt_fit_type': 1,  # Monoexponential
        'base_fit_type': 1,  # Linear baseline
        'fit_channels': [1],  # Fit first channel
        'verbose': 1,
    }
    
    processor = bonfire.BonFIREProcessor(config)
    
    # In a real scenario, you would process a directory:
    # results = processor.process_batch('data_directory/', pattern='*.txt')
    
    # For this example, we'll process our synthetic data
    print("\nExample: Processing 3 synthetic datasets...")
    
    for i in range(3):
        print(f"\nDataset {i+1}:")
        T, signal = example_1_generate_synthetic_data()
        
        # In a real processor, you would save to disk and process
        # Here we just create the result structure
        corrector = BaselineCorrector(fit_type=1)
        baseline, corrected = corrector.fit_baseline(T, signal)

        fitter = LifetimeFitter(fit_type=1, pulse_width=30)
        fit_params = fitter.fit(T, corrected)
        
        print(f"  Lifetime: {fit_params.get('lifetime', 0):.2f} ps")
        print(f"  R²: {fit_params.get('r_squared', 0):.4f}")
    
    print("\n✓ Batch processing example complete")


def main():
    """Run all examples."""
    print("\n" + "#"*60)
    print("# BonFIRE Python Package - Usage Examples")
    print("#"*60)
    
    # Example 1: Generate data
    T, signal = example_1_generate_synthetic_data()
    
    # Example 2: Baseline correction
    baseline, corrected_signal = example_2_baseline_correction(T, signal)
    
    # Example 3: Lifetime fitting
    fit_params = example_3_lifetime_fitting(T, corrected_signal)
    
    # Example 4: Compare models
    model_results = example_4_different_decay_models(T, corrected_signal)
    
    # Example 5: Peak fitting
    example_5_peak_fitting()
    
    # Example 6: Batch processing concept
    example_6_batch_processing()
    
    print("\n" + "#"*60)
    print("# All examples completed successfully!")
    print("#"*60)
    print("\nGenerated files:")
    print("  - example_2_baseline_correction.png")
    print("  - example_3_lifetime_fitting.png")
    print("  - example_4_decay_models.png")
    print("  - example_5_peak_fitting.png")


if __name__ == '__main__':
    main()
