# Quick Start Guide - BonFIRE Python Package

Get started with BonFIRE data processing in 5 minutes!

## Installation

### 1. Install the Package

```bash
# Navigate to the package directory
cd bonfire-python

# Install in development mode (editable)
pip install -e .

# Or install normally
pip install .

# Or just install dependencies and use as a module
pip install -r requirements.txt
```

### 2. Verify Installation

```bash
python -c "import bonfire; print(bonfire.__version__)"
```

## Basic Usage

### Processing a Single File

```python
import bonfire

# Create processor
processor = bonfire.BonFIREProcessor()

# Load and process file
result = processor.process_file('data/sample.txt')

# Extract results
print(f"Lifetime: {result['fit_params_ch2']['lifetime']:.2f} ps")
print(f"Fit quality (R²): {result['fit_params_ch2']['r_squared']:.4f}")
```

### Processing Multiple Files

```python
import bonfire

processor = bonfire.BonFIREProcessor()

# Process all files in a directory
results = processor.process_batch('data_folder/', pattern='*.txt')

# Get summary
summary = processor.get_summary()
print(f"Processed: {summary['successfully_processed']} files")
print(f"Average lifetime: {summary['lifetime_mean']:.2f} ps")
```

### Plotting Results

```python
from bonfire.visualization import plot_lifetime_fit

# After processing
fig, axes = plot_lifetime_fit(
    result['T'],
    result['signal_corrected_ch2'],
    result['fit_signal_ch2'],
    residuals=result['residuals_ch2'],
    fit_params=result['fit_params_ch2']
)

fig.savefig('lifetime_fit.png')
```

## Configuration Options

Customize behavior with configuration:

```python
config = {
    'lt_fit_type': 1,        # 1=monoexp, 2=biexp, 3=stretched
    'base_fit_type': 1,      # 1=linear, 2=exp, 3=combined
    'fit_channels': [2],     # Which channels to fit
    'verbose': 2,            # Detail level (0, 1, or 2)
}

processor = bonfire.BonFIREProcessor(config)
```

## File Format Support

### Input Formats
- `.txt` - Text files with columns of data
- `.tif` / `.tiff` - TIFF image stacks
- `.raw` - Binary raw data

### Output Formats
- `.json` - Results as JSON
- `.txt` - Results as formatted text
- `.tif` - Images as TIFF

```python
from bonfire.io import save_results, save_tif

# Save results
save_results(result, 'output/results.json')

# Save images
save_tif(result['signal_corrected_ch2'], 'output/signal.tif')
```

## Common Tasks

### Task 1: Fit Decay Curve

```python
import numpy as np
from bonfire.core import LifetimeFitter

# Generate or load your data
T = np.linspace(0, 500, 1000)
signal = np.exp(-T / 50) + np.random.normal(0, 0.01, len(T))

# Fit monoexponential decay
fitter = bonfire.LifetimeFitter(fit_type=1)
params = fitter.fit(T, signal)

print(f"Lifetime: {params['lifetime']:.2f} ps")
```

### Task 2: Remove Baseline

```python
from bonfire.core import BaselineCorrector

# Create corrector
corrector = BaselineCorrector(fit_type=1)  # Linear

# Correct signal
baseline, corrected = corrector.fit_baseline(T, signal)

# Plot
import matplotlib.pyplot as plt
plt.figure()
plt.plot(T, signal, label='Original')
plt.plot(T, baseline, label='Baseline')
plt.plot(T, corrected, label='Corrected')
plt.legend()
plt.show()
```

### Task 3: Fit Spectral Peaks

```python
from bonfire.fitting import peak_fitting

# Your spectral data
wavenumbers = np.linspace(1500, 1700, 500)
intensity = 100*np.exp(-((wavenumbers-1600)**2)/400) + noise

# Fit Voigt profile
result = peak_fitting(wavenumbers, intensity, 
                     peak_type='voigt', num_peaks=1)

print(f"Peak center: {result['peak_info'][0]['center']:.2f}")
print(f"FWHM: {result['peak_info'][0]['fwhm']:.2f}")
print(f"R²: {result['r_squared']:.4f}")
```

### Task 4: Batch Processing with Configuration

```python
import bonfire
from bonfire.io import save_batch_summary

config = {
    'lt_fit_type': 2,        # Biexponential
    'base_fit_type': 1,
    'fit_channels': [1, 2],  # Fit both channels
}

processor = bonfire.BonFIREProcessor(config)

# Process directory
results = processor.process_batch('my_data/')

# Save summary
summary = processor.get_summary()
save_batch_summary(summary, 'output/')
```

## Troubleshooting

### Issue: Import Error

```python
# ImportError: No module named 'bonfire'
# Solution: Make sure you installed the package
pip install -e .
```

### Issue: File Not Found

```python
# FileNotFoundError: File not found: data/sample.txt
# Solution: Use absolute path or check current directory
import os
os.listdir('.')  # List files in current directory
```

### Issue: Fit Doesn't Converge

```python
# Provide better initial guess
initial_guess = {'amplitude': 100, 'tau': 20, 'offset': 5}
fitter = bonfire.LifetimeFitter(fit_type=1)
params = fitter.fit(T, signal, initial_guess=initial_guess)
```

### Issue: Memory Error with Large Files

```python
# Process files one at a time instead of loading all
import glob

for filepath in glob.glob('data/*.raw'):
    result = processor.process_file(filepath)
    # Save results immediately
    bonfire.io.save_results(result, f'output/{Path(filepath).stem}.json')
```

## Next Steps

1. **Run Examples**: `python examples/basic_usage.py`
2. **Read Full Docs**: See `README.md` for complete documentation
3. **Check API Reference**: Review docstrings in `bonfire/` modules
4. **Explore Functions**: Use `help(bonfire.FunctionName)` in Python

## Getting Help

### Online Resources
- README.md - Full package documentation
- CONVERSION_SUMMARY.md - MATLAB to Python mapping
- examples/ - Usage examples

### In Python
```python
import bonfire
help(bonfire.BonFIREProcessor)         # Package help
help(bonfire.BonFIREProcessor.process_file)  # Method help
```

### Citation
If you use this package, please cite:

Kocheril, PA et al. *Journal of Physical Chemistry Letters* **2024**, *15*(19), 5306-5314.

---

**Ready to process some BonFIRE data?** 🔬 Happy analyzing!
