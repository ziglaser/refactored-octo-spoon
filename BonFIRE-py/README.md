# BonFIRE Python Processing Package

A Python package for processing BonFIRE (Bond-selective Fluorescence-detected InfraRed-Excited) spectroscopic data: data loading, baseline correction, lifetime fitting (Gaussian IRF convolved with exponential decays), spectral peak fitting, and batch processing.

**Ported from the MATLAB BonFIRE Processing Code by:** PA Kocheril, H Wang, D Lee, N Naji, and L Wei

## Installation

From the folder containing this README:

```bash
cd BonFIRE-py
pip install -e .
```

This installs the package in "editable" mode along with its dependencies (NumPy, SciPy, Matplotlib, Pillow). Requires Python ≥ 3.8.

To verify the installation, run the test suite:

```bash
python tests/test_bonfire.py
```

You should see `All 11 tests passed.` (The tests also run under `pytest tests/` if you have pytest.)

Then try the worked examples, which generate figures in the current directory:

```bash
python examples/basic_usage.py
```

## Quick Start

### Process a data file

```python
import bonfire

# Configure the processor
processor = bonfire.BonFIREProcessor({
    'lt_fit_type': 1,      # 1=monoexp, 2=biexp, 3=stretched exp, 4=stretched biexp
    'base_fit_type': 1,    # 0=none, 1=linear, 2=exponential, 3=linear+exponential
    'fit_channels': [1],   # which signal column(s) to fit (1-based)
    'pulse_width': None,   # IRF FWHM in ps; None = use default (50 ps)
})

result = processor.process_file('path/to/scan.txt')

fit = result['fit_params_ch1']
if fit['status'] == 'success':
    print(f"Lifetime: {fit['lifetime']:.2f} ps  (R² = {fit['r_squared']:.4f})")
else:
    print(f"Fit failed: {fit['error']}")
```

`.txt` data files are read as whitespace-separated columns: the first column is the time delay, and each following column is one signal channel (`fit_channels=[1]` fits the first signal column). Lines starting with `%` or `#` are treated as header/comments. `.tif` and `.raw` files are also supported (see `bonfire.io.loaders`).

The result dictionary contains, per fitted channel `N`:

| Key | Contents |
|---|---|
| `T`, `signal` | time-delay array and list of raw channel arrays |
| `baseline_chN` | fitted baseline |
| `signal_corrected_chN` | baseline-subtracted signal |
| `fit_params_chN` | dict of fitted parameters (`lifetime`, `tau`, `t0`, `offset`, `r_squared`, `chisq`, `status`, ...) |
| `fit_signal_chN` | fitted model curve evaluated at `T` (only when the fit succeeded) |
| `residuals_chN` | data minus fit (only when the fit succeeded) |

### Batch processing

```python
results = processor.process_batch('data_directory/', pattern='*.txt')

summary = processor.get_summary()
print(f"Processed {summary['successfully_processed']}/{summary['total_files']} files")
print(f"Lifetime: {summary['lifetime_mean']:.2f} ± {summary['lifetime_std']:.2f} ps")
```

### Baseline correction only

`cut_low` and `cut_high` are fractions of the *scan*, matching the MATLAB code: the baseline is fit to the first `cut_low` fraction of time points (before the transient) and the last `1 - cut_high` fraction (after it).

```python
from bonfire.core import BaselineCorrector

corrector = BaselineCorrector(fit_type=1, cut_low=0.03, cut_high=0.8)
baseline, corrected = corrector.fit_baseline(T, signal)
```

### Lifetime fitting only

```python
from bonfire.core import LifetimeFitter

fitter = LifetimeFitter(fit_type=1, pulse_width=30.0)  # IRF FWHM in ps
params = fitter.fit(T, corrected)

if params['status'] == 'success':
    print(f"tau = {params['tau']:.2f} ps, t0 = {params['t0']:.2f} ps")
    fitted_curve = fitter.model(T, **params)   # evaluate the fitted model
```

Fit types:

- `1` – Gaussian IRF ⊗ monoexponential (returns `amplitude`, `tau`, `offset`, `t0`)
- `2` – Gaussian IRF ⊗ biexponential (returns `amp1`, `tau1`, `amp2`, `tau2`; `lifetime` is the amplitude-weighted mean)
- `3` – stretched exponential (returns `tau`, `beta`; `lifetime` is the mean lifetime `tau·Γ(1 + 1/β)`)
- `4` – stretched biexponential (currently fit with the biexponential model)

### Spectral peak fitting

```python
from bonfire.fitting import peak_fitting

result = peak_fitting(wavenumbers, intensity, peak_type='gaussian', num_peaks=2)
# peak_type: 'gaussian', 'lorentzian', or 'voigt'

for i, peak in enumerate(result['peak_info']):
    print(f"Peak {i+1}: center = {peak['center']:.2f} cm⁻¹, FWHM = {peak['fwhm']:.2f} cm⁻¹")
```

### Visualization

```python
from bonfire.visualization import (
    plot_lifetime_fit, plot_baseline_correction, plot_peak_fit, plot_signal,
)
import matplotlib.pyplot as plt

fig, axes = plot_baseline_correction(T, signal, baseline, corrected)
fig, axes = plot_lifetime_fit(T, corrected, fitted_curve,
                              residuals=params.get('residuals'),
                              fit_params=params)
plt.show()
```

## Package layout

```
bonfire/
├── core/
│   ├── processor.py           BonFIREProcessor: single-file and batch pipelines
│   ├── lifetime_fitter.py     LifetimeFitter: IRF-convolved decay fitting
│   └── baseline_corrector.py  BaselineCorrector: linear/exponential baselines
├── io/
│   ├── loaders.py             load_bonfire_data (.txt/.tif/.raw), load_metadata
│   └── savers.py              save_tif, save_results (JSON/text)
├── fitting/
│   └── line_shapes.py         Gaussian/Lorentzian/Voigt profiles, peak_fitting
├── utils/
│   └── helpers.py             ensure_column, length_match, find_area, ...
└── visualization/
    └── plots.py               plotting helpers
```

## Troubleshooting

- **`ModuleNotFoundError: No module named 'bonfire'`** — install the package first (`pip install -e .` from this folder). The bundled `examples/` and `tests/` scripts also work uninstalled because they add the repo to `sys.path` themselves.
- **Fit returns `status: 'failed'`** — check the `error` key in the returned dict. The processor logs a warning and omits `fit_signal_chN`/`residuals_chN` for that channel rather than crashing.
- **Every lifetime looks wrong** — make sure `pulse_width` matches your actual IRF FWHM (in ps). If `None`, a 50 ps default is assumed.

## Citation

If you use this package, please cite the original MATLAB work:

1. PA Kocheril, H Wang, D Lee, N Naji, and L Wei. *J Phys Chem Lett* **2024**, *15* (19), 5306-5314.
2. PA Kocheril, J Du, H Wang, RE Leighton, D Lee, Z Yang, N Naji, A Colazo, and L Wei. *Chem Sci* **2025**, *16*, 14905-14918.

## License

MIT License — see LICENSE.
