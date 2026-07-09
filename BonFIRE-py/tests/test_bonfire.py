"""
Test suite for the BonFIRE Python package.

Run directly:      python tests/test_bonfire.py
Or with pytest:    pytest tests/

Each test builds synthetic data with known ground truth and checks that the
package recovers it. This exercises the full pipeline: loading, baseline
correction, lifetime fitting, peak fitting, and batch processing.
"""

import sys
import tempfile
import traceback
from pathlib import Path

import numpy as np

# Allow running from the repo without installing the package
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib
matplotlib.use('Agg')  # No display needed for tests

import bonfire
from bonfire.core import BonFIREProcessor, LifetimeFitter, BaselineCorrector
from bonfire.fitting import peak_fitting
from bonfire.utils import ensure_column, length_match, find_area
from bonfire.visualization import plot_lifetime_fit, plot_baseline_correction


# ---------------------------------------------------------------------------
# Synthetic data helpers
# ---------------------------------------------------------------------------

def make_decay(tau=50.0, t0=50.0, irf_fwhm=30.0, amplitude=100.0,
               baseline_intercept=5.0, baseline_slope=0.01,
               noise=2.0, n=1000, t_max=500.0, seed=0):
    """Gaussian-IRF-convolved monoexponential decay on a linear baseline."""
    from scipy.special import erfc

    rng = np.random.default_rng(seed)
    T = np.linspace(0, t_max, n)

    sigma = irf_fwhm / 2.355
    x = sigma / (np.sqrt(2) * tau)
    ts = T - t0
    decay = 0.5 * amplitude * np.exp(np.clip(x**2 - ts / tau, -700, 700)) \
        * erfc(x - ts / (np.sqrt(2) * sigma))

    baseline = baseline_intercept + baseline_slope * T
    signal = decay + baseline + rng.normal(0, noise, n)
    return T, signal, baseline


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

def test_package_imports():
    """All public modules import and the top-level API is present."""
    for name in ('BonFIREProcessor', 'LifetimeFitter', 'BaselineCorrector',
                 'load_bonfire_data', 'save_tif', 'peak_fitting'):
        assert hasattr(bonfire, name), f"bonfire.{name} missing"


def test_baseline_correction():
    """Linear baseline is recovered from the scan wings."""
    T, signal, true_baseline = make_decay()

    corrector = BaselineCorrector(fit_type=1)
    baseline, corrected = corrector.fit_baseline(T, signal)

    # The recovered baseline should track the true one within the noise level
    err = np.mean(np.abs(baseline - true_baseline))
    assert err < 2.0, f"baseline error too large: {err:.2f}"
    # Corrected signal should retain negative noise (no clamping at zero)
    assert corrected.min() < 0, "corrected signal was clamped at zero"


def test_lifetime_fit_recovers_tau():
    """Monoexponential fit recovers a known lifetime within 10%."""
    tau_true, t0_true = 50.0, 50.0
    T, signal, _ = make_decay(tau=tau_true, t0=t0_true)

    corrector = BaselineCorrector(fit_type=1)
    _, corrected = corrector.fit_baseline(T, signal)

    fitter = LifetimeFitter(fit_type=1, pulse_width=30.0)
    params = fitter.fit(T, corrected)

    assert params.get('status') == 'success', f"fit failed: {params.get('error')}"
    assert abs(params['tau'] - tau_true) / tau_true < 0.10, \
        f"tau {params['tau']:.1f} not within 10% of {tau_true}"
    assert abs(params['t0'] - t0_true) < 10.0, f"t0 {params['t0']:.1f} far from {t0_true}"
    assert params['r_squared'] > 0.9


def test_model_evaluation_from_fit_params():
    """fitter.model(T, **fit_params) works with the dict fit() returns.

    Regression test: this used to raise TypeError because fit() returns
    metadata keys ('lifetime', 'status', ...) that model() did not filter.
    """
    T, signal, _ = make_decay()
    fitter = LifetimeFitter(fit_type=1, pulse_width=30.0)
    params = fitter.fit(T, signal)

    curve = fitter.model(T, **params)
    assert curve.shape == T.shape
    assert np.all(np.isfinite(curve))


def test_model_gives_clear_error_on_failed_fit():
    """model() raises an informative ValueError, not a cryptic TypeError."""
    fitter = LifetimeFitter(fit_type=1)
    failed = {'status': 'failed', 'error': 'synthetic failure'}
    try:
        fitter.model(np.linspace(0, 10, 5), **failed)
    except ValueError as e:
        assert 'fit' in str(e).lower()
    else:
        raise AssertionError("model() should raise ValueError for a failed fit")


def test_biexponential_fit():
    """Biexponential fit succeeds and reports an amplitude-weighted lifetime."""
    T, signal, _ = make_decay(tau=50.0)
    fitter = LifetimeFitter(fit_type=2, pulse_width=30.0)
    params = fitter.fit(T, signal)

    assert params.get('status') == 'success', f"fit failed: {params.get('error')}"
    assert params['r_squared'] > 0.9
    curve = fitter.model(T, **params)
    assert np.all(np.isfinite(curve))


def test_peak_fitting():
    """Two Gaussian peaks are located within a few cm^-1."""
    rng = np.random.default_rng(1)
    wn = np.linspace(1500, 1700, 500)
    intensity = 100 * np.exp(-((wn - 1600) ** 2) / (2 * 20 ** 2))
    intensity += 40 * np.exp(-((wn - 1655) ** 2) / (2 * 10 ** 2))
    intensity += rng.normal(0, 1.5, len(wn))

    result = peak_fitting(wn, intensity, peak_type='gaussian', num_peaks=2)

    assert result.get('status') == 'success', f"peak fit failed: {result.get('error')}"
    centers = sorted(p['center'] for p in result['peak_info'])
    assert abs(centers[0] - 1600) < 5, f"peak 1 center off: {centers[0]:.1f}"
    assert abs(centers[1] - 1655) < 5, f"peak 2 center off: {centers[1]:.1f}"
    assert result['r_squared'] > 0.9


def test_processor_end_to_end(tmp_dir=None):
    """Full pipeline: .txt file on disk -> load -> baseline -> lifetime fit."""
    tau_true = 50.0
    T, signal, _ = make_decay(tau=tau_true)

    own_tmp = tmp_dir is None
    tmp_dir = tmp_dir or tempfile.mkdtemp(prefix='bonfire_test_')
    data_file = Path(tmp_dir) / 'synthetic_750nm_3mW_1600cm.txt'
    np.savetxt(data_file, np.column_stack([T, signal]),
               header='synthetic BonFIRE test data')

    processor = BonFIREProcessor({
        'lt_fit_type': 1,      # monoexponential
        'base_fit_type': 1,    # linear baseline
        'fit_channels': [1],   # single signal column
        'pulse_width': 30.0,
    })
    result = processor.process_file(str(data_file))

    params = result['fit_params_ch1']
    assert params.get('status') == 'success', f"fit failed: {params.get('error')}"
    assert abs(params['lifetime'] - tau_true) / tau_true < 0.10, \
        f"lifetime {params['lifetime']:.1f} not within 10% of {tau_true}"
    assert 'fit_signal_ch1' in result
    assert result['fit_signal_ch1'].shape == T.shape
    assert result['residuals_ch1'].ndim == 1, "residuals should be 1-D, not broadcast"

    if own_tmp:
        import shutil
        shutil.rmtree(tmp_dir, ignore_errors=True)


def test_batch_processing():
    """process_batch handles a directory of files and summarizes lifetimes."""
    import shutil
    tmp_dir = tempfile.mkdtemp(prefix='bonfire_batch_')
    try:
        for i, tau in enumerate([30.0, 50.0, 80.0]):
            T, signal, _ = make_decay(tau=tau, seed=i)
            np.savetxt(Path(tmp_dir) / f'scan_{i}.txt',
                       np.column_stack([T, signal]))

        processor = BonFIREProcessor({
            'lt_fit_type': 1,
            'base_fit_type': 1,
            'fit_channels': [1],
            'pulse_width': 30.0,
        })
        results = processor.process_batch(tmp_dir, pattern='*.txt')
        assert results['num_files'] == 3
        assert len(results['errors']) == 0, f"errors: {results['errors']}"

        summary = processor.get_summary()
        assert summary['successfully_processed'] == 3
        assert 20 < summary['lifetime_mean'] < 100
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def test_visualization():
    """Plot helpers run and produce figure files."""
    import shutil
    import matplotlib.pyplot as plt

    T, signal, _ = make_decay()
    corrector = BaselineCorrector(fit_type=1)
    baseline, corrected = corrector.fit_baseline(T, signal)

    fitter = LifetimeFitter(fit_type=1, pulse_width=30.0)
    params = fitter.fit(T, corrected)
    curve = fitter.model(T, **params)

    tmp_dir = tempfile.mkdtemp(prefix='bonfire_plots_')
    try:
        fig, _ = plot_baseline_correction(T, signal, baseline, corrected)
        fig.savefig(Path(tmp_dir) / 'baseline.png')
        plt.close(fig)

        fig, _ = plot_lifetime_fit(T, corrected, curve, fit_params=params)
        fig.savefig(Path(tmp_dir) / 'lifetime.png')
        plt.close(fig)

        assert (Path(tmp_dir) / 'baseline.png').stat().st_size > 0
        assert (Path(tmp_dir) / 'lifetime.png').stat().st_size > 0
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def test_utils():
    """Utility helpers behave as documented."""
    assert ensure_column(np.arange(5)).shape == (5, 1)

    a, b = length_match(np.arange(5), np.arange(8), mode='shortest')
    assert len(a) == len(b) == 5

    x = np.linspace(0, np.pi, 200)
    area = find_area(x, np.sin(x))
    assert abs(area - 2.0) < 0.01  # integral of sin over [0, pi] = 2


# ---------------------------------------------------------------------------
# Standalone runner
# ---------------------------------------------------------------------------

def main():
    tests = [
        test_package_imports,
        test_baseline_correction,
        test_lifetime_fit_recovers_tau,
        test_model_evaluation_from_fit_params,
        test_model_gives_clear_error_on_failed_fit,
        test_biexponential_fit,
        test_peak_fitting,
        test_processor_end_to_end,
        test_batch_processing,
        test_visualization,
        test_utils,
    ]

    print(f"BonFIRE package test suite ({bonfire.__version__})")
    print("=" * 60)

    failures = 0
    for test in tests:
        name = test.__name__
        try:
            test()
            print(f"  PASS  {name}")
        except Exception:
            failures += 1
            print(f"  FAIL  {name}")
            traceback.print_exc()

    print("=" * 60)
    if failures:
        print(f"{failures}/{len(tests)} tests FAILED")
        return 1
    print(f"All {len(tests)} tests passed.")
    return 0


if __name__ == '__main__':
    sys.exit(main())
