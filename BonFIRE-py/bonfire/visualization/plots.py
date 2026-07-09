"""Plotting utilities for BonFIRE data visualization."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from typing import Optional, Dict, Any, List, Tuple
import logging

logger = logging.getLogger(__name__)


def plot_signal(T: np.ndarray,
               signal: np.ndarray,
               title: str = "Signal vs Time",
               xlabel: str = "Time (ps)",
               ylabel: str = "Intensity (a.u.)",
               ax: Optional[plt.Axes] = None,
               **kwargs) -> Tuple[Figure, plt.Axes]:
    """
    Plot signal data.
    
    Parameters
    ----------
    T : ndarray
        Time or independent variable
    signal : ndarray
        Signal data
    title : str, optional
        Plot title
    xlabel : str, optional
        X-axis label
    ylabel : str, optional
        Y-axis label
    ax : Axes, optional
        Axes object to plot on
    **kwargs
        Additional keyword arguments for plot()
    
    Returns
    -------
    fig, ax
        Matplotlib figure and axes objects
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 5))
    else:
        fig = ax.get_figure()
    
    ax.plot(T, signal, **kwargs)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    
    return fig, ax


def plot_lifetime_fit(T: np.ndarray,
                     signal: np.ndarray,
                     fit_signal: np.ndarray,
                     residuals: Optional[np.ndarray] = None,
                     fit_params: Optional[Dict] = None,
                     ax: Optional[plt.Axes] = None) -> Tuple[Figure, List[plt.Axes]]:
    """
    Plot lifetime decay data with fit and residuals.
    
    Parameters
    ----------
    T : ndarray
        Time delay
    signal : ndarray
        Measured signal
    fit_signal : ndarray
        Fitted signal
    residuals : ndarray, optional
        Fit residuals
    fit_params : dict, optional
        Fitting parameters for annotation
    ax : Axes, optional
        Axes object to plot on
    
    Returns
    -------
    fig, axes
        Figure and list of axes objects
    """
    if ax is None:
        if residuals is not None:
            fig, axes = plt.subplots(2, 1, figsize=(8, 7))
        else:
            fig, axes = plt.subplots(1, 1, figsize=(8, 5))
            axes = [axes]
    else:
        fig = ax.get_figure()
        axes = [ax]
    
    # Plot signal and fit
    axes[0].semilogy(T, signal, 'o', label='Data', markersize=4, alpha=0.7)
    axes[0].plot(T, fit_signal, 'r-', label='Fit', linewidth=2)
    axes[0].set_xlabel('Time Delay (ps)')
    axes[0].set_ylabel('Intensity (a.u.)')
    axes[0].set_title('Lifetime Fitting')
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)
    
    # Add fit parameters to plot
    if fit_params:
        text_str = _format_fit_params(fit_params)
        axes[0].text(0.98, 0.97, text_str,
                    transform=axes[0].transAxes,
                    verticalalignment='top',
                    horizontalalignment='right',
                    bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5),
                    fontsize=8, family='monospace')
    
    # Plot residuals if available
    if residuals is not None and len(axes) > 1:
        axes[1].plot(T, residuals, 'o-', markersize=3, alpha=0.7)
        axes[1].axhline(y=0, color='r', linestyle='--', alpha=0.5)
        axes[1].set_xlabel('Time Delay (ps)')
        axes[1].set_ylabel('Residuals')
        axes[1].set_title('Fit Residuals')
        axes[1].grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    return fig, axes


def plot_baseline_correction(T: np.ndarray,
                            signal: np.ndarray,
                            baseline: np.ndarray,
                            corrected_signal: Optional[np.ndarray] = None,
                            ax: Optional[plt.Axes] = None) -> Tuple[Figure, List[plt.Axes]]:
    """
    Plot baseline correction visualization.
    
    Parameters
    ----------
    T : ndarray
        Independent variable
    signal : ndarray
        Original signal
    baseline : ndarray
        Fitted baseline
    corrected_signal : ndarray, optional
        Baseline-corrected signal
    ax : Axes, optional
        Axes object to plot on
    
    Returns
    -------
    fig, axes
        Figure and list of axes objects
    """
    if ax is None:
        if corrected_signal is not None:
            fig, axes = plt.subplots(2, 1, figsize=(8, 7))
        else:
            fig, axes = plt.subplots(1, 1, figsize=(8, 5))
            axes = [axes]
    else:
        fig = ax.get_figure()
        axes = [ax]
    
    # Plot original and baseline
    axes[0].plot(T, signal, 'o-', label='Signal', markersize=3, alpha=0.7)
    axes[0].plot(T, baseline, 'r-', label='Baseline', linewidth=2)
    axes[0].set_ylabel('Intensity (a.u.)')
    axes[0].set_title('Baseline Correction')
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)
    
    # Plot corrected signal
    if corrected_signal is not None and len(axes) > 1:
        axes[1].plot(T, corrected_signal, 'g-', label='Corrected Signal')
        axes[1].axhline(y=0, color='k', linestyle='--', alpha=0.3)
        axes[1].set_xlabel(T.name if hasattr(T, 'name') else 'X')
        axes[1].set_ylabel('Intensity (a.u.)')
        axes[1].set_title('Baseline-Corrected Signal')
        axes[1].legend()
        axes[1].grid(True, alpha=0.3)
    else:
        axes[0].set_xlabel(T.name if hasattr(T, 'name') else 'X')
    
    plt.tight_layout()
    
    return fig, axes


def plot_peak_fit(x: np.ndarray,
                 y: np.ndarray,
                 fit_result: Dict[str, Any],
                 ax: Optional[plt.Axes] = None) -> Tuple[Figure, plt.Axes]:
    """
    Plot spectral peak fitting result.
    
    Parameters
    ----------
    x : ndarray
        Wavenumber, wavelength, or independent variable
    y : ndarray
        Intensity/signal
    fit_result : dict
        Result dictionary from peak_fitting()
    ax : Axes, optional
        Axes object to plot on
    
    Returns
    -------
    fig, ax
        Figure and axes objects
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 6))
    else:
        fig = ax.get_figure()
    
    # Plot data
    ax.plot(x, y, 'o', label='Data', markersize=4, alpha=0.7)
    
    # Plot fit
    if 'fit_signal' in fit_result:
        ax.plot(x, fit_result['fit_signal'], 'r-', label='Fit', linewidth=2)
    
    # Annotate peaks
    if 'peak_info' in fit_result:
        for i, peak in enumerate(fit_result['peak_info']):
            center = peak.get('center', 0)
            amplitude = peak.get('amplitude', 0)
            ax.axvline(center, color='g', linestyle='--', alpha=0.5)
            ax.text(center, amplitude*0.9, f"Peak {i+1}", rotation=90, va='top')
    
    ax.set_xlabel('Wavenumber / Wavelength')
    ax.set_ylabel('Intensity (a.u.)')
    ax.set_title(f"Peak Fitting ({fit_result.get('peak_type', 'unknown')})")
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    # Add fit quality info
    if 'r_squared' in fit_result:
        quality_text = f"R² = {fit_result['r_squared']:.4f}"
        ax.text(0.05, 0.95, quality_text,
               transform=ax.transAxes,
               verticalalignment='top',
               bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5),
               fontsize=10)
    
    plt.tight_layout()
    
    return fig, ax


def plot_batch_summary(summary: Dict[str, Any],
                      figsize: Tuple[int, int] = (12, 8)) -> Figure:
    """
    Plot batch processing summary.
    
    Parameters
    ----------
    summary : dict
        Summary dictionary from batch processing
    figsize : tuple, optional
        Figure size (width, height)
    
    Returns
    -------
    Figure
        Matplotlib figure object
    """
    fig = plt.figure(figsize=figsize)
    
    # Create grid
    gs = fig.add_gridspec(2, 2, hspace=0.3, wspace=0.3)
    
    # Plot 1: Processing statistics
    ax1 = fig.add_subplot(gs[0, 0])
    if 'total_files' in summary and 'errors' in summary:
        categories = ['Successful', 'Failed']
        counts = [summary['successfully_processed'], summary['errors']]
        colors = ['green', 'red']
        ax1.bar(categories, counts, color=colors, alpha=0.7)
        ax1.set_ylabel('Count')
        ax1.set_title('Processing Results')
        ax1.grid(True, alpha=0.3, axis='y')
    
    # Plot 2: Lifetime distribution
    ax2 = fig.add_subplot(gs[0, 1])
    if 'lifetime_mean' in summary:
        lifetimes = [
            summary.get('lifetime_min', 0),
            summary.get('lifetime_mean', 0),
            summary.get('lifetime_max', 0),
        ]
        ax2.bar(['Min', 'Mean', 'Max'], lifetimes, color=['blue', 'green', 'red'], alpha=0.7)
        ax2.set_ylabel('Lifetime (ps)')
        ax2.set_title('Lifetime Statistics')
        ax2.grid(True, alpha=0.3, axis='y')
    
    # Plot 3: Summary text
    ax3 = fig.add_subplot(gs[1, :])
    ax3.axis('off')
    
    summary_text = "Batch Processing Summary\n" + "="*40 + "\n"
    for key, value in summary.items():
        if not isinstance(value, (list, dict)):
            summary_text += f"{key}: {value}\n"
    
    ax3.text(0.1, 0.95, summary_text,
            transform=ax3.transAxes,
            verticalalignment='top',
            fontfamily='monospace',
            fontsize=10)
    
    plt.tight_layout()
    
    return fig


def _format_fit_params(params: Dict[str, Any]) -> str:
    """Format fitting parameters for display (scalars only - skip arrays)."""
    text = "Fit Parameters:\n"
    for key, value in params.items():
        if isinstance(value, np.ndarray) or isinstance(value, (list, tuple, dict)):
            continue
        if isinstance(value, (float, np.floating)):
            text += f"{key}: {value:.4g}\n"
        else:
            text += f"{key}: {value}\n"
    return text


if __name__ == '__main__':
    # Example usage
    T = np.linspace(0, 100, 100)
    signal = 100 * np.exp(-T / 20) + np.random.normal(0, 5, len(T))
    
    fig, ax = plot_signal(T, signal)
    plt.savefig('signal.png', dpi=100)
    plt.close()
    
    print("Plot saved to signal.png")
