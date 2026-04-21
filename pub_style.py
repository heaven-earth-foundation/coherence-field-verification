"""
Shared publication style for the four Coherence Field paper figures.

Light grey background, serif fonts, monochrome palette with subtle accents.
Matching the visual identity of the broader CU paper series.
"""
import os
import matplotlib as mpl


# Color palette — monochrome with two grey shades for line distinction
BG_COLOR = '#F0F0F0'
PRIMARY = '#333333'
SECONDARY = '#666666'
GRID_COLOR = '#999999'

# Font family — try Baskerville, fall back through Georgia, DejaVu Serif
PREFERRED_FONTS = ['Baskerville', 'Georgia', 'DejaVu Serif', 'serif']


def apply_style():
    """Apply CU figure style to matplotlib's global rcParams.

    Also ensures the local ``figures/`` directory exists, since every
    figure script writes its output there.
    """
    os.makedirs('figures', exist_ok=True)

    mpl.rcParams.update({
        'font.family': 'serif',
        'font.serif': PREFERRED_FONTS,
        'axes.facecolor': BG_COLOR,
        'figure.facecolor': BG_COLOR,
        'savefig.facecolor': BG_COLOR,
        'axes.edgecolor': PRIMARY,
        'axes.labelcolor': PRIMARY,
        'axes.titlecolor': PRIMARY,
        'axes.labelsize': 13,
        'axes.titlesize': 15,
        'axes.titleweight': 'bold',
        'xtick.color': PRIMARY,
        'ytick.color': PRIMARY,
        'xtick.labelsize': 11,
        'ytick.labelsize': 11,
        'grid.color': GRID_COLOR,
        'grid.alpha': 0.3,
        'grid.linewidth': 0.5,
        'legend.frameon': False,
        'legend.fontsize': 11,
        'legend.labelcolor': PRIMARY,
        'lines.linewidth': 1.5,
        'figure.dpi': 100,
        'savefig.dpi': 150,
        'savefig.bbox': 'tight',
    })
