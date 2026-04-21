"""
Figure: Wave dispersion verification — measured vs theoretical dispersion
relation for Hamiltonian CU with gradient-penalty potential.

Reproduces §3.4 of "The Coherence Field" paper.

For the lattice equation
    d²C_i/dt² = 2κ(C_{i+1} - 2C_i + C_{i-1})
the theoretical dispersion is
    ω(k) = 2√(2κ) |sin(k/2)|
The factor of √2 comes from the equation having coefficient 2κ rather than κ
on the lattice Laplacian, since V = -κ Σ(ΔC)² gives -∂V/∂C_i = 2κ Δ²C_i.

We measure this by initializing single Fourier modes, evolving with a
symplectic leapfrog integrator, and extracting frequencies via FFT.
"""
import sys
sys.path.insert(0, '.')
from pub_style import apply_style, PRIMARY, SECONDARY
apply_style()

import numpy as np
import matplotlib.pyplot as plt


# ================================================================
# Parameters
# ================================================================
N = 128
kappa = 1.0
T_final = 200.0
dt = 0.05


# ================================================================
# Symplectic leapfrog integrator for second-order dynamics
#    d²C/dt² = 2κ Δ²_lattice C  (periodic boundaries)
# ================================================================
def force(C, kappa=kappa):
    """2κ(C_{i+1} - 2C_i + C_{i-1}) with periodic boundary conditions."""
    return 2 * kappa * (np.roll(C, -1) - 2 * C + np.roll(C, 1))


def leapfrog_step(C, pi, dt):
    pi_half = pi + 0.5 * dt * force(C)
    C_new = C + dt * pi_half
    pi_new = pi_half + 0.5 * dt * force(C_new)
    return C_new, pi_new


# ================================================================
# Measure dispersion: initialize single Fourier mode, evolve, extract ω
# ================================================================
def measure_omega(k_index, N=N, T_final=T_final, dt=dt):
    """Measure oscillation frequency for mode with k = 2π·k_index/N."""
    k = 2 * np.pi * k_index / N
    sites = np.arange(N)
    C = np.cos(k * sites)
    pi = np.zeros(N)

    n_steps = int(T_final / dt)
    record = np.zeros(n_steps + 1)
    record[0] = C[0]  # track one site's amplitude over time

    for step in range(n_steps):
        C, pi = leapfrog_step(C, pi, dt)
        record[step + 1] = C[0]

    # FFT to extract dominant frequency
    fft_amps = np.abs(np.fft.rfft(record))
    fft_freqs = np.fft.rfftfreq(len(record), d=dt)

    # Skip DC component, find peak
    peak_idx = np.argmax(fft_amps[1:]) + 1
    return 2 * np.pi * fft_freqs[peak_idx]


def omega_theory(k_index, N=N, kappa=kappa):
    k = 2 * np.pi * k_index / N
    return 2 * np.sqrt(2 * kappa) * np.abs(np.sin(k / 2))


# ================================================================
# Sweep across the Brillouin zone
# ================================================================
k_indices = [3, 6, 10, 15, 20, 25, 32, 40, 48, 56, 60, 63]

print(f"Measuring dispersion for N={N}, κ={kappa}, T={T_final}, dt={dt}")
print(f"\n{'k/π':>8}  {'ω_measured':>12}  {'ω_theory':>12}  {'rel error':>12}")
print("-" * 50)

results = []
for k_idx in k_indices:
    om_m = measure_omega(k_idx)
    om_t = omega_theory(k_idx)
    rel_err = abs(om_m - om_t) / om_t if om_t > 0 else 0
    k_over_pi = 2 * k_idx / N
    print(f"{k_over_pi:8.4f}  {om_m:12.6f}  {om_t:12.6f}  {rel_err:12.3e}")
    results.append((k_over_pi, om_m, om_t, rel_err))


# ================================================================
# Theoretical curves for comparison
# ================================================================
k_continuum = np.linspace(0, 2, 200)  # in units of k/π
omega_lattice = 2 * np.sqrt(2 * kappa) * np.abs(np.sin(k_continuum * np.pi / 2))
omega_continuum = np.sqrt(2 * kappa) * np.pi * k_continuum  # ω = √(2κ) k


# ================================================================
# Plot
# ================================================================
fig, ax = plt.subplots(figsize=(8, 5.5))

ax.plot(k_continuum, omega_lattice, '-', color=PRIMARY, linewidth=1.5,
        label=r'lattice $\omega = 2\sqrt{2\kappa}\,|\sin(k/2)|$')
ax.plot(k_continuum, omega_continuum, ':', color=SECONDARY, linewidth=1.2,
        alpha=0.7, label=r'continuum $\omega = \sqrt{2\kappa}\,|k|$')

k_pts = [r[0] for r in results]
om_pts = [r[1] for r in results]
ax.plot(k_pts, om_pts, 'o', color=PRIMARY, markersize=7,
        markerfacecolor='none', markeredgewidth=1.5,
        label='measured (numerical)')

ax.set_xlim(0, 1.05)
ax.set_ylim(0, 3.2)
ax.set_xlabel(r'$k/\pi$')
ax.set_ylabel(r'$\omega$')
ax.set_title(r'Dispersion relation: $\omega(k)$ for Hamiltonian CU with gradient potential')
ax.legend(loc='lower right')
ax.grid(True)

# Annotation: max relative error
max_err = max(r[3] for r in results)
ax.text(0.02, 0.95,
        rf'max relative error: ${max_err:.1e}$ (across Brillouin zone)',
        transform=ax.transAxes, fontsize=11, color=PRIMARY,
        verticalalignment='top',
        bbox=dict(boxstyle='round,pad=0.4', facecolor='#E5E5E5',
                  edgecolor=PRIMARY, linewidth=0.5))

plt.tight_layout()
plt.savefig('figures/wave_dispersion.png', dpi=150, bbox_inches='tight')
print(f"\nSaved: figures/wave_dispersion.png")
print(f"Max relative error: {max_err:.3e}")
