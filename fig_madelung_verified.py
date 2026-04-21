"""
Figure: Madelung residuals — verification that the Madelung equations hold
identically under Schrödinger evolution, confirming the equivalence
CU(ρ,S) + Fisher potential = non-relativistic quantum mechanics.

Reproduces Figure 4 of "The Coherence Field" paper. Two panels: residuals
over time (log scale) and final density snapshot.

Note on the time-derivative extraction: rather than evolving the Schrödinger
equation forward and finite-differencing ρ and S between checkpoints (which
fails because S = ℏ·arg(ψ) wraps modulo 2πℏ in fast-evolving wavefunctions),
we use the identity ∂_t ψ / ψ = ½ ∂_t ρ / ρ + i ∂_t S / ℏ. Taking real and
imaginary parts of the ratio gives ∂_t ρ and ∂_t S directly, with no phase
unwrapping required. See §B.2 of the paper for the full discussion.
"""
import sys
sys.path.insert(0, '.')
from pub_style import apply_style, PRIMARY, SECONDARY, GRID_COLOR
apply_style()

import numpy as np
import matplotlib.pyplot as plt
from scipy.fft import fft, ifft, fftfreq


# ================================================================
# Spatial grid and physical parameters
# ================================================================
N = 512
L = 40.0
x = np.linspace(-L / 2, L / 2, N, endpoint=False)
dx = L / N
k = 2 * np.pi * fftfreq(N, dx)

hbar = 1.0
m = 1.0
V_ext_arr = 0.5 * x**2  # harmonic external potential


# ================================================================
# Differential operators
# ================================================================
def grad(f):
    """Central-difference first derivative (second-order accurate)."""
    return (np.roll(f, -1) - np.roll(f, 1)) / (2 * dx)


def lap_fft(f):
    """Spectral Laplacian via FFT (essentially exact on smooth functions)."""
    return np.real(ifft(-(k**2) * fft(f)))


def schrod_rhs(psi):
    """Right-hand side of the Schrödinger equation: i ℏ ∂_t ψ = Ĥ ψ."""
    psi_xx = ifft(-(k**2) * fft(psi))
    return (1j * hbar / (2 * m)) * psi_xx - (1j / hbar) * V_ext_arr * psi


def schrod_step(psi, dt):
    """Strang splitting: ½-step potential, full-step kinetic, ½-step potential."""
    psi = psi * np.exp(-1j * V_ext_arr * dt / (2 * hbar))
    psi_k = fft(psi) * np.exp(-1j * hbar * k**2 * dt / (2 * m))
    psi = ifft(psi_k)
    return psi * np.exp(-1j * V_ext_arr * dt / (2 * hbar))


# ================================================================
# Initial wavepacket: Gaussian with momentum k0
# ================================================================
x0, sigma0, k0 = -1.5, 0.8, 0.5
psi = (1 / (2 * np.pi * sigma0**2))**0.25 * \
      np.exp(-(x - x0)**2 / (4 * sigma0**2)) * np.exp(1j * k0 * x)
psi = psi / np.sqrt(np.sum(np.abs(psi)**2) * dx)


# ================================================================
# Evolve and check Madelung residuals at each checkpoint
# ================================================================
dt = 0.001
T_final = 5.0
n_steps = int(T_final / dt)
check_every = 100

continuity_max, HJ_max, check_times = [], [], []

print("Running Schrödinger evolution and checking Madelung residuals...")
for step in range(n_steps + 1):
    if step % check_every == 0:
        t = step * dt
        rho = np.abs(psi)**2

        # Spatial gradient of phase, computed without ever materializing S
        grad_psi = ifft(1j * k * fft(psi))
        psi_reg = psi + 1e-30 * (psi == 0)  # regularize at exact zeros
        grad_S = hbar * np.imag(grad_psi / psi_reg)

        # Time derivatives via the ratio trick (see module docstring and §B.2)
        dpsi_dt = schrod_rhs(psi)
        ratio = dpsi_dt / psi_reg
        drho_dt = 2 * rho * np.real(ratio)
        dS_dt = hbar * np.imag(ratio)

        # Continuity equation residual: ∂_t ρ + ∇·(ρ v) where v = ∇S/m
        v = grad_S / m
        continuity_res = drho_dt + grad(rho * v)

        # Hamilton-Jacobi + quantum-potential residual
        sqrt_rho = np.sqrt(rho + 1e-20)
        Q = -(hbar**2 / (2 * m)) * lap_fft(sqrt_rho) / sqrt_rho
        HJ_res = dS_dt + grad_S**2 / (2 * m) + V_ext_arr + Q

        # Restrict to where ρ is non-negligible (phase is meaningful there)
        mask = rho > 1e-5
        if np.any(mask):
            continuity_max.append(np.max(np.abs(continuity_res[mask])))
            HJ_max.append(np.max(np.abs(HJ_res[mask])))
        else:
            continuity_max.append(0)
            HJ_max.append(0)
        check_times.append(t)

    psi = schrod_step(psi, dt)

continuity_max = np.array(continuity_max)
HJ_max = np.array(HJ_max)
check_times = np.array(check_times)

print(f"Continuity max: {np.max(continuity_max):.3e}, "
      f"median: {np.median(continuity_max):.3e}")
print(f"HJ+Q max:       {np.max(HJ_max):.3e}, "
      f"median: {np.median(HJ_max):.3e}")


# ================================================================
# Plot
# ================================================================
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

# Left: residuals over time
ax = axes[0]
ax.semilogy(check_times, continuity_max, '-', color=SECONDARY, linewidth=1.5,
            label=r'continuity: $\partial_t \rho + \nabla\!\cdot\!(\rho\nabla S/m)$')
ax.semilogy(check_times, HJ_max, '-', color=PRIMARY, linewidth=1.5,
            label=r'Hamilton-Jacobi+$Q$: $\partial_t S + (\nabla S)^2\!/2m + V + Q$')
ax.axhline(dx**2, ls='--', color=GRID_COLOR, linewidth=1, alpha=0.7)
ax.text(check_times[-1] * 0.97, dx**2 * 0.55,
        r'$O(\Delta x^2)$ spatial truncation',
        ha='right', va='top', color=PRIMARY, fontsize=10, alpha=0.85)
ax.set_ylim(1e-13, 1e-1)
ax.set_xlabel('time $t$')
ax.set_ylabel(r'max $|$residual$|$ where $\rho > 10^{-5}$')
ax.set_title('Madelung equation residuals in Schrödinger evolution')
ax.legend(loc='center right')
ax.grid(True, which='both')

# Right: final density and external potential on twinned y-axes
ax = axes[1]
rho_final = np.abs(psi)**2
ax.plot(x, rho_final, '-', color=PRIMARY, linewidth=1.8, label=r'$\rho = |\psi|^2$')
ax.fill_between(x, 0, rho_final, color=PRIMARY, alpha=0.1)

ax2 = ax.twinx()
ax2.plot(x, V_ext_arr, '--', color=SECONDARY, linewidth=1.2,
         label=r'$V_{\mathrm{ext}}$')
ax2.set_ylabel(r'$V_{\mathrm{ext}}$', color=SECONDARY, fontsize=12)
ax2.tick_params(axis='y', colors=SECONDARY, labelsize=10)
ax2.spines['right'].set_color(SECONDARY)
ax2.set_ylim(0, V_ext_arr.max() * 1.05)

ax.set_xlim(-5, 5)
ax.set_ylim(0, rho_final.max() * 1.2)
ax.set_xlabel('$x$')
ax.set_ylabel(r'density $\rho$', color=PRIMARY)
ax.set_title(f'Final state at $t = {T_final}$')

# Combined legend across both y-axes
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax.legend(lines1 + lines2, labels1 + labels2, loc='upper right')
ax.grid(True)

plt.tight_layout()
plt.savefig('figures/madelung_verified.png', dpi=150, bbox_inches='tight')
print("Saved: figures/madelung_verified.png")
