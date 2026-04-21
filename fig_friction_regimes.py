"""
Figure: Friction regimes — 5×2 vertical grid scan of η values from undamped
through deeply overdamped. Each panel shows the spacetime evolution of C(x,t)
under Hamiltonian CU with friction.

Reproduces Figure 5 of "The Coherence Field" paper. Visualizes the transition
from oscillatory (wave-like) dynamics at η = 0 to diffusive (relaxational)
dynamics at η ≫ ω₀, holding all other parameters fixed.
"""
import sys
sys.path.insert(0, '.')
from pub_style import apply_style, PRIMARY
apply_style()

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp


N = 32
kappa = 1.0
v_wave = np.sqrt(2 * kappa)              # wave speed = √(2κ) ≈ 1.414 for κ=1
omega_0 = v_wave * np.pi / N             # lowest-mode frequency ≈ 0.139
eta_crit = 2 * omega_0                   # critical damping ≈ 0.278


def grad_V(C, kappa=kappa):
    """Gradient-penalty force 2κ Δ²C with open boundaries."""
    F = np.zeros_like(C)
    F[1:-1] = 2 * kappa * (C[2:] - 2 * C[1:-1] + C[:-2])
    F[0] = 2 * kappa * (C[1] - C[0])
    F[-1] = 2 * kappa * (C[-2] - C[-1])
    return F


def rhs_damped(t, y, eta):
    """Hamiltonian CU with ohmic friction: C̈ + ηĊ = ∇_F V."""
    N = len(y) // 2
    C, pi = y[:N], y[N:]
    return np.concatenate([pi, -eta * pi + grad_V(C)])


def init(N, width=2.0, amp=1.0):
    """Gaussian bump centered on the lattice, with zero initial momentum."""
    x = np.arange(N) - N / 2 + 0.5
    C0 = amp * np.exp(-x**2 / (2 * width**2))
    return np.concatenate([C0, np.zeros(N)])


def classify_regime(eta, eta_crit):
    """Classify damping regime based on η/η_crit ratio.

    Boundaries follow the standard harmonic-oscillator convention:
      η/η_crit < 0.5  : underdamped (clear oscillations)
      0.5 ≤ η/η_crit < 1.5  : critically damped (no oscillation, fast decay)
      1.5 ≤ η/η_crit < 10  : overdamped (slow exponential relaxation)
      η/η_crit ≥ 10  : deeply overdamped (first-order flow regime)
    """
    if eta == 0:
        return "undamped"
    r = eta / eta_crit
    if r < 0.5:
        return "underdamped"
    if r < 1.5:
        return "critically damped"
    if r < 10:
        return "overdamped"
    return "deeply overdamped"


# ================================================================
# Run the 10 simulations
# ================================================================
etas = [0.0, 0.01, 0.03, 0.06, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]
T_final = 60.0
n_t = 300

results = {}
print("Running friction regime scan...")
for eta in etas:
    y0 = init(N)
    t_eval = np.linspace(0, T_final, n_t)
    sol = solve_ivp(rhs_damped, [0, T_final], y0,
                    t_eval=t_eval, args=(eta,),
                    method='RK45', rtol=1e-8, atol=1e-10)
    results[eta] = (sol.t, sol.y[:N, :])
    print(f"  η={eta:6.3f}  ({classify_regime(eta, eta_crit)})")


# ================================================================
# Plot — 5 rows × 2 cols, each panel ≥ 4 in wide for readability
# Using RdGy_r: monochrome diverging colormap (white at center, dark grey
# for negative, subtle red for positive). Preserves sign information without
# being garish.
# ================================================================
fig, axes = plt.subplots(5, 2, figsize=(9, 13))
cmap_choice = 'RdGy_r'

for idx, eta in enumerate(etas):
    row, col = idx // 2, idx % 2
    ax = axes[row, col]
    t, C_evo = results[eta]
    im = ax.imshow(C_evo, aspect='auto', origin='lower',
                   extent=[0, N - 1, 0, T_final],
                   cmap=cmap_choice, vmin=-0.5, vmax=1.0)

    regime = classify_regime(eta, eta_crit)
    ratio = eta / (2 * omega_0) if 2 * omega_0 > 0 else 0
    ax.set_title(rf'$\eta = {eta}$  ({regime}); $\eta/(2\omega_0) = {ratio:.2f}$',
                 fontsize=11, fontweight='normal')
    ax.set_xlabel('site $i$', fontsize=11)
    ax.set_ylabel('time $t$', fontsize=11)

    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.ax.tick_params(labelsize=9, color=PRIMARY)
    cbar.outline.set_edgecolor(PRIMARY)

plt.suptitle(rf'Hamiltonian CU with friction: $\omega_0 = {omega_0:.4f}$,'
             rf' $\eta_{{\mathrm{{crit}}}} \approx {eta_crit:.4f}$',
             fontsize=15, fontweight='bold', y=0.995, color=PRIMARY)
plt.tight_layout()
plt.subplots_adjust(top=0.96)
plt.savefig('figures/friction_regimes.png', dpi=150, bbox_inches='tight')
print("Saved: figures/friction_regimes.png")
