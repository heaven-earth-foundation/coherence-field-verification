"""
Figure: Friction match — direct comparison of Hamiltonian CU (η=30) with the
Universal Flow Equation (rate 1/η = 1/30) at matched physical time t=5.

Reproduces Figure 2 of "The Coherence Field" paper. Demonstrates that in the
strongly-damped limit, Hamiltonian CU with friction reduces to the first-order
Universal Flow Equation of the Physics paper, with corrections scaling as 1/η.
"""
import sys
sys.path.insert(0, '.')
from pub_style import apply_style, PRIMARY, SECONDARY
apply_style()

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp


N = 32
kappa = 1.0


def grad_V(C, kappa=kappa):
    """Gradient-penalty force 2κ Δ²C with open boundaries (matches §A.1)."""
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


def rhs_overdamped(t, C, eta):
    """First-order Universal Flow Equation: η Ċ = ∇_F V."""
    return grad_V(C) / eta


def init(N, width=2.0, amp=1.0):
    """Gaussian bump centered on the lattice, with zero initial momentum."""
    x = np.arange(N) - N / 2 + 0.5
    C0 = amp * np.exp(-x**2 / (2 * width**2))
    return np.concatenate([C0, np.zeros(N)])


# ================================================================
# Run both dynamics from the same initial condition
# ================================================================
eta = 30.0
t_final = 5.0

y0 = init(N)
sol_A = solve_ivp(rhs_damped, [0, t_final], y0,
                  args=(eta,), method='RK45',
                  rtol=1e-10, atol=1e-12,
                  t_eval=np.linspace(0, t_final, 50))
C_A_final = sol_A.y[:N, -1]

C0 = init(N)[:N]
sol_ufe = solve_ivp(rhs_overdamped, [0, t_final], C0,
                    args=(eta,), method='RK45',
                    rtol=1e-10, atol=1e-12,
                    t_eval=np.linspace(0, t_final, 50))
C_ufe_final = sol_ufe.y[:, -1]

diff = np.max(np.abs(C_A_final - C_ufe_final))
rel_diff = diff / max(np.max(np.abs(C_A_final)), 1e-12)
print(f"η={eta}, t={t_final}: max abs diff = {diff:.3e}, rel = {rel_diff:.3e}")


# ================================================================
# Plot
# ================================================================
fig, ax = plt.subplots(figsize=(8, 5))
x = np.arange(N)

ax.plot(x, init(N)[:N], '--', color=SECONDARY, alpha=0.7,
        linewidth=1.2, label='initial')
ax.plot(x, C_A_final, 'o-', color=PRIMARY, markersize=5,
        linewidth=1.5, label=rf'Hamiltonian CU with friction $\eta={int(eta)}$')
ax.plot(x, C_ufe_final, 's--', color=SECONDARY, markersize=4,
        linewidth=1.2, markerfacecolor='none',
        label=rf'UFE with rate $1/\eta = 1/{int(eta)}$')

ax.set_xlabel('site index $i$')
ax.set_ylabel('$C_i$')
ax.set_title(f'Hamiltonian CU vs Universal Flow Equation at $t = {t_final}$')
ax.legend(loc='upper right')
ax.grid(True)

ax.text(0.02, 0.97,
        rf'max relative difference: ${rel_diff:.1e}$',
        transform=ax.transAxes, fontsize=11, color=PRIMARY,
        verticalalignment='top',
        bbox=dict(boxstyle='round,pad=0.4', facecolor='#E5E5E5',
                  edgecolor=PRIMARY, linewidth=0.5))

plt.savefig('figures/friction_match.png', dpi=150, bbox_inches='tight')
print("Saved: figures/friction_match.png")
