# Numerical Verification Code: The Coherence Field

This repository contains the numerical verification scripts and figure-generation code for the paper:

**The Coherence Field: Wave Dynamics, Emergent Gravity, and Equivalence with Quantum Mechanics in Hamiltonian Coherence Universalism**
G.K.D. Rader, Heaven≡Earth Foundation (2026)
[Link to PDF on heavenearthfoundation.org]

The paper extends the framework of Coherence Universalism by promoting the first-order Universal Flow Equation to a second-order Hamiltonian dynamics on the probability simplex with Fisher-Rao metric. It establishes three principal results: a classical Klein-Gordon wave equation from a gradient-penalty potential, a Jacobson-style derivation of Einstein's equations, and exact equivalence with non-relativistic Schrödinger quantum mechanics via the Madelung transformation.

This repository contains the code that produces the four figures in the paper and verifies the corresponding numerical claims.

## Contents

```
.
├── README.md                       — this file
├── LICENSE                         — MIT license
├── requirements.txt                — Python dependencies
├── scripts/
│   ├── pub_style.py                — shared publication styling
│   ├── fig_wave_dispersion.py      — §3.4: dispersion relation verification
│   ├── fig_madelung_verified.py    — §5.5: Madelung equation residuals
│   ├── fig_friction_regimes.py     — §6.4: friction regime scan (Figure 5)
│   └── fig_friction_match.py       — §6.4: Hamiltonian CU vs UFE (Figure 2)
└── figures/                        — generated PNG figures (created on first run)
    ├── wave_dispersion.png
    ├── madelung_verified.png
    ├── friction_regimes.png
    └── friction_match.png
```

## What each script verifies

### `fig_wave_dispersion.py` — §3 Klein-Gordon waves

Verifies that the discrete wave equation $\ddot C_i = 2\kappa(C_{i+1} - 2C_i + C_{i-1})$ on a 1D lattice produces the dispersion relation $\omega(k) = 2\sqrt{2\kappa}|\sin(k/2)|$. Initializes single Fourier modes, evolves with a symplectic leapfrog integrator over $T = 200$, extracts oscillation frequencies via FFT, and compares to theory across the Brillouin zone.

Maximum relative error across measured wavenumbers: ~6%, dominated by FFT bin width at low frequencies (finite time-window resolution).

### `fig_madelung_verified.py` — §5 Schrödinger from Madelung-CU

Verifies that the Madelung equations
$$\partial_t \rho + \nabla \cdot (\rho \nabla S/m) = 0$$
$$\partial_t S + (\nabla S)^2/(2m) + V_{\text{ext}} + Q[\rho] = 0$$
hold under Schrödinger evolution to numerical precision. Avoids the well-known instability of direct Madelung integration by evolving Schrödinger forward and computing time derivatives from the exact Schrödinger right-hand side via the identity $\partial_t \psi / \psi = \tfrac{1}{2}\partial_t \rho/\rho + i\partial_t S/\hbar$ — taking real and imaginary parts of the ratio yields $\partial_t \rho$ and $\partial_t S$ without phase unwrapping.

Hamilton-Jacobi residual: ~$10^{-11}$ (machine precision).
Continuity residual: ~$10^{-3}$ (limited by $O(\Delta x^2)$ spatial discretization).

### `fig_friction_regimes.py` — §6 overdamped limit (regime scan)

Runs Hamiltonian CU with friction across ten values of $\eta$, from undamped wave propagation through deeply overdamped relaxation. Shows visually how the dynamics transitions from oscillatory to diffusive as friction increases past the critical value $\eta_{\text{crit}} = 2\omega_0 \approx 0.278$ (for the chosen lattice with $N = 32$, $\kappa = 1$).

### `fig_friction_match.py` — §6 overdamped limit (quantitative match)

Compares Hamiltonian CU at $\eta = 30$ with the Universal Flow Equation at rate $1/\eta = 1/30$ at matched physical time $t = 5$. Demonstrates the overdamped reduction quantitatively: the two solutions agree to relative accuracy $\sim 4 \times 10^{-4}$, with errors scaling as $1/\eta$.

## How to reproduce

### Setup

```bash
git clone https://github.com/[your-username]/coherence-field-paper.git
cd coherence-field-paper
pip install -r requirements.txt
```

### Run all figures

From the repository root:

```bash
python scripts/fig_wave_dispersion.py
python scripts/fig_madelung_verified.py
python scripts/fig_friction_regimes.py
python scripts/fig_friction_match.py
```

Each script generates one PNG in `figures/` (created automatically on first run) and prints the corresponding numerical results to stdout. Total runtime: approximately 5 minutes on a standard laptop.

If you prefer to run each script from its own directory, `cd scripts` first — the scripts use relative paths and will create `scripts/figures/` instead. Either workflow works, just don't mix them.

### Dependencies

- Python 3.10+
- NumPy
- SciPy
- Matplotlib

Specific versions tested are listed in `requirements.txt`.

## On reproducibility

These scripts are intended to make the verification claims in the paper independently checkable. Each script is self-contained except for the shared `pub_style.py` (which only affects figure styling, not numerical results).

If you reproduce these results and they differ from the values reported above or in the paper, please open an issue. If you extend the verification to other parameter regimes, other potentials, or other initial conditions, I would be interested to hear about it.

## Paper structure and figure references

| Paper section | Figure | Script |
|---|---|---|
| §3.4 Dispersion relation | wave_dispersion.png | fig_wave_dispersion.py |
| §5.5 Numerical verification | madelung_verified.png | fig_madelung_verified.py |
| §6.4 Numerical verification | friction_match.png | fig_friction_match.py |
| §C.6 Range of validity | friction_regimes.png | fig_friction_regimes.py |

## Citation

If you use this code or build on the verification work, please cite the paper:

```bibtex
@misc{rader2026coherencefield,
  author = {Rader, G.K.D.},
  title = {The Coherence Field: Wave Dynamics, Emergent Gravity, and Equivalence with Quantum Mechanics in Hamiltonian Coherence Universalism},
  year = {2026},
  publisher = {Heaven$\equiv$Earth Foundation},
  url = {[paper URL on heavenearthfoundation.org]},
}
```

If you also reference the code specifically, the Zenodo DOI for this repository archive is [DOI here once Zenodo is set up].

## Related work

This paper builds on:

- **Madelung, E.** (1927). Quantentheorie in hydrodynamischer Form. *Zeitschrift für Physik* 40, 322.
- **Reginatto, M.** (1998). Derivation of the equations of nonrelativistic quantum mechanics using the principle of minimum Fisher information. *Physical Review A* 58, 1775.
- **Hall, M.J.W. & Reginatto, M.** (2002). Schrödinger equation from an exact uncertainty principle. *Journal of Physics A* 35, 3289.
- **Jacobson, T.** (1995). Thermodynamics of spacetime: The Einstein equation of state. *Physical Review Letters* 75, 1260.
- **Caldeira, A.O. & Leggett, A.J.** (1983). Quantum tunnelling in a dissipative system. *Annals of Physics* 149, 374.
- **Wallstrom, T.C.** (1994). Inequivalence between the Schrödinger equation and the Madelung hydrodynamic equations. *Physical Review A* 49, 1613.
- **Rader, G.K.D.** (2026c). *Coherence Universalism — Physics: Coherence Dynamics, Emergent Spacetime, and the Laws of Physical Order*. Heaven≡Earth Foundation. [the Physics paper of the CU series]

## License

MIT License — see `LICENSE`. Use freely; attribution appreciated.

## Contact

For questions about the paper or the framework: gaura@heavenearthfoundation.org

For questions about reproducibility of these specific results: [issue tracker preferred]
