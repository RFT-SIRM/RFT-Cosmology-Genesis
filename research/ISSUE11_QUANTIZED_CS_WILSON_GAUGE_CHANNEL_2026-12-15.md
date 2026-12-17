# Quantized 5D Chern–Simons channel for the Wilson-line phase

**Date:** 2026-12-15  
**Status:** explicit UV/regulator benchmark and finite-band test-field calculation. This is an extension of the parity-even action on main, not a term already derived by the current model. It is not a reheating solution and does not close Issue #11.

## 1. Why test this channel

The existing model already contains a five-dimensional Abelian gauge field whose fifth component defines the Wilson-line phase. A five-dimensional Abelian Chern–Simons interaction is the minimal local bulk operator that reduces to a four-dimensional phase–F F-dual coupling without inserting a freely adjustable continuous axion-photon coefficient.

The five-dimensional connection is normalized so a unit-charge field has D = d + i A, and
$$
\theta=\oint_{S^1} A_5\,dy,\qquad \mathcal W=e^{i\theta}.
$$
The added parity-odd term is
$$
S_{\rm CS}=\frac{k_{\rm eff}}{24\pi^2}
\int_{M_4\times S^1} A\wedge F\wedge F,
\qquad F=dA.
$$
The Maxwell term remains the one used by the repository. The calculation uses the smallest non-zero integer effective level, k_eff = 1, as a benchmark.

**Important UV qualification.** The original main action does not specify this Chern–Simons term or its regulator. The existing charged five-dimensional Dirac fermion also makes the parity anomaly relevant: the regulated determinant and its local counterterm determine the effective level. The integer k_eff = 1 is therefore an explicit regulator/counterterm choice for this test, not a unique prediction of the low-energy model. An allowed integer counterterm can shift the level, including to zero. The normalization stated here assumes a spin compactification with the relevant gravitational characteristic contribution controlled; other global bundle/spacetime data must be treated in a full UV completion.

## 2. Reduction and fixed four-dimensional coupling

For zero modes, write
$$
A=A_\mu dx^\mu+\frac{\theta(x)}{L}dy,
\qquad F=F_4+d\left(\frac{\theta}{L}\right)\wedge dy.
$$
After integrating over the circle and dropping a four-dimensional boundary term, the mixed pieces combine as
$$
\int_{S^1}A\wedge F\wedge F
=3\int_{M_4}\theta\,F\wedge F.
$$
Thus
$$
S_{\rm CS,4}=\frac{k_{\rm eff}}{8\pi^2}
\int_{M_4}\theta F\wedge F
=\frac{k_{\rm eff}}{16\pi^2}
\int d^4x\sqrt{-g}\,
\theta F_{\mu\nu}\widetilde F^{\mu\nu}.
$$

The existing Einstein-frame zero-mode Maxwell term has
$$
\mathcal L_{\rm Maxwell}
=-\frac{\Phi^{1/3}}{4g_4'^2}F_{\mu\nu}F^{\mu\nu}.
$$
With canonical photon field strength F_c = Phi^(1/6) F / g4', the reduced parity-odd interaction is
$$
\mathcal L_{\rm CS,4}
=-\frac{g_{\theta\gamma}}{4}
\theta F_{c\,\mu\nu}\widetilde F_c^{\mu\nu},
\qquad
\boxed{g_{\theta\gamma}
=\frac{k_{\rm eff}g_4'^2}{4\pi^2\Phi^{1/3}}}.
$$
Its coefficient is fixed by the integer level, gauge coupling and radion; it is not independently fitted.

The two-field metric already used in the repository is
$$
ds_{\rm fs}^2=d\chi^2+f_\theta(\chi)^2d\theta^2,
\qquad
f_\theta=\frac{M_\psi}{g_4'x},
\qquad
x=LM_\psi\Phi^{1/3}.
$$
With Z_theta = dot(theta) f_theta / (sqrt(6) M4 H),
$$
\theta_N=\frac{d\theta}{dN}
=\frac{\sqrt6M_4Z_\theta}{f_\theta},
\qquad
\xi=\frac{g_{\theta\gamma}\dot\theta}{2H}
=\frac12g_{\theta\gamma}\theta_N.
$$

## 3. Gauge-mode equation, including the radion pump

The Maxwell normalization is time-dependent. Setting I^2 = Phi^(1/3) and v_lambda = I A_lambda, the helicity modes obey
$$
v_\lambda''+
\left[
k^2-\frac{I''}{I}
-\lambda k g_{\theta\gamma}\theta'
\right]v_\lambda=0,
\qquad \lambda=\pm1.
$$
The dimensionless radion pump is
$$
P_I\equiv\frac{I''}{I(aH)^2}
=X_N+X^2+(1-\epsilon_H)X,
\qquad
X=\frac{\dot\chi}{\sqrt6M_4H}.
$$
For K = k/(aH),
$$
\frac{\omega_\lambda^2}{k^2}
=1-\frac{P_I}{K^2}
-\lambda\frac{g_{\theta\gamma}\theta_N}{K}.
$$
A tachyonic helicity band requires K < |g_theta_gamma theta_N| = 2|xi|. The numerical script includes both the radion pump and the Chern–Simons term; the zero-CS comparison retains the same radion pump.

## 4. Conservative bound from the existing 120-trajectory scan

The script reads, rather than rewrites, the committed 120-case two-field scan and cross-checks the canonical normalization against the independent angular-momentum audit. For a deliberately conservative envelope it multiplies the largest sampled |Z_theta| by the largest endpoint x, while taking the largest coupling factor at the minimum Phi^(1/3) on the interval. Those extrema need not coincide on one trajectory, so this is an upper envelope.

| g4' | Conservative max |xi|, k_eff=1 | Tachyonic K ceiling 2 max |xi| |
|---:|---:|---:|
| 1e-8 | 9.00e-25 | 1.80e-24 |
| sqrt(1e-15) | 4.09e-23 | 8.18e-23 |
| 1e-7 | 1.76e-21 | 3.51e-21 |

The smallest initial physical momentum used in the mode scan is K = 5. It is many orders of magnitude above the conservative tachyonic ceiling. The script independently reintegrates nine representative initial conditions and directly evolves the lowest tested adiabatic mode, K_i = 5, for both helicities. This is the most CS-sensitive mode in the tested band because the helicity correction to omega^2 scales as 1/K. For larger K, the 120-trajectory conservative envelope still places the tachyonic threshold many orders of magnitude below the band, and the first-order Born estimate is retained as a finite-interval perturbative diagnostic. The direct mode check compares the full CS evolution against a CS-free evolution on the same radion-pumped background and checks Wronskian conservation, the Bogoliubov identity, positive mode frequency, WKB adiabaticity, and agreement with the 120-trajectory envelope. CSV output is uploaded by CI.

The level-one coupling is therefore far too small to produce a tachyonic instability in the tested band. A first-order Born amplitude estimate is recorded over the finite background interval; it is a perturbative estimate, not a bound on the exact Bogoliubov coefficient and not a replacement for the renormalized stress tensor.

## 5. What this result does and does not establish

**Established by this PR if its CI run passes:** the stated 5D Chern–Simons extension reduces to the displayed 4D operator in the declared normalization; the fixed level-one coefficient is evaluated on the repository's existing two-field trajectories; and the tested finite-band modes do not develop a tachyonic CS instability. The calculation does not change the 120-trajectory source data from earlier work.

**Not established:** that k_eff = 1 is selected by the full UV theory; that the Chern–Simons term is already part of the original model; that gauge production thermalizes; that a visible Standard Model bath is present or localized; that the photon stress tensor backreacts self-consistently; or that the finite-band Born estimate is a full renormalized energy density. The model still needs an explicit charged visible sector and interaction rates before it can claim reheating.

The parity-even two-field equations and previous finite-interval phase/entropy diagnostics remain the existing Issue #11 baseline. This PR tests one action-level gauge-transfer extension only. It does not prove an asymptotic basin of attraction, does not continue through the potential zero, does not derive the prescribed radiation fluid, and **does not close Issue #11**.

## 6. Reproduction

Run from the repository root:
python research/issue11_cs_axion_reheating_2026-12-15.py

Outputs:
- research/data/issue11_cs_axion_reheating_2026-12-15.csv
- research/data/issue11_cs_axion_reheating_summary_2026-12-15.csv

The CI workflow reruns the calculation from the committed source data and uploads both outputs as an artifact.
