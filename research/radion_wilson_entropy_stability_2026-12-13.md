# Covariant Wilson-line entropy-mass and mode-transfer calculation

**Date:** 2026-12-13  
**Background:** the existing Einstein-frame radion FRW tracker at (r=0.005), (	heta=pi).  
**Field content:** the two-scalar zero-mode model from the five-dimensional Einstein-Hilbert and U(1) reduction. Radiation is still the externally prescribed fluid used by the tracker.

## 1. Covariant mass

The field-space metric and curvature are
[
ds_{m fs}^2=dchi^2+f(chi)^2d	heta^2,qquad
f=(g'_4L)^{-1}e^{-etachi/M_4},qquad
eta=sqrt{2/3},
]
[
R_{m fs}=-rac{4}{3M_4^2}.
]

On the radial (	heta=pi) trajectory the turn rate vanishes. The covariant entropy mass is
[
m_s^2=V_{;ss}+rac12R_{m fs}dotsigma^2
=rac{V_{	heta	heta}}{f^2}
-rac{eta}{M_4}V_chi
-rac{eta^2}{M_4^2}dotchi^2.
]
With (X=dotchi/(sqrt6M_4H)),
[
rac{m_s^2}{H^2}
=(g'_4)^2rac{x^2}{m_psi^2}rac{V_{	heta	heta}}{H^2}
-rac{eta V_chi}{M_4H^2}-4X^2.
]

The last term is negative: it is the negative field-space-curvature contribution. The middle term is the covariant-Hessian connection term. The code evaluates the derivatives of the same one-loop potential used by the reference FRW integration.

The background interval is
[
x: 5.9961625230longrightarrow103.8331750572,qquad
N_{m end}=4.2699522276.
]
The reproduced background agrees with the committed FRW interval.

## 2. Entropy mass across six gauge couplings

The scan covers (g'_4=10^{-12},10^{-10},10^{-8},sqrt{10^{-15}},10^{-7},10^{-6}). The mass is positive at every sampled point for all six cases:

| (g'_4) | Minimum (m_s^2/H^2) | (N) at minimum | Initial (m_s^2/H^2) | Final (m_s^2/H^2) |
|---:|---:|---:|---:|---:|
| (10^{-12}) | 0.2031905 | 1.2080 | 0.2182375 | 0.2110556 |
| (10^{-10}) | 0.2031913 | 1.2080 | 0.2183231 | 0.2110556 |
| (10^{-8}) | 0.2061293 | 1.4439 | 1.0746389 | 0.2110556 |
| (sqrt{10^{-15}}) | 0.2102463 | 1.6681 | 8.7822521 | 0.2110556 |
| (10^{-7}) | 0.2110556 | 4.2700 | 85.85838 | 0.2110556 |
| (10^{-6}) | 0.2110556 | 4.2700 | 8564.233 | 0.2110556 |

**Result:** there is no negative-mass-squared (tachyonic) entropy interval on this finite FRW background for the six tested couplings. This is a finite-background linear result; it is not a proof of nonlinear stability or a global basin of attraction.

## 3. Superhorizon entropy-mode transfer

For (k/(aH)	o0), with vanishing turn rate, the canonical entropy perturbation (Q_s=f,delta	heta) obeys
[
Q_{s,NN}+(3-epsilon_H)Q_{s,N}
+rac{m_s^2}{H^2}Q_s=0.
]

The initial conditions are (Q_s(0)=1) and (Q_{s,N}(0)=-2X(0)). These correspond to a unit initial coordinate-phase displacement with zero initial coordinate angular velocity, because (f_N/f=-2X).

Since (fpropto x^{-1}), the coordinate-phase transfer is
[
rac{delta	heta(N)}{delta	heta(0)}
=rac{Q_s(N)}{Q_s(0)}rac{x(N)}{x(0)}.
]

| (g'_4) | Final (Q_s/Q_s(0)) | Final (delta	heta/delta	heta(0)) | Maximum absolute phase-transfer factor |
|---:|---:|---:|---:|
| (10^{-12}) | 0.057748 | 1.000000 | 1.000000 |
| (10^{-10}) | 0.057732 | 0.999726 | 1.000000 |
| (10^{-8}) | -0.094272 | -1.632468 | 1.632468 |
| (sqrt{10^{-15}}) | -0.972980 | -16.848708 | 16.848708 |
| (10^{-7}) | 1.795715 | 31.095679 | 31.095679 |
| (10^{-6}) | 3.415809 | 59.150210 | 59.150210 |

The phase-transfer factors are linear transfer coefficients, not absolute phase displacements: the result for an infinitesimal initial displacement scales linearly with that displacement. Their growth at stronger coupling is not a tachyonic instability. It comes from finite-time evolution of (Q_s) combined with the shrinking metric factor (f), and demonstrates that a positive entropy mass alone does not make (	heta=pi) an attractor for coordinate phase perturbations.

For the two largest couplings, the final phase-transfer coefficient was recomputed with (rtol=10^{-12}), (atol=10^{-14}), and a four-times smaller maximum step:

| (g'_4) | Standard transfer | Refined transfer | Relative difference |
|---:|---:|---:|---:|
| (10^{-7}) | 31.09567875249 | 31.09567875249 | (2.319	imes10^{-14}) |
| (10^{-6}) | 59.15021031728 | 59.15021029066 | (4.501	imes10^{-10}) |

The ODE convergence check passes the (10^{-7}) relative tolerance for both couplings.

## 4. Interpretation

The calculation separates two statements:

1. **No linear tachyonic entropy instability** is found on the tested (r=0.005) FRW interval for the six couplings.
2. **No general attraction to (	heta=pi)** follows. For small (g'_4), the coordinate phase perturbation is nearly frozen. For larger (g'_4), the finite-interval transfer can change sign and grow by factors up to about 59 for the specified unit-normalized initial perturbation. This is compatible with the earlier nonlinear finite-grid result that phases do not concentrate at (	heta=pi).

This is a zero-mode, superhorizon, linear perturbation diagnostic on a prescribed-radiation background. It does not include finite-(k) metric/adiabatic mode coupling, a Boltzmann radiation treatment, higher KK fluctuations, loop corrections to the field-space metric, or a derived radiation sector. It is not a Lean theorem and does not close Issue #11.

## Reproduction

Run from the repository root:

```bash
python research/radion_wilson_entropy_mass_stability_2026-12-13.py
```

It writes the six-coupling summary, the full 12,006-row mode evolution, and the two-coupling tightened convergence table under `research/data/`.
