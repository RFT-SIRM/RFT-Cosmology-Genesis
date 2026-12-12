# Direct FRW integration of the radion radiation-tracker window

**Date:** 2026-12-12

## 1. Scope

This calculation integrates the homogeneous Einstein-frame system
containing a canonical radion and a separately conserved radiation
fluid. The Wilson-line phase is fixed at theta = pi, an exact
reflection-symmetric background solution of the potential.

This is not a full two-field perturbation calculation. The angular
curvature is monitored separately, and the gauge coupling is left
symbolic in the reported ratio m_theta/(g4 H).

The one-loop potential is the c1 = 1, c2 = 4 specialization of
Abe, Inami, Kawamura and Koyama, with charged mass m and neutral
mass mu = r m.

## 2. Einstein-frame radion normalization

The five-dimensional metric is

\[
d\hat s^2=
\Phi^{-1/3}g_{\mu\nu}dx^\mu dx^\nu
+\Phi^{2/3}dy^2.
\]

With the four-dimensional Einstein-Hilbert prefactor
M4^2/2, the reduction gives the radion kinetic term

\[
-\frac{M_4^2}{12}(\partial\ln\Phi)^2.
\]

The canonical radion is therefore

\[
\chi=\frac{M_4}{\sqrt6}\ln\Phi.
\]

Since

\[
x=Lm\Phi^{1/3},
\]

one has

\[
\frac{d\ln x}{d(\chi/M_4)}
=\sqrt{\frac23}.
\]

The normalization used in the preceding radion calculations is
consistent with the standard Einstein-frame Kaluza-Klein reduction.

## 3. Potential

Define

\[
P(x,\theta)=
\sum_{n=1}^{\infty}
\frac{e^{-nx}}{n^5}
\left(1+nx+\frac{n^2x^2}{3}\right)\cos(n\theta).
\]

For one charged and four neutral 5D Dirac fermions,

\[
U_r(x,\theta)=
-2\zeta(5)+P(x,\theta)+4P(rx,0).
\]

The four-dimensional potential is

\[
V(x,\theta)=
\frac{3m^6L^2}{\pi^2x^6}U_r(x,\theta).
\]

We use theta = pi, where the Wilson-line potential is at its
reflection-symmetric minimum. The positive-potential interval
used in the integration terminates before the first zero of
U_r(x,pi).

## 4. Dimensionless FRW equations

Use

\[
X=\frac{\dot\chi}{\sqrt6M_4H},
\qquad
Y=\frac{\sqrt V}{\sqrt3M_4H},
\qquad
u=\ln x,
\qquad N=\ln a.
\]

The Friedmann constraint is

\[
\Omega_r=1-X^2-Y^2.
\]

Define

\[
\lambda(x)=-M_4\frac{V_\chi}{V}
=-\sqrt{\frac23}\,x\frac{W'(x)}{W(x)},
\qquad W(x)=\frac{U_r(x,\pi)}{x^6}.
\]

The evolution equations, with prime denoting d/dN, are

\[
X'=-3X+\sqrt{\frac32}\lambda Y^2
+X(3X^2+2\Omega_r),
\]

\[
Y'=Y\left[-\sqrt{\frac32}\lambda X
+3X^2+2\Omega_r\right],
\]

\[
\Omega_r'=\Omega_r(-4+6X^2+4\Omega_r),
\]

\[
u'=2X.
\]

The total equation of state and radion equation of state are

\[
w_{\rm total}=X^2-Y^2+\frac{\Omega_r}{3},
\]

\[
w_\chi=\frac{X^2-Y^2}{X^2+Y^2}.
\]

For a constant exponential slope, the exact radiation scaling
fixed point is

\[
X_*=\frac{\sqrt{8/3}}{\lambda},
\qquad
Y_*=\frac{\sqrt{4/3}}{\lambda},
\qquad
\Omega_{\chi,*}=\frac4{\lambda^2}.
\]

It exists for lambda squared greater than four.

## 5. Numerical integration

The calculation starts at the lower edge of the selected window,
with X and Y initialized at the instantaneous exponential
scaling fixed point for the local lambda. It integrates the full
homogeneous FRW equations until the upper edge of the local
H4/tracker window.

Parameters:

\[
M_4=2.435\cdot10^{18}\ {\rm GeV},
\quad
m=10^{10}\ {\rm GeV},
\quad
L=3\cdot10^{-17}\ {\rm GeV}^{-1},
\]

\[
c_1=1,\quad c_2=4.
\]

The resulting e-fold counts are:

| r | x interval | Direct FRW e-folds | Quasi-tracker estimate |
|---:|---:|---:|---:|
| 0.030 | 6.397–17.295 | 1.483 | 1.509 |
| 0.020 | 6.069–25.958 | 2.169 | 2.198 |
| 0.010 | 5.996–51.917 | 3.232 | 3.257 |
| 0.005 | 5.996–103.833 | 4.270 | 4.297 |

For r = 0.005, the directly integrated trajectory has

\[
0.16175\le\Omega_\chi\le0.17249,
\]

\[
0.32963\le w_\chi\le0.35276,
\]

\[
0.33272\le w_{\rm total}\le0.33648.
\]

The quasi-tracker estimate overstates the direct FRW duration by
about 0.62% for r = 0.005. The discrepancy is below 1.9% for
all four tabulated mass ratios.

## 6. Phase-dependent amplitude

The dimensionless Wilson-line barrier relative to the full
radion potential is

\[
f_\theta(x)=
\frac{P(x,0)-P(x,\pi)}{U_r(x,\pi)}.
\]

For r = 0.005, it falls from approximately

\[
f_\theta(x_{\rm lower})=4.6625\cdot10^{-2}
\]

to

\[
f_\theta(x_{\rm upper})=3.1735\cdot10^{-42}.
\]

Along the actual FRW trajectory, it crosses:

| Barrier fraction | Elapsed e-folds |
|---:|---:|
| 1e-2 | 0.4218 |
| 1e-3 | 0.8671 |
| 1e-4 | 1.1974 |
| 1e-6 | 1.6843 |

Thus the normalized angular profile stays within the H4 error
bound, while the absolute phase-dependent contribution becomes
negligible well before the end of the radion radiation-like
interval.

## 7. Initial-condition sensitivity

For r = 0.005, multiply both initial tracker variables X and Y
by a common factor while keeping the same initial x.

| Initial X,Y factor | Final Omega_chi | Final w_chi | Final w_total |
|---:|---:|---:|---:|
| 0.9 | 0.15972 | 0.33577 | 0.33372 |
| 1.0 | 0.16175 | 0.35276 | 0.33648 |
| 1.1 | 0.16491 | 0.36936 | 0.33927 |

This is a finite-interval sensitivity check, not a proof that
the trajectory reaches the scaling solution from arbitrary
initial conditions. The initial tracker state has been selected
deliberately; a wider basin study and longer integration are
required before claiming a robust cosmological attractor.

## 8. Energy and KK-scale diagnostics

For the illustrative r = 0.005 trajectory:

- H decreases from about 1.08e-7 GeV to 2.10e-11 GeV.
- The first KK mass m_KK = m/x decreases from about 1.67e9 GeV
  to 9.63e7 GeV.
- H/m_KK remains below 6.5e-17.
- Under the illustrative assumption g_star = 106.75, the
  radiation temperature decreases from about 2.64e5 GeV to
  3.70e3 GeV, remaining below 1.6e-4 of m_KK.

These ratios show a large kinematic separation from the first
KK mass for the chosen parameters. They do not establish
perturbative control of the full five-dimensional quantum
theory or the validity of the assumed thermal particle content.

The canonical radion excursion is

\[
\Delta\chi/M_4
=\sqrt{\frac32}\ln(x_{\rm upper}/x_{\rm lower})
\simeq3.493
\]

for r = 0.005. This is a trans-Planckian field excursion and
requires a UV-control argument.

## 9. Angular-mode diagnostic

The kinetic metric of the Wilson-line phase is

\[
f_\theta^2=
\frac{\Phi^{-2/3}}{g_4'^2L^2}
=\frac{m^2}{g_4'^2x^2}.
\]

The curvature at theta = pi defines

\[
\frac{m_\theta}{g_4'H}
=
\frac{x}{mH}\sqrt{V_{\theta\theta}}.
\]

For r = 0.005 this dimensionless coefficient falls from about
9.25e7 at the beginning to about 1.26e-11 at the end. The
absolute angular restoring force therefore disappears along
the trajectory. The exact theta = pi background remains a
symmetric solution, but its transverse stability cannot be
assumed throughout the interval without specifying g4' and
integrating the angular perturbation equation.

## 10. Verification performed

The script checks independently:

1. The constant-slope exponential tracker fixed point has
   vanishing autonomous-system residual.
2. Radiation continuity is integrated as an independent
   variable and compared with the Friedmann closure
   Omega_r = 1 - X^2 - Y^2.
3. The e-fold state variable is compared with an independent
   quadrature of dN/du = 1/(2X).

The calculation uses DOP853 with relative tolerance 1e-9.
No Lean build, pytest suite or GitHub Actions workflow is run.

## 11. Conclusion and limitations

The local H4/tracker window survives direct homogeneous FRW
integration when theta is held at pi. The total equation of
state remains close to radiation during the selected interval.

This is not yet a complete cosmological mechanism:

- the H4-sensitive phase amplitude rapidly disappears;
- the selected radion trajectory begins near the instantaneous
  scaling solution;
- the angular restoring mass becomes negligible;
- the field excursion is trans-Planckian;
- the one-loop potential's UV validity and radiative corrections
  have not been established;
- no BBN, CMB or perturbation-level likelihood has been computed.

The next step is to integrate the angular perturbation with an
explicit gauge coupling and then extend the trajectory beyond
the local Gamma window, stopping before the potential crosses
zero. The radiation-era basin of attraction and the modulus
stability must be established before treating this as a
cosmological solution.

## References

- Y. Abe, T. Inami, Y. Kawamura and Y. Koyama, Radion
  stabilization in the presence of a Wilson line phase,
  PTEP 2014, 073B04, especially Eqs. (2), (6), (12), (14),
  and the discussion of radion stability:
  https://doi.org/10.1093/ptep/ptu097
- E. J. Copeland, A. R. Liddle and D. Wands, Exponential
  potentials and cosmological scaling solutions,
  Phys. Rev. D 57, 4686 (1998):
  https://doi.org/10.1103/PhysRevD.57.4686
- J. M. Overduin and P. S. Wesson, Kaluza-Klein Gravity,
  Physics Reports 283 (1997), 303-378:
  https://doi.org/10.1016/S0370-1573(96)00046-4
