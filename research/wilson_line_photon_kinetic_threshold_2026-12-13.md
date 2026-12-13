# One-loop Wilson-line threshold in the 4D photon kinetic term

**Date:** 2026-12-13
**Background:** the existing \(r=0.005\), \(\theta=\pi\) radion FRW solution.
**Matter content:** one charged massive 5D Dirac fermion; the four neutral
fermions do not contribute to the \(U(1)\) vacuum polarization.

## 1. Why this term is allowed by the existing action

The 5D model already contains a charged Dirac fermion and the same \(U(1)\)
field whose fifth component defines the Wilson-line phase. Integrating out
the fermion KK tower therefore generates a finite, nonlocal Wilson-line
dependence in the four-dimensional gauge kinetic term. This is not an added
Chern–Simons term or an arbitrary phenomenological coupling.

The physical circle size is

\[
L_{\rm phys}=L\Phi^{1/3},\qquad
x=m_\psi L_{\rm phys}.
\]

The charged KK mass spectrum in a slowly varying background is

\[
M_n^2=m_\psi^2+
\frac{(2\pi n+\theta)^2}{L_{\rm phys}^2},
\qquad n\in\mathbb Z.
\]

The product identity

\[
\prod_{n\in\mathbb Z}\bigl[(n+\alpha)^2+a^2\bigr]
\propto \cosh(2\pi a)-\cos(2\pi\alpha)
\]

with \(2\pi a=x\), \(2\pi\alpha=\theta\) gives the finite
\(\theta\)-dependent logarithmic determinant

\[
\left.\sum_{n\in\mathbb Z}\ln M_n^2\right|_{\theta-\text{dependent}}
=-2\,S_1(x,\theta),
\qquad
S_1(x,\theta)=\sum_{k=1}^{\infty}
\frac{e^{-kx}}{k}\cos(k\theta).
\]

Equivalently,

\[
S_1(x,\theta)=
-\frac12\ln\!\left(1-2e^{-x}\cos\theta+e^{-2x}\right).
\]

The \(\theta\)-independent divergence renormalizes the 5D gauge kinetic
coefficient. The difference \(S_1(x,\theta)-S_1(x,0)\) is finite and
independent of that subtraction.

For one 4D Dirac threshold, the QED vacuum-polarization coefficient is
\(1/(12\pi^2)\) multiplying \(\ln M_n^2\). Thus, in the Einstein-frame
normalization of the repository, the magnitude of the relative
Wilson-line-dependent threshold is

\[
\boxed{
\left|\frac{\Delta Z_{\gamma,\theta}}{Z_{\gamma,0}}\right|
=
\frac{g_4'^2}{6\pi^2\Phi^{1/3}}\,
\left|S_1(x,\theta)-S_1(x,0)\right|.
}
\]

Here \(Z_{\gamma,0}\propto\Phi^{1/3}\) is the tree-level zero-mode Maxwell
factor, and the canonically normalized 4D charge is
\(g_{\rm eff}=g'_4\Phi^{-1/6}\). The overall sign of \(\Delta Z\) depends on
the convention used for the vacuum-polarization function; the magnitude
above and the finite phase profile are the quantities used below.

## 2. Connection to the H4 angular profile

For \(q=e^{-x}\ll1\),

\[
S_1(x,\theta)-S_1(x,0)
=q(\cos\theta-1)+O(q^2)
=-2e^{-x}\sin^2(\theta/2)+O(e^{-2x}).
\]

The leading winding therefore has the same \(\sin^2(\theta/2)\) angular
shape as the normalized H4 invariant \(I_m(\theta)\). This is a genuine
structural similarity produced by the existing charged fermion determinant.

It is **not** an identification of the graph-refinement index \(m\) with a
KK winding number. The exact threshold contains all winding harmonics,
whereas \(I_m(\theta)\) has the graph-theoretic coefficient fixed by the
H4 theorem. On the selected background, the maximum relative deviation
from the leading \(-2e^{-x}\sin^2(\theta/2)\) shape over
\(0<\theta\le\pi\) is **0.4995%** at the initial \(x\); it decreases as
\(x\) grows. At \(\theta=\pi\), the leading-harmonic error is only about
\(2.1\times10^{-6}\) relative.

## 3. Numerical size on the radion FRW trajectory

The background interval is

\[
x: 5.9961625\longrightarrow 103.8331751,
\qquad
\Phi^{1/3}=\frac{x}{Lm_\psi},
\]

with \(Lm_\psi=3.0\times10^{-7}\). At the beginning of the interval:

- \(\Phi^{1/3}=1.99872084\times10^7\);
- \(e^{-x}=2.48828261\times10^{-3}\);
- \(S_1(x,\pi)=-2.48519196\times10^{-3}\);
- \(S_1(x,\pi)-S_1(x,0)=-4.97657548\times10^{-3}\).

The phase-dependent threshold is largest at the beginning and then
decreases exponentially. The scan below uses the five \(g'_4\) values
already examined in Issue #11.

| \(g'_4\) | Maximum \(|\Delta Z_{\gamma,\theta}/Z_{\gamma,0}|\) | Maximum \(|\Delta P_\gamma|\) |
|---:|---:|---:|
| \(10^{-12}\) | \(4.20\times10^{-36}\) | \(4.47\times10^{-35}\) |
| \(10^{-10}\) | \(4.20\times10^{-32}\) | \(4.47\times10^{-31}\) |
| \(10^{-8}\) | \(4.20\times10^{-28}\) | \(4.47\times10^{-27}\) |
| \(10^{-7}\) | \(4.20\times10^{-26}\) | \(4.47\times10^{-25}\) |
| \(10^{-6}\) | \(4.20\times10^{-24}\) | \(4.47\times10^{-23}\) |

Here \(\Delta P_\gamma\) is the linearized change in the canonical photon
pump \(I''/[I(aH)^2]\), computed from the derivatives of the finite
threshold along the FRW trajectory. The uncorrected tree-level photon pump
on this background lies between \(-0.23171\) and \(-0.21929\).

As an intentionally overconservative check, setting the additional
Einstein-frame factor \(\Phi^{-1/3}\) to unity still gives a maximum phase
modulation below \(8.41\times10^{-17}\) at the largest scanned coupling
\(g'_4=10^{-6}\). The actual Einstein-frame result is much smaller.

The analytic determinant identity was also checked against a direct finite
KK sum with \(10^6\) terms; the log-determinant difference agrees with the
closed form to \(5\times10^{-7}\) absolute.

## 4. Conclusion

The existing charged fermion does generate a periodic, action-derived
correction to the photon gauge kinetic function. Its first winding has the
same leading \(\sin^2(\theta/2)\) shape as the H4 invariant, which is a
useful structural bridge between the Wilson-line and photon sectors.

However, on the parameter range and FRW background already used in the
repository, the correction is exponentially suppressed by
\(e^{-m_\psi L_{\rm phys}}\), carries the ordinary one-loop factor, and is
further reduced by the Einstein-frame radion normalization. Even at the
largest tested coupling it changes the photon pump by less than
\(4.5\times10^{-23}\). At \(g'_4=10^{-7}\), the change is below
\(5\times10^{-25}\).

Therefore this particular one-loop threshold cannot supply the order-one
or percent-level photon-sector modification used in Pass-1, nor can it
explain the prescribed radiation density. It does show how the existing
charged matter produces a genuine periodic photon coupling without adding
an arbitrary operator. A larger effect would require different charged
matter content, a different coupling regime, or another interaction that
must be derived from an explicit 5D action.

Reproduction:
- `research/wilson_line_photon_kinetic_threshold_2026-12-13.py`
- `research/data/wilson_line_photon_kinetic_threshold_2026-12-13.csv`
