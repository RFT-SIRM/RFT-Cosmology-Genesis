# Metric Kaluza–Klein graviphoton zero-mode production

**Date:** 2026-12-13
**Background:** radion FRW tracker, \(r=0.005\), \(\theta=\pi\).
**Scope:** metric KK graviphoton zero mode as a test field; not the independent
five-dimensional \(U(1)\) field already studied in PR #16.

## 1. Reduction of the metric vector

The Einstein-frame metric in the repository is

\[
d\hat s^2=\Phi^{-1/3}g_{\mu\nu}dx^\mu dx^\nu
+\Phi^{2/3}(dy+A_\mu dx^\mu)^2,\qquad y\sim y+L.
\]

Set \(r=\Phi^{1/3}\), so the base metric in the ordinary KK decomposition is
\(\tilde g_{\mu\nu}=r^{-1}g_{\mu\nu}\). The five-dimensional determinant is

\[
\sqrt{-\hat g}=r\sqrt{-\tilde g}=r^{-1}\sqrt{-g}.
\]

The curvature term containing the KK field strength is
\(-r^2F_{\mu\nu}F^{\mu\nu}_{\tilde g}/4\). Since
\(F^2_{\tilde g}=r^2F^2_g\), the Einstein-Hilbert action reduces to

\[
S_4\supset-\frac{M_4^2}{8}
\int d^4x\sqrt{-g}\,\Phi F_{\mu\nu}F^{\mu\nu}.
\]

Thus, in the convention \(-Z_{\rm KK}F^2/4\),

\[
Z_{\rm KK}=\frac{M_4^2}{2}\Phi
\]

up to a constant rescaling of \(A_\mu\). The time-dependent factor is
therefore \(Z_{\rm KK}\propto\Phi\). This is distinct from the independent
5D Maxwell zero mode, for which the earlier reduction gives
\(Z_{U(1)}\propto\Phi^{1/3}\).

For a transverse Fourier mode, let \(I=\sqrt{Z_{\rm KK}}\) and \(v_k=I A_k\).
Its canonical equation is

\[
v_k''+\left(k^2-\frac{I''}{I}\right)v_k=0.
\]

The canonical radion is \(\chi=M_4\ln\Phi/\sqrt6\), and the background
variable is \(X=\dot\chi/(\sqrt6M_4H)\). Since \(\Phi\propto x^3\) and
\(d\ln x/dN=2X\),

\[
\frac{d\ln I}{dN}=3X.
\]

With \(\epsilon_H=-\dot H/H^2\), the dimensionless pump is

\[
\boxed{
P_{\rm KK}\equiv\frac{I''}{I(aH)^2}
=3X_N+9X^2+3(1-\epsilon_H)X.
}
\]

## 2. Near-cancellation on the radiation tracker

For an exact radiation-scaling solution with \(X=1/3\),
\(\epsilon_H=2\), and \(X_N=0\),

\[
P_{\rm KK}=0.
\]

In that limit \(I\propto a\), so \(I''=0\) in conformal time. The actual
selected background stays close to that scaling solution:

| Quantity | Numerical range |
|---|---:|
| \(x\) | 5.9961625 to 103.8331751 |
| \(N_f\) | 4.26995223 |
| \(X\) | 0.33066917 to 0.33949439 |
| \(\epsilon_H\) | 1.99908419 to 2.00471251 |
| \(\lambda_{\rm eff}\) | 4.81552291 to 5.05906588 |
| \(P_{\rm KK}\) | −0.02694292 to +0.02159226 |

The pump crosses zero near \(N=0.817,\ 2.877,\ 3.349\), but no tachyonic
interval occurs. On the adiabatic band \(K_0=k/(a_0H_0)\ge1.25\), the
minimum dimensionless oscillator frequency squared is at least 0.98618095.

## 3. Mode integration and numerical checks

The integration uses \(s=k\eta\) and the exact chain rule

\[
\frac{dN}{ds}=\frac1K,\qquad
\frac{dK}{ds}=\epsilon_H-1,\qquad K=\frac{k}{aH}.
\]

The initial state is **second-order adiabatic WKB**. Final \(\alpha_k,\beta_k\)
are projected onto the corresponding instantaneous WKB basis. This is a
finite-interval, endpoint-basis occupation diagnostic.

The CSV contains 53 modes: three IR diagnostics and 50 samples in the
adiabatic band \(1.25\le K_0\le30\). The IR rows \(K_0=0.5,0.75,1.0\)
are flagged and excluded from the particle-energy integral because their
initial adiabaticity is poor.

- Maximum initial WKB2 adiabaticity in the energy band: **0.0992153**.
- Maximum absolute drift of \(-\operatorname{Im}(v^*v_s)=1/2\):
  **\(2.48\times10^{-11}\)**.
- Maximum Bogoliubov identity residual
  \(\bigl||\alpha|^2-|\beta|^2-1\bigr|\):
  **\(4.96\times10^{-11}\)**.
- Tightening tolerances and reducing the maximum step from 0.2 to 0.025
  changes \(|\beta|^2\) by \(1.48\times10^{-10}\),
  \(1.09\times10^{-10}\), and \(4.71\times10^{-8}\) relative at
  \(K_0=1.25,3,10\), respectively.

Representative occupations:

| \(K_0\) | \(|\beta_k|^2\) |
|---:|---:|
| 0.5 | \(1.8607\times10^2\) *(non-adiabatic; excluded)* |
| 0.75 | \(1.5581\times10^{-1}\) *(non-adiabatic; excluded)* |
| 1.0 | \(6.1762\times10^{-3}\) *(IR diagnostic; excluded)* |
| 1.25 | \(5.8107\times10^{-4}\) |
| 1.5 | \(8.5914\times10^{-5}\) |
| 2.0 | \(4.1405\times10^{-6}\) |
| 3.0 | \(5.2325\times10^{-8}\) |
| 5.0 | \(1.7269\times10^{-10}\) |
| 10.0 | \(5.4760\times10^{-14}\) |
| 30.0 | \(1.1361\times10^{-19}\) |

The fitted UV occupation tail is \(|\beta|^2\propto K_0^{-11.9485}\).
The fitted contribution beyond \(K_0=30\) to the dimensionless energy
integral is \(1.16\times10^{-14}\), negligible relative to the resolved
grid contribution.

## 4. Finite-band produced-particle energy

For two transverse polarizations,

\[
\rho_{\rm KK,particles}(N_f)=
\frac{H_0^4e^{-4N_f}}{\pi^2}
\int_{1.25}^{\infty}d\ln K_0\,K_0^4|\beta_{K_0}|^2.
\]

The resolved integral is \(2.18093347\times10^{-4}\); the fitted UV
tail is \(1.15777888\times10^{-14}\). With
\(H_0=1.07978487\times10^{-7}\,\mathrm{GeV}\), this gives

\[
\rho_{\rm KK,particles}\simeq
1.14821934\times10^{-40}\,\mathrm{GeV}^4.
\]

The endpoint prescribed radiation density is
\(\rho_{r,f}\simeq6.55991536\times10^{15}\,\mathrm{GeV}^4\). Therefore

\[
\boxed{
\frac{\rho_{\rm KK,particles}}{\rho_{r,f}}
\simeq1.75036\times10^{-56}.
}
\]

This is a finite-band produced-particle estimate, not a renormalized full
\(\langle T_{\mu\nu}\rangle\). It excludes the non-adiabatic IR sector,
vacuum-polarization terms, finite local counterterm choices, higher KK
modes, interactions/thermalization, and backreaction.

## 5. Conclusion and boundary

The metric KK graviphoton zero mode is not an efficient radiation source on
this selected tracker interval. The reason is structural: the radion
radiation-tracker solution makes \(I=\sqrt{Z_{\rm KK}}\) nearly proportional
to the scale factor, cancelling the conformal-time pump in the exact
scaling limit. The actual departure from that limit is small, the sampled
mode frequency never becomes tachyonic, and the finite-band particle energy
is about \(1.75\times10^{-56}\) of the prescribed radiation density.

This tests only the metric-vector zero mode on this background. It does not
rule out the higher KK tower, a different field content or background,
interactions and thermalization, or a separate H4-derived photon-sector
coupling. The radiation sector in Issue #11 remains externally prescribed.

Reproduction:
- `research/radion_kk_graviphoton_production_2026-12-13.py`
- `research/data/radion_kk_graviphoton_production_2026-12-13.csv`
