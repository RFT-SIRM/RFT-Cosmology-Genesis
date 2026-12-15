# Thermal accessibility, adiabaticity and interaction scales of the KK sector

**Date:** 2026-12-15  
**Status:** conditional spectrum and rate diagnostic. The equilibrium energy density is hypothetical; gravitational and gauge rates are dimensional estimates, not collision-integral results.

## 1. Correcting the massless-tower interpretation

The preceding species-cutoff audit counted a massless KK tower. That count is appropriate for a massless metric/gauge tower, but it must not be applied unchanged to the five massive 5D Dirac fields used to generate the one-loop radion/Wilson-line potential.

The specified field content is one charged Dirac field of bare mass \(m_\psi=10^{10}\) GeV and four neutral Dirac fields of mass \(\mu=0.005m_\psi\). Their 4D Einstein-frame spectrum is
\[
m_{f,n}^2
=\frac{m_f^2}{\Phi^{1/3}}
+\frac{(2\pi n+q_f\theta)^2}{\Phi L^2}.
\]
This is the KK mass structure used by Abe, Inami, Kawamura and Koyama, *PTEP* 2014, 073B04, especially Eq. (7): [DOI 10.1093/ptep/ptu097](https://doi.org/10.1093/ptep/ptu097).

The zero-momentum mass is
\[
m_{f,0}=\frac{m_f}{\sqrt{\Phi^{1/3}}}.
\]
For neutral fields \(q_f=0\), so the \(n=0\) mode is present. For the charged field \(q_f=1\), \(\theta=\pi\), and KK momenta are half-integer shifted.

## 2. Actual Dirac thresholds at BBN

| \(H_i/m_{\rm KK,1,i}\) | lightest charged level (MeV) | \(m_{\psi,\min}/T_{\rm BBN}\) | neutral zero-mode mass \(\mu_0\) (keV) | \(\mu_0/T_{\rm BBN}\) |
|---:|---:|---:|---:|---:|
| 0.10 | 63.37 | 10.63 | 316.9 | 0.0532 |
| 0.20 | 31.69 | 5.32 | 158.4 | 0.0266 |
| 0.30 | 21.12 | 3.54 | 105.6 | 0.0177 |
| 0.35 | 18.11 | 3.04 | 90.54 | 0.0152 |
| 0.50 | 12.67 | 2.13 | 63.37 | 0.0106 |
| 0.75 | 8.45 | 1.42 | 42.25 | 0.00709 |
| 1.00 | 6.34 | 1.06 | 31.69 | 0.00532 |

The charged tower has no zero mode at \(\theta=\pi\): its KK momenta are half-integer shifted. Its lightest state has \(m_{\psi,\min}=\sqrt{m_{\psi,0}^2+(m_{\rm KK,1}/2)^2}\). This state and every higher charged KK excitation are heavier than \(T_{\rm BBN}\) across the scan; the half-step correction is negligible at the displayed precision. The four neutral towers have ordinary zero modes, which are lighter than \(T_{\rm BBN}\). Each neutral tower has
\[
N_{\rm neutral}\simeq
2\left\lfloor
\frac{\sqrt{T_{\rm BBN}^2-\mu_0^2}}{m_{\rm KK,1}}
\right\rfloor+1
\]
integer momentum labels below the thermal threshold: approximately \(2.23\times10^{14}\) to \(2.24\times10^{17}\) per Dirac tower. These are kinematically accessible levels, not occupied states.

## 3. Hypothetical equilibrium energy density

For \(T\gg m_{\rm KK,1}\), the sum over KK levels is accurately approximated by a continuum. For one 4D Dirac mode (four particle/spin degrees), define
\[
\mathcal I_F(a)=\frac{1}{4\pi}
\int_0^\infty du\,
u^3\frac{\sqrt{u^2+a^2}}{e^{\sqrt{u^2+a^2}}+1},
\qquad a=\frac{m_{f,0}}{T}.
\]
Then one dense Dirac tower has the equilibrium density
\[
\rho_{f,\mathrm{tower}}^{\rm eq}
\simeq4\,\mathcal I_F(m_{f,0}/T)\frac{T^5}{m_{\rm KK,1}}.
\]
The analytic massless limit is
\[
\mathcal I_F(0)=\frac{22.5\,\zeta(5)}{4\pi}=1.856612\ldots,
\]
which is independently checked by the script. The half-integer shift of the charged tower is negligible in the continuum limit because \(m_{\rm KK,1}/T\ll10^{-14}\).

If all five Dirac towers were fully thermalized, the result would be
\[
\frac{\rho_{\rm five\ towers}^{\rm eq}}{\rho_{\rm rad}}
\simeq9.4\times10^{14}\ \text{to}\ 1.15\times10^{18},
\]
where \(\rho_{\rm rad}=(\pi^2/30)g_*T^4\) with \(g_*=10.75\). Relative to the actual kination-dominated background density, the hypothetical towers would exceed the total by roughly \(8.3\times10^3\) to \(1.0\times10^{11}\).

This is a hypothetical equilibrium comparison, not a prediction of the actual KK abundance. It shows that the tower cannot be assumed to share the BBN temperature while preserving the previous background solution.

## 4. Adiabaticity on the smooth radion background

The BBN scan has \(H/m_{\rm KK,1}\simeq\eta\) and \(X=\dot\chi/(\sqrt6M_4H)\simeq1\). Since
\[
m_{\rm KK,1}\propto\Phi^{-1/2},\qquad
\frac{d\ln\Phi^{1/3}}{dN}=2X,
\]
one obtains
\[
\left|\frac{d\ln m_{\rm KK,1}}{dN}\right|=3X.
\]
At zero physical three-momentum, the worst-case adiabaticity measure for the \(n\)-th massless KK level is therefore
\[
\mathcal A_n
=\frac{|\dot\omega_n|}{\omega_n^2}
\simeq\frac{3XH}{n\,m_{\rm KK,1}}
=\frac{3X\eta}{n}.
\]
A nonzero physical momentum increases \(\omega_n\) and reduces this measure.

The number of potentially non-adiabatic positive levels (\(\mathcal A_n\gtrsim1\)) is only 0, 0, 0, 1, 1, 2, and about 3 over the seven scan points. This is radically smaller than the \(10^{14}\)–\(10^{17}\) levels that are merely below the thermal energy. Thus a smooth Hubble-time radion evolution cannot efficiently excite the entire thermally accessible tower; only the first few massless KK levels require an exact mode calculation near the upper edge of the scan.

For the massive Dirac towers, \(m_{f,n}\ge m_{f,0}\). Their mass derivatives satisfy \(|d\ln m_{f,n}/dN|\le3X\), so
\[
\mathcal A_{f,n}
\le\frac{3XH}{m_{f,0}}.
\]
The largest neutral-fermion value is about \(1.7\times10^{-14}\); the charged value is smaller still. The five Dirac towers are therefore extremely adiabatic on the smooth BBN background.

This is an adiabaticity screen, not a Bogoliubov occupation-number calculation. A rapid transition on a timescale shorter than \(H^{-1}\) could change the conclusion, but no such transition is specified by the current action or background.


## 4A. Conformal protection of the neutral Dirac zero modes

The zero-momentum Dirac mass obeys
\[
m_{f,0}=\frac{m_f}{\sqrt{\Phi^{1/3}}}.
\]
On exact radion kination, \(X=\dot\chi/(\sqrt6M_4H)=1\), and
\[
\frac{d\ln\Phi^{1/3}}{dN}=2,\qquad
\frac{d\ln m_{f,0}}{dN}=-1.
\]
Thus
\[
a\,m_{f,0}=\mathrm{constant}.
\]
A conformally coupled fermion with this time-dependent mass has a constant conformal mass in the exact kination limit; the changing zero-mode mass alone does not generate fermions in that idealized limit. The BBN trajectories approach this regime closely. The script checks the integrated drift
\[
\Delta_{\rm conf}
=N_{\rm BBN}-\frac12\ln\left(\frac{x_{\rm BBN}}{x_i}\right),
\]
which is below \(2.1\times10^{-8}\) for the seven inputs.

This does not establish the initial vacuum state or particle number. It only shows that the smooth late kination segment does not strongly violate the zero-mode conformal scaling. The transition into kination, any departure from exact exponential evolution, and interactions with other fields still require a mode-function calculation.

For nonzero KK number, the KK momentum contribution scales as \(m_{\rm KK}\propto\Phi^{-1/2}\), faster than the fermion bare-mass contribution. The lowest few nonzero modes can therefore have a different time-dependent frequency; their Bogoliubov coefficients must be calculated individually if a rapid or non-adiabatic transition is specified.


## 4B. Mode-resolved Dirac adiabaticity on exact kination

The endpoint estimate \(3XH/m_{f,0}\) above is a conservative local BBN bound. For the full smooth kination segment, a sharper statement follows from the two-level Dirac mode Hamiltonian.

For a comoving three-momentum \(k\) and KK momentum label \(\ell=n+q_f\theta/(2\pi)\), the rescaled Dirac mode satisfies a two-level equation with instantaneous Hamiltonian
\[
\mathcal H_{k,n}(N)=
\begin{pmatrix}
M_n(N)&K(N)\\
K(N)&-M_n(N)
\end{pmatrix},
\quad
K=\frac{k}{aH},
\quad M_n=\frac{m_{f,n}}{H}.
\]
On exact kination, \(H=H_i e^{-3N}\) and \(\Phi^{1/3}=\Phi_i^{1/3}e^{2N}\), so
\[
K=\frac{k}{H_i}e^{2N},\qquad
M_n(N)=\sqrt{\mu^2e^{4N}+b_n^2},
\quad
\mu=\frac{m_{f,0,i}}{H_i},\qquad
b_n=\frac{|\ell|}{\eta}.
\]
Writing the instantaneous eigenspinors as a rotation by \(\vartheta(N)\), \(\tan\vartheta=K/M_n\), the dimensionless basis-rotation parameter is
\[
\gamma_{k,n}
=\frac{|\vartheta_N|}{2\sqrt{M_n^2+K^2}}
=\frac{K b_n^2}
{M_n(M_n^2+K^2)^{3/2}}.
\]
Since \(M_n\ge b_n\), maximizing the resulting upper bound over all \(K\ge0\) gives
\[
\boxed{\gamma_{k,n}\le
\frac{2}{3\sqrt3\,b_n}}.
\]

For the neutral tower, \(\ell=n\). The \(n=0\) mode has \(b_0=0\) and exactly constant eigenspinor angle: its conformal mass is constant and this mode is not produced by the exact kination evolution. For every nonzero neutral level,
\[
\gamma_{k,n}\le\frac{2\eta}{3\sqrt3\,n}
\le0.385.
\]
For the charged tower at \(\theta=\pi\), \(|\ell|\ge1/2\), hence
\[
\gamma_{k,n}\le\frac{4\eta}{3\sqrt3}
\le0.770
\]
throughout the scan \(0.1\le\eta\le1\).

These analytic bounds show that the exact kination segment has no parametrically large Dirac basis-rotation rate. They do **not** imply zero Bogoliubov production: a parameter below one is an adiabaticity screen, not an occupation-number calculation. The early transition into kination, an unspecified initial state, a departure from exact kination, and interactions can change the result. A quantitative \(|\beta_{k,n}|^2\) still requires integrating the Dirac mode equations with a stated in-vacuum and an explicit pre-kination history.

## 5. Interaction scales and thermalization

The four neutral Dirac fields carry no charge under the model's \(U(1)\). Their direct interaction in the stated minimal field content is gravitational (and through the radion). The charged Dirac field is above the BBN temperature and therefore has an additional Boltzmann suppression.

For a brane-localized relativistic bath emitting one massless KK gravitational level, a dimensional single-vertex estimate is
\[
\Gamma_{\rm grav}^{(1\ \mathrm{tower})}
\sim N_{\rm KK}(T)\frac{T^3}{M_4^2}
\sim\frac{T^4}{M_4^2m_{\rm KK,1}}.
\]
The script reports a deliberately generous envelope with unit matrix-element coefficient, multiplied by five towers and all \(g_*=10.75\) bath degrees. Its maximum is about \(4.0\times10^{-6}H\). This is not a first-principles collision integral; it is an order-of-magnitude screening estimate for a brane-to-bulk gravitational channel. The Standard Model localization and its couplings are not specified in the current 5D action.

For the lightest charged state, the unsuppressed relativistic U(1) rate scale is
\[
\Gamma_{U(1)}\sim\alpha_4'^2T
=\frac{g_4'^4}{16\pi^2}T.
\]
At the largest coupling considered in the related threshold study, \(g'_4=10^{-6}\), the maximum \(\Gamma_{U(1)}/H\) is about \(7.1\times10^{-10}\); for \(g'_4=10^{-8}\) it is another eight orders smaller. These are unsuppressed estimates, so the actual rate for the heavy charged state is smaller. The charged threshold table uses the lightest half-shifted level, not a nonexistent charged zero mode.

No exact neutral-fermion collision rate can be calculated until the interacting visible sector and its localization are specified. The present action does not contain a Standard Model bath.

## 6. What this establishes

- The massless KK level count cannot be assigned to the massive Dirac fields without including their bare-mass terms.
- Four neutral Dirac towers are light and have enormous kinematic multiplicity; the charged tower is above \(T_{\rm BBN}\).
- If the five towers were in equilibrium, their energy density would overwhelm both the standard radiation density and the background.
- On the smooth kination solution the massive Dirac modes are extremely adiabatic; for the massless tower, only O(1) lowest levels can be non-adiabatic.
- Dimensional gauge/gravitational interaction estimates are much slower than \(H\), but they do not replace a microscopic production calculation.

The existing model still does not derive a standard radiation bath or its transfer from the radion. A rapid radion transition, the initial quantum state, the visible-sector localization, and exact mode functions remain to be specified before a genuine non-thermal KK production calculation can be claimed.

## 7. Reproduction

Run in order from the repository root:

    python research/radion_kinetic_radiation_reheating_2026-12-15.py
    python research/kk_fermion_tower_thermalization_2026-12-15.py

The second script writes:

    research/data/kk_fermion_tower_thermalization_2026-12-15.csv

It checks the analytic massless Fermi-integral normalization, the charged/neutral threshold ordering, the seven input rows, and adiabaticity bounds.
