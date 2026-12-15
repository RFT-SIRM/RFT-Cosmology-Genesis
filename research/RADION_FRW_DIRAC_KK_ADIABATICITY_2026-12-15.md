# Dirac KK adiabaticity on the actual radion-radiation FRW tracker

**Date:** 2026-12-15  
**Status:** background-dependent adiabaticity screen. It is not a Bogoliubov occupation calculation and it retains the externally prescribed radiation fluid of the existing tracker.

## 1. Why this check is needed

The preceding Dirac Bogoliubov calculation used exact kination, \(X=\dot\chi/(\sqrt6M_4H)=1\), with the scan parameter \(H_i/m_{\rm KK,1,i}=0.1,0.35,1\). This is useful as a controlled diagnostic, but it is not the actual radion-radiation tracker implemented in the repository.

The present calculation reuses the existing \(r=0.005\) positive-potential tracker from \`radion_frw_h4_tracker_integration_2026-12-12.py\`. It fixes \(\theta=\pi\), follows the existing homogeneous \((X,Y,\Omega_r)\) trajectory, and computes the first Einstein-frame KK gap and the instantaneous Dirac mixing parameter along that trajectory.

The radiation component remains externally prescribed. This exercise checks adiabaticity on the current background; it does not derive the radiation sector.

## 2. Exact masses and instantaneous Dirac Hamiltonian

Let \(\phi=\Phi^{1/3}\), so \(m_{f,0}=m_f/\sqrt{\phi}\), and
\[
m_{{\rm KK},1}=\frac{2\pi}{L\phi^{3/2}}.
\]
For a KK label \(\ell=n+q_f\theta/(2\pi)\), the 4D Einstein-frame mass is
\[
m_{f,\ell}^2=m_{f,0}^2+\ell^2m_{{\rm KK},1}^2.
\]
The rescaled helicity block has dimensionless Hamiltonian
\[
\mathcal H_N=\begin{pmatrix}M&K\\K&-M\end{pmatrix},
\quad M=\frac{m_{f,\ell}}{H},\quad K=\frac{k}{aH}.
\]
The instantaneous eigenspinors are rotated by \(\vartheta=\arctan(K/M)\), with
\[
\vartheta_N=\frac{KM}{M^2+K^2}
\left(\frac{d\ln K}{dN}-\frac{d\ln M}{dN}\right).
\]

Along the FRW tracker,
\[
\frac{d\ln\phi}{dN}=2X,\qquad
\epsilon_H=-\frac{d\ln H}{dN}=3X^2+2\Omega_r.
\]
The component masses obey \(d\ln m_{f,0}/dN=-X\) and \(d\ln m_{\rm KK,1}/dN=-3X\), so
\[
\frac{d\ln m_{f,\ell}}{dN}
=-X\frac{m_{f,0}^2+3\ell^2m_{\rm KK,1}^2}
{m_{f,0}^2+\ell^2m_{\rm KK,1}^2}.
\]
Also \(d\ln K/dN=-1+\epsilon_H\) and \(d\ln M/dN=\epsilon_H+d\ln m_{f,\ell}/dN\).

The script reports the conservative screen
\[
\gamma_{\rm cons}=\frac{|\vartheta_N|}{2\sqrt{M^2+K^2}}.
\]
This is twice the ratio to the full \(2\Omega\) level splitting, so it deliberately overestimates the usual instantaneous-basis transition parameter. The reference comoving momentum is chosen with \(K_i=M_i/\sqrt2\).

## 3. Results on the actual \(r=0.005\) tracker

The positive-potential H4/tracker window is
\[
x\in[5.996162523,\;103.833175057],\qquad
N_{\rm end}=4.269952227.
\]
The first Einstein-frame KK hierarchy is extremely strong:
\[
\frac{H}{m_{{\rm KK},1}}
=4.607\times10^{-14}
\quad\text{at the start},\qquad
6.449\times10^{-16}
\quad\text{at the end}.
\]

| Mode | \(\gamma_{\rm cons,max}\) | \(\gamma_{\rm cons,end}\) |
|---|---:|---:|
| neutral zero mode \((\ell=0)\) | \(1.228\times10^{-12}\) | \(1.072\times10^{-16}\) |
| first neutral KK mode \((\ell=1)\) | \(1.535\times10^{-16}\) | \(1.510\times10^{-18}\) |
| lightest charged mode \((\ell=1/2)\) | \(4.237\times10^{-15}\) | \(6.034\times10^{-19}\) |

The neutral zero mode is no longer exactly protected by constant conformal mass on this tracker because \(X\ne1\); nevertheless its conservative mixing screen is still only \(1.23\times10^{-12}\). The first nonzero neutral and charged KK modes are even more adiabatic.

This is a stronger hierarchy result than the exact-kination \(\eta\le1\) screen, because the actual tracker sits at \(H/m_{{\rm KK},1}\lesssim5\times10^{-14}\). It indicates that smooth evolution along the repository's positive-potential tracker is highly adiabatic for these modes. It does not calculate the occupation acquired at the onset of the tracker or through an earlier rapid transition.

## 4. Numerical cross-checks

The script evaluates the background on 801, 1601, 3201, and 6401 uniform \(\ln x\) grids. The maximum mode screen agrees across refinements within \(2\times10^{-6}\).

It independently checks:
- Friedmann closure \(X^2+Y^2+\Omega_r=1\);
- \(d\ln H/dN=-\epsilon_H\);
- \(d\ln x/dN=2X\);
- the analytic \(\vartheta_N\) against a finite-difference derivative of \(\arctan(K/M)\).

The finite-difference check on \(\vartheta_N\) is better than \(2\times10^{-5}\) for all three mode families on the finest grid. These checks validate the background and instantaneous screen within the stated effective model, not a particle number.

## 4A. Thermal comparison with the first KK gap

The background's radiation component is still external, but its effective temperature can be compared with the first Einstein-frame KK gap:
\[
\rho_r=3M_4^2H^2\Omega_r,\qquad
T_r=\left(\frac{30\rho_r}{\pi^2g_*}\right)^{1/4},
\quad g_*=106.75
\]
using the same degree-of-freedom convention as the tracker integrator.

On the 801-point trajectory,
\[
T_r=2.644\times10^{-4}\ {\rm GeV}
\quad\text{at the start},\qquad
3.697\times10^{-6}\ {\rm GeV}
\quad\text{at the end}.
\]
The first KK gap is respectively \(2.344\) MeV and \(32.53\) keV, giving
\[
\boxed{0.1128\leq T_r/m_{{\rm KK},1}\leq0.1153}.
\]
Thus the prescribed radiation bath on this particular positive-potential tracker remains below the first unshifted massless KK threshold throughout. This differs from the separate PR #20 BBN-slice kination continuation, where the radion has rolled much farther and \(T_{\rm BBN}\) exceeds the instantaneous KK gap by many orders of magnitude. The two trajectories are different model regimes and should not be conflated.

This thermal comparison is not a calculation of KK occupation. It simply says the tracker background's radiation temperature is below the first gap. The code now checks \(T_r/m_{{\rm KK},1}<1\) across all four grid refinements and writes the ratio to the FRW diagnostic CSV.

## 5. Physical scope

This audit does **not**:
- choose an in-vacuum or pre-tracker quantum state;
- integrate Bogoliubov coefficients on the actual tracker;
- sum the full KK tower or compute a renormalized \(\langle T_{\mu\nu}\rangle\);
- derive thermalization or energy transfer from a Standard Model bath;
- include backreaction on the radion or geometry.

The relevant next step, if a physical pre-tracker transition is specified, is to integrate the Dirac mode functions through that transition using an explicit initial state and then evaluate a renormalized stress tensor. The smooth tracker segment alone is too adiabatic to be a plausible efficient source of radiation.

## 6. Reproduction

Run from the repository root:

    python research/radion_frw_dirac_kk_adiabaticity_2026-12-15.py

The script writes:
- research/data/radion_frw_dirac_kk_adiabaticity_2026-12-15.csv
- research/data/radion_frw_dirac_kk_adiabaticity_grid_2026-12-15.csv
