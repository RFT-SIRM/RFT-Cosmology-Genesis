# Conditional Dirac KK Bogoliubov mode evolution on exact radion kination

**Date:** 2026-12-15  
**Status:** finite-time, initial-state-dependent mode calculation. It is not a complete pre-kination vacuum prescription, a sum over the full KK tower, or a physical abundance prediction.

## 1. 4D Einstein-frame Dirac mode equation

For a 5D Dirac field of bare mass \(m_f\), KK label \(n\), charge \(q_f\), and Wilson-line phase \(\theta\), the 4D Einstein-frame mass is
\[
m_{f,n}^2(N)
=\frac{m_f^2}{\Phi^{1/3}(N)}
+\frac{(2\pi n+q_f\theta)^2}{\Phi(N)L^2}.
\]
After the usual FRW spinor rescaling \(\Psi=a^{3/2}\psi\), a helicity block of the 4D Dirac equation in conformal time has Hamiltonian
\[
\mathcal H_\eta=
\begin{pmatrix}
a m_{f,n}&k\\
k&-a m_{f,n}
\end{pmatrix}.
\]
Using \(d/d\eta=aH\,d/dN\), the dimensionless e-fold-time equation is
\[
i\frac{d\Psi_k}{dN}
=
\begin{pmatrix}
M_n(N)&K(N)\\
K(N)&-M_n(N)
\end{pmatrix}\Psi_k,
\quad
M_n=\frac{m_{f,n}}{H},
\quad K=\frac{k}{aH}.
\]

## 2. Exact kination background

The diagnostic uses the exact kinetic-dominated limit \(X=\dot\chi/(\sqrt6 M_4 H)=1\), normalized at \(N=0\):
\[
H=H_i e^{-3N},\qquad
\Phi^{1/3}=\Phi_i^{1/3}e^{2N},\qquad a=e^N.
\]
Let
\[
\ell=n+\frac{q_f\theta}{2\pi},\qquad
\mu=\frac{m_{f,0,i}}{H_i},\qquad
b=\frac{|\ell|}{\eta},\qquad
\eta=\frac{H_i}{m_{\rm KK,1,i}}.
\]
Then the mode equation reduces to
\[
K(N)=K_i e^{2N},\qquad
M_n(N)=\sqrt{\mu^2e^{4N}+b^2}.
\]
The code uses the initial \(x_i\), \(L\), \(m_\psi\), and fermion mass ratios from the preceding BBN setup. It scans \(\eta=0.10,0.35,1.00\), neutral \(n=0\), neutral \(n=1\), and the lightest charged mode \(\ell=1/2\). Three initial momentum scales are used around \(K_i=M_i/\sqrt2\).

## 3. Initial-state prescriptions and occupation

At \(N=0\), define the instantaneous positive/negative energy eigenvectors \(v_+,v_-\) of the 2×2 Hamiltonian, with \(\Omega=\sqrt{M^2+K^2}\) and \(\tan\vartheta=K/M\).

Two different in-states are compared:

1. **Instantaneous negative-energy state:** \(\Psi_i=v_-\). This is the zeroth-order instantaneous vacuum boundary condition.
2. **First-adiabatic-order corrected state:**
   \[
   \Psi_i\propto v_- - i\frac{\vartheta_N}{4\Omega}v_+.
   \]
   This includes the leading basis-rotation correction at the initial slice. It is an approximate boundary prescription, not a unique physical vacuum selection.

The mode is evolved with a DOP853 integrator to \(N_f=3\). The reported
\[
|\beta_k|^2=|v_+^\dagger(N_f)\Psi_k(N_f)|^2
\]
is the positive-energy projection at the final slice. It is a finite-time, mode-level occupation for the chosen initial state, not a complete renormalized energy density.

### Representative results

The table gives the reference momentum \(K_i=M_i/\sqrt2\) and compares the two initial-state prescriptions.

| \(\eta\) | Mode | \(|\beta|^2\), instantaneous | \(|\beta|^2\), first adiabatic order |
|---:|---|---:|---:|
| 0.10 | neutral \(n=1\) | \(3.7688\times10^{-4}\) | \(2.9832\times10^{-8}\) |
| 0.35 | neutral \(n=1\) | \(5.5922\times10^{-3}\) | \(8.5422\times10^{-5}\) |
| 1.00 | neutral \(n=1\) | \(3.8465\times10^{-2}\) | \(8.4071\times10^{-3}\) |
| 0.10 | charged \(\ell=1/2\) | \(1.4195\times10^{-5}\) | \(4.4898\times10^{-7}\) |
| 0.35 | charged \(\ell=1/2\) | \(1.2382\times10^{-4}\) | \(4.4159\times10^{-5}\) |
| 1.00 | charged \(\ell=1/2\) | \(3.9170\times10^{-4}\) | \(9.4293\times10^{-4}\) |

The initial-state choice changes the result by orders of magnitude in several cases. For the charged \(\eta=1\) example, the first-order correction increases the occupation relative to the instantaneous state; this is a sign that the leading adiabatic correction is not uniformly small at the edge of the scan. No single row should be advertised as a physical yield without a justified prehistory and vacuum.

The three-momentum scan also matters. Across \(K_i/K_{\rm ref}=0.5,1,2\), the first-adiabatic-order neutral-\(n=1\) occupation ranges from \(2.98\times10^{-8}\) to \(9.08\times10^{-7}\) at \(\eta=0.10\), from \(8.54\times10^{-5}\) to \(4.30\times10^{-4}\) at \(\eta=0.35\), and from \(4.85\times10^{-3}\) to \(1.23\times10^{-2}\) at \(\eta=1\). The corresponding charged-lightest ranges are \(1.35\times10^{-7}\)–\(4.49\times10^{-7}\), \(1.48\times10^{-5}\)–\(4.42\times10^{-5}\), and \(3.86\times10^{-4}\)–\(9.43\times10^{-4}\), respectively.

For the neutral zero-mode control, the computed projection is at most \(6.75\times10^{-31}\), consistent with its exact analytic value zero. Across all 54 mode rows, the maximum spinor norm drift is \(2.59\times10^{-7}\). The \(N_f=3.0\) versus \(3.5\) convergence comparison has a maximum relative difference of \(2.62\times10^{-3}\) (neutral \(n=1\), \(\eta=0.10\)); all other tested cases are closer.

The neutral \(n=0\) mode is an exact control. Here \(b=0\), so both \(M\) and \(K\) scale as \(e^{2N}\); their ratio and the instantaneous eigenspinors are constant. Therefore \(|\beta_k|^2=0\) exactly for either in-state.

## 4. Numerical convergence and unitarity

For the first-adiabatic-order state at reference momentum, the script repeats each nonzero mode at \(N_f=2.5,3.0,3.5\). The \(N_f=3.0\) and \(N_f=3.5\) values must agree within 1%. The spinor norm is monitored for every run and must remain within \(2\times10^{-6}\) of unity.

The CSVs retain the full \(\eta\), mode, initial-momentum, initial-state and endpoint labels, so the run is reproducible and can be reviewed mode by mode. The successful PR CI run at commit 0e2785b79a6f34f222f7c833fc31f4917a3abd1f produced both CSV artifacts; the numerical values above are taken from those uploaded artifacts.

## 5. What this does and does not establish

Established for the explicitly specified exact-kination mode system:
- the 4D Einstein-frame Dirac Hamiltonian and its time-dependent masses;
- exact zero production for the conformally protected neutral zero mode;
- finite-time \(|\beta_k|^2\) for the first neutral and lightest charged KK modes under two explicit in-state prescriptions;
- convergence in final e-fold time and spinor norm.

Not established:
- the physical pre-kination geometry or initial quantum state;
- an adiabatic in-vacuum selected by a full earlier cosmological history;
- the occupation numbers of the entire KK tower or the integrated energy density;
- backreaction on the radion, metric, or prescribed radiation;
- the interactions and localization of a Standard Model bath.

This calculation demonstrates the state dependence of the conditional mode result. It does not derive the radiation seed used in the BBN-slice scan and does not close the reheating problem.

## 6. Reproduction

Run from the repository root:

    python research/dirac_kk_bogoliubov_kination_2026-12-15.py

The script writes:
- research/data/dirac_kk_bogoliubov_modes_2026-12-15.csv
- research/data/dirac_kk_bogoliubov_convergence_2026-12-15.csv
