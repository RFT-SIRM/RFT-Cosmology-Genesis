# RFT-Cosmology-Genesis — state and research audit

**Snapshot date:** 2026-12-13

## Repository state verified from GitHub

- `main`: `93a163ace81625329dfa601c5829fcf0a2370ba4` (`Correct extended vector mode precision`).
- Only open PR: [#16 — Test radion-driven vector zero-mode production](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/pull/16).
- PR #16 head: `6c13388bfe971ae36978d8d4c82945aa13762c04`, branch `research/issue11-vector-mode-production-clean-20261213`; base `main`; 27 commits, 10 changed files.
- CI at that exact head: push run [49128481920](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/actions/runs/49128481920) and pull-request run [49128490371](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/actions/runs/49128490371) both completed successfully.
- Issue [#11](https://github.com/RFT-SIRM/RFT-Cosmology-Genesis/issues/11) remains open. Its constraints explicitly prohibit treating the external radiation fluid as derived from the 5D theory or claiming a completed cosmological solution before the radiation sector and perturbative stability are established.

## PR #16 documentation inconsistencies

These do not fail CI, but they should be corrected before merging.

1. The PR description still reports a 13-point spectrum and old values (e.g. \(|\beta|^2=2.35\times10^{-2}\) at \(K_0=0.5\)). The current code generates an expanded grid and different corrected occupations.
2. `research/radion_vector_zero_mode_energy_budget_2026-12-13.md` says the initial state uses a fourth-order WKB frequency and labels the column `Initial WKB4 adiabaticity`.
3. The actual implementation `research/radion_vector_zero_mode_production_2026-12-13.py` calls `second_order_adiabatic_wkb` and exports `WKB2_frequency_initial` / `initial_adiabaticity_WKB2`. Fourth order is used for the energy subtraction, not for the initial state.
4. `research/radion_vector_zero_mode_production_2026-12-13.md` still contains the earlier leading-WKB result and should be marked superseded or replaced by the corrected report.

The push and pull-request CI runs are green; these are scientific-documentation mismatches, not the cause of a red check.

## New calculation A: metric KK graviphoton

The metric-vector zero mode \(A_\mu\), distinct from the independent 5D Maxwell zero mode in PR #16, has \(Z_{\rm KK}\propto\Phi\). Its canonical pump is

\[
P_{\rm KK}=3X_N+9X^2+3(1-\epsilon_H)X.
\]

On the \(r=0.005,\theta=\pi\) tracker, this pump is only
\([-2.6943\times10^{-2},\,2.1592\times10^{-2}]\) and the sampled oscillator
frequency stays positive. The finite-band produced-particle energy in
\(1.25\le K_0\le30\) is \(1.1482\times10^{-40}\,\mathrm{GeV}^4\), or
\(1.7504\times10^{-56}\) of the externally prescribed endpoint radiation
density. This is a test-field, finite-band result, not a full renormalized
stress tensor or a full KK-tower computation.

The nonzero KK masses satisfy the conservative estimate
\(m_{{\rm KK},n}\ge n M_{\rm charged}/x\) (omitting any possible \(2\pi\)
factor). On this background \(H/m_{{\rm KK},1}\le6.48\times10^{-17}\);
the corresponding conservative WKB parameter is below
\(1.1\times10^{-16}/n\). This is a scale-separation estimate, not an
integrated massive-tower spectrum.

## New calculation B: charged-fermion Wilson-line photon threshold

The finite Wilson-line-dependent part of the charged 5D Dirac KK determinant
has Fourier series

\[
S_1(x,\theta)=\sum_{n\ge1}\frac{e^{-nx}}{n}\cos(n\theta).
\]

Its first winding is proportional to \(-2e^{-x}\sin^2(\theta/2)\), matching
the leading angular shape of the H4 invariant. The exact higher harmonics
are not identical to \(I_m(\theta)\), and no map from graph refinement to KK
winding has been established.

For the existing one-charged-Dirac matter content and the scanned
\(g'_4\le10^{-6}\), the relative one-loop gauge-kinetic modulation is at most
\(4.21\times10^{-24}\) on the selected background (about
\(4.21\times10^{-26}\) for \(g'_4=10^{-7}\)). The maximum pump correction
is \(4.47\times10^{-23}\) at \(g'_4=10^{-6}\). This is a derived, finite
threshold from the existing action, but it is far too small to supply the
Pass-1 photon normalization or the radiation density.

## What remains open

- The radiation fluid in the FRW integration is still externally prescribed.
- The full renormalized \(\langle T_{\mu\nu}\rangle\), vacuum-polarization
  counterterms, and self-consistent backreaction are not computed.
- The full massive KK vector/fermion spectrum is not integrated; only a
  strong adiabatic scale-separation estimate is available for nonzero KK
  masses.
- Issue #11's basin-of-attraction and complete perturbation requirements
  remain open.

## Prepared local artifacts

- `radion_kk_graviphoton_production_2026-12-13.py`
- `radion_kk_graviphoton_production_2026-12-13.md`
- `research/data/radion_kk_graviphoton_production_2026-12-13.csv`
- `wilson_line_photon_kinetic_threshold_2026-12-13.py`
- `wilson_line_photon_kinetic_threshold_2026-12-13.md`
- `research/data/wilson_line_photon_kinetic_threshold_2026-12-13.csv`

These artifacts are prepared locally; no commit, push, PR update, or merge
has been made to GitHub.
