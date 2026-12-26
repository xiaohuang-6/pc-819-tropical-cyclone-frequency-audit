# PC-000819: Physical Theory for the Global Annual Number of Tropical Cyclones (Partial Result)

This repository contains an independently verified, reproducible **partial result** for [PC-000819 · Physical theory for the global annual number of tropical cyclones](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000819).

## Scope & Honest Boundary

This package does **not** solve the open problem of deriving Earth's observed global annual tropical-cyclone count (~80–90 yr$^{-1}$) from first principles without calibration, nor does it resolve the coupled radiative-convective and ocean-atmosphere response to greenhouse warming. Instead, it provides:

1. **Full forensic audit & portable ISO C++17 repair** (`src/solve_fixed.cpp`) of the 16,384-row archived simulation (`archive/solve.cpp`, `archive/results_0..3.json.gz`), exposing a cross-case `std::mt19937_64` seed-collision bug producing spurious correlations up to **+0.4910** (global `S`, `c=0,1`) and **+0.7222** (1-year `b=0`), while reproducing **256 / 256** legacy 64-year trajectories bit-exactly (`0.0` error).
2. **Theorem 1 (Exact Poisson Thinning, Shift/Translation Invariance & Seed-Definition Non-Identifiability):** Exact proof of $\mu_b = \frac{A_b p}{5\times 10^6}\Phi(\delta)$, integer-shift invariance across NH/SH (`182` vs `182.5` d), $(f,\delta)$ translation symmetry $P_2(1;-1)=P_2(0;+2)$, exact $\mathrm{Fano}=1$ and $7/4=1.75$ scaling, and a quantitative Emanuel (2022) threshold-attribution sweep (`data/emanuel_thresholds.json`) shifting attribution continuously from $31.2\%$ ($v_*=7\ \mathrm{m\,s^{-1}}$) to $100\%$ ($17\ \mathrm{m\,s^{-1}}$).
3. **Theorem 2 (Deterministic Bifurcation, Clamped-OU Bias & Spectral Feynman-Kac Operator):** Closed-form logistic shear ceilings ($\gamma_\infty = 0.068\ \mathrm{d}^{-1}$), purely subcritical winter escape at $\delta=-1, f=0$ ($P_2 = 2.250\times 10^{-15}$), exact clamped-AR(1) moisture bias ($\mathbb{E}[M_\infty]=0.816481$ vs. nominal $0.85$, boundary atom $P(M_\infty=1)=7.04\%$), and deterministic 2D Gauss-Legendre Feynman-Kac solutions matching all 8 archived 131,072-yr case means within $|z|\le 2.37$ (coarse-to-fine convergence $2.757\times 10^{-5}$).
4. **Theorem 3 (Sub-Poisson Dead-Time Suppression & Spatiotemporal Packing):** Exact Type-I renewal formula $\mathrm{Fano}_\infty = (1+\Lambda\tau_{\mathrm{rec}})^{-2} < 1$ and packing ceiling $N_{\mathrm{pack}} \le A_{\mathrm{tot}}\cdot 365/(a_{\mathrm{inf}}\tau_{\mathrm{rec}})$ connecting PC-819's lack of feedback to Zhou & Lin (2024) and Emanuel (2022) Appendix B Eq. (B1).
5. **Theorem 4 (Trend-Detection Power & Primary-Source Audits):** Exact closed-form asymptotic power formula and 50,000-trial MC audit of Emanuel (2022) Footnote 1 (finding **30.1%–31.3%** two-sided power vs. printed **9%** for a literal 41-yr linear $-8\%$ trend with Poisson noise, plus **8.50%** for a two-sample endpoint check), detection horizons for Zhao et al. (2026) CMIP6 projections, and verbatim cross-reference notes in `data/literature_audit.json`.

## Repository Layout

- `archive/` — Original `solve.cpp`, `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json.gz` (SHA-256 verified in `data/archive_manifest.json`). Original scheduler script and raw logs are omitted to avoid exposing cluster account/path metadata.
- `src/solve_fixed.cpp` — Portable ISO C++17 solver (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`), supporting `--seed-mode fixed|legacy`, `--thresholds`, and `--quick`.
- `src/exact_markov.py` — Deterministic clamped-OU Fredholm solver, bifurcation thresholds, 2D Gauss-Legendre Feynman-Kac solver, packing bounds, and detection-power audit.
- `src/replay_archive.py` — Legacy replay, seed-collision diagnostic, and Emanuel (2022) threshold sweep driver.
- `src/verify_pc819.py` & `verify.sh` — Full verification suite and 14-test `--tamper` suite.
- `data/` — Certified JSON outputs (`archive_manifest.json`, `archive_audit.json`, `legacy_replay_summary.json`, `fixed_seed_audit.json`, `emanuel_thresholds.json`, `theory_results.json`, `literature_audit.json`).
- `proof.md` — Complete mathematical proofs and audit tables.
- `log.md` — Audit timeline and caught/resolved iterations.
- `check_output.txt` — Canonical output of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `manifest.json` — Hashes, pinned metrics, and environment metadata.
- `trace/events.jsonl` — Sanitized session trajectory log.

## Reproduction

Requires `g++` (C++17), Python 3.10+, and `numpy` (optional `scipy` accelerates `ndtr`).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```
