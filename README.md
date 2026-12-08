# Recoverability Length Scales, Kramers–Wannier Center Duality, and Wilson Loops in 2D Z2 Lattice Gauge Theory

**AIRR Record:** `ARR-2026-4P264G2DC08DTTKP` v2 (supersedes v1 / `ai.vixra:2601.0044`)  
**Author:** Lluis Eriksson (Independent Researcher, Östersund, Sweden)  
**Canonical Record:** https://airr.science/papers/ARR-2026-4P264G2DC08DTTKP/  
**License:** MIT (code) / CC-BY-4.0 (manuscript) / CC0-1.0 (data & metadata)

## Summary of Results

This repository contains the complete formal, zero-float, and exact-diagonalization verification suite for `ARR-2026-4P264G2DC08DTTKP` v2:

1. **Forensic Audit of v1's $4\times 1$ Open Ladder ($13$ links, correcting v1's "14 links" count):** Exact $2^{13}$ Gauss-enforced link-space ED matches the $2^4$ Wegner dual to $|\Delta E_0| \le 2.49\times 10^{-14}$, reproduces all five v1 $\xi_W$ values to `0.000` error (`6.851, 2.437, 1.179, 0.798, 0.383`), achieves exact trace preservation $|\mathrm{Tr}(\sigma_{ABC})-1|\le 5.4\times 10^{-15}$ (max `5.33e-15`) via Golub–Van Loan orthogonal projection before $s_B^{-1}$ scaling ($\xi_{\mathrm{rec}}^{\mathrm{SVD}}\in[0.076,0.221]$), and proves that boundary longitudinal fields $m=(3,2,2,3)$ lock the spectral gap at $\Delta(g) \ge 4.687$ across the five v1 couplings ($\ge 4.600$ globally for $g > 0$) while $P_{\mathrm{loop}}=2A+2$ prevents 2D Creutz ratios.
2. **Resolution of v1's $L=14, g=0.5$ TFIM Control Instability:** Zero-float Sylvester/Temple certification proves $\Delta_{\mathrm{tun}} = 0.000091552738 < 10^{-4}$; parity mixing across the $\mathbb{Z}_2$ doublet explains v1's non-monotone instability, collapsing to clean exponential decay ($\xi_{\mathrm{rec}}=0.4737$, $R^2=0.9990$) once polarized ($\theta=\pi/4$).
3. **Exact Kramers–Wannier Center Duality on the $16$-Link $4\times 2$ 2D Torus:** Link-space EHS ($\mathcal{Z}_E$, $2^{16}$) vs. Wegner-dual algebraic plaquette center ($\mathcal{Z}_M$, $2^7$, $|\Delta E_0| \le 4.62\times 10^{-14}$, `22/22` JRSWW) establishes the sign-flipping order parameter $\Delta I_{\mathrm{center}} = I_{\mathcal{Z}_E} - I_{\mathcal{Z}_M} \in (+0.6918, -0.6930)$ ($+\ln 2 \to -\ln 2$) and Petz $\Delta E_{\mathrm{center}} \in (+0.6907, -0.6929)$.
4. **Genuine 2D Bulk Resolution ($32$-Link $4\times 4$ Torus & $33$-Link $5\times 3$ Cylinder):**
   - **Conjecture 1 confirmed:** Multi-decade exponential decay in both gapped phases ($R^2_{\mathrm{CMI}} \in [0.99898, 0.99999]$, $R^2_{\mathrm{rec}} \in [0.9914, 0.9996]$, `11/11` JRSWW), peaking at $g_c^{2+1\mathrm{D}} \approx 0.573$ ($\xi_{\mathrm{CMI}} = 0.4960$, $\xi_{\mathrm{rec}} = 0.4593$).
   - **Conjecture 2 resolved as phase-asymmetric with a perturbative lattice strong-coupling law:** Spearman correlation between $\sigma^{-1/2} = \chi(2,2)^{-1/2}$ and $(\xi_{\mathrm{CMI}}, \xi_{\mathrm{rec}})$ is **`-1.000` in the deconfined phase** (strictly falsified; vison mass governs $\xi_{\mathrm{rec}}$) and **`+1.000` in the confined phase**, obeying the perturbative lattice linear law $\xi_{\mathrm{CMI}}^{-1} \simeq 4\,\sigma + c$ (deep-window slope `4.0103`, $c=3.320$, $R^2 = 0.999993$ on $g\in[1.20, 2.40]$; full confined branch $R^2_{\mathrm{lin}} = 0.99817$ vs. $R^2_{\sqrt{\sigma}} = 0.99127$, while the positive offset $c$ produces a pre-asymptotic local log-log slope $p_{\mathrm{mid}}=0.566$ on $g\in[0.72, 1.08]$ without reaching the $\xi\gg 1$ continuum scaling window).

## Verification Artifacts

- **Lean 4.36.0 (`-DwarningAsError=true`, Mathlib-free, `0 sorry`):** `lean/LgtRecoverabilityWilsonV2.lean` (18 public theorems) + `lean/AuditAxioms.lean`.
- **Zero-Float Certificate (`ZERO_FLOAT_AST_CLEAN`, `24/24` red-team):** `scripts/verify_lgt_recoverability_v2.py` -> `results/zero_float_certificate_v2.json` (`MASTER_SHA256 = d9edc28307c66b8089f4a18b8b8e30abdb6af76f6451d445cab32e4ef8869fcb`).
- **Deterministic 2D ED & Petz Benchmarks:** `scripts/lgt_recoverability_wilson_v2.py` -> `results/lgt_recoverability_wilson_v2_results.json`.
- **Figures & Tests:** `scripts/plot_figures_v2.py` (`figures/fig1..fig4.{pdf,png}`) and `tests/test_lgt_recoverability_v2.py` (`6/6 PASSED`).

## Quick Reproduction

```bash
lean -DwarningAsError=true lean/LgtRecoverabilityWilsonV2.lean
LEAN_PATH=lean lean -DwarningAsError=true lean/AuditAxioms.lean
python scripts/verify_lgt_recoverability_v2.py
python scripts/lgt_recoverability_wilson_v2.py
python scripts/plot_figures_v2.py
pytest -v
```
