#!/usr/bin/env python3
"""
plot_figures_v2.py — Publication-grade vector figures for ARR-2026-4P264G2DC08DTTKP v2.
Generates 4 two-panel PDF + 300-DPI PNG figures from results/lgt_recoverability_wilson_v2_results.json.
"""

import json
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
RES_FILE = ROOT / "results" / "lgt_recoverability_wilson_v2_results.json"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.6,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.7,
    "lines.markersize": 5.0,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.06,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_BLUE = "#1b4f72"
C_RED = "#b03a2e"
C_TEAL = "#117864"
C_AMBER = "#b9770e"
C_PURPLE = "#6c3483"
C_GRAY = "#566573"


def save_both(fig, stem: str):
    fig.savefig(FIG_DIR / f"{stem}.pdf")
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300)
    plt.close(fig)
    print(f"Saved {stem}.pdf and {stem}.png")


def make_fig1(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))
    fig.subplots_adjust(wspace=0.34)

    # Panel (a): v1 4-plaquette (13-link) open ladder forensic audit
    b1 = data["block1_v1_ladder_4x1"]
    gs = [r["g"] for r in b1]
    xiW = [r["xi_W"] for r in b1]
    v1_xiW = [6.851, 2.437, 1.179, 0.798, 0.383]
    gaps = [r["gap_dual"] for r in b1]
    xi_svd = [r["xi_rec_svd"] for r in b1]

    ax1.semilogy(gs, xiW, color=C_BLUE, marker="o", label=r"Exact dual $\xi_W$ (13-link)")
    ax1.scatter(gs, v1_xiW, facecolors="none", edgecolors="#17202a", s=85, lw=1.3, zorder=5,
                label=r"v1 Table ($\max|\Delta|=0.000$)")
    ax1.semilogy(gs, xi_svd, color=C_RED, marker="s", ls="--", label=r"Link-space EHS $\xi_{\mathrm{rec}}^{\mathrm{SVD}}$")
    ax1.set_xlabel(r"Gauge coupling $g$ ($4\times 1$ open ladder, 13 links)")
    ax1.set_ylabel(r"Decay length $\xi_W,\ \xi_{\mathrm{rec}}$ (lattice units)", color=C_BLUE)
    ax1.tick_params(axis="y", labelcolor=C_BLUE)
    ax1.set_ylim(0.05, 14.0)
    ax1.grid(True, which="major", alpha=0.25, lw=0.6)

    ax1b = ax1.twinx()
    ax1b.plot(gs, gaps, color=C_AMBER, marker="^", ls=":", label=r"Boundary-field gap $\Delta(g)\geq 4.60$")
    ax1b.set_ylabel(r"Spectral gap $\Delta(g)$", color=C_AMBER)
    ax1b.tick_params(axis="y", labelcolor=C_AMBER)
    ax1b.set_ylim(0.0, 18.0)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper center", frameon=True, framealpha=0.92, fontsize=7.2)
    ax1.set_title(r"(a) v1 $4\times 1$ ladder forensic audit: no transition ($\Delta\geq 4.60$)")

    # Panel (b): v1 Section 2 TFIM L=14 control instability (parity mixing at g=0.5)
    b2 = data["block2_tfim_control_L14"]
    ws = [2, 3, 4]
    sw05 = b2["g_0.5"]["sweep"]
    # Pick representative mixing angles: theta=0 (cat), 0.72, 0.772, pi/4 (polarized)
    e_cat = sw05[0]["E_rec_w234"]
    e_mid1 = sw05[5]["E_rec_w234"]
    e_mid2 = sw05[8]["E_rec_w234"]
    e_pol = [max(x, 1e-12) for x in sw05[-1]["E_rec_w234"]]
    e_g10 = b2["g_1.0"]["sweep"][0]["E_rec_w234"]
    e_g20 = b2["g_2.0"]["sweep"][0]["E_rec_w234"]

    ax2.semilogy(ws, e_g10, color=C_TEAL, marker="D", label=rf"$g=1.0$ unique ($\Delta=0.217,\ \xi={b2['g_1.0']['sweep'][0]['xi_rec']:.2f}$)")
    ax2.semilogy(ws, e_g20, color=C_PURPLE, marker="v", ls="--", label=rf"$g=2.0$ unique ($\Delta=2.08,\ \xi={b2['g_2.0']['sweep'][0]['xi_rec']:.2f}$)")
    ax2.semilogy(ws, e_cat, color=C_RED, marker="o", label=r"$g=0.5,\ \theta=0$ (pure cat, $w=4$ rebound)")
    ax2.semilogy(ws, e_mid2, color=C_AMBER, marker="s", ls="-.", label=rf"$g=0.5,\ \theta={sw05[8]['theta']:.3f}$ (mixed doublet)")
    ax2.semilogy(ws, e_pol, color=C_BLUE, marker="^", ls=":", label=r"$g=0.5,\ \theta=\pi/4$ (polarized, $\xi=0.47$)")
    ax2.set_xticks([2, 3, 4])
    ax2.set_xlabel(r"Collar width $w$ (open TFIM $L=14,\ |A|=3,\ |C|=4$)")
    ax2.set_ylabel(r"Petz recovery error $E_{\mathrm{rec}}(w) = -\ln F$")
    ax2.set_ylim(1.5e-7, 3.5)
    ax2.grid(True, which="major", alpha=0.25, lw=0.6)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.8)
    ax2.set_title(r"(b) TFIM control instability: $\Delta_{\mathrm{tun}}=9.16\times 10^{-5}$ mixing")

    save_both(fig, "fig1_v1_forensic_and_tfim")


def make_fig2(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))
    fig.subplots_adjust(wspace=0.28)

    b3 = data["block3_center_duality_4x2_torus"]
    gs = [r["g"] for r in b3]
    i_ehs = [r["CMI_EHS"] for r in b3]
    e_ehs = [r["E_rec_EHS"] for r in b3]
    i_alg = [r["CMI_Alg"] for r in b3]
    e_alg = [r["E_rec_Alg"] for r in b3]
    dI = [r["Delta_CMI_center"] for r in b3]
    dE = [r["Delta_E_center"] for r in b3]
    ln2 = math.log(2.0)

    # Panel (a): EHS (Z_E) vs Algebraic Plaquette (Z_M)
    ax1.plot(gs, i_ehs, color=C_BLUE, marker="o", label=r"EHS Electric Center $I_{\mathcal{Z}_E}$")
    ax1.plot(gs, e_ehs, color=C_BLUE, marker="s", ls="--", ms=4.0, alpha=0.78, label=r"EHS Petz $E_{\mathrm{rec}}^{\mathcal{Z}_E}$")
    ax1.plot(gs, i_alg, color=C_RED, marker="^", label=r"Algebraic Plaquette Center $I_{\mathcal{Z}_M}$")
    ax1.plot(gs, e_alg, color=C_RED, marker="v", ls="--", ms=4.0, alpha=0.78, label=r"Algebraic Petz $E_{\mathrm{rec}}^{\mathcal{Z}_M}$")
    ax1.axhline(ln2, color="#17202a", ls=":", lw=1.0, alpha=0.7)
    ax1.text(1.78, ln2 + 0.022, r"$\ln 2 \approx 0.693$", fontsize=7.6, ha="right", color="#17202a")
    ax1.set_xlabel(r"Gauge coupling $g$ ($4\times 2$ 2D Torus, 16 links)")
    ax1.set_ylabel(r"CMI $I(A:C\mid B)$ & Petz $E_{\mathrm{rec}}$ (nats)")
    ax1.set_ylim(-0.04, 0.80)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="center right", frameon=True, framealpha=0.92, fontsize=7.1)
    ax1.set_title(r"(a) Exact Kramers–Wannier duality: $\mathcal{Z}_E$ vs. $\mathcal{Z}_M$")

    # Panel (b): Sign-flipping center order parameter Delta I and Delta E
    ax2.axvspan(0.18, 0.665, color=C_BLUE, alpha=0.07)
    ax2.axvspan(0.665, 1.85, color=C_RED, alpha=0.07)
    ax2.plot(gs, dI, color=C_TEAL, marker="o", label=r"$\Delta I_{\mathrm{center}} = I_{\mathcal{Z}_E} - I_{\mathcal{Z}_M}$")
    ax2.plot(gs, dE, color=C_PURPLE, marker="s", ls="--", label=r"$\Delta E_{\mathrm{center}} = E_{\mathrm{rec}}^{\mathcal{Z}_E} - E_{\mathrm{rec}}^{\mathcal{Z}_M}$")
    ax2.axhline(0.0, color=C_GRAY, ls="-", lw=0.9, alpha=0.7)
    ax2.axhline(ln2, color="#17202a", ls=":", lw=0.9, alpha=0.6)
    ax2.axhline(-ln2, color="#17202a", ls=":", lw=0.9, alpha=0.6)
    max_dE = max(r["abs_E0_diff"] for r in b3)
    exp_dE = int(math.floor(math.log10(max(max_dE, 1e-16))))
    mant_dE = math.ceil((max_dE / (10.0 ** exp_dE)) * 10.0) / 10.0
    ax2.text(0.20, 0.25, "Deconfined\n" + r"($\Delta I \to +\ln 2$)", fontsize=7.6, color=C_BLUE)
    ax2.text(1.22, -0.38, "Confined\n" + r"($\Delta I \to -\ln 2$)", fontsize=7.6, color=C_RED)
    ax2.set_xlabel(rf"Gauge coupling $g$ ($|E_0^{{\mathrm{{link}}}} - E_0^{{\mathrm{{dual}}}}| \leq {mant_dE:.1f}\times 10^{{{exp_dE}}}$)")
    ax2.set_ylabel(r"Center order parameter $\Delta I_{\mathrm{center}},\ \Delta E_{\mathrm{center}}$")
    ax2.set_xlim(0.18, 1.85)
    ax2.set_ylim(-0.80, 0.80)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)
    ax2.set_title(r"(b) Center-duality sign flip ($+\ln 2 \to -\ln 2$)")

    save_both(fig, "fig2_kramers_wannier_center_duality")


def make_fig3(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))
    fig.subplots_adjust(wspace=0.34)

    c53 = data["block4b_bulk_2d_cylinder_5x3"]
    rows = c53["rows"]
    gs = [r["g"] for r in rows]
    chi22 = [r["chi22"] for r in rows]
    chi32 = [r["chi32"] for r in rows]
    xi_c = [r["xi_CMI"] for r in rows]
    xi_r = [r["xi_rec"] for r in rows]

    # Panel (a): 2D Creutz chi(2,2), chi(3,2) vs xi_CMI, xi_rec across g_c
    ax1.axvline(0.573, color=C_GRAY, ls="--", lw=1.0, alpha=0.75)
    ax1.text(0.555, 1.98, r"$g_c^{\mathrm{2+1D}}\approx 0.573$", fontsize=7.5, color=C_GRAY, ha="right")
    ax1.plot(gs, chi22, color=C_BLUE, marker="o", label=r"Creutz $\chi(2,2)$ (2D area law)")
    ax1.plot(gs, chi32, color=C_TEAL, marker="s", ls="--", label=r"Creutz $\chi(3,2)$")
    ax1.set_xlabel(r"Gauge coupling $g$ ($5\times 3$ 2D Cylinder, 33 links)")
    ax1.set_ylabel(r"2D Creutz string tension $\chi(R,T)$", color=C_BLUE)
    ax1.tick_params(axis="y", labelcolor=C_BLUE)
    ax1.set_ylim(-0.08, 2.25)
    ax1.grid(True, alpha=0.25, lw=0.6)

    ax1b = ax1.twinx()
    ax1b.plot(gs, xi_c, color=C_RED, marker="^", label=r"CMI length $\xi_{\mathrm{CMI}}(g)$")
    ax1b.plot(gs, xi_r, color=C_AMBER, marker="v", ls="-.", label=r"Petz length $\xi_{\mathrm{rec}}(g)$")
    ax1b.set_ylabel(r"Recoverability length $\xi_{\mathrm{CMI}},\ \xi_{\mathrm{rec}}$", color=C_RED)
    ax1b.tick_params(axis="y", labelcolor=C_RED)
    ax1b.set_ylim(0.0, 0.64)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, framealpha=0.92, fontsize=6.9)
    ax1.set_title(r"(a) Phase-asymmetric tracking on 2D $5\times 3$ Cylinder")

    # Panel (b): Multi-decade exponential decay profiles E_rec(w) for w=1,2,3
    by_g = {r["g"]: r for r in rows}
    ws = [1, 2, 3]
    sel = [
        (0.38, C_BLUE, "o", "--", "Deconfined"),
        (0.573, C_RED, "s", "-", "Critical peak"),
        (0.80, C_TEAL, "^", "-.", "Confined"),
        (1.08, C_PURPLE, "D", ":", "Deep confined"),
    ]
    for gv, col, mk, ls, tag in sel:
        r = by_g[gv]
        ax2.semilogy(ws, r["E_rec_w123"], color=col, marker=mk, ls=ls,
                     label=rf"$g={gv:g}$ ({tag}, $\xi_{{\mathrm{{rec}}}}={r['xi_rec']:.3f}$)")
    ax2.set_xticks([1, 2, 3])
    ax2.set_xlabel(r"Collar width $w$ ($5\times 3$ Cylinder, fixed $|A|=|C|=3$)")
    ax2.set_ylabel(r"Direct CPTP Petz error $E_{\mathrm{rec}}(w) = -\ln F$")
    ax2.set_ylim(1e-13, 5e-2)
    ax2.grid(True, which="major", alpha=0.25, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.2)
    ax2.set_title(r"(b) Exponential decay confirmed in both gapped phases")

    save_both(fig, "fig3_2d_confinement_vs_recoverability")


def make_fig4(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))
    fig.subplots_adjust(wspace=0.32)

    # Panel (a): Strong-coupling scaling crossover inv_xi_CMI vs sigma vs sqrt(sigma) (g in [0.72, 2.40])
    c53 = data["block4b_bulk_2d_cylinder_5x3"]
    pa = c53["phase_audit"]
    sc_mid = [r for r in c53["rows"] if r["g"] >= 0.72]
    sc_asym = c53.get("asymptotic_strong_coupling_cmi", [])
    sc_all = sc_mid + sc_asym
    sigs = np.array([r["chi22"] for r in sc_all], dtype=float)
    invs = np.array([r["inv_xi_CMI"] for r in sc_all], dtype=float)
    s_grid = np.linspace(sigs[0] * 0.95, sigs[-1] * 1.03, 100)

    sl_l = pa["strong_coupling_inv_xi_vs_sigma"]["slope"]
    ic_l = pa["strong_coupling_inv_xi_vs_sigma"]["intercept"]
    r2_l = pa["strong_coupling_inv_xi_vs_sigma"]["R2"]

    sl_q = pa["strong_coupling_inv_xi_vs_sqrt_sigma"]["slope"]
    ic_q = pa["strong_coupling_inv_xi_vs_sqrt_sigma"]["intercept"]
    r2_q = pa["strong_coupling_inv_xi_vs_sqrt_sigma"]["R2"]

    ax1.plot(s_grid, sl_l * s_grid + ic_l, color=C_RED, ls="-",
             label=rf"Lattice linear $\xi^{{-1}}\propto \sigma$ ($R^2={r2_l:.4f}$)")
    ax1.plot(s_grid, sl_q * np.sqrt(s_grid) + ic_q, color=C_BLUE, ls="--",
             label=rf"v1 ansatz $\xi^{{-1}}\propto \sqrt{{\sigma}}$ ($R^2={r2_q:.4f}$)")
    ax1.scatter([r["chi22"] for r in sc_mid], [r["inv_xi_CMI"] for r in sc_mid],
                color="#17202a", s=42, zorder=5,
                label=rf"$5\times 3$ Cyl ($g\in[{sc_mid[0]['g']:.2f}, {sc_mid[-1]['g']:.2f}]$, full Petz+CMI)")
    if sc_asym:
        ax1.scatter([r["chi22"] for r in sc_asym], [r["inv_xi_CMI"] for r in sc_asym],
                    color=C_TEAL, marker="D", s=40, zorder=5,
                    label=rf"Strong-coupling CMI ($g\in[{sc_asym[0]['g']:.2f}, {sc_asym[-1]['g']:.2f}]$)")
    ax1.set_xlabel(r"2D Creutz string tension $\sigma = \chi(2,2)$ (confined phase)")
    ax1.set_ylabel(r"Inverse CMI decay length $\xi_{\mathrm{CMI}}^{-1}(g)$")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.8)
    ax1.set_title(r"(a) Confined crossover: $\xi_{\mathrm{CMI}}\propto \sigma^{-1}$ vs. $\sigma^{-1/2}$")

    # Panel (b): Pure-bulk 4x4 2D Torus (32 links, zero boundary fields)
    t44 = data["block4a_bulk_2d_torus_4x4"]
    gs = [r["g"] for r in t44]
    gap = [r["gap"] for r in t44]
    cmi1 = [r["CMI_w1"] for r in t44]
    e1 = [r["E_rec_w1"] for r in t44]
    chi22 = [r["chi22"] for r in t44]

    ax2.axvline(0.573, color=C_GRAY, ls="--", lw=1.0, alpha=0.75)
    ax2.semilogy(gs, cmi1, color=C_RED, marker="o", label=r"Pure-bulk $I(w=1)$")
    ax2.semilogy(gs, e1, color=C_AMBER, marker="s", ls="--", label=r"Petz $E_{\mathrm{rec}}(w=1)$")
    ax2.semilogy(gs, [max(c, 1e-6) for c in chi22], color=C_BLUE, marker="^", ls="-.", label=r"Creutz $\chi(2,2)$")
    ax2.set_xlabel(r"Gauge coupling $g$ ($4\times 4$ 2D Torus, 32 links)")
    ax2.set_ylabel(r"$I(w=1),\ E_{\mathrm{rec}}(w=1),\ \chi(2,2)$", color=C_RED)
    ax2.tick_params(axis="y", labelcolor=C_RED)
    ax2.set_ylim(5e-6, 5.0)
    ax2.grid(True, which="major", alpha=0.25, lw=0.6)

    ax2b = ax2.twinx()
    ax2b.plot(gs, gap, color=C_TEAL, marker="D", ls=":", ms=4.2, label=r"Bulk gap $\Delta(g)$")
    ax2b.set_ylabel(r"2D bulk spectral gap $\Delta(g)$", color=C_TEAL)
    ax2b.tick_params(axis="y", labelcolor=C_TEAL)
    ax2b.set_ylim(0.0, 12.5)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="center right", frameon=True, framealpha=0.92, fontsize=6.5, ncol=1)
    ax2.set_title(r"(b) Pure-bulk $4\times 4$ Torus (32 links, zero boundary fields)")

    save_both(fig, "fig4_strong_coupling_and_4x4_torus")


def main():
    with open(RES_FILE, "r", encoding="utf-8") as f:
        data = json.load(f)
    make_fig1(data)
    make_fig2(data)
    make_fig3(data)
    make_fig4(data)


if __name__ == "__main__":
    main()
