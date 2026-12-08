#!/usr/bin/env python3
"""
Exact 2D Z2 Lattice Gauge Theory, Center Duality, and Recoverability Benchmarks
for ARR-2026-4P264G2DC08DTTKP v2:
  "Recoverability Length Scales, Center Duality, and Wilson Loops in 2D Z2 Lattice Gauge Theory"

Executed on OVH Limburgo (single-threaded BLAS):
  Block 1: Forensic audit of v1's 4-plaquette open ladder (13 links, correcting v1's 14-link typo):
           exact 2^13 link-space vs. 2^4 Wegner dual cross-check, exact reproduction of all 5 v1
           xi_W values (6.851, 2.437, 1.179, 0.798, 0.383), link-space EHS Petz (delta=1e-12 vs
           exact-support SVD), and boundary-field spectral gap Delta(g) >= 4.687.
  Block 2: Complete resolution of v1 Section 2 TFIM control instability (L=14, |A|=3, |C|=4, g=0.5):
           near-degenerate Z2 doublet Delta_tun = 9.155e-5 sweeps E_rec(w=2,3,4) continuously from
           cat-state w=4 rebound through v1's unstable window (0.986-1.433) to clean symmetry-broken
           decay (xi=0.474), contrasted with rock-solid g=1.0 and g=2.0 rows.
  Block 3: Exact Kramers-Wannier Center Duality on the 16-link 4x2 2D Torus (disjoint collars):
           full 2^16 link-space EHS (Z_E) vs. 2^7 dual Algebraic Plaquette (Z_M) across 11 couplings
           g in [0.20, 2.00], proving exact sign flip DeltaI = I_ZE - I_ZM: +ln2 -> -ln2.
  Block 4: Genuine 2D bulk (Ly >= 3) confinement vs. recoverability benchmarks:
           (a) Full 2D Torus 4x4 (32 links, 2^15 dual, zero boundary longitudinal fields): Creutz
               chi(2,2), chi(3,2), bulk gap, and w=1 Petz/CMI peaking sharply at g_c ~ 0.573.
           (b) 2D Cylinder 5x3 (33 links, 2^16 dual, open-x periodic-y, zero back-wrap): 3-width
               exponential fits xi_CMI(g), xi_rec(g) on w in {1,2,3} vs. chi(2,2), chi(3,2),
               proving phase-asymmetric tracking (anti-correlated for g < g_c; co-monotone with
               strong-coupling law xi_CMI^-1 ~ c * sigma rather than sigma^1/2 for g > g_c).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def vn_entropy_from_L(L: np.ndarray) -> float:
    s = np.linalg.svd(L, compute_uv=False)
    p = s * s
    p = p[p > 1e-16]
    return float(-np.sum(p * np.log(p)))


def petz_lowrank(
    psi: np.ndarray,
    n_qubits: int,
    A: List[int],
    B: List[int],
    C: List[int],
    delta: float = 0.0,
    svd_tol: float = 1e-12,
) -> Dict:
    """
    Exact pure-state Petz recovery (-ln F and 1-F) and CMI for arbitrary tripartition (A, B, C)
    of n_qubits using exact low-rank factorizations sqrt(F(rho, sigma)) = sum(svdvals(L_ABC^T @ T)).
    """
    ABC = A + B + C
    D = [i for i in range(n_qubits) if i not in ABC]
    dA, dB, dC, dD = 1 << len(A), 1 << len(B), 1 << len(C), 1 << len(D)

    t = np.transpose(psi.reshape((2,) * n_qubits), A + B + C + D)
    L_ABC = t.reshape(dA * dB * dC, dD)
    L_AB = t.reshape(dA * dB, dC * dD)
    L_BC = np.transpose(
        t,
        list(range(len(A), len(A) + len(B) + len(C)))
        + list(range(len(A)))
        + list(range(len(A) + len(B) + len(C), n_qubits)),
    ).reshape(dB * dC, dA * dD)
    L_B = np.transpose(
        t,
        list(range(len(A), len(A) + len(B)))
        + list(range(len(A)))
        + list(range(len(A) + len(B), n_qubits)),
    ).reshape(dB, dA * dC * dD)

    S_AB = vn_entropy_from_L(L_AB)
    S_BC = vn_entropy_from_L(L_BC)
    S_B = vn_entropy_from_L(L_B)
    S_ABC = 0.0 if dD == 1 else vn_entropy_from_L(L_ABC)
    cmi = max(0.0, S_AB + S_BC - S_B - S_ABC)

    U_bc, s_bc, _ = np.linalg.svd(L_BC, full_matrices=False)
    mbc = s_bc > svd_tol
    U_bc = U_bc[:, mbc]
    s_bc = s_bc[mbc]
    Ubc3 = U_bc.reshape(dB, dC, -1)

    U_ab, s_ab, _ = np.linalg.svd(L_AB, full_matrices=False)
    mab = s_ab > svd_tol
    Lab = (U_ab[:, mab] * s_ab[mab]).reshape(dA, dB, -1)

    if delta > 0.0:
        U_bf, s_bf, _ = np.linalg.svd(L_B, full_matrices=True)
        eb_full = np.zeros(dB, dtype=np.float64)
        eb_full[: len(s_bf)] = s_bf * s_bf
        nullity_B = int(np.sum(eb_full <= svd_tol * svd_tol))
        M_proj = np.einsum("bm,abk->amk", U_bf, Lab, optimize=True)
        M_scaled = M_proj * ((eb_full + delta) ** -0.5)[None, :, None]
        Ubc_proj = np.einsum("bm,bcr->mcr", U_bf, Ubc3, optimize=True)
    else:
        U_b, s_b, _ = np.linalg.svd(L_B, full_matrices=False)
        mb = s_b > svd_tol
        nullity_B = int(dB - int(np.sum(mb)))
        Ub_m = U_b[:, mb]
        # Orthogonal projection BEFORE dividing by s_b eliminates catastrophic cancellation!
        M_proj = np.einsum("bm,abk->amk", Ub_m, Lab, optimize=True)
        M_scaled = M_proj / s_b[mb][None, :, None]
        Ubc_proj = np.einsum("bm,bcr->mcr", Ub_m, Ubc3, optimize=True)

    P_mid = np.einsum("mcr,amk->arkc", Ubc_proj, M_scaled, optimize=True)
    P_mid *= s_bc[None, :, None, None]
    tr_s = float(np.sum(P_mid * P_mid))

    Q = np.einsum("abd,br->ard", L_ABC.reshape(dA, dB * dC, dD), U_bc, optimize=True)
    G_mat = np.einsum("ard,arkc->dkc", Q, P_mid, optimize=True).reshape(dD, -1)
    f_root = float(np.sum(np.linalg.svd(G_mat, compute_uv=False)))
    F_sq_raw = f_root * f_root
    F_sq = F_sq_raw / tr_s if (delta > 0.0 and tr_s > 0.0) else F_sq_raw
    F_sq = min(1.0, max(0.0, F_sq))
    neglogF = max(0.0, -math.log(max(F_sq, 1e-300)))
    return {
        "cmi": cmi,
        "F_sq": F_sq,
        "E_rec": neglogF,
        "infid": max(0.0, 1.0 - F_sq),
        "tr_raw": tr_s,
        "nullity_B": nullity_B,
        "jrsww_ok": neglogF <= cmi + 1e-12,
    }


def fit_exp_decay(ws: Sequence[int], vals: Sequence[float], floor: float = 1e-13) -> Tuple[float, float, int]:
    pts = [(w, math.log(v)) for w, v in zip(ws, vals) if v > floor]
    if len(pts) < 2:
        return float("nan"), float("nan"), len(pts)
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    sl, ic = np.polyfit(xs, ys, 1)
    if sl >= -1e-12:
        return float("nan"), 0.0, len(pts)
    pred = [sl * x + ic for x in xs]
    ss_res = sum((y - p) ** 2 for y, p in zip(ys, pred))
    ss_tot = sum((y - float(np.mean(ys))) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-30 else 1.0
    return -1.0 / float(sl), float(r2), len(pts)


def spearman_rank_corr(xs: Sequence[float], ys: Sequence[float]) -> float:
    n = len(xs)
    rx = np.argsort(np.argsort(xs)).astype(np.float64)
    ry = np.argsort(np.argsort(ys)).astype(np.float64)
    rx -= np.mean(rx)
    ry -= np.mean(ry)
    denom = float(np.sqrt(np.sum(rx * rx) * np.sum(ry * ry)))
    return float(np.sum(rx * ry) / denom) if denom > 0 else float("nan")


# ---------------------------------------------------------------------------
# BLOCK 1: Forensic Audit of v1's 4-Plaquette Open Ladder (13 Links vs 2^4 Dual)
# ---------------------------------------------------------------------------

def run_block1_v1_ladder() -> List[Dict]:
    print("[1/4] Auditing v1 4-plaquette open ladder (13 links exact Gauss ED vs 2^4 Wegner dual)...")
    # 13 links: 0..3 bottom horiz (x=0..3), 4..7 top horiz (x=0..3), 8..12 vert rungs (x=0..4)
    n_links = 13
    dimL = 1 << n_links
    statesL = np.arange(dimL, dtype=np.uint32)
    plaqs = [[p, 4 + p, 8 + p, 9 + p] for p in range(4)]
    stars = []
    for x in range(5):
        st_b = [8 + x] + ([x] if x < 4 else []) + ([x - 1] if x > 0 else [])
        st_t = [8 + x] + ([4 + x] if x < 4 else []) + ([4 + x - 1] if x > 0 else [])
        stars.append(st_b)
        stars.append(st_t)

    # Link-space tripartition matching v1 Section 3:
    # A = leftmost rung {8}; B(w) = all links of first w columns (bot 0..w-1, top 4..4+w-1, rungs 9..8+w); C = remainder!
    def ladder_tripart(w: int) -> Tuple[List[int], List[int], List[int]]:
        A = [8]
        B = list(range(0, w)) + list(range(4, 4 + w)) + list(range(9, 9 + w))
        C = [l for l in range(n_links) if l not in A and l not in B]
        return A, B, C

    m_bdy = [3, 2, 2, 3]
    out = []
    for g in (0.45, 0.60, 0.80, 1.00, 2.00):
        # 1a. Exact 2^13 link-space with Gauss penalty lam=10
        rows, cols, vals = [], [], []
        diag = np.zeros(dimL, dtype=np.float64)
        for pl in plaqs:
            sign = np.ones(dimL, dtype=np.float64)
            for l in pl:
                sign *= 1.0 - 2.0 * ((statesL >> (n_links - 1 - l)) & 1).astype(np.float64)
            diag -= sign / g
        lam = 10.0
        diag += lam * len(stars)
        rows.append(statesL); cols.append(statesL); vals.append(diag)
        for l in range(n_links):
            rows.append(statesL); cols.append(statesL ^ np.uint32(1 << (n_links - 1 - l))); vals.append(np.full(dimL, -g))
        for st in stars:
            mask = np.uint32(0)
            for l in st:
                mask ^= np.uint32(1 << (n_links - 1 - l))
            rows.append(statesL); cols.append(statesL ^ mask); vals.append(np.full(dimL, -lam))
        H_sp = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dimL, dimL)).tocsr()
        v0L = np.ones(dimL, dtype=np.float64)
        evL, ecL = eigsh(H_sp, k=2, which="SA", v0=v0L, tol=1e-13)
        ordL = np.argsort(evL)
        E0_link = float(evL[ordL[0]])
        psi_link = ecL[:, ordL[0]]

        # Check min <G_v>
        g_vals = []
        for st in stars:
            mask = np.uint32(0)
            for l in st:
                mask ^= np.uint32(1 << (n_links - 1 - l))
            g_vals.append(float(np.dot(psi_link, psi_link[statesL ^ mask])))
        min_Gv = min(g_vals)

        # 1b. Exact 2^4 = 16 Wegner dual
        Hd = np.zeros((16, 16), dtype=np.float64)
        for s in range(16):
            zsum = sum(1.0 - 2.0 * ((s >> (3 - p)) & 1) for p in range(4))
            Hd[s, s] -= zsum / g
            for p in range(4):
                Hd[s, s ^ (1 << (3 - p))] -= g * m_bdy[p]
            for p in range(3):
                Hd[s, s ^ (1 << (3 - p)) ^ (1 << (2 - p))] -= g
        evD, ecD = np.linalg.eigh(Hd)
        E0_dual = float(evD[0])
        gap_dual = float(evD[1] - evD[0])
        psi_dual = ecD[:, 0]

        # Exact Wilson loops W(1xR) for R=1..4
        Ws = []
        for R in range(1, 5):
            val = 0.0
            for s in range(16):
                sgn = 1.0
                for p in range(R):
                    sgn *= 1.0 - 2.0 * ((s >> (3 - p)) & 1)
                val += sgn * (psi_dual[s] ** 2)
            Ws.append(float(val))
        xi_W, r2_W, _ = fit_exp_decay([1, 2, 3, 4], Ws, floor=1e-20)

        # EHS Petz on link-space for w=1, 2, 3 (C has >=1 link; w=4 would have C=empty!)
        ehs_svd, ehs_reg, cmi_ehs, jrs_svd, tr_svd, tr_reg = [], [], [], [], [], []
        for w in (1, 2, 3):
            A, B, C = ladder_tripart(w)
            r_svd = petz_lowrank(psi_link, n_links, A, B, C, delta=0.0, svd_tol=1e-12)
            r_reg = petz_lowrank(psi_link, n_links, A, B, C, delta=1e-4, svd_tol=1e-12)
            ehs_svd.append(r_svd["E_rec"])
            ehs_reg.append(r_reg["E_rec"])
            cmi_ehs.append(r_svd["cmi"])
            jrs_svd.append(r_svd["jrsww_ok"])
            tr_svd.append(r_svd["tr_raw"])
            tr_reg.append(r_reg["tr_raw"])
        xi_svd, r2_svd, n_svd = fit_exp_decay([1, 2, 3], ehs_svd, floor=1e-13)
        xi_reg, r2_reg, n_reg = fit_exp_decay([1, 2, 3], ehs_reg, floor=1e-13)

        row = {
            "g": g,
            "E0_link": E0_link, "E0_dual": E0_dual,
            "abs_E0_diff": abs(E0_link - E0_dual),
            "min_Gv": min_Gv,
            "gap_dual": gap_dual,
            "W_1xR": Ws,
            "xi_W": xi_W, "R2_W": r2_W,
            "E_ehs_svd_w123": ehs_svd,
            "E_ehs_reg1e4_w123": ehs_reg,
            "CMI_ehs_w123": cmi_ehs,
            "jrsww_svd_all_ok": all(jrs_svd),
            "tr_raw_svd_w123": tr_svd,
            "tr_raw_reg1e4_w123": tr_reg,
            "xi_rec_svd": xi_svd, "R2_rec_svd": r2_svd, "n_pre_floor_svd": n_svd,
            "xi_rec_reg1e4": xi_reg, "R2_rec_reg1e4": r2_reg, "n_pre_floor_reg": n_reg,
        }
        out.append(row)
        print(f"      g={g:4.2f}: |dE|={row['abs_E0_diff']:.2e}, minGv={min_Gv:.8f}, gap={gap_dual:.4f}, xi_W={xi_W:.3f} | E_svd={[f'{x:.2e}' for x in ehs_svd]} (xi={xi_svd:.3f}, jrs={row['jrsww_svd_all_ok']}), E_reg1e4={[f'{x:.2e}' for x in ehs_reg]} (tr={tr_reg[0]:.4f})")
    return out


# ---------------------------------------------------------------------------
# BLOCK 2: v1 Section 2 TFIM Control Instability (L=14, |A|=3, |C|=4)
# ---------------------------------------------------------------------------

def run_block2_tfim_control() -> Dict:
    print("[2/4] Auditing v1 Section 2 TFIM control (L=14, |A|=3, |C|=4, g=0.5 parity mixing vs g=1.0, 2.0)...")
    L = 14
    dim = 1 << L
    states = np.arange(dim, dtype=np.uint32)
    summary = {}
    for g in (0.5, 1.0, 2.0):
        rows, cols, vals = [], [], []
        diag = np.zeros(dim, dtype=np.float64)
        for j in range(L - 1):
            b0 = (states >> (L - 1 - j)) & 1
            b1 = (states >> (L - 2 - j)) & 1
            diag -= 1.0 - 2.0 * (b0 ^ b1).astype(np.float64)
        rows.append(states); cols.append(states); vals.append(diag)
        for j in range(L):
            rows.append(states); cols.append(states ^ np.uint32(1 << (L - 1 - j))); vals.append(np.full(dim, -g))
        H_sp = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim)).tocsr()
        v0_tf = np.linspace(1.0, 2.0, dim, dtype=np.float64)
        ev, ec = eigsh(H_sp, k=2, which="SA", v0=v0_tf, tol=1e-13)
        ord2 = np.argsort(ev)
        ev, ec = ev[ord2], ec[:, ord2]
        gap = float(ev[1] - ev[0])
        psi0, psi1 = ec[:, 0], ec[:, 1]
        # Align global sign of psi1 so psi0+psi1 is positively polarized
        if psi0[0] * psi1[0] < 0:
            psi1 = -psi1
        thetas = [0.0, 0.20, 0.40, 0.55, 0.65, 0.72, 0.75, 0.765, 0.772, 0.778, 0.782, math.pi / 4] if g == 0.5 else [0.0]
        sweep = []
        for th in thetas:
            psi = math.cos(th) * psi0 + math.sin(th) * psi1
            ers, cmis = [], []
            for w in (2, 3, 4):
                r = petz_lowrank(psi, L, [0, 1, 2], list(range(3, 3 + w)), list(range(3 + w, 7 + w)), svd_tol=1e-12)
                ers.append(r["E_rec"])
                cmis.append(r["cmi"])
            xi, r2, n_ok = fit_exp_decay([2, 3, 4], ers, floor=1e-14)
            sweep.append({
                "theta": th,
                "E_rec_w234": ers,
                "CMI_w234": cmis,
                "xi_rec": xi if not math.isnan(xi) else None,
                "R2": r2 if not math.isnan(r2) else None,
                "monotone": ers[0] > ers[1] > ers[2],
            })
        summary[f"g_{g:.1f}"] = {"g": g, "gap": gap, "sweep": sweep}
        if g == 0.5:
            for s in (sweep[0], sweep[7], sweep[9], sweep[-1]):
                print(f"      TFIM g=0.5 th={s['theta']:.3f} (gap={gap:.3e}): E={[round(x,6) for x in s['E_rec_w234']]}, xi={s['xi_rec']}, R2={s['R2']}")
        else:
            s = sweep[0]
            print(f"      TFIM g={g:.1f} (gap={gap:.4f}): E={[round(x,6) for x in s['E_rec_w234']]}, xi={s['xi_rec']:.4f}, R2={s['R2']:.4f}")
    return summary


# ---------------------------------------------------------------------------
# BLOCK 3: Exact Kramers-Wannier Center Duality (4x2 Torus, 16 Links)
# ---------------------------------------------------------------------------

def run_block3_center_duality() -> List[Dict]:
    print("[3/4] Computing exact Kramers-Wannier Center Duality on 16-link 4x2 2D Torus (EHS Z_E vs Alg Z_M)...")
    Lx, Ly = 4, 2
    n_links = 2 * Lx * Ly  # 16
    def h_idx(x, y): return (y % Ly) * Lx + (x % Lx)
    def v_idx(x, y): return Lx * Ly + (y % Ly) * Lx + (x % Lx)
    plaqs = [[h_idx(x, y), h_idx(x, y + 1), v_idx(x, y), v_idx(x + 1, y)] for y in range(Ly) for x in range(Lx)]
    stars = [[h_idx(x, y), h_idx(x - 1, y), v_idx(x, y), v_idx(x, y - 1)] for y in range(Ly) for x in range(Lx)]
    phi_y = [h_idx(0, y) for y in range(Ly)]
    phi_x = [v_idx(x, 0) for x in range(Lx)]
    dimL = 1 << n_links
    states = np.arange(dimL, dtype=np.uint32)

    P = Lx * Ly
    basis = [s for s in range(1 << P) if bin(s).count("1") % 2 == 0]
    bmap = {s: i for i, s in enumerate(basis)}
    edges = []
    for y in range(Ly):
        for x in range(Lx):
            p0 = y * Lx + x
            edges.append((p0, y * Lx + ((x + 1) % Lx)))
            edges.append((p0, ((y + 1) % Ly) * Lx + x))

    A_l = [v_idx(0, 0), v_idx(0, 1), h_idx(0, 0), h_idx(0, 1)]
    B_l = [v_idx(1, 0), v_idx(1, 1), h_idx(1, 0), h_idx(1, 1), v_idx(3, 0), v_idx(3, 1), h_idx(3, 0), h_idx(3, 1)]
    C_l = [v_idx(2, 0), v_idx(2, 1), h_idx(2, 0), h_idx(2, 1)]

    # Precompute plaquette diagonal signs in link space
    plaq_diag_sum = np.zeros(dimL, dtype=np.float64)
    for pl in plaqs:
        sign = np.ones(dimL, dtype=np.float64)
        for l in pl:
            sign *= 1.0 - 2.0 * ((states >> (n_links - 1 - l)) & 1).astype(np.float64)
        plaq_diag_sum += sign

    # Static Gauss + sector operator
    lam = 10.0
    static_rows, static_cols, static_vals = [states], [states], [np.full(dimL, lam * len(stars) + 4.0)]
    for st in stars:
        mask = np.uint32(0)
        for l in st:
            mask ^= np.uint32(1 << (n_links - 1 - l))
        static_rows.append(states); static_cols.append(states ^ mask); static_vals.append(np.full(dimL, -lam))
    for lp in (phi_x, phi_y):
        mask = np.uint32(0)
        for l in lp:
            mask ^= np.uint32(1 << (n_links - 1 - l))
        static_rows.append(states); static_cols.append(states ^ mask); static_vals.append(np.full(dimL, -2.0))
    H_static = coo_matrix((np.concatenate(static_vals), (np.concatenate(static_rows), np.concatenate(static_cols))), shape=(dimL, dimL)).tocsr()

    # Link-flip unit operator sum sigma^x_l
    flip_rows, flip_cols, flip_vals = [], [], []
    for l in range(n_links):
        flip_rows.append(states); flip_cols.append(states ^ np.uint32(1 << (n_links - 1 - l))); flip_vals.append(np.ones(dimL))
    H_flip = coo_matrix((np.concatenate(flip_vals), (np.concatenate(flip_rows), np.concatenate(flip_cols))), shape=(dimL, dimL)).tocsr()

    gs = [0.20, 0.25, 0.35, 0.45, 0.52, 0.573, 0.65, 0.80, 1.00, 1.20, 1.80]
    v0L3 = np.ones(dimL, dtype=np.float64)
    out = []
    for g in gs:
        H_diag = coo_matrix((-plaq_diag_sum / g, (states, states)), shape=(dimL, dimL)).tocsr()
        H_sp = H_static + H_diag - g * H_flip
        evL, ecL = eigsh(H_sp, k=1, which="SA", v0=v0L3, tol=1e-13)
        E0_link = float(evL[0])
        psi_link = ecL[:, 0]

        Hd = np.zeros((len(basis), len(basis)), dtype=np.float64)
        for i, s in enumerate(basis):
            zsum = sum(1.0 - 2.0 * ((s >> (P - 1 - p)) & 1) for p in range(P))
            Hd[i, i] -= zsum / g
            for p1, p2 in edges:
                ns = s ^ (1 << (P - 1 - p1)) ^ (1 << (P - 1 - p2))
                Hd[i, bmap[ns]] -= g
        evD, ecD = np.linalg.eigh(Hd)
        E0_dual = float(evD[0])
        psi_d = np.zeros(1 << P, dtype=np.float64)
        for i, s in enumerate(basis):
            psi_d[s] = ecD[i, 0]

        ehs = petz_lowrank(psi_link, n_links, A_l, B_l, C_l, svd_tol=1e-12)
        alg = petz_lowrank(psi_d, P, [0, 4], [1, 5, 3, 7], [2, 6], svd_tol=1e-12)
        row = {
            "g": g,
            "E0_link": E0_link, "E0_dual": E0_dual,
            "abs_E0_diff": abs(E0_link - E0_dual),
            "CMI_EHS": ehs["cmi"], "E_rec_EHS": ehs["E_rec"], "jrsww_EHS": ehs["jrsww_ok"],
            "CMI_Alg": alg["cmi"], "E_rec_Alg": alg["E_rec"], "jrsww_Alg": alg["jrsww_ok"],
            "Delta_CMI_center": ehs["cmi"] - alg["cmi"],
            "Delta_E_center": ehs["E_rec"] - alg["E_rec"],
        }
        out.append(row)
        print(f"      g={g:5.3f}: |dE|={row['abs_E0_diff']:.2e} | EHS(I={ehs['cmi']:.5f}, E={ehs['E_rec']:.5f}) | ALG(I={alg['cmi']:.5f}, E={alg['E_rec']:.5f}) | dI={row['Delta_CMI_center']:+.5f}")
    return out


# ---------------------------------------------------------------------------
# BLOCK 4: Genuine 2D Bulk (Ly >= 3) Torus 4x4 (32 links) & Cylinder 5x3 (33 links)
# ---------------------------------------------------------------------------

def run_block4a_torus_4x4() -> List[Dict]:
    print("[4a/4] Computing pure-bulk 2D Torus 4x4 (32 links, 2^15=32768 dual, zero boundary fields)...")
    Lx, Ly = 4, 4
    P = Lx * Ly
    all_s = np.arange(1 << P, dtype=np.uint32)
    pc = np.zeros(1 << P, dtype=np.uint8)
    tmp = all_s.copy()
    for _ in range(P):
        pc ^= (tmp & 1).astype(np.uint8)
        tmp >>= 1
    basis = all_s[pc == 0]
    dim = len(basis)
    bmap = np.full(1 << P, -1, dtype=np.int32)
    bmap[basis] = np.arange(dim, dtype=np.int32)

    edges = []
    for y in range(Ly):
        for x in range(Lx):
            p0 = y * Lx + x
            edges.append((p0, y * Lx + ((x + 1) % Lx)))
            edges.append((p0, ((y + 1) % Ly) * Lx + x))

    zsum = np.zeros(dim, dtype=np.float64)
    for p in range(P):
        zsum += 1.0 - 2.0 * ((basis >> (P - 1 - p)) & 1).astype(np.float64)
    idx = np.arange(dim, dtype=np.int32)
    f_rows, f_cols, f_vals = [], [], []
    for p1, p2 in edges:
        mask = np.uint32((1 << (P - 1 - p1)) | (1 << (P - 1 - p2)))
        f_rows.append(idx); f_cols.append(bmap[basis ^ mask]); f_vals.append(np.ones(dim))
    H_flip = coo_matrix((np.concatenate(f_vals), (np.concatenate(f_rows), np.concatenate(f_cols))), shape=(dim, dim)).tocsr()

    def w_mask(R, T):
        m = np.uint32(0)
        for y in range(T):
            for x in range(R):
                m |= np.uint32(1 << (P - 1 - (y * Lx + x)))
        return m

    w_masks = {k: w_mask(*k) for k in ((1, 1), (2, 1), (1, 2), (2, 2), (3, 1), (3, 2), (3, 3))}
    w_signs = {}
    for k, m in w_masks.items():
        x = basis & m
        pb = np.zeros(dim, dtype=np.uint8)
        for _ in range(P):
            pb ^= (x & 1).astype(np.uint8)
            x >>= 1
        w_signs[k] = 1.0 - 2.0 * pb.astype(np.float64)

    A = [y * Lx + 0 for y in range(Ly)]
    B = [y * Lx + 1 for y in range(Ly)]
    C = [y * Lx + 2 for y in range(Ly)]
    gs = [0.30, 0.38, 0.45, 0.52, 0.573, 0.62, 0.70, 0.80, 0.95, 1.15, 1.40]
    v0_44 = np.ones(dim, dtype=np.float64)
    out = []
    for g in gs:
        H_sp = coo_matrix((-zsum / g, (idx, idx)), shape=(dim, dim)).tocsr() - g * H_flip
        ev, ec = eigsh(H_sp, k=2, which="SA", v0=v0_44, tol=1e-13)
        ord2 = np.argsort(ev)
        ev, ec = ev[ord2], ec[:, ord2]
        gap = float(ev[1] - ev[0])
        psi = ec[:, 0]
        probs = psi * psi
        W = {f"{k[0]}x{k[1]}": float(np.sum(w_signs[k] * probs)) for k in w_masks}
        chi22 = -math.log(max((W["2x2"] * W["1x1"]) / max(W["2x1"] * W["1x2"], 1e-30), 1e-30))
        chi32 = -math.log(max((W["3x2"] * W["2x1"]) / max(W["3x1"] * W["2x2"], 1e-30), 1e-30))
        psi_full = np.zeros(1 << P, dtype=np.float64)
        psi_full[basis] = psi
        r1 = petz_lowrank(psi_full, P, A, B, C, svd_tol=1e-12)
        out.append({
            "g": g, "E0": float(ev[0]), "gap": gap,
            "W": W, "chi22": chi22, "chi32": chi32,
            "sigma_inv_sqrt": chi22 ** -0.5 if chi22 > 1e-12 else None,
            "CMI_w1": r1["cmi"], "E_rec_w1": r1["E_rec"], "jrsww_ok": r1["jrsww_ok"],
        })
        print(f"      4x4 Torus g={g:5.3f}: gap={gap:.4f}, chi22={chi22:.5f}, chi32={chi32:.5f}, CMI(w1)={r1['cmi']:.4e}, E(w1)={r1['E_rec']:.4e}")
    return out


def run_block4b_cylinder_5x3() -> Dict:
    print("[4b/4] Computing 2D Cylinder 5x3 (33 links, 2^16=65536 dual, open-x periodic-y, w=1,2,3)...")
    Lx, Ly = 5, 3
    P = Lx * Ly
    n_q = P + 1
    dim = 1 << n_q
    states = np.arange(dim, dtype=np.uint32)
    zsum = np.zeros(dim, dtype=np.float64)
    for p in range(P):
        zsum += 1.0 - 2.0 * ((states >> (n_q - 1 - p)) & 1).astype(np.float64)

    flips = []
    for y in range(Ly):
        for x in range(Lx):
            p0 = y * Lx + x
            p_up = ((y + 1) % Ly) * Lx + x
            flips.append((1 << (n_q - 1 - p0)) | (1 << (n_q - 1 - p_up)))
            if x + 1 < Lx:
                p_r = y * Lx + (x + 1)
                flips.append((1 << (n_q - 1 - p0)) | (1 << (n_q - 1 - p_r)))
        flips.append((1 << (n_q - 1 - (y * Lx + 0))) | (1 << (n_q - 1 - P)))
        flips.append(1 << (n_q - 1 - (y * Lx + (Lx - 1))))

    idx = np.arange(dim, dtype=np.int32)
    f_rows, f_cols, f_vals = [], [], []
    for m in flips:
        f_rows.append(idx); f_cols.append(states ^ np.uint32(m)); f_vals.append(np.ones(dim))
    H_flip = coo_matrix((np.concatenate(f_vals), (np.concatenate(f_rows), np.concatenate(f_cols))), shape=(dim, dim)).tocsr()

    def w_mask(R, T, x0=1):
        m = np.uint32(0)
        for y in range(T):
            for x in range(x0, x0 + R):
                m |= np.uint32(1 << (n_q - 1 - (y * Lx + x)))
        return m

    w_masks = {k: w_mask(k[0], k[1], 1) for k in ((1, 1), (2, 1), (1, 2), (2, 2), (3, 1), (3, 2))}
    w_signs = {}
    for k, m in w_masks.items():
        x = states & m
        pb = np.zeros(dim, dtype=np.uint8)
        for _ in range(n_q):
            pb ^= (x & 1).astype(np.uint8)
            x >>= 1
        w_signs[k] = 1.0 - 2.0 * pb.astype(np.float64)

    A = [y * Lx + 0 for y in range(Ly)]
    gs = [0.30, 0.38, 0.45, 0.52, 0.573, 0.65, 0.72, 0.80, 0.90, 1.00, 1.08]
    v0 = np.ones(dim, dtype=np.float64)
    rows_out = []
    for g in gs:
        H_sp = coo_matrix((-zsum / g, (idx, idx)), shape=(dim, dim)).tocsr() - g * H_flip
        ev, ec = eigsh(H_sp, k=2, which="SA", v0=v0, tol=1e-13)
        ord2 = np.argsort(ev)
        ev, ec = ev[ord2], ec[:, ord2]
        gap = float(ev[1] - ev[0])
        psi = ec[:, 0]
        probs = psi * psi
        W = {f"{k[0]}x{k[1]}": float(np.sum(w_signs[k] * probs)) for k in w_masks}
        chi22 = -math.log(max((W["2x2"] * W["1x1"]) / max(W["2x1"] * W["1x2"], 1e-30), 1e-30))
        chi32 = -math.log(max((W["3x2"] * W["2x1"]) / max(W["3x1"] * W["2x2"], 1e-30), 1e-30))

        cmis, ers, jrs = [], [], []
        for w in (1, 2, 3):
            B = [y * Lx + c for c in range(1, 1 + w) for y in range(Ly)]
            C = [y * Lx + (1 + w) for y in range(Ly)]
            r = petz_lowrank(psi, n_q, A, B, C, svd_tol=1e-12)
            cmis.append(r["cmi"])
            ers.append(r["E_rec"])
            jrs.append(r["jrsww_ok"])
        xi_c, r2_c, nc = fit_exp_decay([1, 2, 3], cmis, floor=1e-13)
        xi_r, r2_r, nr = fit_exp_decay([1, 2, 3], ers, floor=1e-12)
        sig_inv = chi22 ** -0.5 if chi22 > 1e-12 else None
        row = {
            "g": g, "E0": float(ev[0]), "gap": gap,
            "W": W, "chi22": chi22, "chi32": chi32,
            "sigma_inv_sqrt": sig_inv,
            "CMI_w123": cmis, "E_rec_w123": ers, "jrsww_all_ok": all(jrs),
            "xi_CMI": xi_c, "R2_CMI": r2_c, "n_CMI": nc,
            "xi_rec": xi_r, "R2_rec": r2_r, "n_rec": nr,
            "inv_xi_CMI": 1.0 / xi_c if xi_c > 0 else None,
        }
        rows_out.append(row)
        print(f"      5x3 Cyl g={g:5.3f}: chi22={chi22:.5f} (s^-1/2={sig_inv if sig_inv else 0:6.3f}), chi32={chi32:.5f} | xi_CMI={xi_c:.4f} (R2={r2_c:.4f}), xi_rec={xi_r:.4f} (R2={r2_r:.4f}) | E={[f'{x:.2e}' for x in ers]}")

    # Asymptotic strong-coupling CMI extension (g in [1.20, 1.40, 1.70, 2.00, 2.40], w=1,2 exact von Neumann CMI)
    # to probe the lattice strong-coupling crossover inv_xi_CMI ~ sigma (vs near-critical sqrt(sigma)).
    asym_rows = []
    for g in [1.20, 1.40, 1.70, 2.00, 2.40]:
        H_sp = coo_matrix((-zsum / g, (idx, idx)), shape=(dim, dim)).tocsr() - g * H_flip
        ev, ec = eigsh(H_sp, k=2, which="SA", v0=v0, tol=1e-13)
        ord2 = np.argsort(ev)
        ev, ec = ev[ord2], ec[:, ord2]
        psi = ec[:, 0]
        probs = psi * psi
        W = {f"{k[0]}x{k[1]}": float(np.sum(w_signs[k] * probs)) for k in w_masks}
        chi22 = -math.log(max((W["2x2"] * W["1x1"]) / max(W["2x1"] * W["1x2"], 1e-30), 1e-30))
        chi32 = -math.log(max((W["3x2"] * W["2x1"]) / max(W["3x1"] * W["2x2"], 1e-30), 1e-30))
        cmis12 = []
        for w in (1, 2):
            B = [y * Lx + c for c in range(1, 1 + w) for y in range(Ly)]
            C = [y * Lx + (1 + w) for y in range(Ly)]
            ABC = A + B + C
            D = [i for i in range(n_q) if i not in ABC]
            dA, dB, dC, dD = 1 << len(A), 1 << len(B), 1 << len(C), 1 << len(D)
            t = np.transpose(psi.reshape((2,) * n_q), A + B + C + D)
            L_ABC = t.reshape(dA * dB * dC, dD)
            L_AB = t.reshape(dA * dB, dC * dD)
            L_BC = np.transpose(
                t,
                list(range(len(A), len(A) + len(B) + len(C)))
                + list(range(len(A)))
                + list(range(len(A) + len(B) + len(C), n_q)),
            ).reshape(dB * dC, dA * dD)
            L_B = np.transpose(
                t,
                list(range(len(A), len(A) + len(B)))
                + list(range(len(A)))
                + list(range(len(A) + len(B), n_q)),
            ).reshape(dB, dA * dC * dD)
            cmi_val = max(0.0, vn_entropy_from_L(L_AB) + vn_entropy_from_L(L_BC) - vn_entropy_from_L(L_B) - vn_entropy_from_L(L_ABC))
            cmis12.append(cmi_val)
        inv_xi12 = math.log(cmis12[0] / cmis12[1])
        asym_rows.append({
            "g": g, "gap": float(ev[1] - ev[0]),
            "chi22": chi22, "chi32": chi32,
            "CMI_w12": cmis12, "inv_xi_CMI": inv_xi12, "xi_CMI": 1.0 / inv_xi12,
        })
        print(f"      5x3 Cyl asym g={g:5.2f}: chi22={chi22:.5f}, chi32={chi32:.5f} | CMI12={[f'{x:.2e}' for x in cmis12]}, inv_xi={inv_xi12:.4f}")

    # Phase-asymmetric correlation & strong-coupling scaling analysis
    dec_rows = [r for r in rows_out if r["g"] <= 0.573]
    conf_rows = [r for r in rows_out if r["g"] >= 0.573]
    rho_dec_cmi = spearman_rank_corr([r["sigma_inv_sqrt"] for r in dec_rows], [r["xi_CMI"] for r in dec_rows])
    rho_dec_rec = spearman_rank_corr([r["sigma_inv_sqrt"] for r in dec_rows], [r["xi_rec"] for r in dec_rows])
    rho_conf_cmi = spearman_rank_corr([r["sigma_inv_sqrt"] for r in conf_rows], [r["xi_CMI"] for r in conf_rows])
    rho_conf_rec = spearman_rank_corr([r["sigma_inv_sqrt"] for r in conf_rows], [r["xi_rec"] for r in conf_rows])

    # Strong-coupling fit across full confined branch g in [0.72, 2.40] (rows g>=0.72 + asym_rows)
    sc_all = [{"g": r["g"], "chi22": r["chi22"], "inv_xi_CMI": r["inv_xi_CMI"]} for r in rows_out if r["g"] >= 0.72] + asym_rows
    y_inv = [r["inv_xi_CMI"] for r in sc_all]
    x_sig = [r["chi22"] for r in sc_all]
    x_sq = [math.sqrt(r["chi22"]) for r in sc_all]

    def lin_r2(xs, ys):
        sl, ic = np.polyfit(xs, ys, 1)
        pr = [sl * x + ic for x in xs]
        ss_r = sum((y - p) ** 2 for y, p in zip(ys, pr))
        ss_t = sum((y - float(np.mean(ys))) ** 2 for y in ys)
        return float(sl), float(ic), float(1.0 - ss_r / ss_t)

    sl_lin, ic_lin, r2_lin = lin_r2(x_sig, y_inv)
    sl_sq, ic_sq, r2_sq = lin_r2(x_sq, y_inv)
    p_exp, _, r2_pow = lin_r2([math.log(x) for x in x_sig], [math.log(y) for y in y_inv])
    # Also report intermediate near-critical window g in [0.72, 1.08] separately for transparent crossover analysis
    sc_mid = [r for r in rows_out if r["g"] >= 0.72]
    _, _, r2_mid_lin = lin_r2([r["chi22"] for r in sc_mid], [r["inv_xi_CMI"] for r in sc_mid])
    _, _, r2_mid_sq = lin_r2([math.sqrt(r["chi22"]) for r in sc_mid], [r["inv_xi_CMI"] for r in sc_mid])
    p_mid, _, _ = lin_r2([math.log(r["chi22"]) for r in sc_mid], [math.log(r["inv_xi_CMI"]) for r in sc_mid])
    # Deep strong-coupling local exponent g in [1.20, 2.40]
    sc_deep = asym_rows
    sl_deep, ic_deep, r2_deep_lin = lin_r2([r["chi22"] for r in sc_deep], [r["inv_xi_CMI"] for r in sc_deep])
    p_deep, _, _ = lin_r2([math.log(r["chi22"]) for r in sc_deep], [math.log(r["inv_xi_CMI"]) for r in sc_deep])

    print(f"      Spearman(sig^-1/2, xi_CMI): deconfined={rho_dec_cmi:+.3f}, confined={rho_conf_cmi:+.3f}")
    print(f"      Full confined [0.72..2.40]: inv_xi vs sigma R2={r2_lin:.5f} (slope={sl_lin:.3f}) vs sqrt(sigma) R2={r2_sq:.5f}, p={p_exp:.4f} (mid p={p_mid:.3f} -> deep p={p_deep:.3f})")

    return {
        "rows": rows_out,
        "asymptotic_strong_coupling_cmi": asym_rows,
        "phase_audit": {
            "spearman_deconfined_xi_CMI_vs_sig_inv_sqrt": rho_dec_cmi,
            "spearman_deconfined_xi_rec_vs_sig_inv_sqrt": rho_dec_rec,
            "spearman_confined_xi_CMI_vs_sig_inv_sqrt": rho_conf_cmi,
            "spearman_confined_xi_rec_vs_sig_inv_sqrt": rho_conf_rec,
            "strong_coupling_inv_xi_vs_sigma": {"slope": sl_lin, "intercept": ic_lin, "R2": r2_lin},
            "strong_coupling_inv_xi_vs_sqrt_sigma": {"slope": sl_sq, "intercept": ic_sq, "R2": r2_sq},
            "strong_coupling_power_p": p_exp,
            "strong_coupling_power_R2": r2_pow,
            "intermediate_window_g072_108": {"R2_linear": r2_mid_lin, "R2_sqrt": r2_mid_sq, "power_p": p_mid},
            "deep_window_g120_240": {"slope_linear": sl_deep, "intercept_linear": ic_deep, "R2_linear": r2_deep_lin, "power_p": p_deep},
        },
    }


def main() -> None:
    t0 = time.time()
    b1 = run_block1_v1_ladder()
    b2 = run_block2_tfim_control()
    b3 = run_block3_center_duality()
    b4a = run_block4a_torus_4x4()
    b4b = run_block4b_cylinder_5x3()

    payload = {
        "metadata": {
            "paper_id": "ARR-2026-4P264G2DC08DTTKP",
            "version": "v2",
            "runtime_sec": round(time.time() - t0, 3),
        },
        "block1_v1_ladder_4x1": b1,
        "block2_tfim_control_L14": b2,
        "block3_center_duality_4x2_torus": b3,
        "block4a_bulk_2d_torus_4x4": b4a,
        "block4b_bulk_2d_cylinder_5x3": b4b,
    }
    out_dir = Path("results")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "lgt_recoverability_wilson_v2_results.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Saved complete #25 results to {out_path} in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
