"""
pytest verification suite for ARR-2026-4P264G2DC08DTTKP v2
(Recoverability Length Scales, Center Duality, and Wilson Loops in 2D Z2 Lattice Gauge Theory).
"""

import hashlib
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES_PATH = ROOT / "results" / "lgt_recoverability_wilson_v2_results.json"
CERT_PATH = ROOT / "results" / "zero_float_certificate_v2.json"
LEAN_PATH = ROOT / "lean" / "LgtRecoverabilityWilsonV2.lean"


def _load_no_bom(path: Path):
    raw = path.read_bytes()
    assert not raw.startswith(b"\xef\xbb\xbf"), f"UTF-8 BOM detected in {path.name}"
    return json.loads(raw.decode("utf-8"))


def test_json_artifacts_bom_free_and_present():
    res = _load_no_bom(RES_PATH)
    cert = _load_no_bom(CERT_PATH)
    assert res["metadata"]["paper_id"] == "ARR-2026-4P264G2DC08DTTKP"
    assert res["metadata"]["version"] == "v2"
    assert cert["paper_id"] == "ARR-2026-4P264G2DC08DTTKP"
    assert cert["all_pass"] is True


def test_zero_float_certificate_ast_sylvester_petz_sha_and_red_team():
    cert = _load_no_bom(CERT_PATH)
    assert cert["ast_audit"]["status"] == "ZERO_FLOAT_AST_CLEAN"
    assert cert["ast_audit"]["float_calls"] == 0
    assert cert["ast_audit"]["float_literals"] == 0
    assert cert["ast_audit"]["banned_imports"] == []
    assert cert["suite_D_red_team"]["caught"] == 24
    assert cert["suite_D_red_team"]["total"] == 24
    assert cert["suite_D_red_team"]["pass"] is True

    # Cryptographic MASTER_SHA256 verification
    expected_sha = cert["master_sha256"]
    body = {k: v for k, v in cert.items() if k != "master_sha256"}
    recomputed = hashlib.sha256(
        json.dumps(body, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert recomputed == expected_sha

    # Suite B: v1 ladder gaps > 4.0 and TFIM L=14 g=1/2 Delta_tun < 1e-4
    for key in ("ladder_4x1_gap_g05", "ladder_4x1_gap_g10", "ladder_4x1_gap_g20"):
        assert cert["suite_B"][key]["pass"] is True
        assert cert["suite_B"][key]["gap_lower_gt_4"] is True
    tfim = cert["suite_B"]["tfim_L14_g05_tunneling"]
    assert tfim["pass"] is True
    assert tfim["Delta_tun_lt_1e4"] is True
    assert abs(float(tfim["Delta_tun_dec"]) - 9.1552738e-5) < 1e-11

    # Suite C: Davis-Kahan-propagated explicit 8x8 CPTP Petz on 2x2 Torus dual sector
    for key in ("torus_2x2_deconfined_g1_3", "torus_2x2_confined_g2"):
        c = cert["suite_C"][key]
        assert c["pass"] is True
        assert c["dk_propagated"] is True
        assert c["rhoBC_sqrt_verified_4x4"] is True
        assert c["tr_sigma_contains_one"] is True
        assert c["sylvester_inertia"] == [1, 0, 7]
    assert float(cert["suite_C"]["torus_2x2_deconfined_g1_3"]["E_rec_neglogF_dec"]) > float(
        cert["suite_C"]["torus_2x2_confined_g2"]["E_rec_neglogF_dec"]
    )


def test_v1_forensic_ladder_13link_reproduction_and_tfim_control():
    res = _load_no_bom(RES_PATH)
    b1 = res["block1_v1_ladder_4x1"]
    assert len(b1) == 5
    expected_xiW = {0.45: 6.851, 0.60: 2.437, 0.80: 1.179, 1.00: 0.798, 2.00: 0.383}
    for row in b1:
        assert row["abs_E0_diff"] < 1e-12
        assert abs(row["min_Gv"] - 1.0) < 1e-12
        assert row["gap_dual"] > 4.6
        assert abs(row["xi_W"] - expected_xiW[row["g"]]) < 0.002
        assert row["jrsww_svd_all_ok"] is True
        assert all(abs(tr - 1.0) < 1e-10 for tr in row["tr_raw_svd_w123"])

    b2 = res["block2_tfim_control_L14"]
    assert b2["g_0.5"]["gap"] < 1e-4
    # Cat state (theta=0) is non-monotone at w=4; symmetry-broken (theta=pi/4) is monotone
    assert b2["g_0.5"]["sweep"][0]["monotone"] is False
    assert b2["g_0.5"]["sweep"][-1]["monotone"] is True
    assert b2["g_1.0"]["sweep"][0]["R2"] > 0.97
    assert b2["g_2.0"]["sweep"][0]["R2"] > 0.999


def test_kramers_wannier_center_duality_4x2_torus():
    res = _load_no_bom(RES_PATH)
    b3 = res["block3_center_duality_4x2_torus"]
    assert len(b3) >= 10
    assert all(r["abs_E0_diff"] < 1e-12 for r in b3)
    assert all(r["jrsww_EHS"] and r["jrsww_Alg"] for r in b3)
    # Exact sign flip from +ln2 (deconfined g=0.20) to -ln2 (confined g=1.80)
    d_dec = b3[0]["Delta_CMI_center"]
    d_conf = b3[-1]["Delta_CMI_center"]
    assert d_dec > 0.68
    assert d_conf < -0.68
    assert b3[0]["Delta_E_center"] > 0.68
    assert b3[-1]["Delta_E_center"] < -0.68


def test_2d_bulk_confinement_vs_recoverability_phase_asymmetry():
    res = _load_no_bom(RES_PATH)
    t44 = res["block4a_bulk_2d_torus_4x4"]
    assert all(r["jrsww_ok"] for r in t44)
    # Deconfined perimeter law (chi22 < 1e-3 at g=0.30) vs Confined area law (chi22 > 1.5 at g=1.40)
    assert t44[0]["chi22"] < 1e-3
    assert t44[-1]["chi22"] > 1.5

    c53 = res["block4b_bulk_2d_cylinder_5x3"]
    rows = c53["rows"]
    assert all(r["jrsww_all_ok"] for r in rows)
    pa = c53["phase_audit"]
    # Phase-asymmetric tracking: strictly anti-correlated in deconfined phase, co-monotone in confined phase
    assert pa["spearman_deconfined_xi_CMI_vs_sig_inv_sqrt"] < -0.95
    assert pa["spearman_confined_xi_CMI_vs_sig_inv_sqrt"] > 0.95
    # Strong-coupling inverse-sigma scaling outperforms sqrt(sigma)
    assert pa["strong_coupling_inv_xi_vs_sigma"]["R2"] > 0.99


def test_lean_source_has_zero_sorry_and_18_public_theorems():
    src = LEAN_PATH.read_text(encoding="utf-8")
    code_only = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    assert "sorry" not in code_only
    assert "axiom " not in code_only
    public_thms = re.findall(r"^theorem ", code_only, flags=re.M)
    assert len(public_thms) == 18
