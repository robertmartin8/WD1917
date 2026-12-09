#!/usr/bin/env python3
"""Reproduce Table 1, Table A1 (both fixed and free pseudocolour), and the
distant / high-proper-motion control summaries of
'An Astrometric Anomaly in WD 1917+386: Companion Constraints and Calibration Tests'.
"""
from pathlib import Path
import numpy as np
from scipy import optimize, stats

REPO = Path(__file__).resolve().parent.parent
DATA_DIR = REPO / "data"
SCALE = 1.28
T_REF = 2739.375
T_REFOCUS = 2018.921


def wls_fit(X, y, err):
    Xw = X / err[:, None]
    beta, *_ = np.linalg.lstsq(Xw, y / err, rcond=None)
    res = y - X @ beta
    chi2 = float(np.sum((res / err) ** 2))
    cov = np.linalg.pinv(Xw.T @ Xw)
    return chi2, beta, cov


def neg2lnl_jitter(X, y, err):
    e2 = err ** 2
    c0, _, _ = wls_fit(X, y, err)
    val0 = float(np.sum(np.log(e2)) + c0)

    def obj(log_j):
        s2 = e2 + np.exp(2.0 * log_j)
        s = np.sqrt(s2)
        Xw = X / s[:, None]
        b, *_ = np.linalg.lstsq(Xw, y / s, rcond=None)
        r = y - X @ b
        return float(np.sum(np.log(s2) + (r ** 2) / s2))

    res = optimize.minimize_scalar(obj, bounds=(-14.0, -0.5), method="bounded")
    return min(val0, float(res.fun))


def p_to_z(p):
    return float(stats.norm.isf(max(p, 1e-300) / 2.0))


def eval_pair(X0, X1, y, err):
    n = len(y)
    c0, _, _ = wls_fit(X0, y, err)
    c1, _, _ = wls_fit(X1, y, err)
    dc2 = c0 - c1
    dof = n - X1.shape[1]
    z128 = p_to_z(float(stats.chi2.sf(dc2 / (SCALE ** 2), 2)))
    F = (dc2 / 2.0) / (c1 / dof)
    zF = p_to_z(float(stats.f.sf(F, 2, dof)))
    dbic = (neg2lnl_jitter(X0, y, err) - neg2lnl_jitter(X1, y, err)) - 2.0 * np.log(n)
    return dc2, z128, zF, dbic


def main():
    d = np.genfromtxt(DATA_DIR / "wd1917_transits.csv", names=True, delimiter=",")
    dt = (d["t_day"] - T_REF) / 365.25
    yr = 2017.5 + dt
    psi = d["psi"]
    scan = np.column_stack((np.sin(psi), np.cos(psi)))
    pf, w, err, cf = d["pf"], d["w"], d["e"], d["colour_factor_al"]
    w_sub = w - d["field_mas"]
    err_sub = np.hypot(err, d["field_error_mas"])

    X5 = np.column_stack((scan, dt[:, None] * scan, pf))
    ACC = 0.5 * (dt[:, None] ** 2) * scan
    X7 = np.column_stack((X5, ACC))
    H35 = np.column_stack((np.cos(3 * psi), np.sin(3 * psi), np.cos(5 * psi), np.sin(5 * psi)))
    H35d = np.column_stack((H35, dt[:, None] * H35))
    m_dec = (yr >= T_REFOCUS).astype(float)
    S_dec = m_dec[:, None] * scan
    H_split = np.column_stack(((1.0 - m_dec)[:, None] * H35, m_dec[:, None] * H35))
    m_early = yr <= 2019.0

    # Table 1
    print("=== TABLE 1 (Main Acceleration Tests) ===")
    print(f"{'Fit':<26s} {'N':>3s} {'Δχ²':>6s} {'z_1.28':>7s} {'z_F':>6s} {'ΔBIC':>6s}")
    print("-" * 59)
    for name, X0, X1, yv, ev in [
        ("Ordinary", X5, X7, w, err),
        ("Field correction", X5, X7, w_sub, err_sub),
        ("Through 2019.0", X5[m_early], X7[m_early], w[m_early], err[m_early]),
        ("Drifting H + refocus step", np.column_stack((X5, H35d, S_dec)), np.column_stack((X7, H35d, S_dec)), w, err),
    ]:
        dc2, z128, zF, dbic = eval_pair(X0, X1, yv, ev)
        print(f"{name:<26s} {len(yv):3d} {dc2:6.1f} {z128:7.2f} {zF:6.2f} {dbic:6.1f}")

    # Table A1 (Fixed vs Free Pseudocolour)
    print("\n=== TABLE A1 (Fixed vs. Free Pseudocolour, N=90) ===")
    print(f"{'Nuisance terms':<26s} {'Δχ² fix':>8s} {'Δχ² free':>9s} {'ΔBIC fix':>9s} {'ΔBIC free':>10s}")
    print("-" * 66)
    for name, blk in [
        ("Ordinary", None),
        ("Static H", H35),
        ("Drifting H", H35d),
        ("December step", S_dec),
        ("Split H", H_split),
        ("Split H + December step", np.column_stack((H_split, S_dec))),
        ("Drifting H + December step", np.column_stack((H35d, S_dec))),
    ]:
        X0f = X5 if blk is None else np.column_stack((X5, blk))
        X1f = X7 if blk is None else np.column_stack((X7, blk))
        r_fix = eval_pair(X0f, X1f, w, err)
        r_col = eval_pair(np.column_stack((X0f, cf)), np.column_stack((X1f, cf)), w, err)
        print(f"{name:<26s} {r_fix[0]:8.1f} {r_col[0]:9.1f} {r_fix[3]:9.1f} {r_col[3]:10.1f}")
    # Chromaticity jump at refocus
    r_cj = eval_pair(np.column_stack((X5, cf, cf * m_dec)), np.column_stack((X7, cf, cf * m_dec)), w, err)
    print(f"{'Chromaticity jump at ref.':<26s} {r_cj[0]:8.1f}")

    # Control samples
    print("\n=== CONTROL SAMPLE SUMMARIES ===")
    ctrl = np.genfromtxt(DATA_DIR / "unfiltered_distant_controls.csv", names=True, delimiter=",", dtype=None, encoding="utf-8")
    qm = (ctrl["ruwe"] < 1.25) & (ctrl["red7"] < 1.8)
    print(f"Distant parent sample: N = {len(ctrl)} (high_lat = {(ctrl['sample']=='high_lat').sum()}, matched_lat = {(ctrl['sample']=='matched_lat').sum()})")
    print(f"Quality-matched point-like subset (RUWE<1.25, red7<1.8): N = {qm.sum()}")
    for th in (40, 60, 80, 90):
        late = qm & (ctrl["dc2_full"] >= th) & (ctrl["late_frac"] >= 0.90) & (ctrl["dc2_early"] <= 10.0)
        comp = late & (ctrl["c7_minus_decstep"] >= -15.0)
        print(f"  Δχ² >= {th:2d}: {late.sum()}/{qm.sum()} late-concentrated | {comp.sum()}/{qm.sum()} + χ²_step <= χ²_7 + 15")
    cad_qm = qm & (ctrl["N"] >= 80)
    cad_ruwe = (ctrl["ruwe"] < 1.25) & (ctrl["N"] >= 80)
    h_cad = cad_qm & (ctrl["step_mas"] >= 0.22) & (ctrl["dc2_decstep"] >= 40) & (ctrl["c7_minus_decstep"] >= -15.0)
    h_cad_nr = cad_ruwe & (ctrl["step_mas"] >= 0.22) & (ctrl["dc2_decstep"] >= 60) & (ctrl["c7_minus_decstep"] >= -15.0) & (ctrl["dc2_early"] <= 10.0)
    print(f"Cadence-matched (N>=80): quality-matched {h_cad.sum()}/{cad_qm.sum()} (step>=0.22, Δχ²_step>=40) | RUWE<1.25 only {h_cad_nr.sum()}/{cad_ruwe.sum()} (Δχ²_step>=60, early<=10)")

    pm = np.genfromtxt(DATA_DIR / "high_pm_controls.csv", names=True, delimiter=",", dtype=None, encoding="utf-8")
    pm_ruwe = pm["ruwe"] < 1.25
    pm_qm = pm_ruwe & (pm["red7"] < 1.8)
    hit_r = pm_ruwe & (pm["dc2_full"] >= 60) & (pm["late_frac"] >= 0.90) & (pm["dc2_early"] <= 10.0)
    hit_q = pm_qm & (pm["dc2_full"] >= 60) & (pm["late_frac"] >= 0.90) & (pm["dc2_early"] <= 10.0)
    print(f"High-PM sample (μ>=100 mas/yr, G=13.8-15.2): N = {len(pm)} | RUWE<1.25: {hit_r.sum()}/{pm_ruwe.sum()} | quality-matched: {hit_q.sum()}/{pm_qm.sum()}")


if __name__ == "__main__":
    main()
