#!/usr/bin/env python3
"""Standalone verification script for MAJIPOOR Batch 2:
Three active PC TOIs (TOI-1818.01, TOI-6285.01, TOI-6117.01) dynamically
characterized via Gaia DR4 SB1 orbits with full 6x6 orbital covariance
propagation and control-only conjunction-phase calibration.

Requirements: Python 3.10+, numpy (standard library for TAP queries).
Usage:
    python3 findings/code/majipoor-dr4-sb1-three-brown-dwarf-tois/reproduce.py
"""

from __future__ import annotations

import json
import math
import urllib.parse
import urllib.request

import numpy as np

JD_REF_DR4 = 2457936.875  # Gaia DR4 ref_epoch = J2017.5 (TCB)
G_SI = 6.67430e-11
M_SUN_KG = 1.98847e30
M_JUP_KG = 1.89813e27
R_SUN_M = 6.957e8
R_JUP_M = 7.1492e7

PARAM_NAMES = [
    "period",
    "center_of_mass_velocity",
    "semi_amplitude_primary",
    "eccentricity",
    "arg_periastron",
    "t_periastron",
]

CONTROLS = [
    {"name": "KELT-1 b", "tic": 432549364, "source_id": 2881784280929695360},
    {"name": "TOI-2336.01", "tic": 88902249, "source_id": 6206457922905803392},
    {"name": "TOI-2360.01", "tic": 31656385, "source_id": 4671762272913404160},
]

CANDIDATES = [
    {
        "name": "TOI-1818.01",
        "tic": 330799746,
        "source_id": 1516635729123165184,
        "depth_ppm": 3125.1,
        "depth_err_ppm": 85.8,
        "p_tess_refined": None,
    },
    {
        "name": "TOI-6285.01",
        "tic": 308778563,
        "source_id": 407026701955865344,
        "depth_ppm": 2826.2,
        "depth_err_ppm": 88.2,
        "p_tess_refined": None,
    },
    {
        "name": "TOI-6117.01",
        "tic": 436508469,
        "source_id": 2838654459861938944,
        "depth_ppm": 4926.0,
        "depth_err_ppm": 149.0,
        "p_tess_refined": 9.863504,  # S56 -> S83 refined period (-4.92 h over 73 cycles)
    },
]


def gaia_tap(adql: str) -> list[dict]:
    data = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}
    ).encode("utf-8")
    req = urllib.request.Request(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        data=data,
        headers={"User-Agent": "MAJIPOOR-reproduce/1.0"},
    )
    with urllib.request.urlopen(req, timeout=45) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    cols = [m["name"] for m in payload["metadata"]]
    return [dict(zip(cols, row)) for row in payload["data"]]


def nea_tap(adql: str) -> list[dict]:
    url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode(
        {"query": adql, "format": "json"}
    )
    req = urllib.request.Request(url, headers={"User-Agent": "MAJIPOOR-reproduce/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        return json.loads(resp.read().decode("utf-8"))


def unpack_corr_6x6(corr_vec: list[float]) -> np.ndarray:
    """Unpack 15-element column-major upper triangle into 6x6 correlation matrix."""
    mat = np.eye(6, dtype=float)
    idx = 0
    for col in range(1, 6):
        for row in range(col):
            val = float(corr_vec[idx])
            mat[row, col] = val
            mat[col, row] = val
            idx += 1
    return mat


def true_to_mean_anomaly(nu: np.ndarray | float, e: np.ndarray | float) -> np.ndarray | float:
    e_anom = 2.0 * np.arctan2(
        np.sqrt(np.maximum(1.0 - e, 1e-12)) * np.sin(nu / 2.0),
        np.sqrt(1.0 + e) * np.cos(nu / 2.0),
    )
    return (e_anom - e * np.sin(e_anom)) % (2.0 * np.pi)


def solve_m2_mjup(m1_msun: np.ndarray, p_days: np.ndarray, k1_kms: np.ndarray, e: np.ndarray) -> np.ndarray:
    fm_kg = ((p_days * 86400.0) * ((k1_kms * 1000.0) ** 3) * ((1.0 - e**2) ** 1.5)) / (2.0 * math.pi * G_SI)
    m1_kg = m1_msun * M_SUN_KG
    m2 = (fm_kg * (m1_kg**2)) ** (1.0 / 3.0)
    for _ in range(8):
        m2 = (fm_kg * ((m1_kg + m2) ** 2)) ** (1.0 / 3.0)
    return m2 / M_JUP_KG


def evaluate_system(
    target: dict,
    dr4: dict,
    ap: dict,
    toi: dict,
    nu_offset: float,
    n_mc: int = 50_000,
) -> dict:
    rng = np.random.default_rng(42 + (target["tic"] % 1000))
    means = np.array([float(dr4[p]) for p in PARAM_NAMES], dtype=float)
    errs = np.array([float(dr4[f"{p}_error"]) for p in PARAM_NAMES], dtype=float)
    corr = unpack_corr_6x6(dr4["correlations"])
    eigvals, eigvecs = np.linalg.eigh(corr)
    corr_psd = (eigvecs * np.maximum(eigvals, 1e-9)) @ eigvecs.T
    d = np.sqrt(np.diag(corr_psd))
    cov = np.outer(errs, errs) * (corr_psd / np.outer(d, d))
    samples = rng.multivariate_normal(means, cov, size=n_mc)

    p_tess = float(target.get("p_tess_refined") or toi["pl_orbper"])
    t0_jd = float(toi["pl_tranmid"])

    p_s = samples[:, 0]
    k1_s = np.clip(samples[:, 2], 0.05, 200.0)
    e_s = np.clip(samples[:, 3], 0.0, 0.85)
    w_s = np.radians(samples[:, 4])
    tp_s = samples[:, 5]

    m_tr_s = true_to_mean_anomaly(nu_offset - w_s, e_s)
    t_conj_s = JD_REF_DR4 + tp_s + (m_tr_s / (2.0 * math.pi)) * p_s
    m_tr_nom = float(true_to_mean_anomaly(nu_offset - math.radians(float(dr4["arg_periastron"])), float(dr4["eccentricity"])))
    t_conj_nom = JD_REF_DR4 + float(dr4["t_periastron"]) + (m_tr_nom / (2.0 * math.pi)) * float(dr4["period"])

    dphi_nom = float(((t0_jd - t_conj_nom) / p_tess + 0.5) % 1.0 - 0.5)
    dphi_s = ((t0_jd - t_conj_s) / p_tess + 0.5) % 1.0 - 0.5
    dphi_err = float(np.std(((dphi_s - dphi_nom + 0.5) % 1.0) - 0.5))

    m_star = float(ap["mass_flame"])
    m_star_e = math.hypot(0.5 * (float(ap["mass_flame_upper"]) - float(ap["mass_flame_lower"])), 0.05 * m_star)
    r_star = float(ap["radius_flame"])
    r_star_e = math.hypot(0.5 * (float(ap["radius_flame_upper"]) - float(ap["radius_flame_lower"])), 0.03 * r_star)

    m1_s = np.clip(rng.normal(m_star, m_star_e, n_mc), 0.3, 5.0)
    r1_s = np.clip(rng.normal(r_star, r_star_e, n_mc), 0.3, 10.0)
    m2_sini = solve_m2_mjup(m1_s, np.full(n_mc, p_tess), k1_s, e_s)
    q16, q50, q84 = np.percentile(m2_sini, [16, 50, 84])

    out = {
        "name": target["name"],
        "r_w_tp": float(corr[4, 5]),
        "dphi": dphi_nom,
        "dphi_err": dphi_err,
        "dphi_sig": abs(dphi_nom) / dphi_err,
        "m2_med": float(q50),
        "m2_lo": float(q50 - q16),
        "m2_hi": float(q84 - q50),
    }
    if target.get("depth_ppm"):
        dep_s = np.clip(rng.normal(target["depth_ppm"], target["depth_err_ppm"], n_mc), 50.0, 2e5) * 1e-6
        r2_s = np.sqrt(dep_s) * r1_s * (R_SUN_M / R_JUP_M)
        rq16, rq50, rq84 = np.percentile(r2_s, [16, 50, 84])
        vol_cm3 = (4.0 / 3.0) * math.pi * ((r2_s * R_JUP_M * 100.0) ** 3)
        rho_s = (m2_sini * M_JUP_KG * 1000.0) / vol_cm3
        out["r2_med"] = float(rq50)
        out["r2_err"] = float(0.5 * (rq84 - rq16))
        out["rho_med"] = float(np.median(rho_s))
    return out


def main() -> None:
    all_targets = CONTROLS + CANDIDATES
    sids = ",".join(str(t["source_id"]) for t in all_targets)
    tics = ",".join(str(t["tic"]) for t in all_targets)

    print("Querying ESA Gaia DR4 TAP (nss_two_body_orbit) + DR3 FLAME + NASA Exoplanet Archive TOI...")
    dr4_by_sid = {
        int(r["source_id"]): r
        for r in gaia_tap(f"SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({sids})")
    }
    ap_by_sid = {
        int(r["source_id"]): r
        for r in gaia_tap(
            f"SELECT source_id, mass_flame, mass_flame_lower, mass_flame_upper, "
            f"radius_flame, radius_flame_lower, radius_flame_upper, mh_gspphot "
            f"FROM gaiadr3.astrophysical_parameters WHERE source_id IN ({sids})"
        )
    }
    toi_by_tic = {
        int(r["tid"]): r
        for r in nea_tap(f"SELECT tid, toi, tfopwg_disp, pl_orbper, pl_tranmid FROM toi WHERE tid IN ({tics})")
    }

    print("\n=== Step 1: Control-Only Phase Calibration (J2017.5) ===")
    for label, nu_off in [("nu = pi/2 - w", math.pi / 2.0), ("nu = 3pi/2 - w", 1.5 * math.pi)]:
        parts = []
        for t in CONTROLS:
            r = evaluate_system(t, dr4_by_sid[t["source_id"]], ap_by_sid[t["source_id"]], toi_by_tic[t["tic"]], nu_off)
            parts.append(f"{r['name']}: Δφ={r['dphi']:+.3f}±{r['dphi_err']:.3f} ({r['dphi_sig']:.1f}σ)")
        print(f"  {label:15s} => " + " | ".join(parts))

    print("\n=== Step 2: Independent Blind Test on 3 Active PC TOIs (full 6x6 DR4 covariance) ===")
    for t in CANDIDATES:
        r = evaluate_system(
            t, dr4_by_sid[t["source_id"]], ap_by_sid[t["source_id"]], toi_by_tic[t["tic"]], math.pi / 2.0
        )
        print(
            f"  {r['name']:12s} | R[w,Tp]={r['r_w_tp']:+.4f} | "
            f"Δφ={r['dphi']:+.4f}±{r['dphi_err']:.4f} ({r['dphi_sig']:.2f}σ) | "
            f"M2*sin(i)={r['m2_med']:.1f} +{r['m2_hi']:.1f}/-{r['m2_lo']:.1f} M_Jup | "
            f"R2={r['r2_med']:.2f}±{r['r2_err']:.2f} R_Jup | ρ2={r['rho_med']:.1f} g/cm³"
        )


if __name__ == "__main__":
    main()
