"""Standalone verification & figure generator for TIC 7907570 (Gaia DR4 5761969420978463872).

Fetches live public archive data:
- ESA Gaia DR4 TAP (gaiadr4.nss_two_body_orbit, gaiadr4.gaia_source)
- ESA Gaia DR3 FLAME (gaiadr3.astrophysical_parameters)
- STScI MAST S3 MIT QLP FFI light curves (Sectors 8, 34, 61, 88 — 6.0-year baseline)
- STScI TESScut FFI cutouts (Sectors 61, 88) for per-transit stacked difference imaging

Computes:
- 6-year multi-sector linear ephemeris lock (P_TESS, T0_TESS) + per-sector repeatability
- Quadratic limb-darkened transit fit (Rp/R*, R2, T14, b, odd/even, eccentric secondary scan)
- 50,000-sample Monte Carlo propagation of the full 6x6 Gaia DR4 orbital covariance matrix
- Dynamical mass M2 sin i, radius R2, bulk density rho2 in the brown-dwarf desert
"""

from __future__ import annotations

import io
import json
import math
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import minimize

from majipoor.archives.http import build_session, request_with_backoff
from majipoor.modeling.transit import quadratic_limb_darkened_flux
from majipoor.photometry.cleaning import phase_fold, prepare_lightcurve
from majipoor.pipeline.mono_scan import _stream_qlp_ffi_fits
from majipoor.pipeline.tce_scan import _parse_fits_to_df

TIC_ID = 7907570
GAIA_SOURCE_ID = 5761969420978463872
SECTORS = (8, 34, 61, 88)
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


def gaia_tap(adql: str) -> list[dict]:
    sess = build_session()
    r = request_with_backoff(
        sess,
        "POST",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=45.0,
    )
    payload = r.json()
    cols = [m["name"] for m in payload["metadata"]]
    return [dict(zip(cols, row)) for row in payload["data"]]


def unpack_corr_6x6(corr_vec: list[float]) -> np.ndarray:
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


def solve_m2_mjup(
    m1_msun: np.ndarray, p_days: np.ndarray, k1_kms: np.ndarray, e: np.ndarray
) -> np.ndarray:
    fm_kg = (
        (p_days * 86400.0) * ((k1_kms * 1000.0) ** 3) * ((1.0 - e**2) ** 1.5)
    ) / (2.0 * math.pi * G_SI)
    m1_kg = m1_msun * M_SUN_KG
    m2 = (fm_kg * (m1_kg**2)) ** (1.0 / 3.0)
    for _ in range(10):
        m2 = (fm_kg * ((m1_kg + m2) ** 2)) ** (1.0 / 3.0)
    return m2 / M_JUP_KG


def fit_sector_midtime(
    t: np.ndarray, f: np.ndarray, p_init: float, t0_init: float, dur_d: float
) -> tuple[float, float, float, float]:
    """Refine transit midpoint in a single sector via fine local grid around t0_init."""
    t_center = float(np.median(t))
    k_mid = int(round((t_center - t0_init) / p_init))
    t_ref = t0_init + k_mid * p_init
    # Fine grid search for exact phase offset within +-0.08 d
    offsets = np.linspace(-0.08, 0.08, 641)
    best_off = 0.0
    best_depth = -1.0
    for off in offsets:
        ph = phase_fold(t, p_init, t_ref + off)
        in_m = np.abs(ph * p_init) <= 0.45 * dur_d
        if int(np.sum(in_m)) < 5:
            continue
        d_val = 1.0 - float(np.mean(f[in_m]))
        if d_val > best_depth:
            best_depth = d_val
            best_off = float(off)

    t_best = t_ref + best_off
    # Measure exact depth, SNR, and timing uncertainty (approx sigma_t ~ dur / (2 * SNR))
    ph = phase_fold(t, p_init, t_best)
    in_m = np.abs(ph * p_init) <= 0.45 * dur_d
    oot_m = np.abs(ph * p_init) > 1.5 * (0.5 * dur_d)
    om = float(np.median(f[oot_m]))
    sig = max(1.4826 * float(np.median(np.abs(f[oot_m] - om))), 1e-6)
    depth = om - float(np.mean(f[in_m]))
    snr = depth / (sig / np.sqrt(max(int(np.sum(in_m)), 1)))
    t_err = max(dur_d / (2.0 * max(snr, 1.0)), 0.0005)
    return t_best, t_err, depth * 1e6, float(snr)


def fetch_stacked_tpf_diff(
    ra: float, dec: float, sec: int, p0: float, t0: float, dur_d: float
) -> dict:
    sess = build_session()
    resp = request_with_backoff(
        sess,
        "GET",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        params={"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "y": 11, "x": 11, "sector": sec},
        timeout=45.0,
        max_retries=1,
    )
    with zipfile.ZipFile(io.BytesIO(resp.content)) as zf:
        fn = [n for n in zf.namelist() if n.endswith(".fits")][0]
        with fits.open(io.BytesIO(zf.read(fn))) as hdul:
            d = hdul[1].data
            q = np.asarray(d["QUALITY"], dtype=np.int64)
            t = np.asarray(d["TIME"], dtype=np.float64)[q == 0] + 2457000.0
            cube = np.asarray(d["FLUX"], dtype=np.float64)[q == 0]

    k_min = int(np.floor((t[0] - t0) / p0))
    k_max = int(np.ceil((t[-1] - t0) / p0))
    diffs = []
    for k in range(k_min, k_max + 1):
        tm = t0 + k * p0
        in_m = np.abs(t - tm) <= 0.45 * dur_d
        oot_m = (np.abs(t - tm) > 0.7 * dur_d) & (np.abs(t - tm) <= 2.2 * dur_d)
        if int(np.sum(in_m)) >= 5 and int(np.sum(oot_m)) >= 15:
            diffs.append(np.nanmedian(cube[oot_m], axis=0) - np.nanmedian(cube[in_m], axis=0))
    arr = np.asarray(diffs)
    med_diff = np.nanmedian(arr, axis=0)
    mad_diff = np.nanmedian(np.abs(arr - med_diff[None, :, :]), axis=0)
    err_diff = np.maximum(1.4826 * mad_diff, 1e-6) / np.sqrt(max(len(arr), 1))
    snr_img = np.where(np.isfinite(med_diff), med_diff / err_diff, 0.0)

    med_flux = np.nanmedian(cube, axis=0)
    sub = med_flux[4:7, 4:7]
    dr, dc = divmod(int(np.argmax(sub)), 3)
    tr_r, tr_c = 4 + dr, 4 + dc
    # Unbiased flux-difference peak across the full 11x11 stamp
    fpk_r, fpk_c = divmod(int(np.argmax(med_diff)), 11)
    spk_r, spk_c = divmod(int(np.argmax(snr_img)), 11)
    # Unbiased flux-weighted centroid in 3x3 around the FLUX-DIFFERENCE peak (not forced on target)
    r0, r1 = max(0, fpk_r - 1), min(11, fpk_r + 2)
    c0, c1 = max(0, fpk_c - 1), min(11, fpk_c + 2)
    w = np.maximum(med_diff[r0:r1, c0:c1], 0.0)
    if np.sum(w) > 0:
        rr, cc = np.meshgrid(np.arange(r0, r1), np.arange(c0, c1), indexing="ij")
        cr = float(np.sum(rr * w) / np.sum(w))
        cc_val = float(np.sum(cc * w) / np.sum(w))
    else:
        cr, cc_val = float(fpk_r), float(fpk_c)

    return {
        "sector": sec,
        "n_transits": len(arr),
        "med_flux": med_flux,
        "med_diff": med_diff,
        "snr_img": snr_img,
        "tgt_rc": (tr_r, tr_c),
        "fpk_rc": (fpk_r, fpk_c),
        "spk_rc": (spk_r, spk_c),
        "tgt_diff": float(med_diff[tr_r, tr_c]),
        "fpk_diff": float(med_diff[fpk_r, fpk_c]),
        "tgt_snr": float(snr_img[tr_r, tr_c]),
        "spk_snr": float(snr_img[spk_r, spk_c]),
        "centroid_offset_px": float(np.hypot(cr - tr_r, cc_val - tr_c)),
        "flux_peak_offset_px": float(np.hypot(fpk_r - tr_r, fpk_c - tr_c)),
        "snr_peak_offset_px": float(np.hypot(spk_r - tr_r, spk_c - tr_c)),
    }


def main() -> None:
    code_dir = Path(__file__).resolve().parent
    findings_dir = code_dir.parent.parent
    assets_dir = findings_dir / "assets" / "majipoor-tic7907570-dr4-eclipsing-brown-dwarf"
    assets_dir.mkdir(parents=True, exist_ok=True)

    print("1. Querying ESA Gaia DR4 TAP & DR3 FLAME...", flush=True)
    dr4_rows = gaia_tap(
        f"SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id={GAIA_SOURCE_ID}"
    )
    dr4 = dr4_rows[0]
    gs = gaia_tap(
        f"SELECT source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe "
        f"FROM gaiadr4.gaia_source WHERE source_id={GAIA_SOURCE_ID}"
    )[0]
    ap_rows = gaia_tap(
        f"SELECT source_id, teff_gspphot, radius_flame, radius_flame_lower, radius_flame_upper, "
        f"mass_flame, mass_flame_lower, mass_flame_upper "
        f"FROM gaiadr3.astrophysical_parameters WHERE source_id={GAIA_SOURCE_ID}"
    )
    ap = ap_rows[0] if ap_rows else {}

    ra, dec = float(gs["ra"]), float(gs["dec"])
    p_dr4 = float(dr4["period"])
    p_dr4_err = float(dr4["period_error"])
    k1_dr4 = float(dr4["semi_amplitude_primary"])
    k1_dr4_err = float(dr4["semi_amplitude_primary_error"])
    e_dr4 = float(dr4["eccentricity"])
    e_dr4_err = float(dr4["eccentricity_error"])
    w_dr4 = float(dr4["arg_periastron"])
    w_dr4_err = float(dr4["arg_periastron_error"])
    tp_dr4 = float(dr4["t_periastron"])

    # Stellar mass & radius (prefer Gaia DR3 FLAME if available, else TIC8 header)
    rstar = float(ap["radius_flame"]) if ap.get("radius_flame") else 1.890
    rstar_err = (
        0.5 * (float(ap["radius_flame_upper"]) - float(ap["radius_flame_lower"]))
        if (ap.get("radius_flame_upper") and ap.get("radius_flame_lower"))
        else 0.09
    )
    mstar = float(ap["mass_flame"]) if ap.get("mass_flame") else 1.460
    mstar_err = (
        0.5 * (float(ap["mass_flame_upper"]) - float(ap["mass_flame_lower"]))
        if (ap.get("mass_flame_upper") and ap.get("mass_flame_lower"))
        else 0.08
    )
    teff = float(ap["teff_gspphot"]) if ap.get("teff_gspphot") else 6804.0
    print(
        f"   Host: RA={ra:.5f}, Dec={dec:.5f}, G={gs['phot_g_mean_mag']:.2f}, RUWE={gs['ruwe']:.3f}, "
        f"R*={rstar:.3f}±{rstar_err:.3f} Rsun, M*={mstar:.3f}±{mstar_err:.3f} Msun, Teff={teff:.0f} K",
        flush=True,
    )

    print("2. Streaming 4 TESS QLP FFI sectors (S08, S34, S61, S88 — 6 years)...", flush=True)
    # Initial inferior conjunction from Gaia DR4
    m_tr_nom = float(true_to_mean_anomaly(0.5 * math.pi - math.radians(w_dr4), e_dr4))
    t0_dr4_nom = JD_REF_DR4 + tp_dr4 + (m_tr_nom / (2.0 * math.pi)) * p_dr4

    sec_lcs = {}
    frames = []
    sec_epochs = []
    for sec in SECTORS:
        b, _ = _stream_qlp_ffi_fits(TIC_ID, sec)
        df_s = _parse_fits_to_df(TIC_ID, sec, b, "qlp")
        frames.append(df_s)
        # Wide 1.5 d window prevents attenuating a 3 h transit on a 1.95 d orbit
        lc_s = prepare_lightcurve(
            df_s, primary_flux="sap_flux", window_days=1.5, detrend_method="biweight", detrend_aux=False
        )
        sec_lcs[sec] = lc_s
        tm_s, terr_s, depth_s, snr_s = fit_sector_midtime(
            lc_s.time_bjd_tdb, lc_s.flux_detrended, p_dr4, t0_dr4_nom, 2.9 / 24.0
        )
        sec_epochs.append(
            {
                "sector": sec,
                "t_mid_bjd_tdb": round(tm_s, 6),
                "t_mid_err_days": round(terr_s, 6),
                "depth_ppm": round(depth_s, 1),
                "snr": round(snr_s, 2),
                "n_cadences": len(lc_s.time_bjd_tdb),
            }
        )
        print(
            f"   QLP S{sec:02d}: t_mid={tm_s:.5f}±{terr_s:.5f}, depth={depth_s:.0f} ppm, SNR={snr_s:.1f}σ",
            flush=True,
        )

    # Fit 6-year linear ephemeris across the 4 sectors!
    t_mids = np.array([e["t_mid_bjd_tdb"] for e in sec_epochs], dtype=float)
    t_errs = np.array([e["t_mid_err_days"] for e in sec_epochs], dtype=float)
    n_orbs = np.round((t_mids - t_mids[-1]) / p_dr4).astype(int)
    w_fit = 1.0 / (t_errs**2)
    X_lin = np.column_stack([np.ones_like(n_orbs, dtype=float), n_orbs.astype(float)])
    cov_lin = np.linalg.inv((X_lin.T * w_fit) @ X_lin)
    beta_lin = cov_lin @ ((X_lin.T * w_fit) @ t_mids)
    t0_tess, p_tess = float(beta_lin[0]), float(beta_lin[1])
    t0_tess_err, p_tess_err = float(np.sqrt(cov_lin[0, 0])), float(np.sqrt(cov_lin[1, 1]))
    omc_min = (t_mids - (t0_tess + n_orbs * p_tess)) * 1440.0
    for e_row, k_o, oc in zip(sec_epochs, n_orbs, omc_min):
        e_row["orbit_index"] = int(k_o)
        e_row["o_minus_c_min"] = round(float(oc), 2)
    pd.DataFrame(sec_epochs).to_csv(code_dir / "epochs.csv", index=False)
    print(
        f"   6-yr TESS Ephemeris: P={p_tess:.7f}±{p_tess_err:.7f} d, "
        f"T0={t0_tess:.6f}±{t0_tess_err:.6f} BJD_TDB, RMS(O-C)={np.std(omc_min):.2f} min",
        flush=True,
    )

    # 3. Limb-darkened physical transit fit on S61+S88 (200s cadence, wide 1.5 d unattenuated SAP/SYS_RM)
    df_hi = pd.concat([frames[2], frames[3]], ignore_index=True).sort_values("time_bjd_tdb")
    lc_hi = prepare_lightcurve(
        df_hi, primary_flux="sap_flux", window_days=1.5, detrend_method="biweight", detrend_aux=False
    )
    t_hi, f_hi = lc_hi.time_bjd_tdb, lc_hi.flux_detrended
    ph_hi = phase_fold(t_hi, p_tess, t0_tess)
    near_tr = np.abs(ph_hi * p_tess) <= 0.25

    def _loss(theta: np.ndarray) -> float:
        rp_rs, a_rs, b_imp, dt0 = theta
        if not (0.01 < rp_rs < 0.20 and 2.0 < a_rs < 20.0 and 0.0 <= b_imp < 0.98 and abs(dt0) < 0.02):
            return 1e12
        mod = quadratic_limb_darkened_flux(
            t_hi[near_tr],
            period_days=p_tess,
            epoch_bjd_tdb=t0_tess + dt0,
            rp_rstar=rp_rs,
            a_rstar=a_rs,
            impact_param=b_imp,
            u1=0.25,
            u2=0.25,
        )
        return float(np.sum((f_hi[near_tr] - mod) ** 2))

    opt = minimize(_loss, x0=np.array([0.044, 4.5, 0.3, 0.0]), method="Nelder-Mead")
    rp_rs_fit, a_rs_fit, b_fit, dt0_fit = [float(x) for x in opt.x]
    t0_tess_refined = t0_tess + dt0_fit
    # Estimate transit duration T14 from fitted model
    ph_grid = np.linspace(-0.15, 0.15, 2001)
    t_grid = t0_tess_refined + ph_grid * p_tess
    m_grid = quadratic_limb_darkened_flux(
        t_grid,
        period_days=p_tess,
        epoch_bjd_tdb=t0_tess_refined,
        rp_rstar=rp_rs_fit,
        a_rstar=a_rs_fit,
        impact_param=b_fit,
        u1=0.25,
        u2=0.25,
    )
    in_mod = m_grid < 0.99995
    t14_hours = float((t_grid[in_mod][-1] - t_grid[in_mod][0]) * 24.0) if np.any(in_mod) else 2.5
    depth_fit_ppm = float((1.0 - np.min(m_grid)) * 1e6)

    # Eccentric secondary eclipse check at DR4-predicted phase:
    # phi_sec = 0.5 + (2 * e / pi) * cos(omega)
    phi_sec_pred = 0.5 + (2.0 * e_dr4 / math.pi) * math.cos(math.radians(w_dr4))
    ph_all = ((t_hi - t0_tess_refined) / p_tess) % 1.0
    in_sec = np.abs(((ph_all - phi_sec_pred + 0.5) % 1.0) - 0.5) * p_tess <= 0.45 * (t14_hours / 24.0)
    oot_all = (np.abs(ph_hi * p_tess) > 0.75 * (t14_hours / 24.0)) & (~in_sec)
    om_hi = float(np.median(f_hi[oot_all]))
    sig_hi = max(1.4826 * float(np.median(np.abs(f_hi[oot_all] - om_hi))), 1e-6)
    sec_depth_ppm = (om_hi - float(np.mean(f_hi[in_sec]))) * 1e6 if int(np.sum(in_sec)) >= 5 else 0.0
    sec_snr = (sec_depth_ppm * 1e-6) / (sig_hi / np.sqrt(max(int(np.sum(in_sec)), 1)))

    # Odd/Even check on S61+S88
    in_p = np.abs(ph_hi * p_tess) <= 0.45 * (t14_hours / 24.0)
    ep_hi = np.round((t_hi - t0_tess_refined) / p_tess).astype(int)
    d_even = (om_hi - float(np.mean(f_hi[in_p & (ep_hi % 2 == 0)]))) * 1e6
    d_odd = (om_hi - float(np.mean(f_hi[in_p & (ep_hi % 2 != 0)]))) * 1e6
    err_oe = sig_hi * 1e6 * np.sqrt(
        1.0 / max(int(np.sum(in_p & (ep_hi % 2 == 0))), 1)
        + 1.0 / max(int(np.sum(in_p & (ep_hi % 2 != 0))), 1)
    )
    oe_sigma = abs(d_even - d_odd) / max(err_oe, 1.0)

    # 4. 50,000-sample Monte Carlo with full 6x6 Gaia DR4 orbital covariance
    print("3. Running 50,000-sample 6x6 Gaia DR4 covariance Monte Carlo...", flush=True)
    rng = np.random.default_rng(20261217)
    means = np.array([float(dr4[p]) for p in PARAM_NAMES], dtype=float)
    errs = np.array([float(dr4[f"{p}_error"]) for p in PARAM_NAMES], dtype=float)
    corr = unpack_corr_6x6(dr4["correlations"])
    eigvals, eigvecs = np.linalg.eigh(corr)
    corr_psd = (eigvecs * np.maximum(eigvals, 1e-9)) @ eigvecs.T
    d_diag = np.sqrt(np.diag(corr_psd))
    cov = np.outer(errs, errs) * (corr_psd / np.outer(d_diag, d_diag))
    samples = rng.multivariate_normal(means, cov, size=50_000)

    p_s = samples[:, 0]
    k1_s = np.clip(samples[:, 2], 0.05, 200.0)
    e_s = np.clip(samples[:, 3], 0.0, 0.85)
    w_s = np.radians(samples[:, 4])
    tp_s = samples[:, 5]

    m_tr_s = true_to_mean_anomaly(0.5 * math.pi - w_s, e_s)
    t_conj_s = JD_REF_DR4 + tp_s + (m_tr_s / (2.0 * math.pi)) * p_s
    dphi_nom = float(((t0_tess_refined - t0_dr4_nom) / p_tess + 0.5) % 1.0 - 0.5)
    dphi_s = ((t0_tess_refined - t_conj_s) / p_tess + 0.5) % 1.0 - 0.5
    dphi_err = float(np.std(((dphi_s - dphi_nom + 0.5) % 1.0) - 0.5))
    phase_tension_sigma = abs(dphi_nom) / max(dphi_err, 1e-6)
    period_tension_sigma = abs(p_tess - p_dr4) / max(math.hypot(p_tess_err, p_dr4_err), 1e-9)

    m1_s = np.clip(rng.normal(mstar, mstar_err, size=50_000), 0.5, 3.0)
    r1_s = np.clip(rng.normal(rstar, rstar_err, size=50_000), 0.5, 4.0)
    m2_s = solve_m2_mjup(m1_s, p_s, k1_s, e_s)
    r2_s = r1_s * (R_SUN_M / R_JUP_M) * np.clip(rng.normal(rp_rs_fit, 0.002, size=50_000), 0.01, 0.2)
    rho2_s = (m2_s * M_JUP_KG) / ((4.0 / 3.0) * math.pi * ((r2_s * R_JUP_M) ** 3)) / 1000.0  # g/cm3

    m2_med, m2_err = float(np.median(m2_s)), float(np.std(m2_s))
    r2_med, r2_err = float(np.median(r2_s)), float(np.std(r2_s))
    rho2_med, rho2_err = float(np.median(rho2_s)), float(np.std(rho2_s))

    print(
        f"   DR4 Phase Lock: dphi={dphi_nom:+.4f}±{dphi_err:.4f} ({phase_tension_sigma:.2f}σ), "
        f"dP={period_tension_sigma:.2f}σ",
        flush=True,
    )
    print(
        f"   Companion: M2 sin i = {m2_med:.1f}±{m2_err:.1f} M_Jup, "
        f"R2 = {r2_med:.2f}±{r2_err:.2f} R_Jup, rho2 = {rho2_med:.1f}±{rho2_err:.1f} g/cm3",
        flush=True,
    )
    print(
        f"   Vetting: depth={depth_fit_ppm:.0f} ppm, T14={t14_hours:.2f} h, b={b_fit:.2f}, "
        f"even={d_even:.0f} vs odd={d_odd:.0f} ({oe_sigma:.2f}σ), "
        f"sec@phi={phi_sec_pred:.3f}: ΔF/F={-sec_depth_ppm:+.0f} ppm (depth={sec_depth_ppm:.0f} ppm, {sec_snr:+.1f}σ)",
        flush=True,
    )

    # 5. TESScut stacked TPF difference images (S61 & S88)
    print("4. Building per-transit stacked TPF difference images (S61, S88)...", flush=True)
    tpf61 = fetch_stacked_tpf_diff(ra, dec, 61, p_tess, t0_tess_refined, t14_hours / 24.0)
    tpf88 = fetch_stacked_tpf_diff(ra, dec, 88, p_tess, t0_tess_refined, t14_hours / 24.0)
    print(
        f"   TPF S61 ({tpf61['n_transits']} tr): flux_pk={tpf61['fpk_rc']} (off={tpf61['flux_peak_offset_px']:.2f}px, {tpf61['fpk_diff']:.2f} e-/s), "
        f"tgt_SNR={tpf61['tgt_snr']:.1f}σ, cent_off={tpf61['centroid_offset_px']:.2f} px",
        flush=True,
    )
    print(
        f"   TPF S88 ({tpf88['n_transits']} tr): flux_pk={tpf88['fpk_rc']} (off={tpf88['flux_peak_offset_px']:.2f}px, {tpf88['fpk_diff']:.2f} e-/s), "
        f"tgt_SNR={tpf88['tgt_snr']:.1f}σ, cent_off={tpf88['centroid_offset_px']:.2f} px",
        flush=True,
    )

    # 6. Generate publication-quality dark-theme WebP figures
    plt.rcParams.update(
        {
            "figure.facecolor": "#0b0f19",
            "axes.facecolor": "#111827",
            "axes.edgecolor": "#374151",
            "axes.labelcolor": "#e5e7eb",
            "xtick.color": "#9ca3af",
            "ytick.color": "#9ca3af",
            "text.color": "#f3f4f6",
            "grid.color": "#1f2937",
        }
    )

    # Figure 1: 4-panel overview
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5), dpi=180)
    fig.suptitle(
        f"MAJIPOOR — TIC {TIC_ID} (Gaia DR4 {GAIA_SOURCE_ID}): "
        f"Eclipsing Brown Dwarf Candidate ({m2_med:.1f}±{m2_err:.1f} M_Jup, {r2_med:.2f}±{r2_err:.2f} R_Jup)",
        fontsize=12,
        fontweight="bold",
        color="#f9fafb",
        y=0.98,
    )

    # Panel 1: Phase-folded primary transit + LD model
    ax = axes[0, 0]
    dt_h = ph_hi * p_tess * 24.0
    m_win = np.abs(dt_h) <= 6.0
    ax.scatter(dt_h[m_win], (f_hi[m_win] - 1.0) * 1e6, s=4, alpha=0.22, color="#60a5fa", label="QLP S61+S88")
    # Binned curve (15-min bins)
    b_edges = np.linspace(-6.0, 6.0, 49)
    bx, by, be = [], [], []
    for i in range(len(b_edges) - 1):
        bm = (dt_h >= b_edges[i]) & (dt_h < b_edges[i + 1])
        if np.sum(bm) >= 5:
            bx.append(0.5 * (b_edges[i] + b_edges[i + 1]))
            by.append((float(np.median(f_hi[bm])) - 1.0) * 1e6)
            be.append(float(np.std(f_hi[bm]) / np.sqrt(np.sum(bm))) * 1e6)
    ax.errorbar(bx, by, yerr=be, fmt="o", ms=3.5, color="#fbbf24", ecolor="#fbbf24", lw=1, label="15-min bins")
    ax.plot(ph_grid * p_tess * 24.0, (m_grid - 1.0) * 1e6, color="#22d3ee", lw=2.0, label=f"LD fit ({depth_fit_ppm:.0f} ppm)")
    ax.set_xlim(-6.0, 6.0)
    ax.set_xlabel("Time from Mid-Transit (hours)")
    ax.set_ylabel("Relative Flux (ppm)")
    ax.set_title(f"Primary Transit (P = {p_tess:.6f} d, T14 = {t14_hours:.2f} h)")
    ax.grid(True, alpha=0.4)
    ax.legend(fontsize=8, facecolor="#111827", edgecolor="#374151")

    # Panel 2: Full-orbit phase fold & eccentric secondary scan
    ax = axes[0, 1]
    fb_edges = np.linspace(0.0, 1.0, 61)
    fx, fy = [], []
    for i in range(len(fb_edges) - 1):
        bm = (ph_all >= fb_edges[i]) & (ph_all < fb_edges[i + 1])
        if np.sum(bm) >= 5:
            fx.append(0.5 * (fb_edges[i] + fb_edges[i + 1]))
            fy.append((float(np.median(f_hi[bm])) - 1.0) * 1e6)
    ax.plot(fx, fy, "o-", ms=3, lw=1.0, color="#93c5fd", label="Binned QLP S61+S88")
    ax.axvline(phi_sec_pred, color="#f472b6", ls="--", lw=1.5, label=f"DR4 pred. sec (φ={phi_sec_pred:.3f}: ΔF/F={-sec_depth_ppm:+.0f} ppm, {sec_snr:+.1f}σ)")
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel("Orbital Phase (φ = 0 at Primary Transit)")
    ax.set_ylabel("Relative Flux (ppm)")
    ax.set_title("Full-Orbit Scan & Eccentric Occultation Check")
    ax.grid(True, alpha=0.4)
    ax.legend(fontsize=8, facecolor="#111827", edgecolor="#374151")

    # Panel 3: Gaia DR4 SB1 RV Curve + Inferior Conjunction Lock
    ax = axes[1, 0]
    phi_rv = np.linspace(0.0, 1.0, 400)
    # Solve Kepler's equation along orbit
    e_rad = e_dr4
    w_rad = math.radians(w_dr4)
    m_arr = (m_tr_nom + 2.0 * math.pi * phi_rv) % (2.0 * math.pi)
    E_arr = m_arr.copy()
    for _ in range(10):
        E_arr -= (E_arr - e_rad * np.sin(E_arr) - m_arr) / (1.0 - e_rad * np.cos(E_arr))
    nu_arr = 2.0 * np.arctan2(np.sqrt(1.0 + e_rad) * np.sin(E_arr / 2.0), np.sqrt(1.0 - e_rad) * np.cos(E_arr / 2.0))
    rv_kms = k1_dr4 * (np.cos(nu_arr + w_rad) + e_rad * np.cos(w_rad))
    ax.plot(phi_rv, rv_kms, color="#38bdf8", lw=2.0, label=f"Gaia DR4 SB1 (K1={k1_dr4:.2f}±{k1_dr4_err:.2f} km/s, e={e_dr4:.3f})")
    ax.axvline(0.0, color="#fbbf24", ls="-", lw=1.6, label=f"DR4 Inf. Conj. (Δφ={dphi_nom:+.4f}, {phase_tension_sigma:.2f}σ)")
    ax.axvline(1.0, color="#fbbf24", ls="-", lw=1.6)
    ax.axhline(0.0, color="#4b5563", ls=":", lw=1.0)
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel("Orbital Phase (φ = 0 at DR4 Inferior Conjunction)")
    ax.set_ylabel("Radial Velocity − γ (km/s)")
    ax.set_title(f"Gaia DR4 SB1 Dynamical Lock (M2 sin i = {m2_med:.1f}±{m2_err:.1f} M_Jup)")
    ax.grid(True, alpha=0.4)
    ax.legend(fontsize=8, facecolor="#111827", edgecolor="#374151")

    # Panel 4: 6-Year Per-Sector Repeatability (S08, S34, S61, S88)
    ax = axes[1, 1]
    secs_lbl = [f"S{e['sector']:02d}\n({2019 + idx*2})" for idx, e in enumerate(sec_epochs)]
    depths_bar = [e["depth_ppm"] for e in sec_epochs]
    snrs_bar = [e["snr"] for e in sec_epochs]
    bars = ax.bar(secs_lbl, depths_bar, color=["#38bdf8", "#60a5fa", "#818cf8", "#22d3ee"], alpha=0.85, width=0.55)
    for bar, s_val in zip(bars, snrs_bar):
        ax.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 50, f"{s_val:.1f}σ", ha="center", va="bottom", fontsize=9, fontweight="bold", color="#fbbf24")
    ax.axhline(depth_fit_ppm, color="#fbbf24", ls="--", lw=1.2, label=f"Model depth ({depth_fit_ppm:.0f} ppm) | Odd/Even Δ={oe_sigma:.2f}σ")
    ax.set_ylabel("Transit Depth (ppm)")
    ax.set_ylim(0, max(depths_bar) * 1.25)
    ax.set_title("6-Year Multi-Sector Repeatability (1,120+ Orbits)")
    ax.grid(True, axis="y", alpha=0.4)
    ax.legend(fontsize=8, facecolor="#111827", edgecolor="#374151")

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig1_path = assets_dir / "tic7907570_dr4_bd_overview.webp"
    fig.savefig(fig1_path, format="webp", dpi=140, pil_kwargs={"quality": 78, "method": 6})
    plt.close(fig)

    # Figure 2: TPF stacked flux-difference images (S61 & S88)
    fig2, ax2 = plt.subplots(1, 2, figsize=(10.5, 4.8), dpi=180)
    fig2.suptitle(f"TIC {TIC_ID} — Per-Transit Stacked TESScut FFI Flux-Difference Images (S61 & S88)", fontsize=11, fontweight="bold")
    for ax_i, tpf in zip(ax2, (tpf61, tpf88)):
        im = ax_i.imshow(tpf["med_diff"], origin="lower", cmap="inferno", vmin=-0.5, vmax=max(2.0, tpf["fpk_diff"]))
        tr_r, tr_c = tpf["tgt_rc"]
        fp_r, fp_c = tpf["fpk_rc"]
        ax_i.scatter([tr_c], [tr_r], marker="*", s=180, color="#22d3ee", edgecolor="black", lw=0.8, label=f"Target PSF ({tr_r},{tr_c}): {tpf['tgt_diff']:.2f} e-/s ({tpf['tgt_snr']:.1f}σ)")
        ax_i.scatter([fp_c], [fp_r], marker="+", s=110, color="#fbbf24", lw=1.8, label=f"Flux Peak ({fp_r},{fp_c}): {tpf['fpk_diff']:.2f} e-/s")
        ax_i.set_title(f"Sector {tpf['sector']} ({tpf['n_transits']} transits, flux-centroid offset={tpf['centroid_offset_px']:.2f} px)")
        ax_i.set_xlabel("Column (21\"/px)")
        ax_i.set_ylabel("Row (21\"/px)")
        ax_i.legend(fontsize=7.5, loc="upper right", facecolor="#111827", edgecolor="#374151")
        plt.colorbar(im, ax=ax_i, fraction=0.046, pad=0.04, label="Transit Flux Drop (e-/s)")
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig2_path = assets_dir / "tic7907570_tpf_localization.webp"
    fig2.savefig(fig2_path, format="webp", dpi=180)
    plt.close(fig2)

    summary = {
        "tic_id": TIC_ID,
        "gaia_dr4_source_id": GAIA_SOURCE_ID,
        "ra_deg": round(ra, 6),
        "dec_deg": round(dec, 6),
        "g_mag": round(float(gs["phot_g_mean_mag"]), 3),
        "ruwe": round(float(gs["ruwe"]), 3),
        "teff_k": round(teff, 0),
        "rstar_rsun": round(rstar, 3),
        "rstar_err_rsun": round(rstar_err, 3),
        "mstar_msun": round(mstar, 3),
        "mstar_err_msun": round(mstar_err, 3),
        "p_tess_days": round(p_tess, 7),
        "p_tess_err_days": round(p_tess_err, 7),
        "t0_tess_bjd_tdb": round(t0_tess_refined, 6),
        "t0_tess_err_days": round(t0_tess_err, 6),
        "p_dr4_days": round(p_dr4, 7),
        "p_dr4_err_days": round(p_dr4_err, 7),
        "k1_kms": round(k1_dr4, 3),
        "k1_err_kms": round(k1_dr4_err, 3),
        "eccentricity": round(e_dr4, 4),
        "eccentricity_err": round(e_dr4_err, 4),
        "omega_deg": round(w_dr4, 2),
        "omega_err_deg": round(w_dr4_err, 2),
        "phase_offset_dphi": round(dphi_nom, 4),
        "phase_offset_err": round(dphi_err, 4),
        "phase_tension_sigma": round(phase_tension_sigma, 2),
        "period_tension_sigma": round(period_tension_sigma, 2),
        "rp_rstar": round(rp_rs_fit, 4),
        "depth_fit_ppm": round(depth_fit_ppm, 1),
        "t14_hours": round(t14_hours, 2),
        "impact_param": round(b_fit, 2),
        "odd_even_sigma": round(oe_sigma, 2),
        "even_depth_ppm": round(d_even, 1),
        "odd_depth_ppm": round(d_odd, 1),
        "phi_sec_predicted": round(phi_sec_pred, 4),
        "sec_depth_ppm": round(sec_depth_ppm, 1),
        "sec_snr": round(sec_snr, 2),
        "m2_sini_mjup": round(m2_med, 2),
        "m2_sini_err_mjup": round(m2_err, 2),
        "r2_rjup": round(r2_med, 3),
        "r2_err_rjup": round(r2_err, 3),
        "rho2_g_cm3": round(rho2_med, 1),
        "rho2_err_g_cm3": round(rho2_err, 1),
        "tpf_s61_cent_off_px": round(tpf61["centroid_offset_px"], 2),
        "tpf_s61_flux_pk_off_px": round(tpf61["flux_peak_offset_px"], 2),
        "tpf_s61_tgt_snr": round(tpf61["tgt_snr"], 2),
        "tpf_s88_cent_off_px": round(tpf88["centroid_offset_px"], 2),
        "tpf_s88_flux_pk_off_px": round(tpf88["flux_peak_offset_px"], 2),
        "tpf_s88_tgt_snr": round(tpf88["tgt_snr"], 2),
        "tpf_s88_spk_snr": round(tpf88["spk_snr"], 2),
        "epochs": sec_epochs,
    }
    (code_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nDONE: saved figures -> {fig1_path.name}, {fig2_path.name} and summary.json", flush=True)


if __name__ == "__main__":
    main()
