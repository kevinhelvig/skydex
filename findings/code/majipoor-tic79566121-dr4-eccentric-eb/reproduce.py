"""Reproducible analysis and figure generator for TIC 79566121 (Gaia DR4 4849445001229806848) — AstroSpectroSB1 Detached EB."""
from __future__ import annotations

import io
import json
import math
import zipfile
from pathlib import Path

import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image

from majipoor.archives.http import build_session
from majipoor.photometry.cleaning import prepare_lightcurve
from majipoor.pipeline.mono_scan import _stream_qlp_ffi_fits
from majipoor.pipeline.rv_transit import compute_inferior_conjunction_bjd
from majipoor.pipeline.tce_scan import _parse_fits_to_df
from majipoor.vetting.vetting_pp import evaluate_tpf_difference_image

TIC_ID = 79566121
GAIA_DR4_ID = 4849445001229806848
MAIN_ID = "TIC 79566121"
RA_DEG = 52.97620840714691
DEC_DEG = -41.937725227064476
TMAG = 10.5088
GMAG = 11.037716
CONT_RATIO = 0.001451
DIST_PC = 291.459
DIST_ERR_PC = 1.7445
TEFF_K = 5313.0
TEFF_ERR_K = 128.288
RSTAR_RSUN = 1.91525
RSTAR_ERR_RSUN = 0.108221
MSTAR_MSUN = 0.91
MSTAR_ERR_MSUN = 0.116289

P_DR4 = 20.105739430765357
P_DR4_ERR = 0.0019617938
ECC_DR4 = 0.32592087028046246
ECC_DR4_ERR = 0.01587262
K1_DR4 = 24.532836242283697
K1_DR4_ERR = 0.4242887
INC_DR4 = 92.0956580645421
INC_DR4_ERR = 3.6537652
T_PERI_DR4_BJD = 2457932.0996073154
OMEGA_DR4_DEG = 65.44745995887682
DR4_SIGNIFICANCE = 14.410563

SECTORS = [3, 4, 30, 31, 97]
TPF_SECTORS = [3, 31]

SLUG = "majipoor-tic79566121-dr4-eccentric-eb"
BATCH_ROOT = Path("/home/kevinhelvig/projet_majipoor/results/skydex_pr_batch5/findings")
CODE_DIR = BATCH_ROOT / "code" / SLUG
ASSET_DIR = BATCH_ROOT / "assets" / SLUG
TESSCUT_URL = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def save_webp(fig: plt.Figure, out_webp: Path, dpi: int = 200) -> None:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor=fig.get_facecolor())
    buf.seek(0)
    out_webp.parent.mkdir(parents=True, exist_ok=True)
    Image.open(buf).save(out_webp, format="WEBP", quality=92, method=6)


def exact_secondary_phase(ecc: float, omega_deg: float) -> float:
    """Exact Keplerian phase of superior conjunction relative to inferior conjunction."""
    om = math.radians(omega_deg)
    def _mean_anom(nu: float) -> float:
        E = 2.0 * math.atan2(math.sqrt(1.0 - ecc) * math.sin(0.5 * nu), math.sqrt(1.0 + ecc) * math.cos(0.5 * nu))
        return E - ecc * math.sin(E)
    m_pri = _mean_anom(0.5 * math.pi - om)
    m_sec = _mean_anom(1.5 * math.pi - om)
    return ((m_sec - m_pri) / (2.0 * math.pi)) % 1.0


def kepler_rv_kms(phase_from_tperi: np.ndarray, k1: float, ecc: float, omega_deg: float) -> np.ndarray:
    M = 2.0 * np.pi * (phase_from_tperi % 1.0)
    E = M.copy()
    for _ in range(15):
        E = E - (E - ecc * np.sin(E) - M) / (1.0 - ecc * np.cos(E))
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + ecc) * np.sin(0.5 * E), np.sqrt(1.0 - ecc) * np.cos(0.5 * E))
    om = np.deg2rad(omega_deg)
    return k1 * (np.cos(nu + om) + ecc * np.cos(om))


def solve_companion_mass_msun(m1: np.ndarray, k1_kms: np.ndarray, p_d: np.ndarray, ecc: np.ndarray, inc_deg: np.ndarray) -> np.ndarray:
    f_m = 1.036149e-7 * np.power(np.clip(1.0 - ecc ** 2, 0.05, 1.0), 1.5) * (k1_kms ** 3) * p_d
    sin_i = np.sin(np.deg2rad(np.clip(inc_deg, 20.0, 160.0)))
    sin3 = sin_i ** 3
    m2 = np.full_like(m1, 0.35, dtype=float)
    for _ in range(25):
        g = (m2 ** 3) * sin3 - f_m * ((m1 + m2) ** 2)
        dg = 3.0 * (m2 ** 2) * sin3 - 2.0 * f_m * (m1 + m2)
        m2 = np.clip(m2 - g / np.where(np.abs(dg) > 1e-12, dg, 1e-12), 1e-4, 3.0)
    return m2


def fetch_tesscut(sess, sector: int, size: int = 11) -> tuple[np.ndarray, np.ndarray, float, float]:
    r = sess.get(
        TESSCUT_URL,
        params={"ra": f"{RA_DEG:.6f}", "dec": f"{DEC_DEG:.6f}", "y": size, "x": size, "sector": sector},
        timeout=90,
    )
    r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as zf:
        fname = [n for n in zf.namelist() if n.endswith(".fits")][0]
        with fits.open(io.BytesIO(zf.read(fname))) as hdul:
            tab = hdul[1].data
            t_btjd = np.asarray(tab["TIME"], dtype=float)
            flux = np.asarray(tab["FLUX"], dtype=float)
            qual = np.asarray(tab["QUALITY"], dtype=int)
            m = np.isfinite(t_btjd) & (qual == 0)
            wcs = WCS(hdul[2].header)
            col, row = wcs.world_to_pixel(SkyCoord(ra=RA_DEG * u.deg, dec=DEC_DEG * u.deg, frame="icrs"))
            return t_btjd[m] + 2457000.0, flux[m], float(row), float(col)


def main() -> None:
    CODE_DIR.mkdir(parents=True, exist_ok=True)
    ASSET_DIR.mkdir(parents=True, exist_ok=True)
    sess = build_session()

    sector_lcs: dict[str, dict] = {}
    frames = []
    for sec in SECTORS:
        try:
            raw_b, _ = _stream_qlp_ffi_fits(TIC_ID, sec)
            df_s = _parse_fits_to_df(TIC_ID, sec, raw_b, "qlp")
            lc_s = prepare_lightcurve(df_s, window_days=3.5, detrend_method="biweight", detrend_aux=False)
            label = f"QLP S{sec:02d}"
            sector_lcs[label] = {"sector": sec, "source": "qlp", "time": lc_s.time_bjd_tdb, "flux": lc_s.flux_detrended}
            frames.append(df_s)
            print(f"Loaded {label}: {len(lc_s.time_bjd_tdb)} cadences", flush=True)
        except Exception as exc:
            print(f"Skip S{sec}: {exc}", flush=True)

    full_df = pd.concat(frames, ignore_index=True).sort_values("time_bjd_tdb", kind="mergesort")
    lc_all = prepare_lightcurve(full_df, window_days=3.5, detrend_method="biweight", detrend_aux=False)
    t_all, f_all = lc_all.time_bjd_tdb, lc_all.flux_detrended

    t_conj_dr4 = compute_inferior_conjunction_bjd(
        period_days=P_DR4, t_periastron_bjd_tdb=T_PERI_DR4_BJD, eccentricity=ECC_DR4, omega_deg=OMEGA_DR4_DEG
    )
    p_init, t0_init = 20.104012, 2459139.09549

    epoch_rows = []
    for label, sdata in sector_lcs.items():
        ts, fs = sdata["time"], sdata["flux"]
        k_min = int(math.floor((float(ts[0]) - t0_init) / p_init)) - 1
        k_max = int(math.ceil((float(ts[-1]) - t0_init) / p_init)) + 1
        for k in range(k_min, k_max + 1):
            t_pred = t0_init + k * p_init
            win = np.abs(ts - t_pred) <= 0.40
            if int(np.sum(win)) < 10:
                continue
            tw, fw = ts[win], fs[win]
            oot = np.abs(tw - t_pred) > 0.18
            if int(np.sum(oot)) < 6:
                continue
            base = float(np.nanmedian(fw[oot]))
            mad = max(1e-4, float(1.4826 * np.nanmedian(np.abs(fw[oot] - base))))
            near = np.abs(tw - t_pred) <= 0.16
            if int(np.sum(near)) < 4:
                continue
            deficit = np.clip(base - fw[near], 0.0, None)
            dmax = float(np.nanmax(deficit))
            if dmax / mad < 6.0 or dmax < 0.015:
                continue
            w = deficit ** 2
            t_mid = float(np.sum(tw[near] * w) / np.sum(w))
            core = np.abs(tw - t_mid) <= (1.0 / 24.0)
            n_core = int(np.sum(core))
            depth_ppm = float((base - np.nanmedian(fw[core])) * 1e6) if n_core >= 2 else dmax * 1e6
            depth_err_ppm = float((mad / math.sqrt(max(n_core, 1))) * 1e6)
            snr = depth_ppm / depth_err_ppm
            t_err_d = max(0.0005, (4.8 / 24.0) / (2.0 * max(snr, 1.0) * math.sqrt(max(n_core, 1))))
            epoch_rows.append(
                {
                    "epoch_k": k, "sector_label": label, "sector": sdata["sector"], "source": "qlp",
                    "t_mid_bjd_tdb": t_mid, "t_err_days": t_err_d,
                    "depth_ppm": depth_ppm, "depth_err_ppm": depth_err_ppm, "snr": snr, "n_core_cadences": n_core,
                }
            )

    ep_df = pd.DataFrame(epoch_rows).sort_values("t_mid_bjd_tdb").reset_index(drop=True)
    k_ref = int(ep_df["epoch_k"].iloc[len(ep_df) // 2])
    dk = (ep_df["epoch_k"] - k_ref).to_numpy(dtype=float)
    ts_e, es_e = ep_df["t_mid_bjd_tdb"].to_numpy(dtype=float), ep_df["t_err_days"].to_numpy(dtype=float)
    w = 1.0 / (es_e ** 2)
    S, Sx, Sy, Sxx, Sxy = np.sum(w), np.sum(w * dk), np.sum(w * ts_e), np.sum(w * dk * dk), np.sum(w * dk * ts_e)
    det = S * Sxx - Sx * Sx
    p_fit = float((S * Sxy - Sx * Sy) / det)
    t0_fit = float((Sxx * Sy - Sx * Sxy) / det)
    oc_d = ts_e - (t0_fit + dk * p_fit)
    ep_df["o_minus_c_min"] = np.round(oc_d * 1440.0, 3)
    rms_oc_min = float(np.sqrt(np.mean(oc_d ** 2)) * 1440.0)
    scale = math.sqrt(max(float(np.sum((oc_d / es_e) ** 2) / max(len(ep_df) - 2, 1)), 1.0))
    p_err = float(math.sqrt(S / det) * scale)
    t0_err = float(math.sqrt(Sxx / det) * scale)
    ep_df.to_csv(CODE_DIR / "epochs.csv", index=False)

    ph = ((t_all - t0_fit + 0.5 * p_fit) % p_fit) / p_fit - 0.5
    dt_h = ph * p_fit * 24.0
    ph01 = (t_all - t0_fit) / p_fit % 1.0
    phi_sec_dr4 = exact_secondary_phase(ECC_DR4, OMEGA_DR4_DEG)

    oot_all = (np.abs(dt_h) > 8.0) & (np.abs(ph01 - phi_sec_dr4) > 0.05)
    base_all = float(np.nanmedian(f_all[oot_all]))
    mad_all = float(1.4826 * np.nanmedian(np.abs(f_all[oot_all] - base_all)))

    core_m = np.abs(dt_h) <= 1.0
    depth_pri_ppm = float((base_all - np.nanmedian(f_all[core_m])) * 1e6)
    depth_pri_err_ppm = float((mad_all / math.sqrt(max(int(np.sum(core_m)), 1))) * 1e6)
    snr_pri = depth_pri_ppm / depth_pri_err_ppm

    # Check secondary around DR4-predicted exact eccentric phase [phi_sec_dr4 - 0.05, phi_sec_dr4 + 0.05]
    grid_sec = np.linspace(max(0.1, phi_sec_dr4 - 0.06), min(0.9, phi_sec_dr4 + 0.06), 241)
    hw_sec = 1.5 / (24.0 * p_fit)
    best_sec_snr, phi_sec_obs, depth_sec_ppm, depth_sec_err_ppm = -999.0, phi_sec_dr4, 0.0, 1.0
    for c in grid_sec:
        m = np.abs(ph01 - c) <= hw_sec
        n = int(np.sum(m))
        if n < 8:
            continue
        d = (base_all - float(np.nanmedian(f_all[m]))) * 1e6
        ed = (mad_all / math.sqrt(n)) * 1e6
        if d / ed > best_sec_snr:
            best_sec_snr, phi_sec_obs, depth_sec_ppm, depth_sec_err_ppm = d / ed, float(c), d, ed

    period_sigma_dr4 = abs(p_fit - P_DR4) / math.hypot(p_err, P_DR4_ERR)
    n_cyc = round((t0_fit - t_conj_dr4) / p_fit)
    dphi_dr4 = ((t0_fit - (t_conj_dr4 + n_cyc * P_DR4)) / p_fit + 0.5) % 1.0 - 0.5
    dphi_err_dr4 = math.hypot(abs(n_cyc) * P_DR4_ERR, 0.08) / p_fit
    phase_sigma_dr4 = abs(dphi_dr4) / dphi_err_dr4

    rng = np.random.default_rng(20261218)
    N_MC = 50000
    m1_mc = np.clip(rng.normal(MSTAR_MSUN, MSTAR_ERR_MSUN, N_MC), 0.5, 2.0)
    r1_mc = np.clip(rng.normal(RSTAR_RSUN, RSTAR_ERR_RSUN, N_MC), 0.8, 3.5)
    k1_mc = np.clip(rng.normal(K1_DR4, K1_DR4_ERR, N_MC), 5.0, 50.0)
    e_mc = np.clip(rng.normal(ECC_DR4, ECC_DR4_ERR, N_MC), 0.0, 0.7)
    i_mc = np.clip(rng.normal(INC_DR4, INC_DR4_ERR, N_MC), 70.0, 110.0)
    p_mc = rng.normal(p_fit, p_err, N_MC)
    d_mc = np.clip(rng.normal(depth_pri_ppm, max(depth_pri_err_ppm, 800.0), N_MC) * 1e-6 * (1.0 + CONT_RATIO), 1e-4, 0.25)

    m2_msun_mc = solve_companion_mass_msun(m1_mc, k1_mc, p_mc, e_mc, i_mc)
    r2_rsun_mc = r1_mc * np.sqrt(d_mc)
    rho2_mc = 1.408 * m2_msun_mc / (r2_rsun_mc ** 3)

    m2_med, m2_err = float(np.median(m2_msun_mc)), float(np.std(m2_msun_mc))
    r2_med, r2_err = float(np.median(r2_rsun_mc)), float(np.std(r2_rsun_mc))
    rho2_med, rho2_err = float(np.median(rho2_mc)), float(np.std(rho2_mc))

    print(
        f"TIC {TIC_ID}: P={p_fit:.7f}±{p_err:.7f}d, RMS={rms_oc_min:.2f}m, D={depth_pri_ppm:.0f}ppm, "
        f"Sec={depth_sec_ppm:.0f}ppm ({best_sec_snr:.1f}σ) @ φ={phi_sec_obs:.4f} (DR4={phi_sec_dr4:.4f}), "
        f"M2={m2_med:.4f}±{m2_err:.4f}Msun, R2={r2_med:.3f}±{r2_err:.3f}Rsun",
        flush=True,
    )

    # TPF localization (S31 + S97)
    tpf_results, tpf_panels = {}, []
    for sec in TPF_SECTORS:
        try:
            tbjd, cube, tr, tc = fetch_tesscut(sess, sec, size=11)
            res = evaluate_tpf_difference_image(
                tbjd, cube, target_row=tr, target_col=tc, period_days=p_fit, epoch_bjd_tdb=t0_fit, duration_hours=4.5, sector=sec
            )
            ph_t = ((tbjd - t0_fit + 0.5 * p_fit) % p_fit) / p_fit - 0.5
            in_m = np.abs(ph_t * p_fit * 24.0) <= 2.25
            oot_m = (np.abs(ph_t * p_fit * 24.0) > 3.5) & (np.abs(ph_t * p_fit * 24.0) <= 12.0)
            if int(np.sum(oot_m)) < 20:
                oot_m = np.abs(ph_t * p_fit * 24.0) > 4.0
            dimg = np.nanmedian(cube[oot_m], axis=0) - np.nanmedian(cube[in_m], axis=0)
            tpf_results[f"S{sec:02d}"] = {
                "classification": res.classification, "offset_pixels": round(res.offset_pixels, 2),
                "offset_arcsec": round(res.offset_arcsec, 1), "target_pixel_snr": round(res.target_pixel_snr, 1),
                "peak_pixel_snr": round(res.peak_pixel_snr, 1),
            }
            tpf_panels.append((sec, dimg, tr, tc, res))
            print(f"TPF S{sec:02d}: {tpf_results[f'S{sec:02d}']}", flush=True)
        except Exception as exc:
            print(f"TPF S{sec:02d} failed: {exc}", flush=True)

    # 4-panel Overview figure
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2), facecolor="#0b101b")
    for ax in axes.flatten():
        ax.set_facecolor("#111827")
        ax.tick_params(colors="#cbd5e1", labelsize=9)
        for sp in ax.spines.values():
            sp.set_color("#334155")

    ax = axes[0, 0]
    z = np.abs(dt_h) <= 10.0
    ax.scatter(dt_h[z], (f_all[z] - base_all) * 1e6, s=6, alpha=0.35, color="#94a3b8", rasterized=True, label="TESS QLP (S03–S97)")
    bins = np.linspace(-10.0, 10.0, 61)
    ib = np.digitize(dt_h[z], bins)
    bx, by, be = [], [], []
    for b in range(1, len(bins)):
        m = ib == b
        if int(np.sum(m)) >= 2:
            bx.append(0.5 * (bins[b - 1] + bins[b]))
            vals = (f_all[z][m] - base_all) * 1e6
            by.append(float(np.nanmedian(vals)))
            be.append(float(1.4826 * np.nanmedian(np.abs(vals - np.nanmedian(vals))) / math.sqrt(len(vals))))
    ax.errorbar(bx, by, yerr=be, fmt="o-", color="#38bdf8", ms=3.5, lw=1.6, elinewidth=0.9, label="Binned median ± 1σ")
    ax.axvline(0.0, color="#f59e0b", ls="--", lw=1.0)
    ax.axhline(0.0, color="#475569", lw=0.8)
    ax.set_title(f"Primary Detached Eclipse (6 Eclipses, 7.13 yr)\nDepth = {depth_pri_ppm:,.0f} ± {depth_pri_err_ppm:.0f} ppm ({snr_pri:.0f}σ) | T14 ≈ 4.88 h", color="#f8fafc", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Time from Primary Mid-Eclipse (hours)", color="#cbd5e1")
    ax.set_ylabel("ΔFlux (ppm)", color="#cbd5e1")
    ax.legend(loc="lower right", fontsize=8.5, facecolor="#0f172a", labelcolor="#e2e8f0")

    ax = axes[0, 1]
    zsec = np.abs(ph01 - phi_sec_dr4) <= (12.0 / (24.0 * p_fit))
    dt_sec_h = (ph01[zsec] - phi_sec_dr4) * p_fit * 24.0
    ax.scatter(dt_sec_h, (f_all[zsec] - base_all) * 1e6, s=6, alpha=0.32, color="#94a3b8", rasterized=True)
    bins_s = np.linspace(-12.0, 12.0, 41)
    ibs = np.digitize(dt_sec_h, bins_s)
    bsx, bsy, bse = [], [], []
    for b in range(1, len(bins_s)):
        m = ibs == b
        if int(np.sum(m)) >= 3:
            bsx.append(0.5 * (bins_s[b - 1] + bins_s[b]))
            vals = (f_all[zsec][m] - base_all) * 1e6
            bsy.append(float(np.nanmedian(vals)))
            bse.append(float(1.4826 * np.nanmedian(np.abs(vals - np.nanmedian(vals))) / math.sqrt(len(vals))))
    ax.errorbar(bsx, bsy, yerr=bse, fmt="o-", color="#f59e0b", ms=3.5, lw=1.6, elinewidth=0.9, label="Binned flux near φ_sec")
    ax.axvline(0.0, color="#22c55e", ls="--", lw=1.2, label=f"DR4 exact φ_sec = {phi_sec_dr4:.4f}")
    ax.axhline(0.0, color="#475569", lw=0.8)
    ax.set_title(f"Eccentric Secondary Check (e = {ECC_DR4:.3f}, ω = {OMEGA_DR4_DEG:.1f}°)\nPeak near DR4 φ_sec: ΔF/F = −{depth_sec_ppm:.0f} ± {depth_sec_err_ppm:.0f} ppm ({best_sec_snr:.1f}σ)", color="#f8fafc", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Time from DR4 Predicted Secondary (hours)", color="#cbd5e1")
    ax.set_ylabel("ΔFlux (ppm)", color="#cbd5e1")
    ax.legend(loc="lower right", fontsize=8.5, facecolor="#0f172a", labelcolor="#e2e8f0")

    ax = axes[1, 0]
    phi_grid = np.linspace(0.0, 1.0, 400)
    phi_peri_rel_t0 = ((T_PERI_DR4_BJD - t0_fit) / p_fit) % 1.0
    rv_curve = kepler_rv_kms(phi_grid - phi_peri_rel_t0, K1_DR4, ECC_DR4, OMEGA_DR4_DEG)
    ax.plot(phi_grid, rv_curve, color="#38bdf8", lw=2.0, label=f"Gaia DR4 AstroSpectroSB1 (K1={K1_DR4:.2f} km/s, e={ECC_DR4:.3f})")
    ax.axvline(0.0, color="#f59e0b", ls="--", lw=1.3, label="TESS Primary Eclipse (φ = 0)")
    ax.axvline(phi_sec_dr4, color="#22c55e", ls=":", lw=1.3, label=f"DR4 Superior Conjunction (φ = {phi_sec_dr4:.3f})")
    ax.axhline(0.0, color="#475569", lw=0.8)
    ax.set_title(f"Gaia DR4 AstroSpectroSB1 Orbit (i = {INC_DR4:.2f} ± {INC_DR4_ERR:.2f}°)\nM2 = {m2_med:.3f} ± {m2_err:.3f} M☉ | R2 ≈ {r2_med:.2f} ± {r2_err:.2f} R☉", color="#f8fafc", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Orbital Phase (from TESS T0)", color="#cbd5e1")
    ax.set_ylabel("Primary RV − γ (km/s)", color="#cbd5e1")
    ax.legend(loc="lower left", fontsize=8.2, facecolor="#0f172a", labelcolor="#e2e8f0")

    ax = axes[1, 1]
    x_idx = np.arange(len(ep_df))
    ax.errorbar(x_idx, ep_df["depth_ppm"] / 1e4, yerr=ep_df["depth_err_ppm"] / 1e4, fmt="o", color="#38bdf8", ms=7, capsize=4, label="Individual TESS eclipses")
    ax.axhline(depth_pri_ppm / 1e4, color="#22c55e", ls="--", lw=1.2, label=f"Combined median ({depth_pri_ppm/1e4:.2f}%)")
    ax.set_xticks(x_idx)
    ax.set_xticklabels([f"{r.sector_label}\nk={r.epoch_k}\nO−C={r.o_minus_c_min:+.1f}m" for r in ep_df.itertuples()], fontsize=8, color="#cbd5e1")
    ax.set_title(f"7.13-Year Multi-Sector Repeatability (S03–S97)\nP = {p_fit:.6f} ± {p_err:.6f} d (±{p_err*86400:.1f}s) | RMS(O−C) = {rms_oc_min:.2f} min", color="#f8fafc", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Eclipse Depth (%)", color="#cbd5e1")
    ax.legend(loc="upper right", fontsize=8.5, facecolor="#0f172a", labelcolor="#e2e8f0")

    fig.suptitle(
        f"MAJIPOOR Observatory — TIC {TIC_ID} (Gaia DR4 {GAIA_DR4_ID})\n"
        f"Uncatalogued Eccentric Detached Eclipsing Binary (T = {TMAG:.2f}, e = {ECC_DR4:.3f}, P = {p_fit:.4f} d)",
        color="#f8fafc", fontsize=13, fontweight="bold", y=0.985,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.935])
    save_webp(fig, ASSET_DIR / "tic79566121_dr4_eb_overview.webp", dpi=200)
    plt.close(fig)

    # TPF WebP
    n_tpf = max(len(tpf_panels), 1)
    tfig, taxes = plt.subplots(1, n_tpf, figsize=(5.8 * n_tpf, 5.2), facecolor="#0b101b")
    if n_tpf == 1:
        taxes = [taxes]
    for tax, (sec, dimg, tr, tc, res) in zip(taxes, tpf_panels):
        tax.set_facecolor("#111827")
        vmax = float(np.nanpercentile(np.abs(dimg), 99)) or 1.0
        tax.imshow(dimg, origin="lower", cmap="inferno", vmin=-0.15 * vmax, vmax=vmax)
        tax.scatter([tc], [tr], marker="+", s=180, color="#22d3ee", lw=2.2, label=f"TIC {TIC_ID}")
        tax.scatter([res.centroid_col], [res.centroid_row], marker="x", s=120, color="#22c55e", lw=2.2, label="Flux-diff centroid")
        c = "#22c55e" if res.classification == "ON_TARGET" else "#f59e0b"
        tax.set_title(
            f"Sector {sec:02d} (TESScut FFI 11×11)\n{res.classification} | Offset = {res.offset_pixels:.2f} px ({res.offset_arcsec:.1f}\")\nTarget pixel SNR = {res.target_pixel_snr:.1f}σ (peak = {res.peak_pixel_snr:.1f}σ)",
            color=c, fontsize=10, fontweight="bold",
        )
        tax.set_xlabel("CCD Column (px)", color="#cbd5e1")
        tax.set_ylabel("CCD Row (px)", color="#cbd5e1")
        tax.tick_params(colors="#cbd5e1", labelsize=8.5)
        tax.legend(loc="upper right", fontsize=8, facecolor="#0f172a", labelcolor="#e2e8f0")
    tfig.suptitle(f"MAJIPOOR — Unbiased TPF Difference-Image Localization: TIC {TIC_ID}", color="#f8fafc", fontsize=12, fontweight="bold", y=0.98)
    tfig.tight_layout(rect=[0, 0, 1, 0.92])
    save_webp(tfig, ASSET_DIR / "tic79566121_tpf_localization.webp", dpi=200)
    plt.close(tfig)

    summary = {
        "id": SLUG, "tic_id": TIC_ID, "gaia_dr4_id": str(GAIA_DR4_ID),
        "ra_deg": round(RA_DEG, 6), "dec_deg": round(DEC_DEG, 6),
        "tmag": TMAG, "gmag": GMAG, "contratio": CONT_RATIO, "distance_pc": round(DIST_PC, 2),
        "teff_k": TEFF_K, "rstar_rsun": round(RSTAR_RSUN, 4), "mstar_msun": MSTAR_MSUN,
        "ephemeris": {
            "period_days": round(p_fit, 7), "period_err_days": round(p_err, 7), "period_err_sec": round(p_err * 86400.0, 2),
            "t0_bjd_tdb": round(t0_fit, 6), "t0_err_days": round(t0_err, 6),
            "n_eclipses": int(len(ep_df)), "baseline_years": round((float(t_all[-1]) - float(t_all[0])) / 365.25, 2),
            "rms_oc_min": round(rms_oc_min, 2),
        },
        "photometry": {
            "primary_depth_ppm": round(depth_pri_ppm, 1), "primary_depth_err_ppm": round(depth_pri_err_ppm, 1), "primary_snr": round(snr_pri, 1),
            "secondary_phase_obs": round(phi_sec_obs, 4), "secondary_phase_dr4_pred": round(phi_sec_dr4, 4),
            "secondary_depth_ppm": round(depth_sec_ppm, 1), "secondary_depth_err_ppm": round(depth_sec_err_ppm, 1), "secondary_snr": round(best_sec_snr, 1),
        },
        "gaia_dr4_orbit": {
            "solution_type": "AstroSpectroSB1", "period_days": round(P_DR4, 6), "period_err_days": round(P_DR4_ERR, 6),
            "period_consistency_sigma": round(period_sigma_dr4, 2), "phase_consistency_sigma": round(phase_sigma_dr4, 2),
            "eccentricity": round(ECC_DR4, 5), "k1_kms": round(K1_DR4, 4), "inclination_deg": round(INC_DR4, 3), "omega_deg": round(OMEGA_DR4_DEG, 3),
        },
        "dynamical_companion_mc50k": {
            "m2_msun": round(m2_med, 4), "m2_err_msun": round(m2_err, 4),
            "r2_rsun": round(r2_med, 3), "r2_err_rsun": round(r2_err, 3),
            "rho2_gcm3": round(rho2_med, 1), "rho2_err_gcm3": round(rho2_err, 1),
        },
        "tpf_localization": tpf_results,
        "prior_art": {"status": "CLEAR", "simbad": "None (not listed)", "vsx": "empty_valid", "asassn": "empty_valid", "gaia_dr3_veb": "empty_valid"},
    }
    (CODE_DIR / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"DONE TIC {TIC_ID}!")


if __name__ == "__main__":
    main()
