#!/usr/bin/env python3
"""Standalone reproducibility script for the MAJIPOOR Batch 1 TESS EA sample.

Downloads public TESS SPOC 2-min or QLP FFI light curves directly from STScI MAST S3
and queries ESA Gaia DR4 TAP (vari_eclipsing_binary & nss_two_body_orbit) to verify:
  1. Primary eclipse core/box depths and phase-folded SNR at the published ephemeris.
  2. Full-phase [0.06, 0.94] secondary eclipse scan and 3-sigma upper limit.
  3. Zero entries in gaiadr4.vari_eclipsing_binary and independent Gaia DR4 SB1 orbits.

Dependencies: numpy, requests, astropy (no local caches or private packages required).
Usage:
    python3 findings/code/majipoor-tess-four-eclipsing-variables/reproduce.py
    python3 findings/code/majipoor-tess-four-eclipsing-variables/reproduce.py --tic 88338227
"""

from __future__ import annotations

import argparse
import csv
import io
import re
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

STPUBDATA = "https://stpubdata.s3.amazonaws.com"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def _fetch_s3_fits(session: requests.Session, tic_id: int, sector: int) -> tuple[bytes, str]:
    """Fetch public SPOC 2-min (preferred) or QLP FFI light curve FITS from STScI S3."""
    tic16 = f"{tic_id:016d}"
    sub = f"{tic16[0:4]}/{tic16[4:8]}/{tic16[8:12]}/{tic16[12:16]}/"
    candidates = [
        (f"tess/public/tid/s{sector:04d}/{sub}", "-s_lc.fits", "spoc"),
        (f"mast/hlsp/qlp/s{sector:04d}/{sub}", "_llc.fits", "qlp"),
    ]
    for prefix, suffix, source in candidates:
        r = session.get(
            f"{STPUBDATA}/",
            params={"list-type": "2", "prefix": prefix},
            timeout=20,
        )
        r.raise_for_status()
        keys = re.findall(r"<Key>([^<]+)</Key>", r.text)
        matches = [k for k in keys if k.endswith(suffix)]
        if matches:
            f_resp = session.get(f"{STPUBDATA}/{matches[0]}", timeout=60)
            f_resp.raise_for_status()
            return f_resp.content, source
    raise FileNotFoundError(f"No public SPOC/QLP light curve found for TIC {tic_id} S{sector}")


def _extract_lc(raw_bytes: bytes, source: str) -> tuple[np.ndarray, np.ndarray]:
    with fits.open(io.BytesIO(raw_bytes)) as hdul:
        d = hdul[1].data
        cols = set(d.columns.names or [])
        t = np.asarray(d["TIME"], dtype=np.float64) + 2457000.0
        q = np.asarray(d["QUALITY"], dtype=np.int64)
        if source == "qlp":
            col = "SYS_RM_FLUX" if "SYS_RM_FLUX" in cols else "DET_FLUX"
            f = np.asarray(d[col], dtype=np.float64)
        else:
            f = np.asarray(d["PDCSAP_FLUX"], dtype=np.float64)
    good = (q == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0)
    t = t[good]
    f = f[good]
    f = f / float(np.nanmedian(f))
    return t, f


def _verify_target(session: requests.Session, row: dict[str, str], max_sectors: int) -> None:
    tic_id = int(row["tic_id"])
    sectors = [int(s) for s in row["sectors"].split(";")][:max_sectors]
    period = float(row["period_days"])
    t0 = float(row["t0_bjd_tdb"])
    t14_d = float(row["t14_pri_hours"]) / 24.0

    t_all, f_all = [], []
    src_used = "?"
    for sec in sectors:
        raw, src_used = _fetch_s3_fits(session, tic_id, sec)
        ts, fs = _extract_lc(raw, src_used)
        t_all.append(ts)
        f_all.append(fs)
    t = np.concatenate(t_all)
    f = np.concatenate(f_all)

    ph_sym = ((t - t0 + 0.5 * period) % period) - 0.5 * period
    ph = ((t - t0) / period) % 1.0
    oot = np.abs(ph_sym) > max(1.5 * t14_d, 0.05 * period)
    oot_med = float(np.nanmedian(f[oot]))
    oot_rms = float(1.4826 * np.nanmedian(np.abs(f[oot] - oot_med)))

    box = np.abs(ph_sym) <= 0.5 * t14_d
    core = np.abs(ph_sym) <= 0.25 * t14_d
    box_depth_pct = (oot_med - float(np.nanmedian(f[box]))) * 100.0
    core_depth_pct = (oot_med - float(np.nanmedian(f[core]))) * 100.0
    pri_snr = (box_depth_pct / 100.0) / (oot_rms / np.sqrt(max(int(np.sum(box)), 1)))

    # Full-phase secondary scan [0.06, 0.94]
    best_snr, best_ph, best_ppm = 0.0, 0.5, 0.0
    for pc in np.linspace(0.06, 0.94, 221):
        m = np.abs(ph - pc) <= (0.5 * t14_d / period)
        n = int(np.sum(m))
        if n >= 15:
            d = oot_med - float(np.nanmedian(f[m]))
            snr = d / (oot_rms / np.sqrt(n))
            if snr > best_snr:
                best_snr, best_ph, best_ppm = snr, float(pc), d * 1e6

    print(
        f"TIC {tic_id:>9d} ({src_used.upper():4s} {sectors}) | P={period:.6f} d | "
        f"box={box_depth_pct:.2f}% core={core_depth_pct:.2f}% (SNR={pri_snr:.1f}) | "
        f"max sec [0.06-0.94]: {best_ppm:.0f} ppm @ ph={best_ph:.3f} ({best_snr:.1f}σ)"
    )


def _check_gaia_dr4(session: requests.Session, source_ids: list[str]) -> None:
    sids = ",".join(source_ids)
    for tbl, cols in [
        ("gaiadr4.vari_eclipsing_binary", "source_id"),
        (
            "gaiadr4.nss_two_body_orbit",
            "source_id,solution_type,period,period_error,eccentricity,semi_amplitude_primary,significance",
        ),
    ]:
        r = session.post(
            GAIA_TAP,
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": f"SELECT {cols} FROM {tbl} WHERE source_id IN ({sids})",
            },
            timeout=30,
        )
        r.raise_for_status()
        lines = [ln for ln in r.text.strip().splitlines() if ln.strip()]
        print(f"[Gaia DR4 TAP] {tbl}: {max(0, len(lines) - 1)} match(es)")
        for ln in lines[1:]:
            print(f"  {ln}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce MAJIPOOR Batch 1 TESS EA measurements.")
    parser.add_argument("--tic", type=int, default=None, help="Verify a single TIC ID.")
    parser.add_argument(
        "--max-sectors",
        type=int,
        default=3,
        help="Maximum sectors to stream per target (default: 3).",
    )
    args = parser.parse_args()

    catalog_path = Path(__file__).resolve().parent / "catalog.csv"
    with catalog_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))

    if args.tic is not None:
        rows = [r for r in rows if int(r["tic_id"]) == args.tic]
        if not rows:
            raise SystemExit(f"TIC {args.tic} not found in {catalog_path.name}")

    session = requests.Session()
    session.headers["User-Agent"] = "MAJIPOOR-Skydex-Reproduce/1.0"
    for row in rows:
        _verify_target(session, row, max_sectors=args.max_sectors)

    gaia_ids = [r["gaia_dr3_id"].split()[-1] for r in rows]
    _check_gaia_dr4(session, gaia_ids)


if __name__ == "__main__":
    main()
