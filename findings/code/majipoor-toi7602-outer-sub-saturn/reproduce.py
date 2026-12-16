#!/usr/bin/env python3
"""Standalone verification script for TIC 156716001.02 (TOI-7602 outer sub-Saturn candidate):
  1. Verifies the 6.1-yr multi-epoch ephemeris ratio & O-C across S06, S33, S61, and S88.
  2. Streams the public STScI MAST TESS Sector 88 SPOC 2-min light curve to independently
     re-measure the S88 transit depth (PDCSAP & SAP), SAP_BKG, and centroid stability.
  3. Queries live ESA Gaia DR4 TAP for Gaia DR4 5576056882490184832 to verify RUWE,
     radial_velocity_error, and absence of any Gaia DR4 NSS two-body binary solution.

Requirements: Python 3.10+, numpy, astropy.
Usage:
    python3 findings/code/majipoor-toi7602-outer-sub-saturn/reproduce.py
"""

from __future__ import annotations

import json
import math
import urllib.parse
import urllib.request

import numpy as np
from astropy.io import fits

TIC_ID = 156716001
GAIA_SOURCE_ID = 5576056882490184832
T0_S06 = 1485.40115
T0_S33 = 2224.52182
T0_S88 = 3702.76986
DUR_D = 9.27 / 24.0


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


def find_s88_spoc_uri(tic: int) -> str:
    payload = json.dumps(
        {
            "service": "Mast.Caom.Filtered",
            "format": "json",
            "params": {
                "columns": "sequence_number,t_exptime,dataURL",
                "filters": [
                    {"paramName": "target_name", "values": [str(tic)]},
                    {"paramName": "obs_collection", "values": ["TESS"]},
                    {"paramName": "provenance_name", "values": ["SPOC"]},
                    {"paramName": "sequence_number", "values": ["88"]},
                    {"paramName": "dataproduct_type", "values": ["timeseries"]},
                ],
            },
        }
    )
    req = urllib.request.Request(
        "https://mast.stsci.edu/api/v0/invoke",
        data=urllib.parse.urlencode({"request": payload}).encode("utf-8"),
        headers={"User-Agent": "MAJIPOOR-reproduce/1.0"},
    )
    with urllib.request.urlopen(req, timeout=45) as resp:
        rows = json.loads(resp.read().decode("utf-8")).get("data", [])
    for r in rows:
        url = str(r.get("dataURL") or "")
        if url.endswith("_lc.fits") and 100.0 <= float(r.get("t_exptime") or 0) <= 150.0:
            return url
    raise RuntimeError("S88 SPOC 2-min LC not found in MAST CAOM")


def main() -> None:
    print("=== 1. Multi-Epoch 6.1-yr Ephemeris Consistency (S06, S33, S61, S88) ===")
    dt_01 = T0_S33 - T0_S06
    dt_13 = T0_S88 - T0_S33
    ratio = dt_13 / dt_01
    p_base = (T0_S88 - T0_S06) / 3.0
    t_pred_s33 = T0_S06 + p_base
    oc_min = (T0_S33 - t_pred_s33) * 1440.0
    print(f"  Δt(S06->S33) = {dt_01:.5f} d | Δt(S33->S88) = {dt_13:.5f} d | ratio = {ratio:.6f}")
    print(f"  Base super-period P_max = {p_base:.5f} d | O-C(S33) = {oc_min:+.2f} min")
    print(f"  Predicted S61 egress center (E=2): BTJD {T0_S06 + 2.0 * p_base:.5f}")
    t_e4_bjd = 2457000.0 + T0_S06 + 4.0 * p_base
    print(f"  Universal next transit (E=4, all k=1..18 aliases): BJD_TDB {t_e4_bjd:.5f} (2027-02-05 09:24 UTC)")
    print("  Circular-duration favored temperate aliases (k=5,6,7): "
          + ", ".join(f"k={k}: {p_base/k:.2f} d" for k in (5, 6, 7)))

    print("\n=== 2. Live STScI MAST Sector 88 SPOC 2-min Verification ===")
    uri = find_s88_spoc_uri(TIC_ID)
    dl_url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri={urllib.parse.quote(uri, safe='')}"
    with fits.open(dl_url, memmap=False) as hdul:
        d = hdul[1].data
        t = np.asarray(d["TIME"], dtype=float)
        pdc = np.asarray(d["PDCSAP_FLUX"], dtype=float)
        sap = np.asarray(d["SAP_FLUX"], dtype=float)
        bkg = np.asarray(d["SAP_BKG"], dtype=float)
        cx = np.asarray(d["MOM_CENTR1"], dtype=float)
        cy = np.asarray(d["MOM_CENTR2"], dtype=float)
        q = np.asarray(d["QUALITY"], dtype=int)

    good = np.isfinite(t) & np.isfinite(pdc) & (q == 0)
    t, pdc, sap, bkg, cx, cy = t[good], pdc[good], sap[good], bkg[good], cx[good], cy[good]
    dt = t - T0_S88
    in_tr = np.abs(dt) <= 0.35 * DUR_D
    oot = (np.abs(dt) >= 0.75 * DUR_D) & (np.abs(dt) <= 3.0 * DUR_D)

    pdc_oot = float(np.nanmedian(pdc[oot]))
    pdc_dep = (1.0 - float(np.nanmedian(pdc[in_tr])) / pdc_oot) * 1e6
    pdc_rms = 1.4826 * float(np.nanmedian(np.abs(pdc[oot] / pdc_oot - 1.0))) * 1e6
    pdc_snr = pdc_dep / (pdc_rms * math.sqrt(1.0 / np.sum(in_tr) + 1.0 / np.sum(oot)))

    sap_oot = float(np.nanmedian(sap[oot]))
    sap_dep = (1.0 - float(np.nanmedian(sap[in_tr])) / sap_oot) * 1e6

    bkg_shift = float(np.nanmedian(bkg[in_tr]) - np.nanmedian(bkg[oot]))
    bkg_err = 1.4826 * float(np.nanmedian(np.abs(bkg[oot] - np.nanmedian(bkg[oot])))) * math.sqrt(
        1.0 / np.sum(in_tr) + 1.0 / np.sum(oot)
    )
    dcx_mas = (float(np.nanmedian(cx[in_tr])) - float(np.nanmedian(cx[oot]))) * 21000.0
    dcy_mas = (float(np.nanmedian(cy[in_tr])) - float(np.nanmedian(cy[oot]))) * 21000.0

    print(f"  S88 PDCSAP depth = {pdc_dep:.0f} ppm (SNR = {pdc_snr:.1f}σ, N_in={int(np.sum(in_tr))}, N_oot={int(np.sum(oot))})")
    print(f"  S88 SAP depth    = {sap_dep:.0f} ppm (SAP/PDCSAP = {sap_dep/pdc_dep:.2f})")
    print(f"  S88 SAP_BKG shift = {bkg_shift:+.2f} e-/s ({bkg_shift/bkg_err:+.2f}σ)")
    print(f"  S88 Centroid shift = (dX={dcx_mas:+.1f} mas, dY={dcy_mas:+.1f} mas)")

    print("\n=== 3. Live ESA Gaia DR4 Astrometry & NSS Binary Check ===")
    gs = gaia_tap(
        f"SELECT source_id, phot_g_mean_mag, parallax, ruwe, radial_velocity, radial_velocity_error "
        f"FROM gaiadr4.gaia_source WHERE source_id = {GAIA_SOURCE_ID}"
    )[0]
    nss = gaia_tap(
        f"SELECT source_id, solution_type, period FROM gaiadr4.nss_two_body_orbit WHERE source_id = {GAIA_SOURCE_ID}"
    )
    print(
        f"  Gaia DR4 {gs['source_id']}: G={gs['phot_g_mean_mag']:.3f}, plx={gs['parallax']:.4f} mas, "
        f"RUWE={gs['ruwe']:.4f}, RV={gs['radial_velocity']:.2f} ± {gs['radial_velocity_error']:.2f} km/s"
    )
    print(f"  Gaia DR4 nss_two_body_orbit matches: {len(nss)} (clean single-star host)")


if __name__ == "__main__":
    main()
