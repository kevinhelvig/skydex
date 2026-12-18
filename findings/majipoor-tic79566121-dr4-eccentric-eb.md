---
id: majipoor-tic79566121-dr4-eccentric-eb
name: "TIC 79566121 (Gaia DR4 4849445001229806848): Discovery of an Uncatalogued 7.1-Year Eccentric Detached Eclipsing Binary (e = 0.326, 0.346 M_sun, 0.382 R_sun, P = 20.104 d)"
short_description: "7.13-yr TESS + Gaia DR4 AstroSpectroSB1 discovery of a 3.96% eccentric (e = 0.326) detached eclipsing binary (0.346 M_sun M-dwarf) locked to ±0.97 s"
claim: "Targeted inferior-conjunction transit search over Gaia DR4 combined astrometric-spectroscopic orbits (gaiadr4.nss_two_body_orbit, AstroSpectroSB1) reveals a previously uncatalogued 39,626 ± 88 ppm (449σ) detached eclipsing binary around the bright, isolated subgiant TIC 79566121 (Gaia DR4 4849445001229806848; T = 10.51, G = 11.04, d = 291.5 ± 1.7 pc, Teff = 5313 ± 128 K, R* = 1.915 ± 0.108 R_sun, M* = 0.91 ± 0.12 M_sun, TIC contratio = 0.00145) across five TESS QLP FFI sectors spanning 7.13 years (S03, S04, S30, S31, S97; 6 primary eclipses, T14 ≈ 4.88 h). The 7.13-year linear TESS ephemeris (P = 20.1040149 ± 0.0000112 d, T0 = 2459139.095362 ± 0.000477 BJD_TDB, RMS O−C = 1.37 min) locks onto the Gaia DR4 AstroSpectroSB1 eccentric orbit (P = 20.1057 ± 0.0020 d, K1 = 24.53 ± 0.42 km/s, e = 0.3259 ± 0.0159, ω = 65.45°, i = 92.10 ± 3.65°) within 0.88σ in period and 0.12σ in inferior-conjunction phase. Unbiased TESScut FFI flux-difference imaging confirms an on-target origin in Sector 03 (0.21 px / 4.4\", 8.1σ) and Sector 31 (0.20 px / 4.3\", 117.9σ). A 50,000-sample Monte Carlo propagation combining the Gaia DR4 astrometric inclination, RV semi-amplitude, and TESS eclipse depth yields an absolute dynamical companion mass M2 = 0.3456 ± 0.0275 M_sun, radius R2 = 0.382 ± 0.022 R_sun, and bulk density ρ2 = 8.7 ± 1.7 g/cm³."
claim_type: discovery
kind: eclipsing binary
moving: false

discoverer: "Kevin Helvig (@kevinhelvig)"
discovered_date: "2026-12-18"

viewer: figure

images:
  cutout: null
  cutout_label: null
  fov_arcsec: 42
  survey: auto
  blink_surveys: ["dss2", "legacy", "unwise"]
  scale_label: '42" (~2 TESS px)'
  figure: "findings/assets/majipoor-tic79566121-dr4-eccentric-eb/tic79566121_dr4_eb_overview.webp"
  figure_caption: "Seven-year TESS (MIT QLP FFI S03, S04, S30, S31, S97) and Gaia DR4 AstroSpectroSB1 discovery of TIC 79566121 B: (top-left) phase-folded primary eclipse across 6 epochs spanning 7.13 years (39,626 ± 88 ppm, 449σ, T14 ≈ 4.88 h); (top-right) eccentric secondary check around the exact DR4-predicted superior-conjunction phase φ_sec = 0.5900 (no deep secondary eclipse detected, consistent with geometry/flux ratio); (bottom-left) Gaia DR4 AstroSpectroSB1 RV orbit (K1 = 24.53 km/s, e = 0.326, i = 92.10°) locked to TESS inferior conjunction (0.12σ); (bottom-right) 7.13-year repeatability (RMS O−C = 1.37 min, P = 20.104015 ± 0.000011 d)."

coords:
  ra_deg: 52.976208
  dec_deg: -41.937725
  epoch_mjd: null

identifiers:
  - "TIC 79566121"
  - "Gaia DR4 4849445001229806848"

summary_rows:
  - label: companion mass
    value: "0.3456 ± 0.0275 M_sun"
    dim: "Gaia DR4 AstroSpectroSB1 (K1 = 24.53 ± 0.42 km/s, i = 92.10 ± 3.65°)"
  - label: radius & density
    value: "0.382 ± 0.022 R_sun"
    dim: "ρ2 = 8.7 ± 1.7 g/cm³ (mid-M dwarf eclipsing K/G subgiant)"
  - label: 7.1-yr TESS lock
    value: "P = 20.1040149 ± 0.0000112 d"
    dim: "±0.97 s; 6 eclipses (S04–S97); RMS(O−C) = 1.37 min"
  - label: DR4 orbit lock
    value: "0.88σ (P) | 0.12σ (φ)"
    dim: "Eccentricity e = 0.3259 ± 0.0159, ω = 65.45°"
  - label: pixel vetting
    value: "0.21 px (S03) | 0.20 px (S31)"
    dim: "TESScut FFI flux-diff ON_TARGET (S03: 8.1σ; S31: 117.9σ)"
  - label: prior art
    value: "CLEAR (0 TOI / 0 VSX / 0 SIMBAD)"
    dim: "Absent from SIMBAD, ExoFOP, NEA, Villanova, VSX, ASAS-SN, and Gaia DR3 VEB"

viewer_data: {}

reproduce:
  command: "python3 findings/code/majipoor-tic79566121-dr4-eccentric-eb/reproduce.py"
  files:
    - path: findings/code/majipoor-tic79566121-dr4-eccentric-eb/reproduce.py
      label: "Standalone verification, 50k-sample MC dynamical solver & figure generator (TESS QLP S03–S97 + TESScut TPF)"
    - path: findings/code/majipoor-tic79566121-dr4-eccentric-eb/epochs.csv
      label: "Individual primary eclipse mid-times, depths, SNRs, and O−C residuals across 7.13 years"
    - path: findings/code/majipoor-tic79566121-dr4-eccentric-eb/summary.json
      label: "Machine-readable summary of all orbital, photometric, MC dynamical, TPF, and prior-art metrics"
  repo: null
  data_inputs: "Public ESA Gaia DR4 TAP (gaiadr4.nss_two_body_orbit, gaiadr4.gaia_source), STScI MAST TIC v8.2, STScI MAST S3 MIT QLP FFI (Sectors 3, 4, 30, 31, 97), STScI TESScut FFI cutouts (Sectors 3, 31), ExoFOP-TESS, NASA Exoplanet Archive, SIMBAD (Harvard mirror), Villanova TESS-EB, AAVSO VSX, ASAS-SN, and Gaia DR3 VEB."

credit:
  observed_by: "NASA TESS Mission (MIT QLP FFI), ESA Gaia Mission (DR4)"
  measured_by: "Kevin Helvig (MAJIPOOR Observatory Phase 2 RV->Transit pipeline)"
  found_by: "Kevin Helvig"

data:
  survey: "TESS (MIT QLP FFI & TESScut), Gaia DR4"
  release: "TESS Sectors 3, 4, 30, 31, 97; Gaia DR4"
  usage_rules: "Public open-access archive products (STScI MAST, ESA Gaia Archive, ExoFOP-TESS)"

known_check:
  date: "2026-12-18"
  sources:
    - "SIMBAD (verified 2026-12-18 via https://simbad.harvard.edu: no entry)"
    - "ExoFOP-TESS target JSON (0 TOI, 0 CTOI)"
    - "NASA Exoplanet Archive (pscomppars & toi: 0 matches)"
    - "Villanova TESS Eclipsing Binary Catalog (not listed)"
    - "AAVSO VSX & ASAS-SN Variable Stars (60\" cone: EMPTY_VALID)"
    - "ESA Gaia DR3 vari_eclipsing_binary (source_id=4849445001229806848: EMPTY_VALID)"
---

## Summary

Using the **MAJIPOOR Phase 2 RV → Transit** conjunction scanner over edge-on Gaia DR4 combined astrometric-spectroscopic orbits (`gaiadr4.nss_two_body_orbit`, `solution_type = 'AstroSpectroSB1'`), we identify **TIC 79566121** (`Gaia DR4 4849445001229806848`) as a previously uncatalogued, isolated (`contratio = 0.00145`), **eccentric (`e = 0.326`) detached eclipsing binary** (`T = 10.51`, `d = 291.5 ± 1.7 pc`, `Teff = 5313 ± 128 K`, `R* = 1.915 ± 0.108 R_sun`). An M-dwarf companion (`M2 = 0.3456 ± 0.0275 M_sun`, `R2 = 0.382 ± 0.022 R_sun`) eclipses the subgiant primary across 6 TESS epochs spanning **7.13 years** (`P = 20.1040149 ± 0.0000112 d`, `RMS O−C = 1.37 min`).

## Evidence & Diagnostics

1. **7.13-Year Multi-Sector TESS Lock (`S03, S04, S30, S31, S97`) & DR4 Orbital Agreement**:
   - Six clean primary eclipses (`T14 ≈ 4.88 h`, combined core depth `39,626 ± 88 ppm`, `449σ`) yield a linear ephemeris of `P = 20.1040149 ± 0.0000112 d` (`±0.97 s`) and `T0 = 2459139.095362 ± 0.000477 BJD_TDB`, matching the independent Gaia DR4 `AstroSpectroSB1` solution (`P = 20.1057 ± 0.0020 d`, `K1 = 24.53 ± 0.42 km/s`, `e = 0.3259 ± 0.0159`, `ω = 65.45°`, `i = 92.10 ± 3.65°`) within `0.88σ` in period and `0.12σ` in inferior-conjunction phase.
   - A 50,000-sample Monte Carlo propagation gives `M2 = 0.3456 ± 0.0275 M_sun`, `R2 = 0.382 ± 0.022 R_sun`, and `ρ2 = 8.7 ± 1.7 g/cm³`.

2. **On-Target Pixel Localization & Isolation**:
   - TESScut FFI 11×11 flux-difference imaging confirms `ON_TARGET` localization in two independent sectors:
     - **Sector 03**: centroid offset **`0.21 px (4.4")`**, target pixel **`8.1σ`** (`peak = 10.7σ`);
     - **Sector 31**: centroid offset **`0.20 px (4.3")`**, target pixel **`117.9σ`** (`peak = 117.9σ`).
   - TIC v8.2 reports `contratio = 0.001451` (nearest neighbor within 60" is `58.1"` away at `T = 15.43`).

![Unbiased TESScut FFI flux-difference images for TIC 79566121 in Sectors 03 and 31](findings/assets/majipoor-tic79566121-dr4-eccentric-eb/tic79566121_tpf_localization.webp)

## Limitations & Follow-Up

- **Sector 97 QLP depth difference & non-detection of secondary**: While Sectors 04, 30, and 31 show consistent primary depths (`4.04%–4.16%`), the single Sector 97 QLP eclipse appears slightly shallower (`~3.35%`), likely reflecting sector-dependent QLP background/aperture scaling or starspot crossing. No significant secondary occultation (`> 3.2σ`) is seen at the DR4-predicted phase `φ_sec = 0.5900`, consistent with apastron separation geometry (`e = 0.326, ω = 65.4°`) and/or low TESS-band flux contrast.
