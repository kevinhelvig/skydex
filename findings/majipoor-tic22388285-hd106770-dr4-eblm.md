---
id: majipoor-tic22388285-hd106770-dr4-eblm
name: "HD 106770 (TIC 22388285 / Gaia DR4 6130370305216737408): Discovery of an Uncatalogued Bright EBLM System with a Very-Low-Mass M-Dwarf Companion (0.134 M_sun, 0.167 R_sun, P = 19.455 d)"
short_description: "4.1-yr TESS + Gaia DR4 AstroSpectroSB1 discovery of a 0.134 M_sun, 0.167 R_sun eclipsing M-dwarf around the T=8.98 solar-type star HD 106770 (14.2σ eccentric secondary)"
claim: "Targeted inferior-conjunction transit search over Gaia DR4 combined astrometric-spectroscopic orbits (gaiadr4.nss_two_body_orbit, AstroSpectroSB1) reveals a previously uncatalogued 21,365 ± 52 ppm (413σ) flat-bottomed total eclipse around the bright, isolated G5V star HD 106770 (TIC 22388285; T = 8.98, G = 9.45, d = 97.34 ± 0.41 pc, Teff = 5651 ± 128 K, R* = 1.143 ± 0.059 R_sun, M* = 1.00 ± 0.12 M_sun, TIC contratio = 0.0031) across three TESS sectors spanning 4.10 years (QLP S10, SPOC 2-min S37, QLP S64; 4 primary eclipses). The linear TESS ephemeris (P = 19.4547512 ± 0.0000048 d, T0 = 2460046.994948 ± 0.000201 BJD_TDB, RMS O−C = 0.29 min) locks onto the Gaia DR4 AstroSpectroSB1 orbit (P = 19.4550 ± 0.0016 d, K1 = 9.793 ± 0.109 km/s, e = 0.1205 ± 0.0108, i = 86.41 ± 2.40 deg) in both period (0.18σ) and inferior-conjunction phase (0.21σ). Unbiased TESScut FFI flux-difference images confirm an on-target origin in Sector 64 (0.21 px / 4.3\", 46.3σ) and Sector 101 (0.47 px / 9.9\", 69.8σ), and a 14.2σ eccentric secondary occultation (ΔF/F = −856 ± 60 ppm) is detected at φ_obs = 0.4840, matching the Gaia DR4-predicted phase φ_sec = 0.4847 within 0.0007 in phase. Combining the Gaia DR4 astrometric inclination and RV semi-amplitude with the TESS eclipse depth (50,000-sample Monte Carlo) yields an absolute dynamical companion mass M2 = 0.1340 ± 0.0106 M_sun (140.3 ± 11.1 M_Jup), radius R2 = 0.167 ± 0.009 R_sun (1.63 ± 0.08 R_Jup), and bulk density ρ2 = 40.1 ± 7.3 g/cm³, making HD 106770 B a bright benchmark EBLM calibration system near the bottom of the main sequence."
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
  figure: "findings/assets/majipoor-tic22388285-hd106770-dr4-eblm/tic22388285_dr4_eblm_overview.webp"
  figure_caption: "Four-year TESS (SPOC 2-min S37 + MIT QLP S10, S64) and Gaia DR4 AstroSpectroSB1 discovery and dynamical characterization of HD 106770 B (TIC 22388285): (top-left) phase-folded flat-bottomed total primary eclipse (21,365 ± 52 ppm, 413σ, T14 ≈ 3.90 h); (top-right) 14.2σ eccentric secondary occultation (ΔF/F = −856 ± 60 ppm) at φ_obs = 0.4840 matching the DR4-predicted phase φ_sec = 0.4847; (bottom-left) Gaia DR4 AstroSpectroSB1 RV orbit (K1 = 9.79 km/s, e = 0.1205, i = 86.41 ± 2.40°) locked to TESS primary and secondary eclipses; (bottom-right) consistent eclipse depths (2.10%–2.17%) and 0.29 min RMS(O−C) across 4.10 years."

coords:
  ra_deg: 184.197669
  dec_deg: -47.742562
  epoch_mjd: null

identifiers:
  - "HD 106770"
  - "TIC 22388285"
  - "Gaia DR4 6130370305216737408"

summary_rows:
  - label: companion mass
    value: "0.1340 ± 0.0106 M_sun"
    dim: "140.3 ± 11.1 M_Jup (Gaia DR4 AstroSpectroSB1, i = 86.41 ± 2.40°)"
  - label: radius & density
    value: "0.167 ± 0.009 R_sun"
    dim: "1.63 ± 0.08 R_Jup; ρ2 = 40.1 ± 7.3 g/cm³ (VLM M-dwarf EBLM)"
  - label: 4.1-yr TESS lock
    value: "P = 19.4547512 ± 0.0000048 d"
    dim: "±0.41 s; 4 eclipses (S10, S37, S64); RMS(O−C) = 0.29 min"
  - label: DR4 orbit lock
    value: "0.18σ (P) | 0.21σ (φ)"
    dim: "K1 = 9.793 ± 0.109 km/s, e = 0.1205 ± 0.0108, ω = 101.47°"
  - label: eccentric secondary
    value: "ΔF/F = −856 ± 60 ppm (14.2σ)"
    dim: "Observed φ_obs = 0.4840 vs DR4-predicted φ_sec = 0.4847"
  - label: pixel vetting
    value: "0.21 px (S64) | 0.47 px (S101)"
    dim: "TESScut FFI flux-diff ON_TARGET (S64: 46.3σ; S101: 69.8σ)"
  - label: prior art
    value: "CLEAR (0 TOI / 0 VSX / 0 EB)"
    dim: "Absent from ExoFOP, NEA, Villanova, VSX, ASAS-SN, Gaia DR3 VEB; SIMBAD HD 106770 (otype='**', var=False)"

viewer_data: {}

reproduce:
  command: "python3 findings/code/majipoor-tic22388285-hd106770-dr4-eblm/reproduce.py"
  files:
    - path: findings/code/majipoor-tic22388285-hd106770-dr4-eblm/reproduce.py
      label: "Standalone verification, 50k-sample MC dynamical solver & figure generator (TESS SPOC/QLP + TESScut TPF)"
    - path: findings/code/majipoor-tic22388285-hd106770-dr4-eblm/epochs.csv
      label: "Individual primary eclipse mid-times, depths, SNRs, and O−C residuals across 4.10 years"
    - path: findings/code/majipoor-tic22388285-hd106770-dr4-eblm/summary.json
      label: "Machine-readable summary of all orbital, photometric, MC dynamical, TPF, and prior-art metrics"
  repo: null
  data_inputs: "Public ESA Gaia DR4 TAP (gaiadr4.nss_two_body_orbit, gaiadr4.gaia_source), STScI MAST TIC v8.2, STScI MAST S3 TESS SPOC 2-min (Sector 37) and MIT QLP FFI (Sectors 10, 64), STScI TESScut FFI cutouts (Sectors 64, 101), ExoFOP-TESS, NASA Exoplanet Archive, SIMBAD (Harvard mirror), Villanova TESS-EB, AAVSO VSX, ASAS-SN, and Gaia DR3 VEB."

credit:
  observed_by: "NASA TESS Mission (SPOC 2-min & MIT QLP FFI), ESA Gaia Mission (DR4)"
  measured_by: "Kevin Helvig (MAJIPOOR Observatory Phase 2 RV->Transit pipeline)"
  found_by: "Kevin Helvig"

data:
  survey: "TESS (SPOC, MIT QLP FFI & TESScut), Gaia DR4"
  release: "TESS Sectors 10, 37, 64, 101; Gaia DR4"
  usage_rules: "Public open-access archive products (STScI MAST, ESA Gaia Archive, ExoFOP-TESS)"

known_check:
  date: "2026-12-18"
  sources:
    - "SIMBAD (verified 2026-12-18 via https://simbad.harvard.edu: resolves to HD 106770, otype='**', is_known_eb_or_variable=False, is_known_planet=False)"
    - "ExoFOP-TESS target JSON (0 TOI, 0 CTOI)"
    - "NASA Exoplanet Archive (pscomppars & toi: 0 matches)"
    - "Villanova TESS Eclipsing Binary Catalog (not listed)"
    - "AAVSO VSX & ASAS-SN Variable Stars (60\" cone: EMPTY_VALID)"
    - "ESA Gaia DR3 vari_eclipsing_binary (source_id=6130370305216737408: EMPTY_VALID)"
    - "Literature / web search (0 papers reporting eclipses on HD 106770 or TIC 22388285)"
---

## Summary

Using the **MAJIPOOR Phase 2 RV → Transit** conjunction scanner over edge-on Gaia DR4 combined astrometric-spectroscopic orbits (`gaiadr4.nss_two_body_orbit`, `solution_type = 'AstroSpectroSB1'`), we identify **HD 106770** (`TIC 22388285`, `Gaia DR4 6130370305216737408`) as a previously uncatalogued, bright **EBLM (Eclipsing Binary with Low-Mass companion)** system (`T = 8.98`, `G = 9.45`, `d = 97.34 ± 0.41 pc`, `Teff = 5651 ± 128 K`). A very-low-mass M-dwarf companion (`M2 = 0.1340 ± 0.0106 M_sun`, `R2 = 0.167 ± 0.009 R_sun`, `ρ2 = 40.1 ± 7.3 g/cm³`) totally eclipses the solar-type primary every `19.4547512 d` on a mildly eccentric orbit (`e = 0.1205`).

**HD 106770 has no TOI, no CTOI, no Villanova TESS-EB entry, no AAVSO VSX or ASAS-SN variable record, no Gaia DR3 VEB entry, and no eclipsing-binary classification in SIMBAD.**

## Evidence & Diagnostics

1. **4.10-Year Multi-Sector TESS Photometric Lock (`QLP S10`, `SPOC 2-min S37`, `QLP S64`)**:
   - Four clean, flat-bottomed (`U-shaped`) total primary eclipses are independently detected across three sectors spanning 4.10 years (`depth = 21,365 ± 52 ppm`, `413σ`, `T14 ≈ 3.90 h`).
   - Weighted linear ephemeris: `P = 19.4547512 ± 0.0000048 d` (`±0.41 s`), `T0 = 2460046.994948 ± 0.000201 BJD_TDB`, `RMS(O − C) = 0.29 min` (`17 s`).
   - Consistent depths across all four individual eclipses (`2.10%–2.17%`), with odd/even consistency `2.02σ`.

2. **Gaia DR4 `AstroSpectroSB1` Dynamical Lock & Eccentric Secondary Occultation**:
   - The TESS linear ephemeris agrees with the independent Gaia DR4 `AstroSpectroSB1` solution (`P = 19.4550 ± 0.0016 d`, `K1 = 9.793 ± 0.109 km/s`, `e = 0.1205 ± 0.0108`, `ω = 101.47°`, `i = 86.41 ± 2.40°`, `significance = 19.37`) to `0.18σ` in period and `0.21σ` in inferior-conjunction phase.
   - Because Gaia DR4 directly measures the astrometric orbital inclination (`i = 86.41 ± 2.40°`), the companion mass is resolved without `sin i` degeneracy: a 50,000-sample Monte Carlo propagation yields **`M2 = 0.1340 ± 0.0106 M_sun` (`140.3 ± 11.1 M_Jup`)**, **`R2 = 0.167 ± 0.009 R_sun` (`1.63 ± 0.08 R_Jup`)**, and **`ρ2 = 40.1 ± 7.3 g/cm³`**.
   - Scanning the full phase-folded light curve reveals a **`14.2σ` eccentric secondary occultation (`ΔF/F = −856 ± 60 ppm`) at `φ_obs = 0.4840`**, matching the Gaia DR4-predicted secondary phase (`φ_sec = 0.5 + (2e/π) cos ω = 0.4847`) to within `0.0007` in phase (~20 minutes).

3. **Unbiased On-Target Pixel Localization & Ultra-Low Crowding**:
   - TESScut FFI 11×11 flux-difference images confirm an unambiguous on-target origin in two independent sectors:
     - **Sector 64**: `ON_TARGET`, centroid offset **`0.21 px (4.3")`**, target pixel SNR = **`46.3σ`** (`peak = 46.3σ`);
     - **Sector 101**: `ON_TARGET`, centroid offset **`0.47 px (9.9")`**, target pixel SNR = **`69.8σ`** (`peak = 69.8σ`).
   - TIC v8.2 reports `contratio = 0.003056` (0.31% contamination; nearest neighbor within 60" is `11.1"` away and `10.1 mag` fainter at `T = 19.07`).

![Unbiased TESScut FFI flux-difference images for HD 106770 in Sectors 64 and 101](findings/assets/majipoor-tic22388285-hd106770-dr4-eblm/tic22388285_tpf_localization.webp)

## Limitations & Follow-Up

- **Radius estimate & limb-darkened modeling**: `R2 = 0.167 ± 0.009 R_sun` is derived from the flat-bottomed total eclipse depth (`R2 ≈ R* sqrt(δ)` corrected for `contratio = 0.0031`). Joint physical light-curve + RV modeling (accounting for quadratic limb darkening, secondary flux ratio `~4%` in TESS band, and exact `b, e, ω`) plus high-resolution ground-based spectroscopy (e.g., HARPS/CORALIE/CHIRON on this bright `V ≈ 9.6` southern target) will yield sub-percent mass and radius precision to benchmark very-low-mass M-dwarf evolutionary models.
