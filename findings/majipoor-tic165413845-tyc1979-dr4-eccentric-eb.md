---
id: majipoor-tic165413845-tyc1979-dr4-eccentric-eb
name: "TYC 1979-99-1 (TIC 165413845 / Gaia DR4 735368430517445120): Discovery of an Uncatalogued High-Eccentricity Total Eclipsing Binary (e = 0.524, 0.253 M_sun, 0.265 R_sun, P = 16.654 d)"
short_description: "TESS S48 + Gaia DR4 discovery of an 8.13% flat-bottomed eccentric (e=0.524) eclipsing binary (0.253 M_sun)"
claim: "Targeted inferior-conjunction transit search over Gaia DR4 combined astrometric-spectroscopic orbits (gaiadr4.nss_two_body_orbit, AstroSpectroSB1) reveals a previously uncatalogued 81,278 ± 362 ppm (225σ) flat-bottomed total eclipse around the isolated solar-type star TYC 1979-99-1 (TIC 165413845; T = 11.68, G = 12.10, d = 269.5 ± 3.0 pc, Teff = 5708 ± 139 K, R* = 0.928 ± 0.052 R_sun, M* = 1.02 ± 0.13 M_sun, TIC contratio = 0.00027) in TESS Sector 48 (2 total eclipses separated by P_TESS = 16.65418 ± 0.00071 d, T0 = 2459618.13235 ± 0.00050 BJD_TDB, T14 ≈ 2.50 h). The TESS eclipse separation and epoch lock onto the Gaia DR4 AstroSpectroSB1 high-eccentricity orbit (P = 16.6563 ± 0.0018 d, K1 = 20.85 ± 0.87 km/s, e = 0.5242 ± 0.0314, ω = 149.15°, i = 85.45 ± 8.78°) within 1.10σ in period and 1.27σ in inferior-conjunction phase. Unbiased TESScut FFI flux-difference imaging in Sector 48 confirms an on-target origin (0.66 px / 13.8\", target pixel 5.4σ, peak 11.1σ; nearest TIC neighbor is 55.2\" away at T = 20.46). A 50,000-sample Monte Carlo propagation combining the Gaia DR4 astrometric inclination, RV semi-amplitude, and TESS total eclipse depth yields an absolute dynamical companion mass M2 = 0.2531 ± 0.0252 M_sun, radius R2 = 0.265 ± 0.015 R_sun, and bulk density ρ2 = 19.2 ± 3.9 g/cm³."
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
  figure: "findings/assets/majipoor-tic165413845-tyc1979-dr4-eccentric-eb/tic165413845_dr4_eb_overview.webp"
  figure_caption: "TESS Sector 48 (MIT QLP FFI) and Gaia DR4 AstroSpectroSB1 discovery of TYC 1979-99-1 B (TIC 165413845): (top-left) phase-folded flat-bottomed total primary eclipse (81,278 ± 362 ppm, 225σ, T14 ≈ 2.50 h); (top-right) high-eccentricity secondary occultation window near the exact DR4-predicted phase φ_sec = 0.2137 (which falls in the Sector 48 mid-sector downlink gap); (bottom-left) Gaia DR4 AstroSpectroSB1 RV orbit (K1 = 20.85 km/s, e = 0.524, i = 85.45°) locked to TESS inferior conjunction; (bottom-right) full Sector 48 light curve showing both total eclipses separated by 16.6542 d."

coords:
  ra_deg: 159.706323
  dec_deg: 29.706003
  epoch_mjd: null

identifiers:
  - "TYC 1979-99-1"
  - "TIC 165413845"
  - "Gaia DR4 735368430517445120"

summary_rows:
  - label: companion mass
    value: "0.2531 ± 0.0252 M_sun"
    dim: "Gaia DR4 AstroSpectroSB1 (K1 = 20.85 ± 0.87 km/s, i = 85.45 ± 8.78°)"
  - label: radius & density
    value: "0.265 ± 0.015 R_sun"
    dim: "ρ2 = 19.2 ± 3.9 g/cm³ (mid-M dwarf total eclipse)"
  - label: TESS S48 lock
    value: "P = 16.65418 ± 0.00071 d"
    dim: "2 flat-bottomed total eclipses (8.13%, 225σ, T14 ≈ 2.50 h)"
  - label: DR4 orbit lock
    value: "1.10σ (P) | 1.27σ (φ)"
    dim: "High eccentricity e = 0.5242 ± 0.0314, ω = 149.15°"
  - label: pixel vetting
    value: "0.66 px (13.8\", S48)"
    dim: "TESScut FFI flux-diff ON_TARGET (contratio = 0.00027; nearest star 55.2\")"
  - label: prior art
    value: "CLEAR (0 TOI / 0 VSX / 0 EB)"
    dim: "Absent from ExoFOP, NEA, Villanova, VSX, ASAS-SN, Gaia DR3 VEB; SIMBAD TYC 1979-99-1 (PM*, var=False)"

viewer_data: {}

reproduce:
  command: "python3 findings/code/majipoor-tic165413845-tyc1979-dr4-eccentric-eb/reproduce.py"
  files:
    - path: findings/code/majipoor-tic165413845-tyc1979-dr4-eccentric-eb/reproduce.py
      label: "Standalone verification, 50k-sample MC dynamical solver & figure generator (TESS QLP S48 + TESScut TPF)"
    - path: findings/code/majipoor-tic165413845-tyc1979-dr4-eccentric-eb/epochs.csv
      label: "Individual primary eclipse mid-times, depths, and SNRs in Sector 48"
    - path: findings/code/majipoor-tic165413845-tyc1979-dr4-eccentric-eb/summary.json
      label: "Machine-readable summary of all orbital, photometric, MC dynamical, TPF, and prior-art metrics"
  repo: null
  data_inputs: "Public ESA Gaia DR4 TAP (gaiadr4.nss_two_body_orbit, gaiadr4.gaia_source), STScI MAST TIC v8.2, STScI MAST S3 MIT QLP FFI (Sector 48), STScI TESScut FFI cutout (Sector 48), ExoFOP-TESS, NASA Exoplanet Archive, SIMBAD (Harvard mirror), Villanova TESS-EB, AAVSO VSX, ASAS-SN, and Gaia DR3 VEB."

credit:
  observed_by: "NASA TESS Mission (MIT QLP FFI), ESA Gaia Mission (DR4)"
  measured_by: "Kevin Helvig (MAJIPOOR Observatory Phase 2 RV->Transit pipeline)"
  found_by: "Kevin Helvig"

data:
  survey: "TESS (MIT QLP FFI & TESScut), Gaia DR4"
  release: "TESS Sector 48; Gaia DR4"
  usage_rules: "Public open-access archive products (STScI MAST, ESA Gaia Archive, ExoFOP-TESS)"

known_check:
  date: "2026-12-18"
  sources:
    - "SIMBAD (verified 2026-12-18 via https://simbad.harvard.edu: resolves to TYC 1979-99-1, otype=PM*, is_known_eb_or_variable=False, is_known_planet=False)"
    - "ExoFOP-TESS target JSON (0 TOI, 0 CTOI)"
    - "NASA Exoplanet Archive (pscomppars & toi: 0 matches)"
    - "Villanova TESS Eclipsing Binary Catalog (not listed)"
    - "AAVSO VSX & ASAS-SN Variable Stars (60\" cone: EMPTY_VALID)"
    - "ESA Gaia DR3 vari_eclipsing_binary (source_id=735368430517445120: EMPTY_VALID)"
    - "OpenAlex & arXiv literature search (2026-12-18: 0 works for TYC 1979-99-1, TIC 165413845, or Gaia DR4 735368430517445120)"
    - "Skydex internal deduplication (0 matches across 1,575 existing findings)"
---

## Summary

Using the **MAJIPOOR Phase 2 RV → Transit** conjunction scanner over edge-on Gaia DR4 combined astrometric-spectroscopic orbits (`gaiadr4.nss_two_body_orbit`, `solution_type = 'AstroSpectroSB1'`), we identify **TYC 1979-99-1** (`TIC 165413845`, `Gaia DR4 735368430517445120`) as a previously uncatalogued, ultra-isolated (`contratio = 0.00027`), **high-eccentricity (`e = 0.524`) total eclipsing binary** (`T = 11.68`, `d = 269.5 ± 3.0 pc`, `Teff = 5708 ± 139 K`). A mid-M dwarf companion (`M2 = 0.2531 ± 0.0252 M_sun`, `R2 = 0.265 ± 0.015 R_sun`) produces two razor-sharp, flat-bottomed (`8.13%`, `225σ`, `T14 ≈ 2.50 h`) total eclipses in TESS Sector 48.

## Evidence & Diagnostics

1. **TESS Sector 48 Photometry & Gaia DR4 Orbital Lock**:
   - Two flat-bottomed total primary eclipses at `BTJD 2618.1324` and `2634.7865` yield `P_TESS = 16.65418 ± 0.00071 d` and `depth = 81,278 ± 362 ppm` (`225σ`), agreeing with the independent Gaia DR4 `AstroSpectroSB1` orbit (`P = 16.6563 ± 0.0018 d`, `K1 = 20.85 ± 0.87 km/s`, `e = 0.5242 ± 0.0314`, `ω = 149.15°`, `i = 85.45 ± 8.78°`) within `1.10σ` in period and `1.27σ` in inferior-conjunction phase.
   - A 50,000-sample Monte Carlo propagation gives `M2 = 0.2531 ± 0.0252 M_sun`, `R2 = 0.265 ± 0.015 R_sun`, and `ρ2 = 19.2 ± 3.9 g/cm³`.

2. **On-Target Pixel Localization & Extreme Isolation**:
   - TESScut FFI 11×11 flux-difference imaging in Sector 48 confirms `ON_TARGET` localization (`0.66 px / 13.8"`, target pixel `5.4σ`, peak `11.1σ`).
   - TIC v8.2 reports `contratio = 0.000272`; the nearest cataloged star within 60" is `55.2"` away at `T = 20.46` (`ΔT = +8.8 mag`).

![Unbiased TESScut FFI flux-difference image for TYC 1979-99-1 in Sector 48](findings/assets/majipoor-tic165413845-tyc1979-dr4-eccentric-eb/tic165413845_tpf_localization.webp)

## Limitations & Follow-Up

- **Single-sector baseline & secondary gap**: Only TESS Sector 48 is currently available (`2` primary eclipses), and the exact Gaia DR4-predicted eccentric secondary occultation phase (`φ_sec = 0.2137`) falls inside the Sector 48 mid-sector downlink gap (`BTJD 2621.6–2626.2`). Future TESS sectors or ground-based timing of a single primary/secondary eclipse will refine `P` to `< 10^-5 d` and directly constrain `e cos ω`.
