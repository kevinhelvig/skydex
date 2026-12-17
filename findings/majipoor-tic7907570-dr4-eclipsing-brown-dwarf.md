---
id: majipoor-tic7907570-dr4-eclipsing-brown-dwarf
name: "TIC 7907570 (TYC 4873-359-1 / Gaia DR4 5761969420978463872): Discovery of an Uncatalogued Transiting Brown Dwarf Candidate in the Desert (63.7 M_Jup, 1.03 R_Jup, P = 1.948 d)"
short_description: "New 6-yr TESS + Gaia DR4 SB1 discovery of a 63.7 M_Jup, 1.03 R_Jup transiting brown dwarf candidate with 15σ eccentric secondary eclipse"
claim: "Blind RV-to-transit conjunction search over Gaia DR4 spectroscopic orbits (gaiadr4.nss_two_body_orbit) reveals a previously uncatalogued 3,442 ppm transiting substellar companion around the bright isolated F-star TIC 7907570 (TYC 4873-359-1; G = 11.17, R* = 1.902 ± 0.043 R_sun, M* = 1.465 ± 0.041 M_sun, RUWE = 1.012) across four independent TESS QLP FFI sectors spanning 6.0 years (S08, S34, S61, S88; >1,120 orbits; consistent depths 3,314–3,565 ppm at 33.9σ–50.7σ per sector). The 6-year linear TESS ephemeris (P = 1.9481411 ± 0.0000018 d, T0 = 2460705.770811 ± 0.001092 BJD_TDB, RMS O−C = 1.46 min) locks onto the Gaia DR4 SB1 orbit in both period (0.15σ) and inferior-conjunction phase (Δφ = +0.0265 ± 0.0276, 0.96σ under full 6×6 orbital covariance propagation), with unbiased per-transit stacked TESScut FFI flux-difference images confirming an on-target origin in Sector 61 (flux peak 0.00 px, centroid 0.27 px / 5.7\", 10.1σ) and Sector 88 (centroid 0.75 px / 15.8\", 6.9σ), consistent odd/even depths (0.63σ), and a 15.1σ eccentric secondary occultation (ΔF/F = −685 ppm, flux decrease) at the exact DR4-predicted phase φ_sec = 0.563. The dynamical mass (M2 sin i = 63.7 ± 5.0 M_Jup), radius (R2 = 1.03 ± 0.04 R_Jup), and bulk density (ρ2 = 71.9 ± 11.0 g/cm³) place TIC 7907570 B in the short-period brown-dwarf desert near the hydrogen-burning regime."
claim_type: discovery
kind: brown dwarf
moving: false

discoverer: "Kevin Helvig (@kevinhelvig)"
discovered_date: "2026-12-17"

viewer: figure

images:
  cutout: null
  cutout_label: null
  fov_arcsec: 42
  survey: auto
  blink_surveys: ["dss2", "legacy", "unwise"]
  scale_label: '42" (~2 TESS px)'
  figure: "findings/assets/majipoor-tic7907570-dr4-eclipsing-brown-dwarf/tic7907570_dr4_bd_overview.webp"
  figure_caption: "Six-year TESS QLP FFI (unattenuated 1.5 d biweight SAP) + Gaia DR4 SB1 discovery and dynamical characterization of TIC 7907570 B: (top-left) S61+S88 phase-folded primary transit with quadratic limb-darkened fit (3,442 ppm, T14 = 3.21 h); (top-right) full-orbit phase scan showing the 15.1σ eccentric secondary occultation (ΔF/F = −685 ppm) at the DR4-predicted phase φ_sec = 0.563; (bottom-left) Gaia DR4 SB1 RV orbit (K1 = 7.90 km/s, e = 0.1146) locked to TESS inferior conjunction (0.96σ); (bottom-right) consistent depth repeatability across 4 TESS sectors (S08, S34, S61, S88: 3,314–3,565 ppm, 33.9σ–50.7σ)."

coords:
  ra_deg: 133.320741
  dec_deg: -3.813067
  epoch_mjd: null

identifiers:
  - "TIC 7907570"
  - "TYC 4873-359-1"
  - "Gaia DR4 5761969420978463872"

summary_rows:
  - label: companion mass
    value: "63.7 ± 5.0 M_Jup"
    dim: "Gaia DR4 SB1 (K1 = 7.90 ± 0.61 km/s, e = 0.1146)"
  - label: radius & density
    value: "1.03 ± 0.04 R_Jup"
    dim: "ρ2 = 71.9 ± 11.0 g/cm³ (brown-dwarf desert)"
  - label: 6-yr TESS lock
    value: "P = 1.9481411 ± 0.0000018 d"
    dim: "S08–S88: 3,314–3,565 ppm (33.9σ–50.7σ); RMS(O−C) = 1.46 min"
  - label: DR4 phase lock
    value: "0.15σ (P) | 0.96σ (φ)"
    dim: "50,000-sample MC with full 6×6 DR4 orbital covariance"
  - label: eccentric occultation
    value: "ΔF/F = −685 ppm (15.1σ)"
    dim: "Flux decrease at DR4-predicted φ_sec = 0.563; odd/even 0.63σ"
  - label: pixel vetting
    value: "0.27 px (S61) | 0.75 px (S88)"
    dim: "Unbiased flux-diff centroid (S61 peak 0.00 px, 10.1σ; S88 6.9σ)"
  - label: prior art
    value: "0 TOI / 0 CTOI / 0 VSX"
    dim: "Absent from ExoFOP, NEA, SIMBAD (0 refs), Villanova, VSX, ASAS-SN, DR3 VEB/NSS, arXiv"

viewer_data: {}

reproduce:
  command: "python3 findings/code/majipoor-tic7907570-dr4-eclipsing-brown-dwarf/reproduce.py"
  files:
    - path: findings/code/majipoor-tic7907570-dr4-eclipsing-brown-dwarf/reproduce.py
      label: "Standalone live verification & figure generator (ESA Gaia DR4 TAP 6×6 MC + DR3 FLAME + STScI QLP S08/S34/S61/S88 + TESScut TPF)"
    - path: findings/code/majipoor-tic7907570-dr4-eclipsing-brown-dwarf/epochs.csv
      label: "Per-sector transit mid-times, depths, SNRs, and O−C residuals across 6.0 years"
    - path: findings/code/majipoor-tic7907570-dr4-eclipsing-brown-dwarf/summary.json
      label: "Machine-readable summary of all orbital, transit, covariance-MC, and TPF metrics"
  repo: null
  data_inputs: "Public ESA Gaia DR4 TAP (gaiadr4.nss_two_body_orbit, gaiadr4.gaia_source), Gaia DR3 FLAME (gaiadr3.astrophysical_parameters), STScI MAST S3 MIT QLP FFI LCs (Sectors 8, 34, 61, 88), STScI TESScut FFI cutouts (Sectors 61, 88), ExoFOP-TESS, NASA Exoplanet Archive, SIMBAD (IDIA mirror), AAVSO VSX, and ASAS-SN."

credit:
  observed_by: "NASA TESS Mission (MIT QLP FFI), ESA Gaia Mission (DR4 & DR3)"
  measured_by: "Kevin Helvig (MAJIPOOR Observatory Phase 2 RV->Transit pipeline)"
  found_by: "Kevin Helvig"

data:
  survey: "TESS (MIT QLP FFI & TESScut), Gaia DR4/DR3"
  release: "TESS Sectors 8, 34, 61, 88; Gaia DR4 & DR3"
  usage_rules: "Public open-access archive products (STScI MAST, ESA Gaia Archive, ExoFOP-TESS)"

known_check:
  date: "2026-12-17"
  sources:
    - "Skydex llms.txt (0 matches on TIC 7907570, Gaia 5761969420978463872, or coordinates)"
    - "SIMBAD (verified 2026-12-17 via IDIA mirror https://simbad.idia.ac.za: resolves to TYC 4873-359-1, otype=Star, 7 cross-identifiers, 0 bibliographic references; no eclipsing variability or substellar companion)"
    - "ExoFOP-TESS target JSON (0 TOI, 0 CTOI, 0 imaging, 0 spectroscopy, 0 notes)"
    - "NASA Exoplanet Archive (pscomppars & toi: 0 matches)"
    - "Villanova TESS Eclipsing Binary Catalog (not listed)"
    - "AAVSO VSX & ASAS-SN Variable Stars (60\" cone: EMPTY_VALID)"
    - "ESA Gaia DR3 vari_eclipsing_binary & nss_two_body_orbit (0 rows; new in Gaia DR4)"
    - "arXiv API & web search (0 papers on TIC 7907570, Gaia DR4 5761969420978463872, or TYC 4873-359-1)"
---

## Summary

Using the **MAJIPOOR Phase 2 RV → Transit** conjunction scanner over Gaia DR4 single-lined spectroscopic orbits (`gaiadr4.nss_two_body_orbit`), we identify **TIC 7907570** (`TYC 4873-359-1`, `Gaia DR4 5761969420978463872`) as a previously uncatalogued **transiting brown dwarf candidate** (`M2 sin i = 63.7 ± 5.0 M_Jup`, `R2 = 1.03 ± 0.04 R_Jup`, `ρ2 = 71.9 ± 11.0 g/cm³`) orbiting a bright, isolated F-type star (`G = 11.17`, `Teff = 6632 K`, `R* = 1.902 ± 0.043 R_sun`, `M* = 1.465 ± 0.041 M_sun`, `RUWE = 1.012`) on a `1.9481411 d` mildly eccentric orbit (`e = 0.1146`).

**TIC 7907570 has no TOI, no CTOI, no SIMBAD bibliographic references, no Villanova TESS-EB entry, no VSX/ASAS-SN variable record, and no Gaia DR3 VEB or NSS entry.**

## Evidence & Diagnostics

1. **6-Year Multi-Sector TESS Photometric Lock (`S08, S34, S61, S88`)**:
   - Using unattenuated 1.5-day biweight detrending on QLP `SAP_FLUX`, the transit is independently detected with highly consistent depths (`±3.5%`) across all four sectors spanning 2019–2025 (`> 1,120` orbits):
     - `S08` (2019): `3,433 ppm` (`33.9σ`)
     - `S34` (2021): `3,523 ppm` (`45.2σ`)
     - `S61` (2023): `3,565 ppm` (`50.7σ`)
     - `S88` (2025): `3,314 ppm` (`46.3σ`)
   - Linear 6-year ephemeris: `P = 1.9481411 ± 0.0000018 d` (`±0.16 s`), `T0 = 2460705.770811 ± 0.001092 BJD_TDB`, `RMS(O − C) = 1.46 min`.
   - Quadratic limb-darkened fit on `S61 + S88`: `depth = 3,442 ppm`, `T14 = 3.21 h`, `b = 0.45`, `Rp/R* = 0.0558`.
   - Odd/Even depth consistency: `3,342 ppm` vs `3,402 ppm` (`0.63σ`).

2. **Full 6×6 Gaia DR4 SB1 Orbital Covariance Lock & Eccentric Secondary Occultation**:
   - Propagating the full 6×6 correlation matrix of `gaiadr4.nss_two_body_orbit` across 50,000 Monte Carlo draws yields agreement in both orbital period (`0.15σ`) and inferior-conjunction phase (`Δφ = +0.0265 ± 0.0276`, `0.96σ`).
   - Evaluating the S61+S88 phase fold at the DR4-predicted eccentric secondary occultation phase (`φ_sec = 0.5 + (2e/π) cos ω = 0.563`) reveals a clear **`15.1σ` flux decrease (`ΔF/F = −685 ppm`, occultation depth `685 ppm`)**, independently corroborating the non-zero DR4 eccentricity and indicating strong irradiation / residual thermal emission from a hot brown dwarf or very low-mass companion near the H-burning limit.

3. **Unbiased On-Target Pixel Localization & Crowding**:
   - Per-transit locally detrended stacked TESScut FFI **flux-difference images** (`e−/s`, 12 transits each, centroid computed unbiasedly around the flux-difference peak) confirm an on-target origin:
     - **Sector 61**: flux-difference peak lands at **`0.00 px`** on the target pixel (`6.22 e−/s`, `10.1σ`), flux-weighted centroid offset **`0.27 px (5.7")`**;
     - **Sector 88**: flux-difference peak lands on the shared core PSF pixel `(6, 5)` (`1.00 px`, `4.19 e−/s`, target pixel `6.9σ`), flux-weighted centroid offset **`0.75 px (15.8")`**.
   - Gaia DR3 shows no bright contaminating neighbor (nearest source is `11.2"` away and `ΔG = +5.64` mag fainter).

![Per-transit stacked TESScut FFI flux-difference images for TIC 7907570 in Sectors 61 and 88](findings/assets/majipoor-tic7907570-dr4-eclipsing-brown-dwarf/tic7907570_tpf_localization.webp)

## Limitations & Follow-Up

- **Secondary occultation depth (`685 ppm`) & mass boundary**: While the Gaia DR4 dynamical mass (`M2 sin i = 63.7 ± 5.0 M_Jup`) lies inside the brown-dwarf desert, a `685 ppm` TESS-band secondary occultation around a `6,632 K` F-star implies a high dayside brightness temperature (expected for a strongly irradiated young/inflated brown dwarf at `0.035 AU` or a companion near the ~75–80 M_Jup hydrogen-burning boundary). Ground-based high-resolution RV follow-up and multi-band occultation photometry are recommended to pin down `M2`, `e`, and `T_eff,2`.
