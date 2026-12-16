---
id: majipoor-tess-four-eclipsing-variables
name: "Four Previously Uncatalogued TESS Eclipsing Variables (Lead: TIC 410280277)"
batch_count: 4
short_description: "Four detached eclipsing variables found in multi-sector TESS photometry, led by a 6.1-yr Gaia DR4 SB1 system"
claim: "Four bright TESS targets (T = 10.07–13.22) exhibit previously uncatalogued multi-sector detached eclipsing variability (EA), with pixel-level TPF localization favoring on-target origins and the lead system (TIC 410280277) independently corroborated by a Gaia DR3/DR4 SB1 orbit."
claim_type: new discovery
kind: eclipsing variable
moving: false

discoverer: "Kevin Helvig (@kevinhelvig)"
discovered_date: "2026-12-16"

viewer: figure

images:
  cutout: null
  cutout_label: null
  fov_arcsec: 42
  survey: auto
  blink_surveys: ["dss2", "legacy", "unwise"]
  scale_label: '42" (~2 TESS px)'
  figure: "findings/assets/majipoor-tess-four-eclipsing-variables/tic410280277_dossier.webp"
  figure_caption: "Lead system TIC 410280277 (Gaia DR3/DR4 6448703802205094656): 6.07-yr TESS QLP S13+S27+S67+S94 phase-folded light curve (P = 2.57364519 d), primary & secondary eclipse zooms (17σ at φ=0.5050), and O − C residuals (30 complete eclipses, RMS = 1.04 min)."

coords:
  ra_deg: 298.972087
  dec_deg: -56.372662
  epoch_mjd: null

identifiers:
  - "TIC 410280277"
  - "Gaia DR3 6448703802205094656"
  - "TIC 396088808"
  - "Gaia DR3 6427145162324282112"
  - "TIC 278411349"
  - "Gaia DR3 5209889651827105920"
  - "TIC 506805435"
  - "Gaia DR3 4063598923954543872"

summary_rows:
  - label: sample
    value: "4 locked EA systems"
    dim: "T = 10.07–13.22, 2–6 TESS sectors each"
  - label: period range
    value: "0.7889 – 8.7695 d"
    dim: "0.14–6.07 yr baselines (10–173 primaries)"
  - label: pixel vetting
    value: "0.11 – 0.62 px"
    dim: "TPF difference centroids inside target aperture"
  - label: Gaia DR4 SB1
    value: "TIC 410280277 (64.5σ)"
    dim: "P = 2.573586 d, K1 = 50.29 km/s, e = 0.034"

viewer_data: {}

reproduce:
  command: "python3 findings/code/majipoor-tess-four-eclipsing-variables/reproduce.py"
  files:
    - path: findings/code/majipoor-tess-four-eclipsing-variables/reproduce.py
      label: "Standalone verification script (STScI MAST S3 TESS LCs + ESA Gaia DR4 TAP)"
    - path: findings/code/majipoor-tess-four-eclipsing-variables/catalog.csv
      label: "Machine-readable catalog of the 4 locked EA systems (astrometry, ephemerides, depths, TPF offsets)"
  repo: null
  data_inputs: "Public STScI MAST TESS QLP FFI light curves & TESScut TPFs (Sectors 13–97), ESA Gaia DR3/DR4 TAP (gaiadr4.vari_eclipsing_binary, gaiadr4.nss_two_body_orbit), VizieR (B/vsx/vsx, II/366/catv2021, I/358/veb), and OpenAlex."

credit:
  observed_by: "NASA TESS Mission (SPOC & MIT QLP), ESA Gaia Mission (DR3/DR4)"
  measured_by: "Kevin Helvig (MAJIPOOR Observatory pipeline)"
  found_by: "Kevin Helvig"

data:
  survey: "TESS (QLP FFI & TESScut), Gaia DR3/DR4"
  release: "TESS Sectors 13–97; Gaia DR3 & DR4"
  usage_rules: "Public open-access archive products (STScI MAST, ESA Gaia Archive, CDS/VizieR)"

known_check:
  date: "2026-12-16"
  sources:
    - "AAVSO VSX (VizieR B/vsx/vsx via CfA & IDIA mirrors, 60\" cone)"
    - "ASAS-SN Variables (VizieR II/366/catv2021, 60\" cone)"
    - "ESA Gaia DR3 (I/358/veb) & live Gaia DR4 TAP (gaiadr4.vari_eclipsing_binary)"
    - "CDS SIMBAD, ExoFOP-TESS (TOI/CTOI), Villanova TESS-EB"
    - "OpenAlex literature search & Skydex llms.txt + existing TESS/Gaia eclipse batches"
  result: "0 eclipsing-variable or literature matches across all 7 catalogs, OpenAlex, and Skydex for all 4 systems; TIC 410280277 has a prior Gaia DR3/DR4 spectroscopic SB1 orbit without previously catalogued photometric eclipses."

reported_to: "not yet"
---

## Evidence

We report **previously uncatalogued photometric eclipsing variability (`EA`)** in four bright TESS stars (`T = 10.07–13.22`) identified during blind multi-sector Box Least Squares (BLS) surveys with the MAJIPOOR Observatory pipeline.

- **Blind benchmark sensitivity:** Across our multi-sector blind TESS surveys, the same pipeline blindly recovered dozens of confirmed exoplanets (down to `339 ppm`, e.g. `HD 15337 b`) and official TOIs (up to `P = 23.52 d`), validating end-to-end period recovery and false-alarm controls.
- **Multi-sector repeatability & linear ephemerides:** Every target exhibits repeated eclipses across 2 to 6 TESS sectors (10 to 173 individual primary eclipses; up to `6.07 yr` / `1,298` orbits), with `SAP` and detrended flux depths in agreement and tight linear `O − C` residuals (`0.49–8.48 min` RMS).
- **Pixel-level localization (TPF difference imaging):** TESScut FFI out-of-eclipse minus in-eclipse difference images place the flux-weighted centroid inside each target's aperture (`offset = 0.11–0.62 px`, peak SNR `7.1–11.1σ`). For `TIC 506805435` (in a crowded Galactic field where S91 shows secondary SNR structures), an independent Sector 92 TESScut check confirms the same on-target peak (`offset = 0.60 px / 12.6"`, `peak SNR = 10.9σ`, consistent with S91 `0.62 px`). Overall, pixel localization strongly supports an on-target origin and disfavors resolved nearby eclipsing binary (NEB) blends beyond ~0.5–1 px, though unresolved sub-pixel or sub-arcsecond contaminants cannot be excluded from TESS pixel data alone.
- **Independent Gaia DR3/DR4 spectroscopic corroboration (`TIC 410280277`):** Gaia DR4 `nss_two_body_orbit` (`SB1`, `flags = 0`, `64.5σ`) gives `P = 2.573586 ± 0.000039 d`, `K1 = 50.29 ± 0.78 km/s`, `e = 0.034 ± 0.019`, matching our 6.07-yr TESS photometric period (`2.57364519 ± 0.00000038 d`) and displaced secondary eclipse (`φ_sec = 0.5050`, `17.0σ`).

![TIC 410280277 TESScut S94 pixel-level difference imaging](findings/assets/majipoor-tess-four-eclipsing-variables/tic410280277_tpf.webp)

## Measured

Full machine-readable measurements are provided in `findings/code/majipoor-tess-four-eclipsing-variables/catalog.csv`. Summary of the four locked systems:

| TIC ID | Gaia DR3/DR4 ID | J2000 Coords | $T$ / $G$ | Sectors | Period (d) | $T_0$ (`BJD_TDB`) | Pri. Depth (`%` / mag) | Sec. Depth / $\phi_{\rm sec}$ | `O−C` RMS | Gaia `RUWE` | TPF Offset |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`410280277`** | `6448703802205094656` *(DR3/4 SB1)* | `19 55 53.30 -56 22 21.6` | `10.94 / 11.33` | `S13,27,67,94` | `2.57364519 ± 3.8e-7` | `2460878.60273` | `3.50%` (`0.038`) | `0.30%` @ `0.5050` (`17σ`) | `1.04 min` *(30/31)* | `1.058` | `0.11 px` (`2.2"`) |
| **`396088808`** | `6427145162324282112` | `19 49 05.19 -67 06 24.7` | `12.77 / 13.17` | `S13,27,67,94` | `8.7695307 ± 9.2e-6` | `2460875.10645` | `1.72%` (`0.019`) | `1.17%` @ `0.4937` (`39σ`) | `5.19 min` | `1.051` | `0.27 px` (`5.7"`) |
| **`278411349`** | `5209889651827105920` | `07 47 49.62 -78 01 41.5` | `13.22 / 13.64` | `S61,67,87,93,94,97` | `0.78886979 ± 7.7e-7` | `2460838.15233` | `1.18%` (`0.013`) | `—` *(OOT 0.68%)* | `8.48 min` | `1.028` | `0.38 px` (`7.9"`) |
| **`506805435`** | `4063598923954543872` | `17 56 10.97 -27 14 28.0` | `10.07 / 10.52` | `S91,92` | `3.578147 ± 3.4e-5` | `2460807.58065` | `4.48%` (`0.050`) | `1.28%` @ `0.5000` | `0.49 min` | `1.048` | `0.62 / 0.60 px` (`S91/S92`) |

Measurement notes:
- **`TIC 410280277` O−C harmonization:** The linear ephemeris fit uses all 31 primary eclipses (`RMS = 1.59 min`); the O−C panel in `tic410280277_dossier.webp` displays the 30 complete, well-constrained eclipses (`RMS = 1.04 min`), omitting 1 partial/gap-truncated eclipse.
- **`TIC 278411349` out-of-eclipse modulation:** Phase-folding with a wider `2.0 d` detrending window preserves a clear out-of-eclipse modulation of `0.68%` (`6,821 ppm` peak-to-peak) synchronized with `P = 0.7889 d`.

Supporting phase-folded light curves and TPF localization plates for all four systems are included under `findings/assets/majipoor-tess-four-eclipsing-variables/`:

![TIC 396088808 eccentric EA phase curve and O-C](findings/assets/majipoor-tess-four-eclipsing-variables/tic396088808_dossier.webp)

![TIC 278411349 6-sector phase curve and O-C](findings/assets/majipoor-tess-four-eclipsing-variables/tic278411349_dossier.webp)

![TIC 506805435 bright EA phase curve and O-C](findings/assets/majipoor-tess-four-eclipsing-variables/tic506805435_dossier.webp)

## Inferred

- **`TIC 410280277`:** Grazing detached `EA` eclipses corroborated by a high-amplitude (`K1 = 50.29 km/s`) Gaia DR3/DR4 `SB1` stellar companion (`e = 0.034 ± 0.019`), consistent with the slight secondary eclipse offset (`φ_sec = 0.5050`).
- **`TIC 396088808`:** The secondary eclipse phase (`φ_sec = 0.49370 ± 0.00016`) and shorter secondary duration (`2.54 h` vs `2.91 h`) imply a mildly eccentric orbit ($e \cos\omega \approx -0.010$, $e \ge 0.010$).
- **`TIC 506805435`:** The secondary eclipse at `φ_sec = 0.50003 ± 0.00018` is consistent with either a circular orbit or an eccentric orbit with $e \cos\omega \approx 0$.
- **`TIC 278411349`:** Detached `EA` eclipses combined with a `0.68%` out-of-eclipse modulation synchronized with `P = 0.7889 d`, consistent with tidal ellipsoidal deformation, reflection/irradiation, and/or synchronized starspot rotation typical of short-period close binaries.

## Confidence

High confidence that the periodic eclipsing signals are astrophysical and originate within the target TESS apertures (multi-sector repeatability over up to 6.07 yr, `7.1–11.1σ` TPF difference peaks confirmed across two independent sectors for `TIC 506805435`, and an independent `64.5σ` Gaia DR4 `SB1` orbit match for `TIC 410280277`).

## Left out

- **`TIC 88338227` (`TYC 6440-73-1`, `P = 12.4374 d`):** Independently recovered in our `cvz_gpu_v1` survey (`SAP/PDCSAP = 1.00`, TPF S106 offset `0.11 px`, corroborated by Gaia DR4 `SB1`), but removed from this new-discovery batch after our pre-submission OpenAlex check identified a prior 2026 Zenodo report (`doi:10.5281/zenodo.22760478`, *"Independent Identification and Initial Characterization of an Uncatalogued 12.44-Day Eclipsing Companion to TIC 88338227"*).
- **`TIC 13064883` & `TIC 423360395`:** Excluded because `TIC 13064883` is already listed in AAVSO VSX as `OID 3092226` (`Type = RS`, warranting a VSX revision rather than a new-discovery entry) and `TIC 423360395` (`P > 34 d`) awaits a second primary eclipse to lock its orbital period.

## Open questions

1. High-angular-resolution speckle/AO imaging for `TIC 506805435` (crowded Galactic field, `TPF offset = 0.60–0.62 px`) to check for sub-arcsecond blends.
2. Radial-velocity follow-up for `TIC 396088808`, `TIC 278411349`, and `TIC 506805435` to measure component mass ratios and orbital eccentricities.
3. Future TESS sectors to extend the `0.14 yr` baseline of `TIC 506805435`.

## Reproduce

Run the standalone verification script (requires only `numpy`, `requests`, and `astropy`; streams public STScI MAST S3 light curves and queries ESA Gaia DR4 TAP directly with no local caches):

```bash
python3 findings/code/majipoor-tess-four-eclipsing-variables/reproduce.py
# Or verify a single target (e.g. lead system TIC 410280277):
python3 findings/code/majipoor-tess-four-eclipsing-variables/reproduce.py --tic 410280277
```

All derived astrometric parameters, ephemerides (`BJD_TDB` and `HJD_UTC`), eclipse depths, Gaia DR3/DR4 metrics, and TPF centroid offsets are tabulated in `findings/code/majipoor-tess-four-eclipsing-variables/catalog.csv`.

## Corrections

- `2026-12-16`: Initial Batch 1 submission prepared (4 strictly novel eclipsing variables; `TIC 88338227` excluded after OpenAlex/Zenodo `10.5281/zenodo.22760478` prior-art match).
