---
id: majipoor-toi7602-outer-sub-saturn
name: "TIC 156716001.02 (TOI-7602): 6.1-Year Recovery & Gaia DR4 Vetting of an Outer Temperate Sub-Saturn Candidate"
short_description: "New S61 egress & S88 SPOC transit confirm a 6.1-yr outer sub-Saturn candidate (~6 R_earth) around TOI-7602"
claim: "Independent recovery of a new Sector 88 SPOC 2-min transit (2025-01-27) and a Sector 61 egress (2023-01-19) on TIC 156716001 (host of inner mini-Neptune TOI-7602.01) extends the Year 1+3 duotransit of Hawthorn et al. (2024) to four consistent epochs over 6.1 years (ratio = 2.000009, O − C = −3.2 min), with S88 TPF localization favoring an on-target origin (0.42 px, 7.3σ), Gaia DR4 astrometry/RV (RUWE = 0.969, RV error = 0.27 km/s, no NSS orbit) consistent with a planetary outer temperate sub-Saturn candidate (Rp ≈ 5.6–6.2 R_earth, P = 739.1229 / k d), and a universal linear-ephemeris next transit predicted on 2027-02-05 09:24 UTC (BJD_TDB 2461441.893) common to all period aliases."
claim_type: recovery
kind: exoplanet-transit-candidate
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
  figure: "findings/assets/majipoor-toi7602-outer-sub-saturn/toi7602_02_4transits_ephemeris.webp"
  figure_caption: "Four consistent TESS epochs of TIC 156716001.02 (TOI-7602 outer candidate) spanning 6.1 years (2018–2025): S06 (E=0) and S33 (E=1) full transits, predicted S61 egress at sector start (E=2), and the newly recovered S88 full transit (E=3, SPOC 2-min + QLP), locking Δt(S33→S88)/Δt(S06→S33) = 2.000009 (O − C = −3.2 min)."

coords:
  ra_deg: 103.106310
  dec_deg: -39.687570
  epoch_mjd: null

identifiers:
  - "TIC 156716001"
  - "TOI-7602"
  - "Gaia DR4 5576056882490184832"

summary_rows:
  - label: outer candidate
    value: "Rp ≈ 5.6–6.2 R_earth"
    dim: "Temperate sub-Saturn (~2330–2900 ppm, T14 ≈ 9.27 h)"
  - label: 6.1-yr ephemeris
    value: "4 epochs (2018–2025)"
    dim: "S06, S33, S61 egress, S88; O − C = −3.2 min"
  - label: period aliases
    value: "P = 739.1229 / k d"
    dim: "k = 1..18 (41–739 d); circular T14 favors ~105–148 d"
  - label: next universal transit
    value: "2027-02-05 09:24 UTC"
    dim: "BJD_TDB 2461441.893 (E=4, common to all k=1..18 aliases)"
  - label: S88 TPF & DR4
    value: "0.42 px (7.3σ) | RUWE 0.969"
    dim: "No DR4 NSS orbit, RV_err = 0.27 km/s, 0 bright blends"

viewer_data: {}

reproduce:
  command: "python3 findings/code/majipoor-toi7602-outer-sub-saturn/reproduce.py"
  files:
    - path: findings/code/majipoor-toi7602-outer-sub-saturn/reproduce.py
      label: "Standalone verification script (live STScI MAST S88 SPOC 2-min LC + ESA Gaia DR4 TAP + 6.1-yr ephemeris check)"
    - path: findings/code/majipoor-toi7602-outer-sub-saturn/epochs.csv
      label: "Machine-readable table of all 4 observed TESS epochs (S06, S33, S61 egress, S88)"
  repo: null
  data_inputs: "Public STScI MAST TESS SPOC 2-min LC & TPF (Sector 88), MIT QLP FFI LCs (Sectors 6, 7, 33, 34, 61, 87, 88), ESA Gaia DR4 TAP (gaiadr4.gaia_source, gaiadr4.nss_two_body_orbit), and ExoFOP-TESS."

credit:
  observed_by: "NASA TESS Mission (SPOC & MIT QLP), ESA Gaia Mission (DR4/DR3)"
  measured_by: "Kevin Helvig (MAJIPOOR Observatory pipeline)"
  found_by: "Kevin Helvig (extending the Year 1+3 duotransit of Hawthorn et al. 2024)"

data:
  survey: "TESS (SPOC 2-min & QLP FFI), Gaia DR4/DR3"
  release: "TESS Sectors 6, 7, 33, 34, 61, 87, 88; Gaia DR4"
  usage_rules: "Public open-access archive products (STScI MAST, ESA Gaia Archive, ExoFOP-TESS)"

known_check:
  date: "2026-12-16"
  sources:
    - "ExoFOP-TESS target JSON (TOI/CTOI list, spectroscopy, imaging, time series)"
    - "Hawthorn, Gill et al. (2024, MNRAS, arXiv:2310.17268 — Year 1+3 Southern duotransits)"
    - "ESA Gaia DR4 TAP (gaiadr4.gaia_source & gaiadr4.nss_two_body_orbit)"
    - "AAVSO VSX (60\" cone), arXiv API, and Skydex llms.txt"
  result: "Hawthorn et al. (2024) previously flagged a Year 1+3 duotransit (S06+S33) on TIC 156716001; ExoFOP-TESS currently lists only the inner mini-Neptune TOI-7602.01 (P = 10.298 d, PC) with no .02 candidate and 0 ground follow-up entries. This work recovers the S61 egress and full S88 SPOC transit over a 6.1-yr baseline, adds S88 pixel-level TPF vetting and Gaia DR4 single-star RV/RUWE constraints, and has 0 prior matches on Skydex."

reported_to: "not yet"
---

## Evidence

While running masked multi-planet residual searches on known TESS Objects of Interest (`MAJIPOOR` companion search), we independently recovered a deep, flat-bottomed ~9.27 h transit in **TESS Sector 88** (SPOC 2-min + QLP) on **TIC 156716001** (`TOI-7602`, $T = 10.90$, $G = 11.32$, $T_{\rm eff} = 6129\,\mathrm{K}$, $R_* = 1.085\,R_\odot$, $M_* \approx 1.16\,M_\odot$), well separated in phase from the known inner mini-Neptune **TOI-7602.01** ($P = 10.2978\,\mathrm{d}$, depth $\approx 794\,\mathrm{ppm}$, $R_p \approx 2.95\,R_\oplus$; transit offset $+2.34\,\mathrm{d}$ / $+0.23$ phase).

### 1. Prior-Art Context & 6.1-Year Multi-Epoch Ephemeris (2018–2025)

Hawthorn, Gill et al. (2024, MNRAS, `arXiv:2310.17268`) originally noted a Year 1 + Year 3 duotransit (`S06 + S33`, $\Delta t = 739.12\,\mathrm{d}$) on `TIC 156716001`, while ExoFOP-TESS promoted only the inner candidate (`TOI-7602.01`, `PC`) and has not created a `.02` entry. Inspecting all seven public TESS sectors (`S06, S07, S33, S34, S61, S87, S88`) reveals **four consistent epochs over 6.1 years**:

| Epoch | Sector (Pipeline) | UTC Date | $T_{\rm mid}$ (BTJD) | Depth (ppm) | $T_{14}$ (h) | Status |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `E = 0` | `S06` (QLP 30-min) | `2018-12-31` | `1485.40115 ± 0.00248` | `2637` | `8.60` | Full flat-bottomed transit (`22.0σ`) |
| `E = 1` | `S33` (QLP 10-min) | `2021-01-09` | `2224.52182 ± 0.00546` | `3167` | `~9.5` | Full flat-bottomed transit (`22.4σ`) |
| `E = 2` | `S61` (QLP 200-s) | `2023-01-19` | `2963.647` *(predicted)* | `+1467` *(rise)* | — | Predicted egress visible at sector start (`2963.69–2963.84`) |
| `E = 3` | `S88` (SPOC 2-min + QLP) | `2025-01-27` | `3702.76986 ± 0.00405` | `2328` SPOC / `2897` QLP | `9.27` | New Year 7 full transit (`12.3σ` SPOC / `20.9σ` QLP) |

- **Strict periodicity across 6.1 years:** $\Delta t(\mathrm{S06}\to\mathrm{S33}) = 739.1207\,\mathrm{d}$ and $\Delta t(\mathrm{S33}\to\mathrm{S88}) = 1478.2480\,\mathrm{d}$, giving an interval ratio of **`2.000009`** and a linear ephemeris residual of **`O − C = −3.2 min`** over `2,217 days`.
- **Allowed orbital periods:** $P = 739.12291 / k\,\mathrm{d}$ for integer $k = 1\text{..}18$ (`41.06 d` to `739.12 d`; all $k \ge 19$, $P \le 38.9\,\mathrm{d}$, are excluded by continuous Sector 87 coverage). For a circular orbit around $R_* = 1.085\,R_\odot, M_* \approx 1.16\,M_\odot$, the observed duration $T_{14} \approx 9.27\,\mathrm{h}$ favors a **temperate orbital period around $P \approx 105\text{–}148\,\mathrm{d}$** ($k = 5, 6, 7$: `147.82`, `123.19`, `105.59 d`), or longer (`185–370 d`) at moderate impact parameter.
- **Estimated planetary radius:** $R_p \approx 5.6\text{–}6.2\,R_\oplus$ ($\sim 0.50\text{–}0.55\,R_{\rm Jup}$, temperate sub-Saturn).

### 2. Sector 88 SPOC 2-Min Diagnostics, TPF Localization & Gaia DR4 Vetting

![Sector 88 SPOC 2-min diagnostics: PDCSAP, SAP, SAP_BKG, and MOM_CENTR1/2](findings/assets/majipoor-toi7602-outer-sub-saturn/toi7602_02_s88_diagnostics.webp)

![Sector 88 SPOC 2-min TPF pixel-level difference image and SNR map](findings/assets/majipoor-toi7602-outer-sub-saturn/toi7602_02_s88_tpf_localization.webp)

- **Photometric & instrumental consistency (S88 SPOC 2-min):** `PDCSAP` depth `2328 ppm` vs `SAP` depth `2524 ppm` (`SAP/PDCSAP = 1.08`), flat background `SAP_BKG` (`−0.32σ`), and null in-transit centroid shifts (`MOM_CENTR1 = −2.7 mas`, `MOM_CENTR2 = +16.0 mas`, `< 0.001 px`).
- **Pixel-level TPF difference imaging (S88):** Combining `230` in-transit and `864` local out-of-transit cadences yields a difference-image peak SNR of **`7.3σ`** (`7.1σ` on the target pixel) with a centroid offset of **`0.42 px` (`8.9"`)** from the target WCS position `(4.58, 4.67)`. Only two faint Gaia stars lie within `21"` (`G = 18.83` at `12.1"`, `G = 19.09` at `16.1"`), whose combined maximum flux contribution (`< 975 ppm`) is mathematically insufficient to produce a `~2300–2900 ppm` transit. These diagnostics strongly favor an on-target origin, though sub-arcsecond unresolved companions cannot be excluded from TESS pixels alone without high-resolution imaging.
- **Gaia DR4 single-star indicators:** `Gaia DR4 5576056882490184832` (`G = 11.317`, `plx = 3.997 mas`, distance `~250 pc`) exhibits **`RUWE = 0.9694`**, **zero `gaiadr4.nss_two_body_orbit` binary solution**, and **`radial_velocity = 64.57 ± 0.27 km/s`** over the 66-month Gaia DR4 baseline. These metrics are consistent with a single-star host and provide supporting evidence favoring a planetary sub-Saturn interpretation, though they do not definitively exclude all massive substellar or long-period companions without dedicated high-precision radial-velocity follow-up.

### 3. Universal 2027 Prediction, Caveats & Next Steps

1. **Universal next transit on `2027-02-05 09:24 UTC` (`BJD_TDB 2461441.8928`, `E = 4`):** Under a linear ephemeris ($T_{\rm mid} = 2458485.40115 + 739.12290 \times E$), the next super-period epoch falls on **February 5, 2027 (`09:24 UTC`, duration `~9.3 h`, ingress `~04:46 UTC`, egress `~14:02 UTC`)** and is **strictly common to all 18 allowed period aliases ($k = 1\text{..}18$)** — making it the highest-priority, zero-ambiguity photometric follow-up window (ideal for Southern-hemisphere ground-based observatories).
2. **Period-alias degeneracy:** Between super-period epochs, the exact orbital period remains degenerate among $P = 739.1229 / k\,\mathrm{d}$ ($k = 1\text{..}18$); targeted photometry at the `k = 5, 6, 7` aliases (`147.82`, `123.19`, `105.59 d`) or RV monitoring will uniquely lock $P$ and measure the companion's mass.
3. **Depth scatter between QLP and SPOC:** The S88 SPOC `PDCSAP` depth (`~2328 ppm`) is slightly shallower than the QLP aperture depths (`2637–3167 ppm` across S06/S33/S88), reflecting aperture/crowding differences and per-sector detrending; both place the companion squarely in the sub-Saturn size regime (`5.6–6.2 R_earth`).

## Reproduce

Run the standalone verification script (verifies the 6.1-yr ephemeris ratio & `O − C`, streams live STScI MAST Sector 88 SPOC 2-min light-curve diagnostics, and queries live ESA Gaia DR4 TAP):

```bash
python3 findings/code/majipoor-toi7602-outer-sub-saturn/reproduce.py
```

Machine-readable epoch table: [epochs.csv](findings/code/majipoor-toi7602-outer-sub-saturn/epochs.csv).
