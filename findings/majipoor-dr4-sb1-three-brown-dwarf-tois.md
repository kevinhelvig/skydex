---
id: majipoor-dr4-sb1-three-brown-dwarf-tois
name: "Dynamical Mass Characterization of Three Active PC TOIs in the Brown-Dwarf / H-Burning-Limit Regime via Gaia DR4 SB1 Orbits (Lead: TOI-1818.01)"
batch_count: 3
short_description: "Gaia DR4 SB1 orbits + TESS vetting place three active PC TOIs (TOI-1818, 6285, 6117) at 52–80 M_Jup"
claim: "Three active TESS Planet Candidates (TOI-1818.01, TOI-6285.01, TOI-6117.01; all currently dispositioned PC on ExoFOP-TESS with no published dynamical masses) match high-significance Gaia DR4 SB1 spectroscopic orbits in both orbital period and inferior-conjunction phase (≤ 2.0σ under full 6×6 orbital covariance propagation), placing them in the brown-dwarf desert to hydrogen-burning-limit regime (M2 sin i = 52.2–79.5 M_Jup, R2 = 0.89–1.10 R_Jup)."
claim_type: characterization
kind: brown dwarf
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
  figure: "findings/assets/majipoor-dr4-sb1-three-brown-dwarf-tois/overview_3tois_bd_vetting.webp"
  figure_caption: "Multi-sector TESS SPOC 2-min vetting and Gaia DR4 SB1 phase-lock for TOI-1818.01 (top), TOI-6285.01 (middle), and TOI-6117.01 (bottom): phase-folded flat-bottomed transits (Col 1), full-phase secondary-eclipse scans with DR4-predicted eccentric occultation phases (Col 2), Gaia DR4 SB1 RV curves and inferior-conjunction lock (Col 3), and SPOC TPF difference-image SNR maps (Col 4)."

coords:
  ra_deg: 193.131191
  dec_deg: 34.901019
  epoch_mjd: null

identifiers:
  - "TOI-1818.01"
  - "TIC 330799746"
  - "Gaia DR4 1516635729123165184"
  - "TOI-6285.01"
  - "TIC 308778563"
  - "Gaia DR4 407026701955865344"
  - "TOI-6117.01"
  - "TIC 436508469"
  - "Gaia DR4 2838654459861938944"

summary_rows:
  - label: lead system
    value: "TOI-1818.01 (52.2 M_Jup)"
    dim: "P = 5.51151 d, R2 = 0.89 ± 0.04 R_Jup, ρ2 = 90.8 g/cm³"
  - label: sample
    value: "3 active PC TOIs"
    dim: "M2 sin i = 52.2, 74.4, 79.5 M_Jup (all TFOPWG PC)"
  - label: DR4 phase lock
    value: "0.47σ – 2.00σ"
    dim: "Full 6×6 DR4 covariance (R[ω,Tp] = +0.984 to +0.997)"
  - label: pixel vetting
    value: "0.25 – 1.00 px"
    dim: "SPOC TPF difference centroids + ExoFOP AO/Speckle"

viewer_data: {}

reproduce:
  command: "python3 findings/code/majipoor-dr4-sb1-three-brown-dwarf-tois/reproduce.py"
  files:
    - path: findings/code/majipoor-dr4-sb1-three-brown-dwarf-tois/reproduce.py
      label: "Standalone verification script (ESA Gaia DR4 TAP 6×6 covariance MC + control-only calibration + NEA TOI TAP)"
    - path: findings/code/majipoor-dr4-sb1-three-brown-dwarf-tois/catalog.csv
      label: "Machine-readable catalog of the 3 PC TOIs and 3 calibration controls (ephemerides, DR4 elements, TPF metrics, M2 sin i, R2, ρ2)"
  repo: null
  data_inputs: "ESA Gaia DR4 TAP (gaiadr4.nss_two_body_orbit, gaiadr4.gaia_source), Gaia DR3 FLAME (gaiadr3.astrophysical_parameters), STScI MAST TESS SPOC 2-min LCs & TPFs (Sectors 49, 76, 83, 85), NASA Exoplanet Archive TOI table, and ExoFOP-TESS."

credit:
  observed_by: "NASA TESS Mission (SPOC), ESA Gaia Mission (DR4/DR3)"
  measured_by: "Kevin Helvig (MAJIPOOR Observatory pipeline)"
  found_by: "Kevin Helvig"

data:
  survey: "TESS (SPOC 2-min LC & TPF), Gaia DR4/DR3"
  release: "TESS Sectors 49, 76, 83, 85; Gaia DR4 & DR3"
  usage_rules: "Public open-access archive products (STScI MAST, ESA Gaia Archive, NASA Exoplanet Archive, ExoFOP-TESS)"

known_check:
  date: "2026-12-16"
  sources:
    - "NASA Exoplanet Archive (toi & pscomppars tables)"
    - "ExoFOP-TESS target JSON (dispositions, spectroscopy, AO/Speckle imaging, ground photometry)"
    - "arXiv API (exact search by TOI, TIC, Gaia ID, TYC designations)"
    - "OpenAlex literature search (by TOI, TIC, Gaia ID)"
    - "exoplanet.eu catalog & Skydex llms.txt"
    - "ESA Gaia DR4 Known Issues documentation (NSS / nss_two_body_orbit)"
  result: "All 3 targets remain dispositioned PC (Planet Candidate) on ExoFOP-TESS and NEA with 0 arXiv, 0 OpenAlex, and 0 Skydex publications reporting dynamical masses. ExoFOP records unpublished TFOPWG follow-up (Palomar PHARO AO / SAI-2.5m Speckle, ground transits, and 11–15 TRES spectra); this work provides the first public dynamical mass characterization via Gaia DR4 SB1 orbits."

reported_to: "not yet"
---

## Evidence

A targeted cross-survey GPU Box Least Squares (BLS) search (`MAJIPOOR`, 2,000 low-$K_1$ Gaia DR4 `SB1` orbits matched against public TESS light curves) recovered three active TESS Planet Candidates (`tfopwg_disp = PC`) whose Gaia DR4 `nss_two_body_orbit` spectroscopic solutions match the TESS transit signals in both **orbital period** and **inferior-conjunction phase**, placing their companions in the **brown-dwarf desert to hydrogen-burning-limit regime** ($M_2 \sin i = 52.2\text{–}79.5\,M_{\rm Jup}$, $R_2 = 0.89\text{–}1.10\,R_{\rm Jup}$).

### 1. Control-Only Phase Calibration & Independent Blind Candidate Test

To avoid circularity, the Gaia DR4 `SB1` inferior-conjunction convention ($\nu_{\rm transit} = \pi/2 - \omega_1$ at the official Gaia DR4 reference epoch `ref_epoch = J2017.5`, $\mathrm{JD}\,2457936.875\;\mathrm{TCB}$) was calibrated **exclusively on three known transiting benchmark systems** recovered in the same sweep (`KELT-1 b` [KP], `TOI-2336.01` [CP], and `TOI-2360.01` [FP]), propagating the full `6 × 6` Gaia DR4 orbital correlation matrix (`correlations`, 15 upper-triangle elements for $[P, \gamma, K_1, e, \omega, T_p]$).

In all six systems, the $(\omega, T_p)$ correlation is $R[\omega, T_p] = +0.966$ to $+0.997$. Propagating this full covariance matrix cancels the low-eccentricity $(\omega, T_p)$ degeneracy and tightens the predicted inferior-conjunction phase uncertainty by **`4×–8×`** compared to diagonal errors alone:

- **Control-only calibration (`J2017.5`):** $\nu = \pi/2 - \omega_1$ locks all three controls near $\Delta\phi = 0$ (`KELT-1 b`: $+0.051 \pm 0.040$, $1.27\sigma$; `TOI-2336.01`: $-0.080 \pm 0.022$; `TOI-2360.01`: $+0.020 \pm 0.028$, $0.71\sigma$), whereas the opposite convention ($\nu = 3\pi/2 - \omega_1$) is rejected at **`10.7σ–14.9σ`** on every control. Moreover, our covariance MC recovers `KELT-1 b`'s mass as $30.4^{+3.7}_{-3.6}\,M_{\rm Jup}$, consistent within $0.8\sigma$ with the literature value ($27.38 \pm 0.93\,M_{\rm Jup}$).
- **Independent blind test on the three `PC` TOIs:** Applying the locked convention blindly to the three `PC` candidates yields inferior-conjunction alignment within **`≤ 2.0σ`** for all three systems under full `6 × 6` covariance propagation (`TOI-1818.01`: $-0.077 \pm 0.040$, $1.92\sigma$; `TOI-6285.01`: $+0.037 \pm 0.019$, $2.00\sigma$; `TOI-6117.01`: $-0.016 \pm 0.034$, $0.47\sigma$).

![Control-only phase calibration and independent blind test on the three PC TOIs](findings/assets/majipoor-dr4-sb1-three-brown-dwarf-tois/control_calibration_phase.webp)

### 2. Physical Characterization & TESS SPOC / TPF Vetting

| System (TIC) | SPOC Sectors | $P_{\rm TESS}$ [d] | $P_{\rm DR4}$ [d] (`sig`) | Depth PDCSAP / SAP [ppm] | $T_{23}/T_{14}$ | Centroid / TPF Offset | $\Delta\phi_{\rm cov}$ ($\sigma$) | $M_2 \sin i$ [$M_{\rm Jup}$] | $R_2$ [$R_{\rm Jup}$] | $\rho_2$ [$\mathrm{g\,cm^{-3}}$] | Host $[\mathrm{M/H}]$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`TOI-1818.01`** (`330799746`) | S49, S76 | `5.511511` | `5.51012 ± 0.00118` (`8.20`) | `3125 ± 86` / `3124` | `0.84` | `1.02σ` / `1.00 px` (`6.6σ`) | `-0.077 ± 0.040` (`1.92σ`) | **`52.2 +7.4/-7.2`** | `0.89 ± 0.04` | `90.8` | `-0.34` |
| **`TOI-6285.01`** (`308778563`) | S85 | `6.858131` | `6.85997 ± 0.00068` (`20.23`) | `2826 ± 88` / `2744` | `0.79` | `0.13σ` / `0.25 px` (`4.7σ`) | `+0.037 ± 0.019` (`2.00σ`) | **`74.4 +4.7/-4.6`** | `1.06 ± 0.04` | `76.8` | `-0.26` |
| **`TOI-6117.01`** (`436508469`) | S83 | `9.863504`* | `9.86495 ± 0.00280` (`9.78`) | `4926 ± 149` / `4813` | `0.70` | `0.41σ` / `0.32 px` (`7.1σ`) | `-0.016 ± 0.034` (`0.47σ`) | **`79.5 +9.2/-8.9`** | `1.10 ± 0.04` | `73.6` | `-0.32` |

*\*For `TOI-6117.01`, the Sector 83 SPOC transit occurred `-4.92 h` early relative to the Sector 56 NEA ephemeris (`9.86631 ± 0.00210 d`), refining the multi-year period across 73 cycles to `P = 9.863504 d` (within `0.5σ` of `P_DR4`).*

![Mass-radius diagram placing the three characterized PC TOIs in the brown-dwarf desert and H-burning-limit regime](findings/assets/majipoor-dr4-sb1-three-brown-dwarf-tois/mass_radius_bd_desert.webp)

- **Physical regime & metallicity-dependent HBML:** Rather than quoting absolute classification probabilities, we interpret these dynamical masses relative to the metallicity- and model-dependent hydrogen-burning mass limit (HBML, $\sim 70\text{–}82\,M_{\rm Jup}$; e.g., Saumon & Marley 2008; Chabrier et al. 2023). All three hosts are mildly metal-poor F-type stars ($[\mathrm{M/H}]_{\rm GSP\text{-}Phot} \approx -0.26$ to $-0.34$), which shifts the HBML slightly upward toward $\sim 75\text{–}78\,M_{\rm Jup}$. **`TOI-1818.01`** ($52.2^{+7.4}_{-7.2}\,M_{\rm Jup}$, $0.89\,R_{\rm Jup}$, $\rho_2 \approx 91\,\mathrm{g\,cm^{-3}}$) lies squarely inside the **brown-dwarf desert**, while **`TOI-6285.01`** ($74.4^{+4.7}_{-4.6}\,M_{\rm Jup}$) and **`TOI-6117.01`** ($79.5^{+9.2}_{-8.9}\,M_{\rm Jup}$) straddle the **brown-dwarf / ultra-low-mass M-dwarf hydrogen-burning boundary**.
- **Photometric & pixel-level vetting:** All three exhibit flat-bottomed U-shaped transits ($T_{23}/T_{14} = 0.70\text{–}0.84$) with `PDCSAP ≈ SAP` depths, null secondary eclipses at the DR4-predicted eccentric occultation phases (`0.7σ`, `-1.2σ`, `0.6σ`), null in-transit centroid shifts (`0.13σ–1.02σ`), and SPOC TPF difference-image peaks inside the target aperture (`0.25–1.00 px`, `4.7σ–7.1σ`) with zero bright Gaia neighbors ($\Delta G < 5$ within `25"`). Existing ExoFOP-TESS high-resolution imaging (Palomar 5m PHARO AO `Δ6.9–7.2 mag @ 0.5"` for `TOI-1818` and `TOI-6285`; SAI-2.5m Speckle `Δ5.5 mag @ 1"` for `TOI-6117`) and ground-based transits further favor an on-target origin, though sub-arcsecond unresolved companions cannot be excluded from TESS pixels alone.

### 3. Gaia DR4 Known-Issues Check & Caveats

- **Gaia DR4 NSS known issues:** We verified all three solutions against the ESA Gaia DR4 known-issues documentation. The missing-parallax/proper-motion bug in `gaia_source` affects `JerkColour`, `OrbitalPoorlyConstrained`, and `AstroSpectroSB2` solutions; all three targets here are clean `solution_type = SB1` (`subtype = Elliptical`, `flags = 0`, `conf_spectro_period = 0.9998–1.0`, `bootstrap_probability = 1.0`, `rv_n_good_obs_primary = 29–52`) with complete DR4 astrometry (`RUWE = 0.981–1.164`). Spectroscopic blend/false-positive caveats in `SB1` tables are independently mitigated by the phase-locked TESS transits and high-resolution ExoFOP imaging.
- **Residual caveats:**
  1. `TOI-1818.01` shows a marginal `4.3σ` (`264 ppm`) dip at $\phi = 0.492$ in the full-phase secondary scan (red noise or a weak occultation if $e$ is closer to $0$, since $e_{\rm DR4} = 0.198 \pm 0.127$ is only $1.5\sigma$ from zero).
  2. `TOI-6117.01` exhibits a `3.3σ` odd/even depth difference across only three transits in Sector 83 (`~3,100 ppm` scatter); a `2P` eclipsing binary is excluded by the Gaia DR4 `SB1` period (`9.8650 ± 0.0028 d`, matching $1\times P_{\rm TESS}$).
  3. Reported masses are minimum masses $M_2 \sin i$ (with $\sin i > 0.99$ for grazing-to-central transits at $a/R_* = 8.6\text{–}13.4$); stellar mass uncertainties include a 5% systematic floor added in quadrature to Gaia DR3 FLAME intervals. Joint fits with the unpublished TRES spectra on ExoFOP will further tighten $e$, $\omega$, and $M_2$.

## Reproduce

Run the standalone verification script (queries live ESA Gaia DR4 TAP, Gaia DR3 FLAME, and NASA Exoplanet Archive TAP, unpacks the full `6 × 6` Gaia DR4 `correlations` matrix, reproduces the control-only phase calibration, and runs the `N = 50,000` covariance Monte Carlo):

```bash
python3 findings/code/majipoor-dr4-sb1-three-brown-dwarf-tois/reproduce.py
```

Machine-readable summary table: [catalog.csv](findings/code/majipoor-dr4-sb1-three-brown-dwarf-tois/catalog.csv).
