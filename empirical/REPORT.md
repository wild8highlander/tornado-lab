# Moore 2013 empirical curation report

## Status

Phase 1 curation is complete for one event, two Norman soundings, and one KTLX
volume. The wide SPC/NCEI phase preserves that curation and adds the bounded
catalog/reconciliation described in `CATALOG_REPORT.md` and
`NCEI_RECONCILIATION.md`. The reproducible checks pass (**9/9 tests**). This is
a curated empirical sample, catalog, and set of reduced-model diagnostics. It is
**not** a tornado-wind inversion, an empirical model-validation result, or a
full-scale simulation.

## 1. Event record reconciliation

The event is the Newcastle–Moore tornado of 2013-05-20. The SPC row is a
**whole track** (`ns=1`, `sn=1`, `sg=1`); the NCEI rows are **county segments**,
not two independent tornadoes.

| Source / scope | Rating | Length | Width | Injuries | Deaths | Time as printed |
|---|---:|---:|---:|---:|---:|---|
| SPC `om=451537`, whole track | magnitude 5 | 13.85 mi | 1900 yd | 212 | 24 | `tz=3`; start 13:56:00 |
| NCEI `451537`, McClain County | EF4 | 1.85 mi | 1280 yd | 5 | 0 | 13:56–14:04, `CST-6` |
| NCEI `451572`, Cleveland County | EF5 | 12.00 mi | 1900 yd | 207 | 24 | 14:04–14:35, `CST-6` |

The reconciliation checks are internally consistent:

- `1.85 + 12.00 = 13.85 mi` (22.2894144 km).
- `5 + 207 = 212` injuries and `0 + 24 = 24` direct deaths.
- SPC `loss=2000.0` million USD and NCEI property damage `2.00B` both become
  $2.000 billion after applying their respective units. SPC warns that its loss
  field must be read with the database specification; this is not a new damage
  estimate.
- The NCEI segments share endpoint `(35.303, -97.605)`. The SPC start
  `(35.284, -97.628)` matches the first segment start, and the SPC end
  `(35.341, -97.3999)` matches the second segment end.
- The NWS event page rounds the path to about 14 miles. Research-survey rounded
  values are not substituted for the database values.

SPC's `om` value is a tornado number, not a universal NCEI `EVENT_ID` mapping.
The two NCEI IDs happen to include `451537`, but the curation does not assume
that this is a general crosswalk.

Machine-readable details: `data/curated/moore_event_reconciliation.json`,
`moore_spc_whole_track.csv`, `moore_ncei_segments.csv`, and
`moore_ncei_locations.csv`.

## 2. Time and fatality QC

### Fixed-offset conversion

The SPC format specification defines `tz=3` as CST, and the NCEI rows carry
`CZ_TIMEZONE=CST-6`. The curation therefore interprets the database clocks with
a fixed UTC−6 offset and then displays the corresponding America/Chicago CDT
values separately:

- database start `2013-05-20 13:56` at UTC−6 → `2013-05-20T19:56:00Z` →
  `2013-05-20T14:56:00-0500` (CDT);
- database end `2013-05-20 14:35` at UTC−6 → `2013-05-20T20:35:00Z` →
  `2013-05-20T15:35:00-0500` (CDT).

DST is not applied a second time. This conversion is reproducible, but it is not
a claim that every NWS webpage uses one consistent local-time label.

### Source-label discrepancy retained

The downloaded NWS assessment states on PDF page 12 that its times are Central
Daylight Time unless otherwise identified. The NWS event page contains a final
table headed `Time (CST)` with `1356-1435`, while its narrative includes
`1:56 PM CST (2:56 PM CDT)` and its fast facts use `2:56 PM–3:35 PM CDT`.
Storm Data page 14 prints the two segments with CST times. These source-specific
labels are preserved in `source_time_qc`; no silent rewrite is made.

### Fatality-date anomaly

The NCEI fatalities file contains 24 rows linked to `EVENT_ID=451572`, matching
the event death total. Aggregate date counts are 23 rows dated `05/20/2013` and
one row dated `08/01/2013`. The count is reconciled, but the anomalous date is
**not** corrected or ignored. Only aggregate counts are used as physical/model
indicators; individual fatality records are not needed for the comparison.

## 3. Observed soundings

Station `72357` is Norman/Max Westheimer A, Oklahoma, at latitude `35.180`,
longitude `-97.440`, elevation `345 m`. The downloaded Wyoming profiles contain
pressure in hPa, height in m, temperature in °C, and wind speed in m/s.

| UTC | MUCAPE (J/kg) | MUCIN (J/kg, source convention) | PWAT (mm) | LCL pressure (hPa) | LCL height (m) | Derived 0–6 km bulk wind difference (m/s) |
|---|---:|---:|---:|---:|---:|---:|
| 2013-05-20 12:00 | 4434.8 | -42.0 | 25.9 | 921 | 754 | 25.9264 |
| 2013-05-20 18:00 | 3316.2 | 0.0 | 32.6 | 880 | 1167 | 26.4936 |

The bulk-wind difference is derived by linear interpolation of observed wind
vectors, with the lowest profile level at 0 m AGL. It is **not** an official SPC
STP/SCP calculation. Missing wind fields remain blank rather than becoming
numeric `nan` values.

The SPC 17 UTC event page and GIF are retained as a lead, but the requested tabular
`OUN.txt` returned HTTP 404. The GIF is not used as a numerical sounding dataset.
These profiles are environmental context, not complete storm-scale initial or
boundary conditions.

Files: `data/curated/moore_soundings.csv` (228 rows) and
`moore_sounding_indices.csv`.

## 4. KTLX radar sample

Source: NOAA NEXRAD Level II, KTLX volume
`KTLX20130520_201643_V06.gz` from the `unidata-nexrad-level2` public archive.
The compressed file is 9,548,976 bytes; SHA-256 is
`772e01b154a5c966982a6d0aa2fc78bc64f08a9b77165b74dc02d7aa5aa69275`.
The decompressed `.ar2v` SHA-256 is
`6c1437c3fe80c6e34675f7812eef486ea84408aebf79bfaf70a39b4f1e44434e`.

The volume spans `2013-05-20T20:16:43Z` through `20:20:50Z` and contains 17
fixed-angle entries. The curated sample retains sweeps `0` and `1`, with 720 rays
and 380 selected range gates per sweep (`5125–99875 m`). Field statistics in the
summary and the NPZ arrays use that **same selected range crop**.

| Sweep | Mean elevation | Available moments in selected range | Reflectivity (dBZ) | Radial velocity (m/s) | Nyquist (m/s) |
|---|---:|---|---|---|---:|
| 0 | 0.5123° | Reflectivity and dual-polarization moments; no velocity/spectrum width | valid 158,692; −23.0 to 69.5 | 0 valid gates | 8.30 |
| 1 | 0.5187° | Reflectivity, velocity, and spectrum width; no dual-polarization moments | valid 136,021; −21.5 to 69.5 | valid 136,012; −26.0 to 26.0 | 26.12 |

These are adjacent split-cut sweeps with different moments; they must not be
collocated as simultaneous dual-polarization/velocity measurements. The curated
NPZ has SHA-256
`697cb28d8308164839ca81a84c20cbda3024743ab8c779b79827432f43a1538c`.
The deterministic CSV gate sample contains 18,563 rows, and the bounded screening
file contains 600 rows.

The screening counts include 2,143 sweep-0 gates with `rho_hv < 0.8` and
reflectivity at least 20 dBZ, and 9,844 sweep-1 gates with absolute radial
velocity at least 15 m/s. These are **screening candidates only**, not confirmed
tornado debris signatures or wind measurements.

The figure `figures/ktlx_20130520_201643_low_sweeps.png` is labelled as radar
observables only. It does not show tangential tornado winds.

## 5. Reduced-model diagnostics and comparison boundary

`scripts/compare_model.py` runs two short, reproducible configurations from the
preserved pre-Stage-3 solver snapshot (`../legacy/lab-snapshot/`):

- `phi_control`: 16³ grid, `Re=20`, `dt=0.02`, 25 steps, control/no rotation;
- `phi_gyre`: the same base settings with gyre mode/rotation and gain 0.35.

At the final step (`t=0.5` in solver units), the control run has energy
`0.4485183009`, enstrophy `0.9104045384`, and maximum vorticity `8.0453155628`.
The gyre run has energy `0.4478546642`, enstrophy `0.9099212076`, and maximum
vorticity `8.5546049616`. Maximum divergence is approximately `5.82e-17` in the
gyre run. These are **solver-unit/dimensionless numerical diagnostics**, not
physical tornado measurements.

The descriptive comparison places empirical and model diagnostics side by side
but marks every physical pairing `comparable=false`:

- EF5 damage rating versus model vorticity;
- 26 m/s maximum absolute radial velocity in the selected sweep versus model
  speed;
- 22.289 km database path length versus periodic solver geometry;
- 3316.2 J/kg sounding MUCAPE versus model energy;
- 26.4936 m/s derived bulk wind difference versus model enstrophy.

No numerical error, skill score, wind inversion, or validation claim is computed.
The model has no calibrated geographic coordinates, physical velocity scale,
storm translation, radar forward operator, or damage-forward operator. The blank
`physical_mapping_template.json` records what would be required; it is not a
calibration.

## 6. Reproduction and remaining work

See `README.md` for the complete commands. The original Moore inventory had 24
entries and 22 raw files; after the wide SPC/NCEI phase, `source_manifest.json`
contains 53 source entries and `data/raw_file_manifest.csv` covers all 57
raw-directory files, including the decompressed radar derivative and acquisition
metadata. The acquisition manifests record existing/downloaded status and hashes
where expected hashes were supplied. The S3 listing contains 323 KTLX objects on
2013-05-20 totaling 2,445,066,817
compressed bytes (about 2.28 GiB); the full day was not downloaded. ERA5, raw
NSSL research-radar data, and structure-level damage records remain deferred.

Before any physical empirical/model comparison, the project needs a documented
coordinate and storm-motion mapping, a radar forward operator (including range,
pulse volume, beam height, radial projection, aliasing, and QC), a separately
labelled damage-forward model for EF ratings, an environmental-to-initial/
boundary-condition procedure with uncertainties, and a physically scaled
full-scale solver with convergence studies.

The existing lab server was smoke-checked successfully at `/api/health` and
`/api/state` (HTTP 200). No empirical server endpoint or full-scale solver run
was added in this phase.

## 7. Wide catalog addendum

The wide phase adds the SPC 1950–2025 actual/segment catalogs, 50 case overviews,
source-version comparisons, aggregate summaries, and a bounded NCEI review for
nine cross-check years. NCEI county/zone segments remain separate from SPC
whole-track rows. Candidate links are diagnostic only. Environmental and radar
indicators remain limited to the curated Moore observations; other event fields
are explicitly marked not acquired. Reduced-lab outputs remain descriptive-only
and are not physically comparable to the catalog without the forward operators
and full-scale mapping listed above; the protocol that supplies them is
specified in `docs/ROADMAP.md` (Stage 6, milestones R1–R3).

## Addendum 2026-12-21 — Stage-6 R3 comparability flips (written rationale per CONTRIBUTING.md rule 5)

The Stage-6 forward operator (`lab/unified/forward_operator.py`) is now
committed: standard 4/3-earth beam geometry, radial projection
`v_r = u sin(az) cos(el) + v cos(az) cos(el) + w sin(el)`, per-ray Nyquist
folding `((v+V_n) mod 2Vn) − Vn`, and one common azimuthal-shear stencil
applied to both the observed sweep-1 velocity and the forward-operated model
fields, on the same (720, 380) polar grid. The track-anchored couplet search
(`radar_reference._pair_search`) runs verbatim on both sides.

Consequences for the pairing status:

- **P1 (azimuthal shear) and P2 (peak folded gate speed) flip to
  `comparable=true`.** Both sides are now the same SI quantity sampled by the
  same operator; the residual differences are physical, not definitional.
  Protocol with the values:
  `data/curated/stage6_r3_comparison.json` (model couplet shear 0.4752 s⁻¹ vs
  observed 0.4331 s⁻¹; common-grid peak shear 0.2452 vs 0.2299 s⁻¹; peak
  folded gate speed 26.089 vs 26.0 m s⁻¹).
- **P5 (anchor position) flips to `comparable=true`** as a drift metric: the
  frame origin is the observed couplet midpoint, so the |shear|-weighted
  centroid offset of the forward-operated model field (355 m after the 1.2 s
  protocol run; tolerance max(1000 m, 4·Δx)) measures the model's ability to
  hold the observed anchor, not a seeded identity.
- **P3 (translation speed) stays `comparable=false`:** the moving frame
  (R2) *imposes* the SPC-timing frame velocity as a configuration parameter;
  comparing it with the SPC survey speed would be circular.
- **P4 (core width) stays `comparable=false`:** the SPC width is a
  damage-survey width; no damage-to-wind forward model exists in this
  repository.

The legacy descriptive rows in `comparison_manifest.json` (dimensionless
prototype vs observations) remain `comparable=false` and are guarded by the
new CI test `tests/test_stage6_comparability.py`: every `comparable=true`
Stage-6 row must reference the committed R3 protocol entry.
