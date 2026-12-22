# PS149 / CONTRASTS — Drone RGB and Surface Classifications

Colocated drone RGB orthomosaics, surface classifications, and sampling-site coordinates from 11 surveys of three Arctic sea-ice floes during the PS149/CONTRASTS expedition (July–August 2025).

The dataset provides RGB imagery and classifications (ice, melt ponds, open water, uncertain areas, and ship) on common **0.1 m grids** in local floe-relative coordinates. Named sampling-site positions are included in the final NetCDF files.

## Examples

### Floe 1 — Ice stations 1a–1c

![Floe 1 RGB and classifications](output/A08_optical_classification/A08_Floe1_ABC_optical_classification.png)

### Floe 2 — Ice stations 2a–2d

![Floe 2 RGB and classifications](output/A08_optical_classification/A08_Floe2_ABCD_optical_classification.png)

### Floe 3 — Ice stations 3a–3d

![Floe 3 RGB and classifications](output/A08_optical_classification/A08_Floe3_ABCD_optical_classification.png)

## Data and outputs

The primary products are 11 NetCDF files containing RGB imagery, surface classifications, and sampling-site coordinates on 0.1 m grids.

| Directory | Contents |
|---|---|
| `output/A12_netcdf_with_sites/` | Final NetCDF datasets |
| `input/` | Frozen transformations, annotations, and metadata |
| `scripts/` | MATLAB processing and export scripts |

Optional scripts A14 and A15 generate additional figures and RGB/classification TIFFs from the final NetCDF files.

## Reproduction

The workflow uses MATLAB with the Image Processing, Mapping, and Statistics and Machine Learning Toolboxes.

Download the original drone orthomosaics from [Blei et al. (2026)](https://doi.org/10.1594/PANGAEA.996057), then run:

```matlab
setenv('PS149_TIFF_DIR', 'C:\path\to\PS149_IceStation_maps_allfiles');
run('C:\path\to\repository\run_clean_reproduction.m');
```

All 11 manual classification annotations, frozen transformations, and sampling-site registrations are included. Run with an empty `output/` directory for a fresh reproduction.

The workflow covers **A06 → A07 → A08 → A09 → A10 → A12 → A13**. Optional A14 and A15 scripts generate further figures and TIFF exports.

## Authors and sources

**Dataset authors:** Evgenii Salganik, Ran Tao, Torben Blei, Marcel Nicolaus.

Original datasets:

- [Blei et al. (2026) — Drone orthomosaics](https://doi.org/10.1594/PANGAEA.996057)
- [Linck Rosenhaim et al. (2026) — Sampling-site coordinates](https://doi.org/10.1594/PANGAEA.992627)