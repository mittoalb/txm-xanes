# Saving results

## Export spectra…

Saves the ticked spectra to a CSV file (default name
`<scan>_spectra.csv`), one column per spectrum:

- `energy_eV`;
- each spectrum (absorption);
- with **Normalize** ticked, also each normalised spectrum;
- with a reference loaded, the reference at your scan's energies (shifted,
  and normalised when **Normalize** is ticked);
- with **Subtract background** ticked, `background`: the level subtracted
  at each energy.

Lines starting with `#` at the top record how the spectra were made: the
source file, binning and dark level, whether the flat-field correction
was on (3D: the series, its files, the crop and binning, and whether the
sign was inverted), the energy calibration (see {doc}`calibration`), the
registration shifts for every energy, how the background was found and
subtracted (when it was), the normalization ranges (when **Normalize** is
ticked), the position and size of every region or point, and the
reference and its energy shift. The energy column is calibrated unless
the header says *as recorded*. The file opens in any spreadsheet,
Athena/Larch or Python.

## Save shifts…

Saves the registration shifts for reuse on other scans; see
[Reusing shifts on other scans](registration.md#reusing-shifts-on-other-scans). Columns:
`energy_eV` (as recorded, not calibrated, so the file matches other
scans), `dy_px`, `dx_px` (3D: also `dz_px`), in full-resolution pixels.

## Save aligned stack…

Saves the registered images to HDF5 (default `<scan>_aligned.h5`):

| Dataset | Content |
|---|---|
| `/exchange/data_od` | Flat-field corrected absorption −ln(I/I0), aligned (3D: the reconstructed volumes, cropped and binned) |
| `/exchange/data_raw` | 2D only: raw images (minus dark), with the same shifts |
| `/exchange/energy` | Energies, eV, calibrated: attributes `energy_offset` = eV subtracted from the recorded energies (0 = as recorded) and `calibration` |
| `/registration/shifts` | Shift of every image (dy, dx; 3D: dz, dy, dx), in the binned pixels the stack was loaded with |

The file also records the source file, binning and dark level (3D: also
the crop). **Open…** or the Datasets table opens it again in seconds,
with its calibration. Use it also to continue the analysis in other
programs.

## Save maps…

Saves the edge-step and edge-energy maps of the whole image (3D: the
whole volume), computed with the current pre/post-edge ranges, with the
background subtracted and hidden if those boxes are ticked
(see {doc}`maps`). Default name `<scan>_maps.h5`.

- **HDF5**: `/maps/edge_step`, `/maps/edge_energy` (eV) and
  `/maps/edge_energy_masked` (blank where the step is below the
  **Mask step** fraction). Attributes of `/maps`: `pre_edge_eV`,
  `post_edge_eV`, `source`, `binning`, `background_subtracted`,
  `energy_offset`, `energy_calibration` (3D: also `crop`).
- **TIFF** (choose it in the file dialog): two files, `<name>_step.tif`
  and `<name>_edge_energy.tif` (masked when **Mask step** is above 0).
  Uses the `tifffile` package (installed with txm-xanes).
