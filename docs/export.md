# Saving results

All four save commands are in the toolbar. Each proposes a file name next
to the dataset, which you can change.

| Command | Saves | Default name |
|---|---|---|
| **Export spectra…** | The ticked spectra, as CSV | `<scan>_spectra.csv` |
| **Save maps…** | Edge-step and edge-energy maps of the whole image or volume, HDF5 or TIFF | `<scan>_maps.h5` |
| **Save aligned stack…** | The registered images (or volumes), HDF5 | `<scan>_aligned.h5` |
| **Save shifts…** | The registration shifts, CSV, to reuse on other scans | `<scan>_shifts.csv` |

## Export spectra…

Saves the **ticked** spectra of the **Spectra** list to a CSV file that
opens in any spreadsheet, Athena/Larch or Python. Columns:

- `energy_eV` (calibrated, unless the header says *as recorded*);
- one column per spectrum (absorption), named as in the list;
- with **Normalize** ticked, also `<name> (normalized)` for each;
- with a reference spectrum loaded, `reference`: the reference at your
  energies (with its energy shift; normalized when **Normalize** is
  ticked);
- with **Subtract background** ticked, `background`: the level subtracted
  at each energy.

Lines starting with `#` at the top record how the spectra were made: the
source file, binning and dark level, flat-field correction on or off (3D:
the series and its files, the crop and binning, and whether the sign was
inverted), the energy calibration, the registration shifts, how the
background was found and subtracted, the normalization ranges, the
position and size of every point and region, and the reference spectrum
with its energy shift. Keep this file: it is the record of your analysis.

Energies unticked in **Energies n/N…** (noise-only frames, see
{doc}`opening`) are left out of the rows; a header line lists them.

## Save maps…

Computes both maps for the whole image (3D: the whole volume) with the
energies ticked in **Energies n/N…**, the
current pre/post-edge ranges, background settings and **Mask step**
({doc}`maps`). Choose the format in the file dialog:

- **HDF5**: `/maps/edge_step`, `/maps/edge_energy` (eV) and
  `/maps/edge_energy_masked` (blank where the step is below the
  **Mask step** fraction). The attributes of `/maps` record the ranges
  (`pre_edge_eV`, `post_edge_eV`), `source`, `binning`,
  `background_subtracted`, `energy_offset`, `energy_calibration` (3D: also
  `crop`).
- **TIFF**: two files, `<name>_step.tif` and `<name>_edge_energy.tif`
  (masked when **Mask step** is above 0). Open them in Fiji, napari or
  ParaView.

## Save aligned stack…

Saves the registered images to HDF5, so you can come back later without
loading and registering again, or continue in other programs:

| Dataset | Content |
|---|---|
| `/exchange/data_od` | Absorption −ln(I/I0), aligned (3D: the loaded volumes, cropped and binned) |
| `/exchange/data_raw` | 2D only: raw images (minus dark), with the same shifts |
| `/exchange/energy` | Energies in eV, calibrated; attribute `energy_offset` = eV subtracted from the recorded energies (0 = as recorded) |
| `/exchange/use` | 1 = energy used, 0 = unticked in **Energies n/N…** (restored when reopened) |
| `/registration/shifts` | Shift of every image (dy, dx; 3D: dz, dy, dx), in the binned pixels of the stack |

The file also records the source file, binning and dark level (3D: the
crop). **Open…** or the Datasets table opens it again in seconds, with its
calibration. Points, regions and background settings are not saved.

## Save shifts…

Saves the registration shifts for reuse on other scans, see
[Reusing shifts on other scans](registration.md#reusing-shifts-on-other-scans).
Columns: `energy_eV` (**as recorded**, not calibrated, so the file matches
other scans), `dy_px`, `dx_px` (3D: also `dz_px`), in full-resolution
pixels.
