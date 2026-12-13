# txm-xanes

*Formerly **xanes2d-analysis** (renamed when 3D XANES was added). The old
commands `xanes2d-analysis` / `xanes2d-refs` still work, as do the old
`XANES2D_*` environment variables, the reference library in
`~/.xanes2d_analysis/references` and the saved settings. To switch an
existing install: `pip uninstall xanes2d-analysis && pip install .`*

**User guide:** in [`docs/`](docs/index.md) (build: `pip install .[docs] &&
sphinx-build -b html docs docs/_build/html`; Read the Docs config included).
The same pages are the "txm-xanes" section of the 32-ID TXM Software
User Guide (https://github.com/mittoalb/32id-gui-docs); edit them here and
copy them over with `tools/sync_docs.sh`.

Analysis of XANES 2D scans from the 32-ID TXM (files written by the XANES 2D
GUI and by pystream's DataMap), and of **3D XANES** series: one reconstructed
volume per energy (tomocupy `*_rec.h5`), see "3D XANES" below.

0. **Datasets** table (like tomogui): pick the experiment's data folder; it
   lists the XANES 2D files, the 3D XANES series (with how many scans are
   reconstructed in `<folder>_rec`) and saved aligned stacks. Double-click
   a row to start the 2D or 3D analysis.
1. **Open** a XANES 2D HDF5 file. Every image is turned into absorption,
   −ln(I/I0), using its own reference image (also when references were
   taken only every N energies). Optional 2×/4× binning and dark level.
2. **Register** the images: sub-pixel phase correlation of every image to a
   reference image (or chained through neighbouring energies), optionally
   only inside a region you place on a sharp feature; multi-scale
   (coarse-to-fine) by default. You see the shifts before applying them.
3. **Spectra**: click a point (N×N average) or add rectangle / ellipse /
   polygon regions; each has its own spectrum, updated when you move it.
4. **Normalize** (pre-edge line, edge step from the post-edge line) with
   ranges you drag on the plot.
5. **Compare** with a reference spectrum, with an energy shift and the
   R-factor against the selected spectrum. **Load reference…** opens the
   local reference library (see below), or any file: XDI, or two columns
   (eV or keV, text or .npy).
6. **Save / load shifts** (CSV, full-resolution pixels vs energy) to reuse
   one scan's registration on other scans that drift the same way.
7. **Edge-energy and edge-step maps** (per-pixel half-step energy / edge
   jump, with masking), and a scale bar. **Save maps…** writes them for the
   whole image to HDF5 or TIFF.
8. **Background removal**: find the sample in the post-edge mean
   (automatic threshold, or **SAM 3** with a text prompt), subtract the
   per-energy background level, hide the background.
9. **Export** spectra to CSV (with ROI definitions, registration and
   normalization settings in the header) and the aligned stack to HDF5.

## Energy calibration

The energies in the files are the recorded monochromator energies, about
30 eV too high at 32-ID (Ni K edge at ~8365 eV). The app corrects them when
a dataset is opened, with the offset from the XANES GUI foil scans
(`Calibrated/`): the foil of the measured element in force when the data
were taken. The **Energy** toolbar button shows the offset and opens a
dialog to choose another foil scan, set it by hand or turn it off. Exported
spectra, maps and aligned stacks record it; saved shifts use the recorded
energies. In Python:

```python
from txm_xanes import calibration
cal = calibration.auto(8300, 8400)     # recorded range in eV
print(cal.describe())                  # recorded energy − 32.25 eV: Ni foil ...
```

The foil scans are also shipped in `txm_xanes/foils/`, so this works away
from the beamline. After each cycle's calibration run
`python tools/update_foils.py` and commit the new files. See the user guide
page *Energy calibration*.

## 3D XANES

Open any `<sample>_<n>_rec.h5` of a series: all volumes of the series are
found and sorted by energy (energy from the reconstruction's
`/measurement/instrument/monochromator/energy`); unwritten reconstructions,
mismatched sizes and repeated energies are left out and listed. Volumes are
~100 GB, so a dialog with XY / XZ previews sets the **crop and binning**, and
shows the memory and reading time; files are read in parallel (4 at once by
default). Reconstructions where the sample came out negative are detected
and the **Invert sign** box is ticked for them. Then everything above
works in 3D on the plane shown (XY, XZ or YZ slice): 3D registration
(dz, dy, dx), volume segmentation and background, voxel (N×N×N) and slab-region spectra, edge maps of the slice, and
**Save maps…** for the whole volume (HDF5 or TIFF). **Save aligned stack…**
writes the loaded volumes to one file that reopens in seconds. User guide:
page "3D XANES".

## Install and run

**At 32-ID** it is installed in the `zview` conda environment (editable
install of `~/Software/xanes2d-analysis`, so a `git pull` there updates it):

```bash
conda activate zview
txm-xanes                       # opens the Datasets table on the last folder
```

Elsewhere:

```bash
pip install .                   # or pip install -e . to follow the checkout
txm-xanes                       # or: txm-xanes scan_001.h5 --bin 2
txm-xanes /data2/32ID/2026-11-experiment     # Datasets table on that folder
txm-xanes /data/exp_rec/sample_095_rec.h5    # a 3D XANES series
python -m txm_xanes scan_001.h5
```

## SAM 3 (optional)

Find sample can use Meta's SAM 3, run from its own environment (Python
>= 3.12, PyTorch, CUDA GPU, Hugging Face access to facebook/sam3):

```bash
conda create -n sam3 python=3.12 && conda activate sam3
pip install torch==2.10.0 torchvision --index-url https://download.pytorch.org/whl/cu128
git clone https://github.com/facebookresearch/sam3.git && pip install -e sam3
hf auth login
```

Then set **SAM 3 Python** in the app (Background → SAM 3 → …) or
`TXM_XANES_SAM3_PYTHON`. Full instructions: user guide, page
"Setting up and using SAM 3".

## Reference spectra library

Measured spectra of standards from the **IXAS XAS Data Library**
(https://xaslib.xrayabsorption.org, public domain): 277 spectra, K edges
S–Cd and L edges of Ce, Eu, W, Pt, Au, Pb (about 6 MB).

- The app downloads the library in the background **on its first start**
  (when the local library is empty). Set `TXM_XANES_NO_AUTO_DOWNLOAD=1` to
  turn this off.
- Or download / update it any time: `txm-xanes-refs download`
  (`--elements Ni Fe` for some only), or **Load reference… → Download /
  update library**. Files already present are skipped.
- `txm-xanes-refs list [--element Ni]` lists it; `txm-xanes-refs where` shows
  the folder: `~/.txm_xanes/references` (set `TXM_XANES_REFS` to use
  another, e.g. a shared one for the beamline).

`pip install` itself does not download anything (pip builds wheels and skips
custom install steps); the first start or `txm-xanes-refs download` does.

Tests: `pip install .[test] && pytest tests`.
