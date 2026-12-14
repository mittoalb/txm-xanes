# txm-xanes

Analysis of TXM XANES data from APS 32-ID: **XANES 2D** scans (files
written by the XANES 2D GUI and by pystream's DataMap) and **3D XANES**
series (one tomocupy reconstruction `*_rec.h5` per energy). From raw data
to aligned images, spectra of points and regions, edge-energy and
edge-step maps, comparison with reference spectra, and exported results.

**User guide:** [`docs/`](docs/index.md) — start with the quick start in
[`docs/index.md`](docs/index.md).

## Start it

At 32-ID it is installed in the `zview` conda environment (editable install
of `~/Software/xanes2d-analysis`, so a `git pull` there updates it):

```bash
conda activate zview
txm-xanes                              # Datasets table on the last data folder
txm-xanes /data2/32ID/<experiment>     # Datasets table on that folder
txm-xanes <scan>_001.h5 --bin 2        # open a XANES 2D file
txm-xanes <exp>_rec/<sample>_095_rec.h5   # open a 3D XANES series
txm-xanes --theme light                # light colours (remembered)
```

Elsewhere:

```bash
pip install .                   # or pip install -e . to follow the checkout
txm-xanes                       # or: python -m txm_xanes
```

## What it does

1. **Datasets** table: lists the XANES 2D files, 3D XANES series (with how
   many scans are reconstructed) and saved aligned stacks of an experiment
   folder; double-click to open.
2. **Open**: every image becomes absorption −ln(I/I0) with its own flat
   (reference) image, also when references were taken only every N
   energies. Optional 2×/4× binning. 3D: crop and binning chosen on
   previews; negative reconstructions detected.
3. **Energy calibration**: the recorded energies (about 30 eV too high at
   32-ID) are corrected automatically with the foil scan of the element
   in force when the data were taken (**Energy** toolbar button).
4. **Register**: sub-pixel phase correlation (multi-scale), optionally
   inside a region or chained through neighbouring energies; optional
   non-rigid step (local shifts in patches, smoothed deformation field) for
   parts of the sample that move differently; shifts can be saved and
   reused on other scans.
5. **Spectra** of points and rectangle / ellipse / polygon regions;
   **normalization** with pre/post-edge ranges dragged on the plot.
6. **Background removal**: find the sample (automatic threshold, or SAM 3
   with a text prompt) and subtract the per-energy background level.
7. **Reference spectra** from a local copy of the IXAS XAS Data Library,
   with energy shift and R-factor.
8. **Edge-energy and edge-step maps**, saved for the whole image or volume
   to HDF5 or TIFF.
9. **Export** spectra to CSV (with all settings in the header) and the
   aligned stack to HDF5.

## Reference spectra library

Measured spectra of standards from the IXAS XAS Data Library
(https://xaslib.xrayabsorption.org, public domain): 277 spectra, K edges
S–Cd and L edges of Ce, Eu, W, Pt, Au, Pb (about 6 MB). The program
downloads it in the background on its first start
(`TXM_XANES_NO_AUTO_DOWNLOAD=1` turns this off). From a terminal:

```bash
txm-xanes-refs download [--elements Ni Fe]   # download / update
txm-xanes-refs list [--element Ni]
txm-xanes-refs where                         # ~/.txm_xanes/references, or $TXM_XANES_REFS
```

`pip install` itself downloads nothing.

## Energy calibration (beamline staff)

Foil scans are read from `$TXM_XANES_CALIBRATED`, then
`~/Software/xanes_gui/Calibrated`, then the copies shipped in
`txm_xanes/foils/`. After each cycle's calibration run
`python tools/update_foils.py` and commit the new files. In Python:

```python
from txm_xanes import calibration
cal = calibration.auto(8300, 8400)     # recorded range in eV
print(cal.describe())
```

## SAM 3 (optional)

**Find sample** can use Meta's SAM 3, run from its own environment (Python
≥ 3.12, PyTorch, CUDA GPU, Hugging Face access to `facebook/sam3`). See the
user guide page *Setting up and using SAM 3* (`docs/sam3.md`).

## Former name

The package was called **xanes2d-analysis** until 3D XANES was added. The
commands are now `txm-xanes` and `txm-xanes-refs`. The old `XANES2D_*`
environment variables, the reference library in
`~/.xanes2d_analysis/references` and the saved settings are still found.
To switch an existing install: `pip uninstall xanes2d-analysis && pip
install .`

## Development

- Tests: `pip install .[test] && pytest tests`.
- Docs (Sphinx + MyST, Read the Docs config included):
  `pip install .[docs] && sphinx-build -W -b html docs docs/_build/html`.
  The same pages are the "txm-xanes" section of the 32-ID TXM Software
  User Guide (https://github.com/mittoalb/32id-gui-docs); edit them here
  and copy them over with `tools/sync_docs.sh`.
- Screenshots: `tools/make_screenshots.py`.
