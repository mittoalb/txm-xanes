# Reference spectra

Compare your spectra with measured spectra of standards (metal foils,
oxides, salts).

## The reference library

txm-xanes keeps a local copy of the **IXAS XAS Data Library**
(<https://xaslib.xrayabsorption.org>, public domain): 277 measured spectra,
K edges of S, V, Cr, Mn, Fe, Co, Ni, Cu, Zn, As, Se, Sr, Mo, Cd and L
edges of Ce, Eu, W, Pt, Au, Pb (about 6 MB).

- On its **first start** the program downloads the library in the
  background (about 2 minutes) while you work; the status bar shows the
  progress. Set the environment variable `TXM_XANES_NO_AUTO_DOWNLOAD=1` to
  turn this off.
- To download or update later: **Load reference… → Download / update
  library**, or in a terminal `txm-xanes-refs download`
  (`--elements Ni Fe` for some only). Spectra already there are skipped.
- `txm-xanes-refs list --element Ni` lists what you have;
  `txm-xanes-refs where` prints the folder (`~/.txm_xanes/references`;
  set `TXM_XANES_REFS` to use another, for example a shared folder on a
  computer without internet).

## Loading a reference

Click **Load reference…**:

```{figure} images/reference_library.png
:alt: Reference spectra library dialog
:width: 85%
```

1. Choose the **Element**. With **Only spectra covering this scan's
   energies** ticked, only spectra spanning your scan's energy range are
   listed.
2. Select a spectrum (sample, edge, beamline, file) and click
   **Load selected**, or double-click it.

**From file…** loads any other reference: XDI files (as from the IXAS
library or Athena/Larch exports) or a plain two-column file (energy,
absorption; text or `.npy`, energies in eV or keV). The XANES GUI
`Calibrated/` foil scans can be read this way too, but they hold detector
counts, not absorption.

## Comparing

The reference is drawn as a white dashed line and its name appears in the
**Reference spectrum** box.

- **Energy shift**: moves the reference in energy (positive = to higher
  energy). Your scan's energies are normally calibrated with the foil scan
  (see {doc}`calibration`), so library spectra line up with a shift near
  0; fine-tune with a standard you measured yourself. If the **Energy**
  button reads *Energy: as recorded*, your energies are about 30 eV too
  high: set the shift to the foil offset of the element, e.g. **+32** eV
  for Ni.
- Tick **Normalize (edge step)** so both are normalised the same way.
- **R-factor** (below the Spectra list): Σ(spectrum − reference)² /
  Σ spectrum² for the selected spectrum, over the energies both cover.
  Smaller is more similar.
- **Remove** takes the reference off the plot.

:::{tip}
Spectra of standards measured on 32-ID with XANES 2D (same resolution and
calibration) are the best references. Save them with
**Export spectra…** and load them with **From file…**.
:::
