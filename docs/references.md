# Reference spectra

Compare your spectra with measured spectra of standards (metal foils,
oxides, salts) to identify the chemical state.

## Load a reference spectrum

1. Click **Load reference…** (toolbar):

   ```{figure} images/reference_library.png
   :alt: Reference spectra library dialog
   :width: 85%
   ```

2. Choose the **Element** (or **All**). With **Only spectra covering this
   scan's energies** ticked (default), only spectra that span your scan's
   energy range are listed.
3. Select a spectrum (the table gives element, edge, sample, beamline and
   file) and click **Load selected**, or double-click it.

**From file…** in the same dialog loads any other spectrum:

- XDI files (from the IXAS library, Athena, Larch);
- plain two-column files, energy and absorption (text, CSV or `.npy`;
  energies in eV or keV), for example a spectrum you exported from
  txm-xanes.

**What you get:** the reference spectrum as a white dashed line on the
plot, and its name, energy range and number of points in the
**Reference spectrum** box. Only one reference spectrum is shown at a
time; **Remove** takes it off.

## Compare

1. Tick **Normalize (edge step)**, so that your spectra and the reference
   spectrum are normalized with the same ranges.
2. Select your spectrum in the **Spectra** list. Below the list, the
   **R-factor** of that spectrum against the reference is shown:
   Σ(spectrum − reference)² / Σ spectrum², over the energies both cover.
   Smaller is more similar; 0 is identical.
3. If needed, set **Energy shift** to move the reference spectrum in
   energy (positive = to higher energy).

When your energies are calibrated (the **Energy** button shows an offset,
see {doc}`calibration`), library spectra line up with an energy shift near
0. If the button reads *Energy: as recorded*, your energies are about
30 eV too high: calibrate first, or set the energy shift to the foil
offset of your element (for example about +32 eV for Ni).

:::{tip}
The best references are standards measured on 32-ID with XANES 2D (same
energy resolution and calibration). Export their spectra with
**Export spectra…** and load them with **From file…**.
:::

## The reference library

txm-xanes keeps a local copy of the **IXAS XAS Data Library**
(<https://xaslib.xrayabsorption.org>, public domain): 277 measured
spectra, K edges of S, V, Cr, Mn, Fe, Co, Ni, Cu, Zn, As, Se, Sr, Mo, Cd
and L edges of Ce, Eu, W, Pt, Au, Pb (about 6 MB).

- It is downloaded in the background on the program's **first start**
  (about 2 minutes; progress in the status bar). Set the environment
  variable `TXM_XANES_NO_AUTO_DOWNLOAD=1` to turn this off.
- To download or update it later: **Load reference… →
  Download / update library**, or in a terminal
  `txm-xanes-refs download` (add `--elements Ni Fe` for some elements
  only). Spectra already present are skipped.
- `txm-xanes-refs list --element Ni` lists what you have;
  `txm-xanes-refs where` prints the folder (`~/.txm_xanes/references`).
  Set `TXM_XANES_REFS` to use another folder, for example a shared one
  on a computer without internet.

The XANES GUI foil scans (`Calibrated/`) can also be loaded with
**From file…**, but they contain detector counts, not absorption.
