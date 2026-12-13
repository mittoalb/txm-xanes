# Energy calibration

The energies stored in the data files are the **monochromator set points
as recorded**, without correction. At 32-ID they are a few tens of eV
too high: the Ni K edge (8333 eV) shows up at about 8365 eV. Edge
energies read from spectra or from the edge-energy maps ({doc}`maps`) have
to be corrected before they are compared with the literature or with
references from other beamlines.

:::{note}
The `EnergyCalibrationFileOne/Two` files that XANES 2D passes to
`tomoscan energy` are *optics* tables (the motor positions that keep the
image in focus at each energy). They do not correct the energy.
:::

## Foil scans

The correction comes from the foil scans of the XANES GUI's **Calibrate**
step: a reference metal foil is put in the beam, the monochromator is
stepped through the edge, and the summed detector counts are saved as
`Calibrated/<El>_calibrated[_cycleN].npy`. The foil's edge appears at the
*recorded* energy where the tabulated edge of the element is, so

```
offset            = recorded foil edge − tabulated edge
calibrated energy = recorded energy − offset
```

The recorded foil edge is the **first inflection point** of −ln(counts),
the same definition as the tabulated edge energies: the first maximum of
the derivative that reaches at least half of the largest one. Ni, Co and Cu
foils have two derivative peaks of similar height a few eV apart. Taking
simply the steepest point would jump between them from scan to scan.

## Offsets in 2026

| Foil (edge, eV) | Mar/Apr | Jul | Sep 22 | Nov 17 |
|---|---|---|---|---|
| Mn K (6539) | +25.0 | +25.0 | +26.8 | +26.8 |
| Fe K (7112) | +21.8 | +22.3 | +22.0 | +22.0 |
| Co K (7709) | +29.0 | +27.8 | +29.0 | +29.0 |
| Ni K (8333) | +35.3 | +31.3 | +33.0 | +32.3 |
| Zn K (9659) | +48.5 | +47.0 | | |
| Pt L3 (11564) | +67.5 | | | (Dec 11) +62.0 |

- **From cycle to cycle** the offset at a given edge stays the same to
  within about ±2 eV. That is about the energy step of most foil scans
  (3–4 eV), so finer foil scans around the edge would pin it down better.
- **Between edges** it changes (it grows with energy, as expected for an
  angle offset of the monochromator). **Always use the foil of the element
  you measured.**

## Where the foil scans are read from

1. `$TXM_XANES_CALIBRATED`, if set;
2. the XANES GUI folder, `~/Software/xanes_gui/Calibrated` (on the
   beamline computers);
3. the copies shipped with txm-xanes, in `txm_xanes/foils/`
   (`<El>_<YYYY-MM-DD>.txt`), so the calibration also works away from
   the beamline.

For a dataset, the foil scan **in force when the data were taken** is
used: the newest foil scan of the element made before the dataset (or up
to a day after it). If all of them are later, the oldest one is used.

## In the app

When a dataset is opened, the energies are **calibrated automatically**:
the element is guessed from the energy range and the foil scan in force at
the date of the data is used. The **Energy** button in the toolbar shows
the result (e.g. *Energy: −32.25 eV (Ni foil)*); its tooltip says which foil
scan was used. If no foil scan fits, it reads *Energy: as recorded* in red.

Click it to open the **Energy calibration** dialog:

```{figure} images/energy_dialog.png
:alt: Energy calibration dialog with the Ni foil scan
:width: 80%

The Ni foil scan in force for the data: its edge (first inflection,
"foil edge") is at 8365.2 eV recorded, the tabulated Ni K edge (dashed) at
8333 eV, so 32.25 eV is subtracted. Dotted green: the energy range of the
data. Synthetic data, real foil scan.
```

- **As recorded**: no correction.
- **From a foil scan**: choose the element and one of its foil scans (the
  one in force for the data is marked). The plot shows the derivative of
  the foil's −ln(counts) with the detected edge (red), the tabulated edge
  (grey) and the energy range of the data (green).
- **Offset set by hand**.
- **Calibrate automatically when a dataset is opened**: untick to always
  start from the recorded energies.

Changing the calibration keeps the pre- and post-edge ranges on the same
energy points. Hovering over the energy label under the image shows the
recorded energy of the frame too.

What is recorded where:

- **Export spectra…**: the energy column is calibrated; a header line
  `# energy: calibrated, …` (or `as recorded`) says how.
- **Save maps…**: edge energies are calibrated; the file has the attributes
  `energy_offset` and `energy_calibration`.
- **Save aligned stack…**: `/exchange/energy` is calibrated, with the
  attribute `energy_offset`. Opened again, the file keeps that calibration
  (it is not corrected a second time).
- **Save shifts…** uses the **recorded** energies, so shifts match other
  scans however each one is calibrated.

## In Python

```python
from txm_xanes import calibration

cal = calibration.auto(e_min=8300, e_max=8400)   # recorded energy range (eV)
print(cal.describe())
# recorded energy − 32.25 eV: Ni foil scan Ni_calibrated.npy has its edge
# at 8365.2 eV, tabulated Ni K edge 8333.0 eV
energies_calibrated = energies - cal.offset
```

`calibration.auto` guesses the element from the energy range. Pass
`scan_time=` (seconds since the epoch, e.g. the file's modification time)
to choose the foil scan in force at that date. `calibration.from_foil(path,
"Ni")` uses one particular foil scan.

## After each cycle's calibration (beamline staff)

Copy the new foil scans into the package and commit them:

```bash
python tools/update_foils.py            # reads ~/Software/xanes_gui/Calibrated
git add txm_xanes/foils && git commit -m "Foil scans, cycle ..."
```

Each new `<El>_calibrated*.npy` becomes `txm_xanes/foils/<El>_<date>.txt`,
dated by the file's modification time. Files already there are kept, so
run it before the XANES GUI overwrites `<El>_calibrated.npy` at the next
calibration. Rename the old one to `<El>_calibrated_cycleN.npy` as usual.
