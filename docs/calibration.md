# Energy calibration

The energies stored in the data files are the monochromator settings **as
recorded**. At 32-ID they are a few tens of eV too high: the Ni K edge
(8333 eV) appears at about 8365 eV. txm-xanes corrects this automatically
when a dataset is opened, using the foil scan of the element measured by
the beamline staff with the XANES GUI (**Calibrate** step). You normally
only need to check that it happened.

## Check it

Look at the **Energy** button in the toolbar after opening a dataset:

| The button reads | Meaning | What to do |
|---|---|---|
| *Energy: −32.25 eV (Ni foil)* (example) | Energies are calibrated: 32.25 eV was subtracted, from the Ni foil scan in force when the data were taken. | Nothing. Hover over the button to see which foil scan was used. |
| *Energy: as recorded* (red) | No correction: no foil scan of the element was found, the element could not be guessed from the energy range, or automatic calibration is off. | Click the button and choose a foil scan, or enter the offset by hand. |

Everything after that (the energy axis, E0, the edge-energy maps, the
exported energies) uses the calibrated energies. Differences between
pixels or regions do not depend on the calibration.

## Change it

Click the **Energy** button to open the **Energy calibration** dialog:

```{figure} images/energy_dialog.png
:alt: Energy calibration dialog with the Ni foil scan
:width: 80%

The Ni foil scan in force for the data: its edge ("foil edge", red) is at
8365.2 eV recorded, the tabulated Ni K edge (dashed) at 8333 eV, so
32.25 eV is subtracted. Dotted green: the energy range of the data.
Synthetic data, real foil scan.
```

Choose one of:

- **As recorded (no correction)**.
- **From a foil scan**: choose the element and one of its foil scans; the
  one in force for your data is marked *← in force for this scan*. The
  plot shows the derivative of the foil spectrum with the detected foil
  edge (red), the tabulated edge (dashed) and the energy range of your
  data (dotted green).
- **Offset set by hand**: the number of eV to subtract.

The line under the plot shows the resulting offset and energy range.
**Calibrate automatically when a dataset is opened**: untick it to always
start from the recorded energies (remembered).

Changing the calibration keeps the pre- and post-edge ranges on the same
energy points.

:::{important}
Always use the foil of the element you measured: the offset is different
at each edge (it grows with energy).
:::

## How the offset is found

A metal foil is put in the beam and the monochromator is stepped through
its edge. The foil's edge appears at a **recorded** energy, while its true
(tabulated) value is known:

```
offset            = recorded foil edge − tabulated edge
calibrated energy = recorded energy − offset
```

The recorded foil edge is the first inflection point of the foil
spectrum, the same definition as the tabulated edge energies.

The program guesses the element from the energy range of the data, then
uses the foil scan **in force when the data were taken**: the newest foil
scan of that element made before the data (or up to a day after). If all
are later, the oldest one is used.

Measured offsets in 2026, for orientation:

| Foil (edge, eV) | Mar/Apr | Jul | Sep 22 | Nov 17 |
|---|---|---|---|---|
| Mn K (6539) | +25.0 | +25.0 | +26.8 | +26.8 |
| Fe K (7112) | +21.8 | +22.3 | +22.0 | +22.0 |
| Co K (7709) | +29.0 | +27.8 | +29.0 | +29.0 |
| Ni K (8333) | +35.3 | +31.3 | +33.0 | +32.3 |
| Zn K (9659) | +48.5 | +47.0 | | |
| Pt L3 (11564) | +67.5 | | | (Dec 11) +62.0 |

At a given edge the offset stays within about ±2 eV from cycle to cycle,
about the energy step of most foil scans.

## What is saved

| Output | Energies |
|---|---|
| **Export spectra…** | Calibrated; a header line `# energy: calibrated, …` (or `as recorded`) says how. |
| **Save maps…** | Edge energies calibrated; attributes `energy_offset` and `energy_calibration`. |
| **Save aligned stack…** | `/exchange/energy` calibrated, attribute `energy_offset`. When reopened the file keeps this calibration (it is not corrected twice). |
| **Save shifts…** | **As recorded**, so the shifts match other scans however each is calibrated. |

## For beamline staff

**Where foil scans are read from**, in this order:

1. the folder in `$TXM_XANES_CALIBRATED`, if set;
2. the XANES GUI folder `~/Software/xanes_gui/Calibrated`
   (`<El>_calibrated[_cycleN].npy`);
3. the copies shipped with txm-xanes in `txm_xanes/foils/`
   (`<El>_<YYYY-MM-DD>.txt`), so calibration also works away from the
   beamline.

**After each cycle's calibration**, copy the new foil scans into the
package and commit them:

```bash
python tools/update_foils.py            # reads ~/Software/xanes_gui/Calibrated
git add txm_xanes/foils && git commit -m "Foil scans, cycle ..."
```

Each new `<El>_calibrated*.npy` becomes `txm_xanes/foils/<El>_<date>.txt`,
dated by the file's modification time; files already there are kept. Run
it before the XANES GUI overwrites `<El>_calibrated.npy` at the next
calibration (and rename the old one to `<El>_calibrated_cycleN.npy` as
usual).

The `EnergyCalibrationFileOne/Two` files that XANES 2D passes to
`tomoscan energy` are optics tables (motor positions that keep the image
in focus); they do not correct the energy.

**In Python:**

```python
from txm_xanes import calibration

cal = calibration.auto(e_min=8300, e_max=8400)   # recorded energy range (eV)
print(cal.describe())
energies_calibrated = energies - cal.offset
```

`calibration.auto` guesses the element from the energy range; pass
`scan_time=` (seconds since the epoch) to use the foil scan in force at
that date. `calibration.from_foil(path, "Ni")` uses one particular foil
scan.
