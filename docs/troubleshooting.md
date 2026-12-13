# Troubleshooting

Each entry: what you see, why, and what to do.

## Starting and opening

### `txm-xanes: command not found`

**Cause:** the environment where txm-xanes is installed is not active.
**Fix:** at 32-ID run `conda activate zview` first.

### The Datasets table is empty or says *Choose a data folder*

**Cause:** no folder chosen, or the folder has no XANES files.
**Fix:** **Browse** to the experiment's data folder (where XANES 2D wrote
its files), then **Refresh**. Check the type list next to the filter is on
**All XANES**.

### A 3D row is red (*not reconstructed*)

**Cause:** no reconstructions found in the **Recon Folder**.
**Fix:** reconstruct the scans with tomocupy, or set **Recon Folder** to
where the `*_rec.h5` files are.

### *…: not a XANES 2D file, a reconstruction or an aligned stack*

**Cause:** the file is none of the kinds txm-xanes reads.
**Fix:** open the file written by XANES 2D (or DataMap's 2D XANES
action), a `*_rec.h5` reconstruction of a 3D XANES series, or a stack
saved with **Save aligned stack…**.

### *… is a raw tomography scan*

**Cause:** you opened a raw scan of a 3D series and its reconstruction is
not in `<data folder>_rec`.
**Fix:** reconstruct the series and open one of the `*_rec.h5` files
({doc}`xanes3d`).

### Loading is slow, or the computer runs out of memory

**Cause:** full-resolution images (2D) or a large crop (3D).
**Fix:** 2D: set **Binning** to 2 or 4 and open the file again (about
3 GB for 100 energies at full resolution). 3D: crop more or bin more in the
open dialog; watch the memory estimate there.

### **Reload** did not apply my new Binning or Dark

**Cause:** **Reload** reads the dataset with the settings it was opened
with.
**Fix:** open the file again (double-click its row or **Open…**).

### My points and regions disappeared

**Cause:** opening a dataset or **Reload** removes them.
**Fix:** place them again. Export spectra before switching datasets.

## Energy

### The **Energies** button is orange, or an energy is missing from the spectra and the export

*Cause:* that frame looked like noise only (no beam, a dead frame, an
empty or failed volume) and was unticked automatically.
*Fix:* click **Energies n/N…** and look at the frame with the slider. If
it is fine, tick it again; **Select all** keeps every energy. To switch the
automatic step off, untick the check box at the bottom of that dialog.

### The energies are about 30 eV too high, or the **Energy** button reads *Energy: as recorded* in red

**Cause:** no foil scan of the element was found, the element was not
recognised from the energy range, or automatic calibration is off.
**Fix:** click the **Energy** button and choose a foil scan, or set the
offset by hand ({doc}`calibration`).

### A reference spectrum is shifted by tens of eV from my spectrum

**Cause:** your energies are not calibrated (see above), or the reference
was measured with a different calibration.
**Fix:** calibrate your energies; fine-tune with **Energy shift**.

## Image and registration

### The image looks wrong: stripes, patches or negative absorption

**Cause:** usually a bad flat image (sample not fully out of the beam, or
beam change between image and flat).
**Fix:** untick **Flat-field correction** to look at the raw images. If
only some energies are affected, try **Subtract background**
({doc}`background`).

### The shift plot has jumps at a few energies

**Cause:** wrong matches, often for low-contrast images below the edge.
**Fix:** **Discard**; put a **Registration region** on a sharp feature
visible at all energies, raise the **Noise filter**, or use the chained
mode ({doc}`registration`).

### The sample still moves after registration

**Cause:** the shifts were discarded, or the registration reference image
was blurred.
**Fix:** move the slider to a sharp image and register again (shifts add
up), or **Reload** and start over.

### *Load shifts*: the shifts do not fit, or a message about 2D/3D shifts

**Cause:** the saved shifts come from a scan that drifted differently, or
from a 2D scan applied to a 3D series (or the reverse).
**Fix:** **Discard** and register this scan itself.

## Spectra and maps

### *No spectra to export*

**Cause:** no point or region, or all are unticked in the **Spectra**
list.
**Fix:** click the image or add a region, and tick it.

### A region's spectrum does not change when I move it, or is empty

**Cause:** it updates when you release the mouse; a region outside the
image has no pixels.
**Fix:** release the mouse; move the region onto the image.

### Spectra are wavy, or the absorption of empty areas is not zero

**Cause:** small beam-intensity changes between each image and its flat
image.
**Fix:** **Find sample**, then tick **Subtract background**
({doc}`background`).

### Normalized spectra do not go from 0 to 1, or look distorted

**Cause:** the blue or red range lies on the edge or on the white line, or
contains too few energy points.
**Fix:** drag the blue range onto the flat part below the edge and the red
range above the white line. Each range needs at least two energy points.

### The edge-energy map is mostly blank

**Cause:** **Mask step** too high, ranges in the wrong place, or the scan
does not cover the edge.
**Fix:** lower **Mask step <**; check the blue and red ranges lie below and
above the edge.

### 3D: edge steps are negative, the edge-energy map makes no sense

**Cause:** the reconstructions are negative (sample darker than the
background).
**Fix:** open the series again and tick **Invert sign** in the open dialog
({doc}`xanes3d`).

### No R-factor is shown

**Cause:** no reference spectrum loaded, or no spectrum selected in the
**Spectra** list.
**Fix:** **Load reference…** and click a spectrum in the list.

## Background and SAM 3

### **Subtract background** and **Hide background** are greyed out

**Cause:** the sample has not been found yet.
**Fix:** click **Find sample** first.

### Find sample includes background, or misses part of the sample

**Cause:** threshold not suited, or the red post-edge range is not above
the edge.
**Fix:** change **Threshold**; tick **Normalize (edge step)** and check
the red range. For difficult samples (2D) try **SAM 3** ({doc}`sam3`).

### SAM 3 is greyed out

**Cause:** a 3D series is open; SAM 3 works on 2D scans only.

### SAM 3 does not work

See the table at the end of {doc}`sam3`.

## Reference library

### The reference list is empty

**Cause:** the library has not been downloaded (no internet on the first
start, or `TXM_XANES_NO_AUTO_DOWNLOAD` set).
**Fix:** **Load reference… → Download / update library**, or run
`txm-xanes-refs download`. On a computer without internet, copy the
library folder from another computer and set `TXM_XANES_REFS` to it.

### The spectrum I want is not listed

**Cause:** **Only spectra covering this scan's energies** hides spectra
that do not span your whole energy range.
**Fix:** untick it, or choose **All** in **Element**.
