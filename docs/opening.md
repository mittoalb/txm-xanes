# Starting and opening data

## Start the program

At 32-ID, txm-xanes is installed in the `zview` conda environment. In a
terminal:

```bash
conda activate zview
txm-xanes                              # opens on the last data folder
txm-xanes /data2/32ID/<experiment>     # opens on this data folder
txm-xanes <scan>_001.h5                # opens this file straight away
txm-xanes <scan>_001.h5 --bin 4        # ... with binning 4
```

| Option | What it does |
|---|---|
| `--theme light` | Light colours instead of the black (dark) theme. Remembered; `--theme dark` goes back. |
| `--bin 1`, `2`, `4` | Binning to load with (default 2), see below. |

Elsewhere, install it with `pip install .` in the `txm-xanes` source folder
and run `txm-xanes` the same way.

On the very first start, the program downloads the library of reference
spectra in the background (about 2 minutes, progress in the status bar;
see {doc}`references`). You can work meanwhile.

## Open a scan

Either way works:

- **Datasets table** (left of the window): pick the experiment's data
  folder with **Browse**, then double-click a row. See {doc}`datasets`.
- **Open…** (toolbar): choose a file.

What can be opened:

| File | What happens |
|---|---|
| XANES 2D file (`<scan>_001.h5`, …) | Loaded with the toolbar **Binning** and **Dark**. |
| One reconstructed volume `<sample>_<n>_rec.h5` of a 3D XANES series | The whole series is found and a crop / binning dialog opens, see {doc}`xanes3d`. |
| A raw tomography scan `<sample>_<n>.h5` | Its reconstruction in `<data folder>_rec` is opened instead, if it exists. |
| A file saved with **Save aligned stack…** | Reopened as it was saved (aligned, same binning and calibration), in seconds. |

Scans taken with **Reference every N energies** are fine: each image is
matched to the flat image recorded for it. A scan that was stopped early
opens with the energies that were completed.

**What you get:** the absorption image at the **highest** energy; the
status bar lists the number of energies, the energy range, the image size
and the number of flat images; the window title shows the dataset; the
**Energy** button shows the energy calibration ({doc}`calibration`).

## Loading settings (toolbar)

| Control | What it does |
|---|---|
| **Binning** | Averages 2×2 or 4×4 pixels while loading (1 = full resolution). Default 2. Faster, less memory and less noise per pixel. A scan of about 100 energies at full camera resolution needs about 3 GB of memory. |
| **Dark** | Camera dark level in counts, subtracted from images and flat images. XANES 2D files contain no dark images, so leave 0 unless you know the offset. |
| **Reload** | Reads the open dataset again with the settings it was opened with, which undoes registration and background removal. |

**Binning** and **Dark** apply when a file is opened. To use other values,
change them and open the file again (double-click its row, or **Open…**).

:::{important}
Opening a dataset, or **Reload**, removes all points and regions and their
spectra. Export what you need first. A loaded reference spectrum stays.
:::

## Energies used: noise-only frames

Sometimes a frame holds no image: the beam was off or lost, the shutter
was closed, the camera returned a dead frame, or (3D) a volume was never
reconstructed or failed. Such a frame ruins spectra, normalization and
edge maps, so when a dataset opens every frame is checked and frames that
look like **noise only** are **unticked** (left out) automatically. The
status bar lists them, e.g. *1 energies excluded (noise only): 8307.8 eV*,
and the toolbar button reads **Energies 30/31…** in orange.

A frame is counted as noise only when any of these holds:

- it is empty (no data, or the same value everywhere);
- it has almost no structure, close to pure noise;
- it looks nothing like the other frames: low correlation with the median
  frame of the series. The sample looks the same at every energy, only
  its absorption changes, so a real image always matches;
- (2D) its raw counts are below 10% of the series median: no beam.

The checks are relative to the rest of the series, so a scan that is
noisy as a whole is not thrown away, and the weaker contrast below the
edge is not mistaken for noise.

To check or change the selection, click **Energies n/N…**. The list shows
every energy with its scores (*structure*, *similarity*, and for 2D
*beam* in % of the median); frames found to be noise are marked *noise*
in orange.

1. Tick or untick energies by hand.
2. **Select all**, **Select none** and **Exclude noise** (back to the
   automatic choice) set the whole list.
3. Untick **Untick noise-only energies automatically when opening data**
   to switch the automatic step off (remembered).
4. **OK** applies the selection.

Unticked energies stay in the stack and you can still look at them with
the energy slider (the label reads *— excluded*). They are left out of:
the spectra and the normalization, the R-factor, the edge maps, the
post-edge image used by **Find sample**, and the exported files (see
{doc}`export`). Registration does not compare them: in chained mode the
chain skips them, and they get the shift of the nearest used frame.
**Save aligned stack…** keeps the selection.

## Flat-field correction

When a XANES 2D file is loaded, every image is divided by its **own flat
image** (I0) and turned into absorption, −ln(I/I0). This is done before
registration, because the flat image records the beam profile on the
camera, which does not move with the sample.

The **Flat-field correction** box in the toolbar (on by default) chooses
what you see and use:

| | On (default) | Off |
|---|---|---|
| Image | absorption −ln(I/I0), or transmission I/I0 | raw images (minus dark): −ln(I), or counts |
| Spectra and maps | from −ln(I/I0) | from −ln(I) |
| **Register…** compares | corrected images | raw images |

Registration shifts are applied to both, so you can switch at any time.
Turn it off only to check the raw data, for example when the flat images
look wrong. It is greyed out for 3D series.

## The image

- **Energy** slider: steps through the energies. The label shows the
  energy and its number (e.g. *8369.75 eV (41/41)*); hover over it to see
  the recorded (uncalibrated) energy too.
- The drop-down under the image shows **Absorption (−ln I/I0)**,
  **Transmission (I/I0)**, **Edge energy map** or **Edge step map**
  ({doc}`maps`). With the flat-field correction off the first two read
  **Absorption (−ln I), raw** and **Intensity (counts), raw**.
- **Contrast:** drag the ends of the bar on the histogram right of the
  image.
- **Zoom** with the mouse wheel; **pan** by dragging the image.
- **Hover** over the image: the status bar shows row, column and value.
- Spectra, regions and the background row are explained in
  {doc}`spectra` and {doc}`background`.

## Scale bar

Tick **Scale bar** under the image; **…** next to it opens the settings:

| Setting | Meaning |
|---|---|
| **Pixel size (full resolution)** | Size of one camera pixel at the sample, in nm (default 16 nm). The program multiplies it by the binning. |
| **Length** | Bar length and unit (nm, µm, mm). |
| **Colour**, **Thickness**, **Text size**, **Position** | Appearance and corner. |

The settings are remembered.

:::{note}
XANES 2D files store the pixel size recorded at scan time. The dialog
shows it for information only and does **not** use it, because it is not
always right. Enter the pixel size you trust.
:::
