# txm-xanes user guide

**txm-xanes** turns TXM XANES data from 32-ID into spectra and chemical
maps. It reads:

- **XANES 2D** scans: one HDF5 file per scan, written by the XANES 2D GUI
  (or by DataMap's 2D XANES action), with one image per energy;
- **3D XANES** series: one tomography scan per energy, reconstructed with
  tomocupy (`*_rec.h5`), see {doc}`xanes3d`.

With it you align the images, click points or draw regions to get their
absorption spectra, compare them with spectra of standards, make
edge-energy and edge-step maps, and export everything.

```{figure} images/main_window.png
:alt: The txm-xanes window with an image, two spectra and a reference
:width: 100%

The window. Left: the **Datasets** table. Middle: the image at the chosen
energy, with a clicked point (orange +) and two regions (green rectangle,
red ellipse), and the controls below it. Right: the spectra, normalized,
with a Ni foil reference spectrum (white dashed); the shaded bands are
the pre-edge (blue) and post-edge (red) ranges. Synthetic data.
```

## Quick start

Typical session for a XANES 2D scan. Each step links to its page.

1. **Start the program.** In a terminal at 32-ID:

   ```bash
   conda activate zview
   txm-xanes
   ```

   It opens on the last data folder you used. The window is dark;
   `txm-xanes --theme light` gives light colours (remembered). See
   {doc}`opening`.

2. **Open a scan.** In the **Datasets** table, **Browse** to the
   experiment's data folder and **double-click** a row ({doc}`datasets`).
   Or use **Open…** in the toolbar. Leave **Binning** at 2 unless you need
   full resolution.
   *You get:* the absorption image at the highest energy, and the
   **Energy** button in the toolbar showing the energy calibration, e.g.
   *Energy: −32.25 eV (Ni foil)*.

3. **Check the energy calibration.** If the **Energy** button reads
   *Energy: as recorded* in red, the energies are uncorrected (about 30 eV
   too high); click it and pick a foil scan ({doc}`calibration`).
   If the **Energies n/N…** button is orange, some frames held only noise
   (e.g. no beam) and were left out; click it to see which
   ({doc}`opening`).

4. **Register (align) the images.** Click **Register…** →
   **Compute shifts**, check that the plot of shifts is smooth, then
   **Apply** ({doc}`registration`).

5. **Get spectra.** Click the sample for the spectrum of a point, or add
   regions with **+ Rectangle**, **+ Ellipse**, **+ Polygon**
   ({doc}`spectra`).

6. **Normalize.** Tick **Normalize (edge step)**, then drag the blue
   (pre-edge) band below the edge and the red (post-edge) band above it.

7. *Optional:* **remove the background.** Click **Find sample**, check the
   cyan outline, tick **Subtract background** ({doc}`background`). This
   removes beam-intensity offsets that make spectra wavy.

8. *Optional:* **compare with a standard.** **Load reference…**, pick a
   spectrum from the library; read the **R-factor** ({doc}`references`).

9. **Look at the maps.** In the drop-down under the image choose
   **Edge energy map** or **Edge step map** ({doc}`maps`).

10. **Save.** **Export spectra…** (CSV), **Save maps…** (HDF5 or TIFF),
    **Save aligned stack…** (HDF5) ({doc}`export`).

For a **3D XANES** series the steps are the same; opening the series asks
for a crop and binning first, and you work on one slice at a time. See
{doc}`xanes3d`.

New to XANES analysis, or unsure what *edge step* or *edge energy* mean
here? See {doc}`concepts`.

```{toctree}
:caption: Getting started
:maxdepth: 2

opening
datasets
concepts
```

```{toctree}
:caption: Analysis steps
:maxdepth: 2

calibration
registration
spectra
background
references
maps
export
```

```{toctree}
:caption: 3D XANES
:maxdepth: 2

xanes3d
```

```{toctree}
:caption: Setup and help
:maxdepth: 2

sam3
troubleshooting
```
