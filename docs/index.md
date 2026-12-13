# txm-xanes: analysing XANES 2D and 3D scans

**txm-xanes** opens the files written by **XANES 2D** (and by
DataMap's 2D XANES action) — and 3D XANES series of reconstructed volumes,
see {doc}`xanes3d` — and turns them into spectra and maps:

1. every image is divided by its own reference image (flat-field
   correction);
2. the images are **registered** (aligned) so the sample is in the same
   place at every energy;
3. you click a point or draw regions and get their **spectra**;
4. you look at **edge-energy** and **edge-step maps**;
5. you **compare** with reference spectra of standards and **export** the
   results.

The energies in the files are the recorded monochromator energies, about
30 eV too high at 32-ID. When a dataset is opened they are corrected with
the foil scan of the element (**Energy** button in the toolbar); see
{doc}`calibration`.

```{figure} images/main_window.png
:alt: The txm-xanes window with an image, two spectra and a reference
:width: 100%

The window: the Datasets table (left), the image at the selected energy
with a clicked point (orange +) and two regions (green rectangle, red
ellipse), and their normalised spectra with a Ni foil reference from the
library (right). Synthetic demonstration data.
```

## Quick start

1. Start it (at 32-ID first `conda activate zview`): `txm-xanes`, `txm-xanes /data/my_experiment` or
   `txm-xanes my_scan_001.h5`.
2. In the **Datasets** table ({doc}`datasets`) pick the experiment folder
   and double-click a dataset — or **Open…** a file. Keep **Binning** at 2
   for large images.
3. **Register…** → **Compute shifts** → check the plot → **Apply**.
4. Optionally **Find sample** and tick **Subtract background** (see
   {doc}`background`).
5. Click the sample, or use **+ Rectangle** / **+ Ellipse** / **+ Polygon**.
6. Tick **Normalize (edge step)** and drag the blue (pre-edge) and red
   (post-edge) ranges on the plot.
7. **Load reference…** to compare, and **Export spectra…** to save.

```{toctree}
:maxdepth: 2

datasets
opening
registration
background
sam3
spectra
maps
references
calibration
export
xanes3d
troubleshooting
```
