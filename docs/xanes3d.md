# 3D XANES

A 3D XANES measurement is one tomography scan per energy. Once the scans
are reconstructed with tomocupy, txm-xanes treats the series like a 2D
scan with volumes instead of images: registration, background, spectra and
edge maps all work in 3D. This page covers only what differs from 2D.

## What it reads

One reconstructed volume per energy, as tomocupy writes them:

```
<experiment>_rec/<sample>_<scan number>_rec.h5
```

The energy of each volume is read from the reconstruction
(`/measurement/instrument/monochromator/energy`), or else from the raw
scan `<experiment>/<sample>_<n>.h5`.

## Open a series

1. In the **Datasets** table, double-click the **3D** row of the sample
   (green: all scans reconstructed; orange: some missing, the series opens
   with the ones there). Or **Open…** any one `*_rec.h5` of the series.
   All volumes of the series are collected and sorted by energy.
2. The **Open 3D XANES series** dialog appears. Its header gives the
   number of volumes, the energy range and the volume size. A box lists
   files that are **left out**: reconstructions never written, volumes of
   a different size (reconstructed with other settings), and repeated
   energies (the later scan is kept).

   ```{figure} images/open_3d_dialog.png
   :alt: Open 3D XANES series dialog
   :width: 90%

   Choosing the crop on the XY and XZ previews (synthetic series).
   ```

3. **Crop:** full volumes are about 100 GB each, so load only the part you
   need. Drag the yellow boxes on the XY (top view, left) and XZ (side
   view, right) previews, or type the ranges in **z / y / x from … to**.
   **XY preview at crop centre** re-reads the previews through the middle
   of your crop; use it to find the sample in z.
4. **Binning:** averages b×b×b voxels while reading. It starts at twice
   the toolbar **Binning** (4 by default), a good first choice.
5. **Invert sign:** see below; normally leave it as the program sets it.
6. Check the line above the buttons: memory needed and approximate reading
   time. It warns in bold when the volumes would take more than half of
   the computer's free memory: crop more or bin more.
7. Click **Load**. **Files read at once** (default 4) sets how many
   volumes are read in parallel; 4 is about 2.7× faster than 1 on the
   beamline file server.

**What you get:** the middle XY slice at the highest energy. Zeros outside
the reconstruction circle become "no data". Volumes that turn out empty
inside the crop are left out and listed in the status bar. The energy
calibration is applied as for 2D ({doc}`calibration`).

:::{tip}
After registration, **Save aligned stack…** writes the loaded (cropped,
binned, aligned) volumes to one HDF5 file that opens again in seconds, so
the large reconstructions are read only once. Save it in the data folder
if you want it listed in the Datasets table.
:::

### Invert sign

Some reconstructions give the sample **negative** values (it looks dark on
a light background, and gets more negative above the edge). Absorption
must be positive and grow across the edge; otherwise edge steps come out
negative and the edge-energy map is meaningless. The dialog compares the
lowest- and highest-energy volumes and ticks **Invert sign** when the
series looks inverted (the label then says *detected in this series*).
The previews are shown with the sign that will be loaded.

## Looking at the volume

```{figure} images/window_3d.png
:alt: 3D XANES series in the main window
:width: 100%

A synthetic 3D series after registration and background removal: the
edge-energy map of one XY slice, an ellipse region through 5 slices and
its spectrum with a Ni foil reference. Energies calibrated with the Ni foil.
```

A row under the **Energy** slider chooses the plane shown,
**XY (z slice)**, **XZ (y slice)** or **YZ (x slice)**, and the slice. The
label gives the slice number in the loaded volume and, in brackets, in
full-resolution voxels. **Flat-field correction**, **Dark** and
**Transmission** do not apply and are greyed out; the first display item
reads **Absorption (reconstructed)**.

## What differs from 2D

| Step | In 3D |
|---|---|
| **Register…** | 3D shifts (dz, dy, dx). The registration region is the dashed box on the plane shown, through all slices. 3D registration is slow on large volumes: a region on a sharp feature makes it much faster and usually more reliable. Saved shift files have a dz column and work only for 3D series. **Non-rigid** works in 3D too (patches of 48 voxels by default), for particles that move relative to each other. |
| Registration reference | Choose a volume where the sample is **sharp**. If it is badly reconstructed (arcs or half-circles around the sample, doubled edges, typically a wrong rotation centre), every shift is wrong. Move the **Energy** slider to a clean volume before **Register…**. Badly reconstructed volumes cannot be registered well; reconstruct them again. |
| **Find sample** | Segments the whole volume (**Threshold** only; **SAM 3** is greyed out). Background voxels are taken away from the sample and inside the reconstruction circle. |
| Point | A click averages an N×N×N cube (**Point average**). |
| Regions | The shape you draw is extended through **Region depth** slices (default 5), centred on the slice shown when you place or move it. Regions are shown only on planes of the kind they were drawn on, dashed when the slice shown is outside their slab. |
| Maps | The maps of the plane shown are computed when displayed. **Save maps…** computes them for the whole volume (HDF5, or TIFF stacks). |
| Export | The header records crop and binning: full-resolution coordinate = crop start + binning × (index + 0.5). |
