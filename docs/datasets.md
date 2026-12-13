# The Datasets table

The **Datasets** panel, on the left of the window, lists the XANES data in
an experiment's data folder. Double-clicking a row opens it in the right
way: a XANES 2D file is loaded directly, a 3D XANES series opens the crop
/ binning dialog ({doc}`xanes3d`).

```{figure} images/datasets_panel.png
:alt: The Datasets panel
:width: 50%

A synthetic experiment folder: a 3D XANES series with part of its scans
reconstructed (orange) and two XANES 2D files (green).
```

## Steps

1. **Data Folder:** click **Browse** and pick the experiment folder (for
   example `/data2/32ID/<experiment>`), or type the path and press Enter.
   The folder is remembered for the next start.
2. **Recon Folder:** where the reconstructions of 3D XANES scans are. It
   is filled in as `<data folder>_rec` (tomocupy's default); change it only
   if they are elsewhere.
3. Find the dataset: type part of its name in **Filter by name…**, and/or
   choose **All XANES**, **XANES 2D**, **XANES 3D** or **Aligned** in the
   list next to it. Click a column header to sort (newest first by
   default).
4. **Double-click** the row, or press its **Open** button. The open
   dataset is shown in bold.

During an experiment, press **Refresh** to see new files; only files that
changed are read again, so it is quick.

## What the columns mean

| Column | Meaning |
|---|---|
| colour strip, **Status** | green: ready (a 2D file, or a 3D series with every scan reconstructed); orange: part of a 3D series is reconstructed (it opens with the volumes that exist; hover for details); red: not reconstructed yet, or wrong **Recon Folder** (cannot be opened); grey: not XANES. |
| **Type** | **2D** (XANES 2D file), **3D** (3D XANES series: tomography scans `<sample>_<n>.h5` of one sample at two or more energies), **Aligned 2D** / **Aligned 3D** (saved with **Save aligned stack…**), **Tomo** (a tomography scan at one energy; listed only with **Tomography** ticked, cannot be opened here). |
| **Pts** | Number of energies. |
| **Range (eV)** | First and last energy, **as recorded** (not calibrated); for aligned stacks, as saved (calibrated). |
| **Size** | Image (x×y) or volume (x×y×z) size, as stored in the file. |
| **Modified** | Date and time of the file. |

**Datasets** in the toolbar hides or shows the panel; it can also be
dragged out as a separate window.
