# The Datasets table

The **Datasets** panel, on the left of the window, lists what is in an
experiment's data folder, like tomogui's file table. Opening a row starts
the 2D or 3D workflow, depending on what it is.

```{figure} images/datasets_panel.png
:alt: The Datasets panel
:width: 50%

A (synthetic) experiment folder: a 3D XANES series with part of its scans
reconstructed (orange) and two XANES 2D files (green).
```

## Folders

- **Data Folder**: the experiment folder (e.g. `/data2/32ID/2026-11-…`).
  **Browse** picks it; **Refresh** scans it again (only files that changed
  are re-read, so a refresh during an experiment is quick).
- **Recon Folder**: where the reconstructions of 3D XANES scans are. Filled
  in as `<data folder>_rec` (tomocupy's default); change it if they are
  somewhere else.

The last folder is remembered and listed again at the next start.
`txm-xanes /data2/32ID/2026-11-…` opens the app on a folder.

## Rows

| Type | What | Opening it |
|---|---|---|
| **2D** | a XANES 2D file (also files without `.h5`) | loads it (binning and dark from the toolbar) |
| **3D** | a 3D XANES series: tomography scans `<sample>_<n>.h5` of the same sample at two or more energies | the crop / binning dialog on its reconstructions, see {doc}`xanes3d` |
| **Aligned 2D / 3D** | a stack saved with **Save aligned stack…** | loads it |
| **Tomo** | a tomography scan at one energy (shown with **Tomography** ticked) | — |

The coloured strip and the **Status** column:

- green — ready (a 2D file; a 3D series with every scan reconstructed);
- orange — part of a 3D series is reconstructed: it opens with the volumes
  that exist (hover over the status for how many are missing or empty);
- red — not reconstructed yet (or the recon folder is wrong);
- grey — not a XANES dataset.

**Pts** is the number of energies, **Range** the energies in eV (as
recorded, not calibrated), **Size**
the image (x×y) or volume (x×y×z) size. Click a header to sort; the newest
datasets come first. Type in the filter field to find a sample, and choose
**All XANES**, **XANES 2D**, **XANES 3D** or **Aligned** in the list next
to it.

**Double-click** a row, or press its **Open** button. The dataset open in
the window is shown in bold. The panel can be hidden with **Datasets** in
the toolbar, or dragged out as its own window.
