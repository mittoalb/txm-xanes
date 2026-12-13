# 3D XANES: series of reconstructed volumes

A 3D XANES measurement is one tomography scan per energy. After each scan is
reconstructed (tomocupy), txm-xanes treats the series like a 2D scan
with volumes instead of images: registration, background, spectra and edge
maps all work in 3D.

## What it reads

One reconstructed volume per energy, as tomocupy writes them:

```
<experiment>_rec/<sample>_<scan number>_rec.h5     /exchange/data  (Z, Y, X) float32
```

The energy of each volume is read from
`/measurement/instrument/monochromator/energy` (keV) in the reconstruction,
or, if missing there, from the raw scan `<experiment>/<sample>_<n>.h5`.

## Opening a series

**Open…** any one `*_rec.h5` file of the series (or the raw scan, if its
reconstruction exists). All `<sample>_<n>_rec.h5` files in that folder are
collected and sorted by energy. The dialog lists the files that are left out:

- **reconstruction not written**: the file exists but the reconstruction
  never filled it;
- **different size**: reconstructed with other settings than the rest;
- **same energy**: the energy was measured twice; the later scan is kept.

Full volumes are about 100 GB each, so you choose what to load:

```{figure} images/open_3d_dialog.png
:alt: Open 3D XANES series dialog
:width: 90%

Choosing the crop on the XY and XZ previews (synthetic series).
```

- **Crop**: drag the yellow boxes on the XY (top) and XZ (side) previews,
  or type the ranges. **XY preview at crop centre** re-reads the previews
  through the middle of your crop — use it to find the sample in z.
- **Binning**: average b×b×b voxels while reading (4 is a good start;
  it starts at twice the toolbar **Binning**).
- **Files read at once**: volumes read in parallel. On the beamline NFS, 4
  is about 2.7× faster than 1.

- **Invert sign**: multiplies the volumes by −1. Some reconstructions give
  the sample *negative* values (it looks dark on a light background, and
  becomes more negative above the edge). Absorption must be positive and
  grow across the edge, otherwise edge steps come out negative and the
  edge-energy map is meaningless. The dialog compares the lowest- and
  highest-energy volumes and ticks it when the series is inverted
  ("detected in this series"); the preview is shown with the sign that will
  be loaded.

The dialog shows the memory the loaded volumes will take and a rough reading
time. Zeros (outside the reconstruction circle) become "no data". Volumes
that are empty inside the crop are left out; the status bar lists them.
The energy calibration is applied as for 2D scans ({doc}`calibration`).

**Save aligned stack…** after registration writes the loaded (cropped,
binned, aligned) volumes to one HDF5 file that opens again in seconds:
read the big files once.

## Looking at the volume

```{figure} images/window_3d.png
:alt: 3D XANES series in the main window
:width: 100%

A synthetic 3D series after registration and background removal: the
edge-energy map of one XY slice, an ellipse region through 5 slices and
its spectrum with a Ni foil reference. Energies calibrated with the Ni foil.
```

A row under the energy slider chooses the plane shown — **XY (z slice)**,
**XZ (y slice)** or **YZ (x slice)** — and the slice. The label gives the
slice in the loaded volume and in full-resolution voxels. The display
drop-down shows **Absorption (reconstructed)** or the maps; **Flat-field
correction**, **Dark** and **Transmission** do not apply and are greyed
out.

## Registration

**Register…** works as in 2D, with 3D shifts (dz, dy, dx). The registration
region is the dashed box on the plane shown, through all slices. 3D phase
correlation is slow on big volumes: a region on a sharp feature makes it
much faster and usually more reliable. Multi-scale search is on by default
(see {doc}`registration`). Saved shifts have a dz column and can only be
applied to 3D scans.

**Choose a sharp reference volume.** The reference starts at the energy
shown, i.e. the last one when the series opens. If that volume is badly
reconstructed (arcs and half-circles around the sample, doubled edges —
typically a wrong rotation centre), every shift is wrong: move the energy
slider to a clean volume first. Volumes that are themselves badly
reconstructed cannot be registered well; reconstruct them again (rotation
centre) rather than trusting their shifts.

## Background

**Find sample** segments the whole volume (mean of the post-edge volumes,
automatic threshold). Background voxels are those away from the sample and
inside the reconstruction circle. SAM 3 is available for 2D scans only.

## Spectra

- **Point**: click a voxel on the plane; the spectrum is the mean of an
  N×N×N cube (**Point average**).
- **Regions**: the shape you draw on the plane is extended through
  **Region depth** slices, centred on the slice shown when you place or move
  it. Regions are shown only on planes of the kind they were drawn on, and
  dashed when the slice shown is outside their slab.

The export header records the crop and binning: full-resolution coordinate =
crop start + binning × (index + 0.5).

## Edge maps

The edge-energy and edge-step maps of the plane shown are computed when you
display them. **Save maps…** computes them for the whole volume and writes
HDF5 (`/maps/edge_step`, `/maps/edge_energy`, `/maps/edge_energy_masked`)
or TIFF stacks — open them in napari, Fiji or ParaView.
