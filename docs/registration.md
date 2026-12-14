# Registering the images

During a scan the sample image moves by a few pixels from energy to energy
(zone-plate motion, stage drift). Registration measures that movement and
shifts every image back, so that a pixel is the same spot of the sample at
all energies. Do it before taking spectra or making maps.

## Steps

1. Move the **Energy** slider to a sharp, clear image to use as the
   registration reference. The scan opens at the highest energy, above
   the edge, which is usually a good choice.
2. Click **Register…** (toolbar):

   ```{figure} images/register_dialog.png
   :alt: Register images dialog
   :width: 60%
   ```

   The defaults work for most scans:

   | Setting | Meaning |
   |---|---|
   | **Reference image** | The image the others are aligned to (number and energy). Starts at the one shown. |
   | **Compare** | **Each image to the reference** (default), or **Each image to its neighbour (chained)**, see below. |
   | **Type** | **Rigid** (default): one shift per image. **Non-rigid**: the shift, then a local deformation, see {ref}`non-rigid`. |
   | **Non-rigid: patch, max, smoothing** | Only for **Non-rigid**: patch size (default 128 px in 2D, 48 in 3D), largest local shift (32 / 12 px) and stiffness of the deformation (1 patch spacing). |
   | **Noise filter** | How strongly pixel noise is ignored, in px (default 1.5; higher for noisy images, 0 = off). |
   | **Sub-pixel factor** | Precision: 1/this value of a pixel (default 20, i.e. 0.05 px). |
   | **Speed: Multi-scale**, **levels** | Coarse-to-fine search (default on, levels **auto**). Faster on large images and volumes, and less easily fooled by noise. Untick it to compare full images at full resolution. |
   | **Only inside the registration region** | Compare only the dashed box (see below). Available when **Registration region** is ticked in the main window. |

3. Click **Compute shifts**. A progress bar runs in the status bar
   (**Cancel** stops it). Then a plot shows the shift found for every
   energy, in x (columns) and y (rows):

   ```{figure} images/shifts_preview.png
   :alt: Registration shifts preview
   :width: 80%
   ```

4. **Check the plot** (see below), then click **Apply** to shift the
   images, or **Discard** to leave them as they were.

**What you get:** aligned images; the status bar says which image was the
reference and the largest shift. Step through the energies with the
slider: the sample should stay still.

You can register again: the new shifts are added to the previous ones.
**Reload** goes back to the original, unshifted images.

## Checking the result

| The shift plot shows | Meaning | What to do |
|---|---|---|
| A smooth curve, or small scatter around one | Good. | **Apply**. |
| Single points far from their neighbours | Wrong match for those images (often low-contrast images below the edge). | **Discard**, then try a registration region, a higher **Noise filter**, or chained mode. |
| Shifts that jump at the edge energy | The image looks too different on the two sides of the edge. | Chained mode. |

## Registration region

Tick **Registration region** under the image: a dashed yellow box appears.
Drag and resize it over a sharp feature visible at **all** energies
(particle edges, a crack, a marker). In the **Register…** dialog,
**Only inside the registration region** is then ticked. This is faster and
ignores areas that change strongly with energy or have no structure.

## Chained mode

**Each image to its neighbour (chained)** compares each image with the
next one towards the reference image and adds up the shifts. Neighbouring
energies look alike even when the image changes a lot across the edge.
Small errors add up along the chain, so use the default mode when it
works.

(non-rigid)=
## Non-rigid registration

A shift moves the whole image the same way. When parts of the sample move
differently, for example loose particles that settle independently, or a
slight rotation or change of magnification between energies, some parts
stay misaligned after a rigid registration. You can see it when stepping
through the energies: one particle stays still, another one wobbles.

Choose **Type: Non-rigid** in **Register…**. The rigid shift is computed
first, as usual. Then the image is cut into half-overlapping **patches**
and each patch is registered to the same patch of the reference by phase
correlation. Patches without structure (empty background) are not
measured; they take the shift of their neighbours, and so do patches whose
shift disagrees with their neighbours by more than 1.5 px. The local shifts
are smoothed into a deformation field, and on **Apply** each image is
warped with the rigid shift and the field in a single interpolation.

The shift plot then also shows, per energy, the largest and the rms
**local** shift (dashed), and the text gives how many patches could be
measured.

| Setting | Meaning |
|---|---|
| **patch** | Patch size. Smaller follows finer deformations, but every patch needs structure, and small patches are fooled more easily. In 3D, 48 voxels on a 4×-binned volume is about 20 µm at 32-ID. |
| **max** | Largest local shift searched for, on top of the rigid shift. If the largest local shift in the plot equals this value, increase it (at most about a third of the patch). |
| **smoothing** | Smoothing of the field in patch spacings (0 = none). Higher = stiffer. |

:::{warning}
Non-rigid registration bends the images until they look like the
reference. With patches that are too small or on noisy images it can also
"align" noise, which moves intensity around and changes spectra. Use it
only when the rigid result is visibly misaligned in places, keep patches
large enough to hold clear features, and check that local shifts change
smoothly with energy. Compare a spectrum with and without it.
:::

Non-rigid registration takes longer: in 3D, a few seconds per volume of
about 200×400×400 voxels, and as long again to warp it. A registration
region limits the patches to the box; outside it, the field takes the
values at the box edge. **Save shifts…** stores only the rigid part (it
asks first); **Save aligned stack…** saves the warped images and notes that
non-rigid registration was applied.

## Reusing shifts on other scans

Scans taken one after the other often drift the same way. You can register
one (for example, a scan with good contrast) and apply its shifts to the
others:

1. Register the first scan, then **Save shifts…** (toolbar). The CSV file
   holds the shift for every energy in **full-resolution pixels**.
2. Open the other scan, click **Load shifts…** and choose that file.
   The shifts are matched by (recorded) energy, interpolated if the energy
   points differ, and converted to the binning of this scan.
3. The usual shift plot appears: **Apply** or **Discard**.

If the new scan has energies outside the saved range, the nearest saved
shift is used and the status bar says for how many. 2D and 3D shift files
cannot be mixed.

## How it works

Each image is compared with the reference image by **phase correlation**:
in the Fourier domain only the phase of each spatial frequency is kept,
which gives a sharp peak at the offset between the two images and is
insensitive to the overall change of absorption across the edge. Image
borders are faded out first, and a band-pass filter ignores pixel noise
(the **Noise filter**) and slow variations such as the beam profile. The
peak is then located to a fraction of a pixel (upsampled DFT,
Guizar-Sicairos et al., 2008). With **Multi-scale**, the search is done
first on a reduced image and refined on finer levels around that
estimate. On **Apply**, each image is shifted with linear interpolation.

Rigid shifts are translations only. Rotation, magnification change and
deformation are corrected only by **Non-rigid**, which measures local
shifts patch by patch with the same phase correlation (sub-pixel peak by a
parabola fit) and interpolates them linearly between patch centres.
