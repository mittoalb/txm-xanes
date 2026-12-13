# Spectra from points and regions

Every point or region you place on the image gives a spectrum: its mean
absorption at every energy. Register the images first
({doc}`registration`).

## A point

1. Click the image. The spectrum of that spot appears on the plot as
   **Point**: the mean of a small square around it, set by
   **Point average** (default 3 px, i.e. 3×3 pixels).
2. Click elsewhere to move the point; the spectrum follows.
3. To keep it and start another, click **Keep point**: it becomes
   **Point 1**, **Point 2**, …, and the next click makes a new **Point**.

## Regions

1. Click **+ Rectangle**, **+ Ellipse** or **+ Polygon**. The region
   appears in the middle of the image, in its own colour, as
   **Region 1**, **Region 2**, ….
2. Drag it onto the area of interest; drag its handles to change its
   shape (for a polygon, drag the corner points).
3. Its spectrum (the mean over all pixels inside) is updated when you
   release the mouse.

Use regions rather than single points when the signal is noisy or the
differences you look for are small.

## The Spectra list

Each point and region has an entry in the **Spectra** list (right).

| What you do | Effect |
|---|---|
| Untick an entry | Hides its curve and its marker or region. Unticked spectra are not exported. |
| Double-click its name | Rename it (used in the legend and as the column name in exported files). |
| Select it, **Remove selected** | Deletes the spectrum and its point or region. |
| Select it | E0 and the R-factor refer to the selected spectrum. |

The dashed vertical line on the plot marks the energy shown in the image.

## Normalize

Raw spectra differ in height because the sample is thicker in some
places. To compare their shapes (the chemistry), normalize them:

1. Tick **Normalize (edge step)**. Two shaded bands appear on the plot:
   **blue** = pre-edge range, **red** = post-edge range. They start at
   the first 20 % and the last 30 % of the energy range.
2. Drag the bands, and their edges, so that the blue one lies on the flat
   part **below** the edge and the red one **above** the edge, past the
   white line (the peak just above the edge).
3. Check that the normalized spectra go from about 0 below the edge to
   about 1 above it.

A straight line fitted in the blue range is subtracted, and the spectrum is
divided by the edge step, the distance between the lines fitted in the red
and blue ranges. All spectra, the reference spectrum and the maps use the
same ranges. The red range is also used by **Find sample**
({doc}`background`).

**What you get:** next to the checkbox, **E0** of the selected spectrum,
the energy of its steepest rise. For the same spectrum, E0 is usually a
few eV different from the half-step energy shown in the edge-energy map
({doc}`concepts`).

:::{tip}
If a scan starts at or above the edge, there is no real pre-edge range;
normalized spectra and maps of such a scan are not meaningful.
:::
