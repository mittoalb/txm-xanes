# Edge-energy and edge-step maps

The maps colour every pixel by a property of its own spectrum:

- **Edge step map**: the height of the edge jump, i.e. where the element
  is and how much of it.
- **Edge energy map**: the energy where the pixel's normalized spectrum
  reaches half of its edge step. Shifts of this energy usually follow the
  oxidation state or phase (for most transition metals, higher means more
  oxidised).

```{figure} images/edge_energy_map.png
:alt: Edge energy map of two particles
:width: 100%

Edge energy map: the two particles have edges about 12 eV apart and show
in different colours (scale in eV on the right). Synthetic data.
```

## Steps

1. Register the images ({doc}`registration`). Maps of unregistered images
   are blurred and show false edge shifts at particle borders.
2. Choose **Edge energy map** or **Edge step map** in the drop-down under
   the image. The pre-edge (blue) and post-edge (red) ranges appear on the
   plot.
3. Drag the ranges so that the blue one lies below the edge and the red
   one above it, past the white line. The map is recomputed when you
   release them. **The ranges matter more than any other setting.**
4. Adjust the display:

   | Control | Meaning |
   |---|---|
   | Colour list (**turbo**, viridis, plasma, inferno, CET-R4) | Colour scale. |
   | **Mask step < … % of max** | Edge energy map only (default 15 %): pixels whose edge step is below this fraction of the largest step (its 99th percentile) are left blank; they contain too little of the element for a meaningful edge energy. |
   | Histogram (right of the image) | Drag its ends to set the colour range. |

5. Hover over the map: the status bar shows the pixel's edge energy or
   edge step (*masked* for blank pixels).
6. Choose **Absorption** in the drop-down to go back to the images.

```{figure} images/edge_step_map.png
:alt: Edge step map
:width: 60%

Edge step map of the same sample.
```

While a map is shown the **Energy** slider is inactive; clicking the image
still gives spectra. The maps follow the background settings
(**Subtract background**, **Hide background**, {doc}`background`) and the
energy calibration ({doc}`calibration`): with *Energy: as recorded* the
edge energies are about 30 eV too high, but differences between pixels are
not affected.

**Save maps…** (toolbar) writes both maps of the whole image (3D: the
whole volume) to HDF5 or TIFF; see {doc}`export`.

## How they are computed

For every pixel:

1. a straight line is fitted to its spectrum in the blue (pre-edge) range
   and another in the red (post-edge) range;
2. **edge step** = distance between the two lines in the middle of the
   gap between the ranges;
3. the spectrum is normalized (pre-edge line subtracted, divided by the
   edge step) and lightly smoothed along energy (3-point average);
4. **edge energy** = where it first crosses 0.5 between the end of the
   blue range and the start of the red one, interpolated between the two
   energy points around the crossing (so it is not limited to the energy
   step).

Pixels without such a crossing, or masked by **Mask step**, are blank.

## Good practice

- Compare regions rather than single pixels when differences are small:
  a strong white line or noise can move the half-step energy of one pixel
  by a few eV. Binning helps.
- Compare edge energies from maps with each other, not with E0 (a
  different definition, see {doc}`concepts`).
- A scan that starts above the edge has no pre-edge range, so its maps are
  not meaningful.
