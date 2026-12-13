# Background removal

The **Background** row under the image finds the sample, and can then
subtract the background level at every energy and hide everything that is
not sample. This is optional, but it often makes spectra cleaner.

**Why subtract the background?** The beam intensity changes slightly
between each image and its flat image. That adds an offset that is the
same for every pixel of one energy and makes spectra wavy. Subtracting
the absorption measured in empty areas of the same image removes it, and
empty areas become 0.

```{figure} images/background.png
:alt: Sample found and outlined, background subtracted and hidden
:width: 100%

**Find sample** with **Threshold**: the sample outline in cyan, the
background subtracted and hidden. Synthetic data.
```

## Steps

1. Register the images first ({doc}`registration`).
2. Tick **Normalize (edge step)** to see the ranges on the plot, and make
   sure the red **post-edge** range lies above the edge. The sample is
   found in the **mean of the post-edge images**, where it has the
   highest contrast. (The red range is used even when it is not shown.)
3. Choose the method in the **Background:** list and click
   **Find sample**:

   | Method | How it works |
   |---|---|
   | **Threshold** (default) | Pixels above a threshold (after light smoothing) are sample; small specks are removed and holes filled. The threshold is set automatically (Otsu's method) and shown in **Threshold**; change it and the mask follows at once. |
   | **SAM 3** | Meta's Segment Anything Model 3 finds the objects described by the text prompt next to the list (default `particle`; try `cell`, `grain`, `crystal`). Needs a separate set-up, see {doc}`sam3`. 2D only. |

4. Check the cyan outline on the image. The grey text at the end of the
   row says how the sample was found, what fraction of the image it covers
   and how many background pixels there are. If the outline is wrong,
   change **Threshold** (or the SAM 3 prompt) and try again.
5. Tick what you want:

   | Box | Effect |
   |---|---|
   | **Subtract background** | At every energy, the median absorption of the background is subtracted from the image, the spectra and the maps. Background pixels are those at least 3 pixels away from the sample. |
   | **Hide background** | Everything outside the sample is left blank in the image and the maps. |
   | **Outline** | Shows or hides the cyan sample outline. |

**What you get:** flatter, cleaner spectra, and with **Hide background**
maps without the empty areas. With **Flat-field correction** off, the empty
areas act as the flat image (I0).

## When the sample is found again

- After **registration** (the sample moved): with **Threshold** it is found
  again with the same threshold; with **SAM 3** the mask is removed and the
  status bar asks you to press **Find sample** again.
- After switching **Flat-field correction**: with **Threshold** a new
  threshold is set; a SAM 3 mask is kept.
- **Reload** or opening another dataset removes it.

## In exported files

With **Subtract background** ticked, **Export spectra…** adds a
`background` column (the level subtracted at each energy) and a header
line saying how the sample was found.
