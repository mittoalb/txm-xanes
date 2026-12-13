# Key terms

The words used in the program and in this guide, in the order you meet
them.

Absorption
: What the image shows, −ln(I/I0): I is the image of the sample, I0 the
  beam without the sample. More material, or a more strongly absorbing
  element, gives a higher value. A spectrum is the absorption of one
  point or region at every energy.

Flat images (I0)
: Images of the beam with the sample moved out, taken during the XANES 2D
  scan. XANES 2D calls them **references**. Every sample image is divided
  by its own flat image when the file is loaded (**flat-field
  correction**). In 3D the reconstruction already gives absorption, so
  there is no flat-field step.

Registration
: Aligning the images so that a pixel is the same spot of the sample at
  every energy. The sample drifts by a few pixels during a scan; without
  registration, spectra mix neighbouring material and maps are blurred at
  edges. The image all others are aligned to is the **registration
  reference image**.

Absorption edge
: The sharp rise of absorption when the energy becomes high enough to
  eject a core electron of the element (for example the Ni K edge near
  8333 eV). Its exact position and shape depend on the chemical state:
  for most transition metals the edge moves to higher energy as the
  element is more oxidised (a few eV between oxidation states).

Pre-edge and post-edge ranges
: Two energy ranges you set on the spectrum plot: blue below the edge,
  red above it. A straight line is fitted to the spectrum in each. They
  define the normalization, the edge step and the edge energy, and the red
  one is also used to find the sample. When the program opens a scan they
  cover the first 20 % and the last 30 % of the energy range.

Edge step
: The height of the jump at the edge: the distance between the post-edge
  and pre-edge lines. It is proportional to how much of the element the
  beam crosses. The **edge step map** shows it for every pixel.

Normalization
: Subtracting the pre-edge line and dividing by the edge step, so that
  every spectrum goes from about 0 below the edge to about 1 above it.
  Normalized spectra of thick and thin parts of the sample can be compared
  directly; only their shape (the chemistry) differs.

Edge energy (edge-energy map)
: For each pixel, the energy where its normalized spectrum crosses 0.5
  (half the edge step). It is less sensitive to noise than the steepest
  point, so this is what the **edge energy map** shows.

E0
: Shown next to **Normalize (edge step)** for the selected spectrum: the
  energy of the steepest rise. For the same spectrum it is usually a few
  eV different from the half-step edge energy of the maps. Compare E0 with
  E0, and map values with map values.

White line
: A peak just above the edge, strong in oxides and other compounds. Keep
  the post-edge range above it.

Energy calibration
: The energies in the files are the monochromator settings as recorded,
  about 30 eV too high at 32-ID. The program subtracts an offset measured
  with a foil of the element, so that edge energies can be compared with
  the literature. See {doc}`calibration`.

Reference spectrum
: The spectrum of a known standard (metal foil, oxide, salt) drawn on the
  plot for comparison. Not to be confused with the flat images or the
  registration reference image. See {doc}`references`.

R-factor
: How different your spectrum is from the reference spectrum,
  Σ(spectrum − reference)² / Σ spectrum². 0 means identical; smaller is
  more similar.
