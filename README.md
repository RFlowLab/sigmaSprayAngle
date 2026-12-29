# sigmaSprayAngle

**Image-based spray angle measurement with a statistical, operator-free fitting domain.**

This repository contains the Python image-processing code used in:

> A. Fauzy and M.-H. Wu, "A Statistical Criterion for Image-Based Spray Angle Determination from Ensemble-Averaged Axial Intensity Profiles," *Results in Engineering*, 112403 (2026). [https://doi.org/10.1016/j.rineng.2026.112403](https://doi.org/10.1016/j.rineng.2026.112403)

Please cite the paper if you use this code (see [Citation](#citation)).

<p align="center">
  <img src="docs/figures/fig13a_fitting_domain.png" width="520" alt="Spray boundary points fitted from the nozzle exit down to Z_sigma',min">
</p>

---

## Why this exists

A spray angle measured from images depends on where you stop the line fit. Move the downstream limit of the fitting window, Z<sub>ROI</sub>, and the angle changes. At 0.5 MPa it changes by more than 45° between the near-nozzle peak and Z<sub>ROI</sub> = 30 mm. A fixed limit can't work across operating conditions either: the same axial position may lie in the intact liquid sheet at one pressure and in the dispersed droplet field at another.

<p align="center">
  <img src="docs/figures/fig7_angle_vs_zroi.png" width="480" alt="Spray angle versus downstream fitting limit Z_ROI">
  <br><em>Fitted spray angle versus the downstream fitting limit Z<sub>ROI</sub> at 0.5, 2.0 and 4.0 MPa (Fig. 7 in the paper).</em>
</p>

This code takes the downstream limit from the image statistics instead of leaving it to the operator. That limit is **Z<sub>σ',min</sub>**, the minimum of the axial derivative of the row-wise intensity standard deviation.

---

## Method in brief

### 1. Pre-processing (each frame)

<p align="center">
  <img src="docs/figures/fig4_preprocessing.png" width="760" alt="Preprocessing workflow">
  <br><em>(a) non-spraying reference, (b) Canny edges, (c) nozzle edges and centreline, (d) cropped reference, (e) cropped spray frame, (f) normalized image G* (Fig. 4).</em>
</p>

1. **Geometric reference.** Canny edge detection on the non-spraying frame (frame 0) gives the injector lip plane (Z = 0) and the spray centreline.
2. **Crop.** The window starts at the lip plane: 50 mm transverse × 30 mm axial.
3. **Background subtraction.** $G = I_{bg} - I_{sp}$. Liquid appears bright on a dark field.
4. **Outlier removal.** A lower-tail Tukey IQR fence, $G_{i,j} < Q_1 - 1.5\,(Q_3 - Q_1)$. Flagged pixels are replaced by linear interpolation along the row.
5. **Normalization.** Each frame is rescaled linearly to 16 bits, $G^* = (G - G_{min})\,\frac{65535}{G_{max} - G_{min}}$.

### 2. Spray boundary: peak-intensity rule

In each row, the column of maximum $G^*$ in the left half and in the right half is taken as the boundary on that side. No threshold, edge model or assumed intensity distribution is used. The method relies on a shallow depth of field: in-focus liquid on the symmetry plane gives the strongest signal, and out-of-plane droplets blur into the background.

<p align="center">
  <img src="docs/figures/fig6a_boundary_points.png" width="430" alt="Detected left and right boundary points">
  <img src="docs/figures/fig6b_transverse_profiles.png" width="230" alt="Transverse intensity profiles with per-row maxima">
  <br><em>Left: detected boundary points at 2.0 MPa. Right: transverse profiles at Z = 5, 15, 25 mm; red crosses mark the per-row maxima (Fig. 6).</em>
</p>

### 3. Statistical markers from σ(Z)

For each row, the standard deviation of $G^*$ between the left and right boundaries is

$\sigma^*(Z) = \sqrt{\frac{1}{n(Z)}\sum_{i=X_L(Z)}^{X_R(Z)}\left(G^*(i,Z)-\mu(Z)\right)^2}$

It is averaged over the ensemble (2000 frames) to give σ(Z). Its derivative dσ/dZ is smoothed with a Savitzky–Golay filter (window 21, order 3). Two markers come out of it:

| Marker | Definition | Physical meaning |
|---|---|---|
| **Z<sub>σ,max</sub>** | maximum of σ(Z) (dσ/dZ = 0) | peak morphological diversity: wrinkled sheet, ligaments and droplets coexist |
| **Z<sub>σ',min</sub>** | minimum of dσ/dZ | fastest loss of resolved structure; operational proxy for the end of primary breakup |

<p align="center">
  <img src="docs/figures/fig8_sigma_analysis_0p5MPa.png" width="760" alt="Sigma(Z) analysis at 0.5 MPa">
  <br><em>σ(Z) analysis at 0.5 MPa: normalized frame, σ profile (single frame in grey, 2000-frame ensemble in blue) and dσ/dZ (Fig. 8).</em>
</p>

### 4. Spray angle

In each frame, the left and right boundary points between Z = 0 and **Z<sub>ROI</sub> = Z<sub>σ',min</sub>** are fitted with straight lines. The spray angle is the sum of the two half-angles measured from the centreline, averaged over all frames.

---

## Results from the paper

Hollow-cone pressure-swirl nozzle (Spraying Systems 1/4M-SS3, 0.71 mm orifice), water, P<sub>inj</sub> = 0.5–4.0 MPa.

<p align="center">
  <img src="docs/figures/fig12_markers_vs_pressure.png" width="400" alt="Z_sigma,max and Z_sigma',min versus injection pressure">
  <img src="docs/figures/fig15_spray_angle_vs_pressure.png" width="400" alt="Spray angle versus injection pressure">
  <br><em>Left: Z<sub>σ,max</sub> and Z<sub>σ',min</sub> versus injection pressure (Fig. 12). Right: spray angle compared with patternator metrics at 100 mm (Fig. 15).</em>
</p>

- Z<sub>σ',min</sub> moves upstream from **11.2 mm** (0.5 MPa) to **6.9 mm** (4.0 MPa), and Z<sub>σ,max</sub> from 8.8 mm to 4.8 mm.
- The spray angle rises from **50°** (0.5 MPa) to **72°** (4.0 MPa).
- Beyond about 1000 frames, both markers converge to within ±0.2 mm.

---

## Requirements

- Python ≥ 3.9 (developed and tested with Python 3.10.16)
- `numpy`, `pandas`, `opencv-python`
- A `.cine` reader: `pycine` (preferred) or `pims`

```sh
pip install numpy pandas opencv-python pycine
```

## How to use

The main file is `sigmaImageProcessing.py`. It reads a Vision Research Phantom `.cine` file directly, with no TIFF export needed.

1. Set `CINE_PATH` to the `.cine` file for one operating condition, or pass it on the command line.
2. Set `BG_FRAME_INDEX` to the non-spraying reference frame (default `0`).
3. Set `FRAME_START` / `FRAME_END` to the frame range to analyse. The paper used frames 100–2100: the first 100 frames were discarded so the spray was statistically stationary.
4. **Set the pixel-to-mm calibration for your own setup.** The paper used 15.7 px/mm (Phantom v12, Nikon 105 mm f/2.8 at about 0.35 m working distance). This value is specific to each optical arrangement.
5. Run:

```sh
python sigmaImageProcessing.py path/to/Pinj_2p0MPa.cine
```

Optional flags:

| Flag | Background-subtracted signal |
|---|---|
| `--raw` | $G = I_{bg} - I_{sp}$ (method used in the paper) |
| `--fractional` | $G / I_{bg}$, a robustness check against non-uniform backlighting |

### Outputs

The script writes outputs to a results folder next to the `.cine` file:

| File | Content |
|---|---|
| `Spray_Summary.csv` | one row per frame: frame index, per-frame preliminary angle (fit over all valid rows), outlier fraction, processing time |
| `Spray_Profiles.csv` | one row per frame and pixel row: `Pixel_Y`, `Edge_Left`, `Edge_Right`, `Std_Dev` (σ*) |
| `Processed_Images/processed_XXXX.png` | normalized 16-bit image $G^*$ for each frame |

The script resumes where it stopped: frames that already have a PNG are skipped.

> **Note.** The per-frame angle in `Spray_Summary.csv` comes from a fit over *all* valid rows. It is only a preliminary bound, not the reported spray angle. To get the paper's result, ensemble-average `Std_Dev` over all frames to form σ(Z), find Z<sub>σ',min</sub> from dσ/dZ, then refit the boundaries in `Spray_Profiles.csv` from Z = 0 to Z<sub>σ',min</sub>.

### Sample data

Sample images (50 frames, P<sub>inj</sub> = 2.0 MPa) from the high-speed camera are available at: **[link to be added]**. They show the processing steps from the raw image to the two markers. The full data set is available from the authors on request.

## Applicability

The method assumes that:

1. the densest in-focus structure in each half-row lies at the spray periphery, so the per-row maximum marks the edge, and
2. the ensemble-averaged dσ/dZ has a clear minimum downstream of the σ peak, meaning there is a resolvable transition from structured liquid to dispersed droplets.

Both hold for the hollow-cone spray studied here. Neither is guaranteed for solid-cone sprays, optically dense cores, or highly viscous or non-Newtonian liquids. The method has so far been demonstrated only with water. The number of frames needed for converged markers depends on the imaging setup and should be checked for each new setup.

## Citation

```bibtex
@article{Fauzy2026sigmaSprayAngle,
  author  = {Fauzy, Annas and Wu, Ming-Hsun},
  title   = {A Statistical Criterion for Image-Based Spray Angle Determination from Ensemble-Averaged Axial Intensity Profiles},
  journal = {Results in Engineering},
  pages   = {112403},
  year    = {2026},
  doi     = {10.1016/j.rineng.2026.112403}
}
```

Figures in this README are reproduced from the article above.

## Links

- [RFlow Lab, NCKU](https://rflowlab.tw/)
