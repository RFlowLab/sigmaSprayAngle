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
pip install -r requirements.txt
```

## How to use

The main file is `sigmaImageProcessing.py`. It reads a Vision Research Phantom `.cine` file directly, with no TIFF export needed. Each run of the script processes one `.cine` file, i.e. one operating condition.

```sh
python sigmaImageProcessing.py path/to/Pinj_2p0MPa.cine
```

Options:

| Option | Default | Meaning |
|---|---|---|
| `--bg-file PATH` | — | separate `.cine` file that holds the non-spraying reference |
| `--bg N` | `0` | index of the reference frame (in the `--bg-file`, if given) |
| `--start N` | `100` (`0` with `--bg-file`) | first frame to process. The paper recorded 2100 frames and discarded the first 100 so the spray was statistically stationary |
| `--end N` | end of file | stop before this frame |
| `--px-per-mm X` | `15.7` | pixel-to-mm calibration (see below) |
| `--raw` | ✓ | $G = I_{bg} - I_{sp}$ (method used in the paper) |
| `--fractional` | | $G / I_{bg}$, a robustness check against non-uniform backlighting |
| `--out DIR` | `Results_<cine name>_<mode>` | output folder, created next to the `.cine` file |

**Set the pixel-to-mm calibration for your own setup.** The paper used 15.7 px/mm (Phantom v12, Nikon 105 mm f/2.8 at about 0.35 m working distance). This value is specific to each optical arrangement. The defaults, and the crop window (50 mm × 30 mm), can also be changed in the configuration block at the top of the script.

For the sample data, where the reference and the spray frames are in two files:

```sh
python sigmaImageProcessing.py Sample_2p0MPa_spray.cine --bg-file Sample_2p0MPa_bg.cine
```

### Outputs

The script writes its outputs to the results folder:

| File | Content |
|---|---|
| `Spray_Summary.csv` | one row per frame: `Index`, `CineFile`, `Angle` (preliminary, fit over all valid rows), `Outlier_Frac`, `Proc_Time` |
| `Spray_Profiles.csv` | one row per frame and pixel row: `Image_Index`, `Pixel_Y` (row from the lip plane, Z = `Pixel_Y` / px-per-mm), `Edge_Left`, `Edge_Right` (crop columns), `Std_Dev` (σ*, Eq. 6) |
| `Processed_Images/processed_XXXX.png` | normalized 16-bit image $G^*$ for each frame |

The script resumes where it stopped: frames that already have a PNG are skipped.

> **Note.** The per-frame angle in `Spray_Summary.csv` comes from a fit over *all* valid rows. It is only a preliminary bound, not the reported spray angle. To get the paper's result, ensemble-average `Std_Dev` over all frames to form σ(Z), find Z<sub>σ',min</sub> from dσ/dZ, then refit the boundaries in `Spray_Profiles.csv` from Z = 0 to Z<sub>σ',min</sub>.

### Sample data

A sample recording at P<sub>inj</sub> = 2.0 MPa is available at: **[link to be added]**. It has two files:

| File | Content |
|---|---|
| `Sample_2p0MPa_bg.cine` | the non-spraying reference (frame 0 of the run) |
| `Sample_2p0MPa_spray.cine` | 50 consecutive spray frames from the statistically stationary part of the run (frames 1000–1049) |

With these 50 frames, the ensemble analysis gives Z<sub>σ,max</sub> ≈ 6.1 mm, Z<sub>σ',min</sub> ≈ 8.3 mm and a spray angle of about 66°, close to the paper's values at 2.0 MPa.

> **The sample shows how the pipeline works; it does not replace the full ensemble.** The markers converge to ±0.2 mm only beyond about 1000 frames (Fig. 11 in the paper). With only 50 frames, dσ/dZ is noisy and Z<sub>σ',min</sub> can change by more than 1 mm depending on which frames are used. The full 2000-frame recordings are available from the authors on request.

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
