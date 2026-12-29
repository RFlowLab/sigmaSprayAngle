"""
sigmaImageProcessing.py
=======================

Per-frame image processing for the sigma(Z) spray-angle method described in

    A. Fauzy and M.-H. Wu, "A Statistical Criterion for Image-Based Spray
    Angle Determination from Ensemble-Averaged Axial Intensity Profiles,"
    Results in Engineering, 112403 (2026).
    https://doi.org/10.1016/j.rineng.2026.112403

Please cite the paper when using this code.

The script reads a Vision Research Phantom .cine file directly and, for every
spray frame, applies the pre-processing of Section 2.2 of the paper:

  1. Geometric reference  - Canny edge detection on the non-spraying
                            reference frame gives the injector-lip plane
                            (Z = 0) and the spray centreline.
  2. Crop                 - window starting at the lip plane,
                            50 mm transverse x 30 mm axial.
  3. Subtraction          - G = I_bg - I_sp                        (Eq. 3)
  4. Outlier removal      - lower-tail Tukey IQR fence,
                            G < Q1 - 1.5 (Q3 - Q1)                 (Eq. 4)
                            flagged pixels replaced by linear
                            interpolation along the row.
  5. Normalization        - G* = (G - Gmin) * 65535 / (Gmax - Gmin) (Eq. 5)
  6. Boundary detection   - per-row maximum of G* in the left and right
                            halves (peak-intensity rule).
  7. Row-wise std. dev.   - sigma*(Z) of G* between the left and right
                            boundaries, inclusive                  (Eq. 6)

The outputs (per-frame boundaries and sigma*(Z)) are the input to the
ensemble analysis: averaging sigma*(Z) over all frames gives sigma(Z), whose
derivative locates Z_sigma,max and Z_sigma',min (Section 3), and the spray
angle is the boundary fit from Z = 0 to Z_sigma',min (Section 4).

Requirements
------------
    pip install numpy pandas opencv-python pycine
(`pims` can be used instead of `pycine` as the .cine reader.)

Usage
-----
    python sigmaImageProcessing.py path/to/run.cine [options]

    --bg-file PATH    separate .cine file holding the non-spraying reference
    --bg N            index of the reference frame, in the --bg-file if given
                      (default 0)
    --start N         first frame to process (default 100, or 0 with
                      --bg-file)
    --end N           stop before this frame (default: end of file)
    --px-per-mm X     pixel-to-mm calibration (default 15.7; setup-specific)
    --raw             G = I_bg - I_sp (default; method used in the paper)
    --fractional      G / I_bg (robustness check against non-uniform
                      backlighting)
    --out DIR         output folder (default: Results_<cine name>_<mode>
                      next to the .cine file)

Example for the sample data (reference and spray frames in two files):
    python sigmaImageProcessing.py Sample_2p0MPa_spray.cine --bg-file Sample_2p0MPa_bg.cine

Outputs
-------
    Spray_Summary.csv     one row per frame: Index, CineFile, Angle
                          (preliminary angle fitted over ALL valid rows; not
                          the reported spray angle), Outlier_Frac, Proc_Time
    Spray_Profiles.csv    one row per frame and pixel row: Image_Index,
                          Pixel_Y, Edge_Left, Edge_Right, Std_Dev (sigma*)
    Processed_Images/     normalized 16-bit image G* for each frame (PNG)

Processing resumes where it stopped: frames whose PNG already exists are
skipped.
"""

import argparse
import sys
import time
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

# ======================================================================
# USER CONFIGURATION (defaults; most can be overridden from the command line)
# ======================================================================

# Pixel-to-mm calibration. 15.7 px/mm is the value of the paper's setup
# (Phantom v12, Nikon 105 mm f/2.8, ~0.35 m working distance).
# It is specific to each optical arrangement: calibrate your own.
PX_PER_MM = 15.7

# Analysis window, starting at the injector-lip plane (Z = 0).
CROP_WIDTH_MM = 50.0     # transverse, centred on the spray centreline
CROP_HEIGHT_MM = 30.0    # axial, downstream of the lip plane

# Frame index of the non-spraying reference (recorded before spray start).
BG_FRAME_INDEX = 0

# Frame range. The paper recorded 2100 frames per condition and discarded
# the first 100 so that the analysed ensemble (2000 frames) is statistically
# stationary. FRAME_END = None processes to the end of the file.
FRAME_START = 100
FRAME_END = None

# False = G = I_bg - I_sp (method used in the paper).
# True  = G / I_bg (fractional transmission; robustness check).
USE_FRACTIONAL = False

# Nozzle detection on the reference frame.
NOZZLE_SEARCH_ROWS = 100       # rows from the top of the image to search
CANNY_LOW, CANNY_HIGH = 30, 70

# Tukey IQR fence multiplier (Eq. 4).
IQR_K = 1.5

# Minimum number of valid rows for the preliminary per-frame line fit.
MIN_FIT_ROWS = 10

# Keep OpenCV from oversubscribing threads (noticeable under WSL).
cv2.setNumThreads(1)


# ======================================================================
# .cine reader: prefer pycine, fall back to pims.
# ======================================================================
_CINE_BACKEND = None
try:
    from pycine.raw import read_frames as _pycine_read_frames
    from pycine.file import read_header as _pycine_read_header
    _CINE_BACKEND = "pycine"
except ImportError:
    try:
        import pims
        _CINE_BACKEND = "pims"
    except ImportError:
        pass


def _open_cine(cine_path):
    """
    Return (n_frames, height, width, frame_reader, bulk_iter).

    frame_reader(index)     -> uint16 ndarray (H, W); random access.
    bulk_iter(start, stop)  -> generator of (index, uint16 ndarray);
                               opens the file once and streams frames.
    """
    if _CINE_BACKEND is None:
        raise ImportError(
            "No .cine reader found. Install one of:\n"
            "    pip install pycine\n"
            "    pip install pims"
        )

    if _CINE_BACKEND == "pycine":
        header = _pycine_read_header(str(cine_path))
        n_frames = header["cinefileheader"].ImageCount
        height = header["bitmapinfoheader"].biHeight
        width = header["bitmapinfoheader"].biWidth

        def _to_uint16(arr_in, bpp):
            """Scale a raw frame to the full uint16 range."""
            arr = np.asarray(arr_in)
            if arr.dtype == np.uint16:
                if bpp is not None and 0 < bpp < 16:
                    return (arr << (16 - int(bpp))).astype(np.uint16)
                return arr
            if arr.dtype == np.uint8:
                return arr.astype(np.uint16) * 257
            arr_clipped = np.clip(arr.astype(np.float32), 0.0, 1.0)
            return (arr_clipped * 65535).astype(np.uint16)

        def frame_reader(index):
            raw_images, _setup, bpp = _pycine_read_frames(
                str(cine_path), start_frame=index, count=1
            )
            return _to_uint16(next(raw_images), bpp)

        def bulk_iter(start, stop):
            count = stop - start
            if count <= 0:
                return
            raw_images, _setup, bpp = _pycine_read_frames(
                str(cine_path), start_frame=start, count=count
            )
            for k, raw_frame in enumerate(raw_images):
                yield start + k, _to_uint16(raw_frame, bpp)

        return n_frames, height, width, frame_reader, bulk_iter

    if _CINE_BACKEND == "pims":
        reader = pims.Cine(str(cine_path))
        n_frames = len(reader)
        height, width = reader.frame_shape[:2]

        def _coerce(arr_in):
            arr = np.asarray(arr_in)
            if arr.ndim == 3:
                arr = arr[:, :, 0]
            if arr.dtype == np.uint16:
                return arr
            if arr.dtype == np.uint8:
                return arr.astype(np.uint16) * 257
            return np.clip(arr.astype(np.float32), 0.0, 65535.0).astype(np.uint16)

        def frame_reader(index):
            return _coerce(reader[index])

        def bulk_iter(start, stop):
            for i in range(start, stop):
                yield i, _coerce(reader[i])

        return n_frames, height, width, frame_reader, bulk_iter

    raise RuntimeError(f"Unsupported .cine backend: {_CINE_BACKEND}")


# ======================================================================
# Processing
# ======================================================================
def detect_nozzle(background):
    """
    Locate the injector on the non-spraying reference frame (Fig. 4a-c).

    Canny edges are computed on the top NOZZLE_SEARCH_ROWS rows. The lowest
    edge row is the injector-lip plane (Z = 0) and the mean column of the
    edge pixels is the spray centreline.

    Returns (lip_row, centre_col, found). If no edges are found, the image
    top row and centre column are returned with found = False.
    """
    bg = background.astype(np.float32)
    top = bg[:NOZZLE_SEARCH_ROWS, :]
    top_max = top.max() if top.max() > 0 else 1.0
    # Canny needs 8-bit input: rescale by the actual maximum rather than
    # truncating 12/16-bit values.
    top_u8 = (top * (255.0 / top_max)).astype(np.uint8)
    edges = cv2.Canny(cv2.GaussianBlur(top_u8, (5, 5), 0), CANNY_LOW, CANNY_HIGH)

    rows, cols = np.nonzero(edges)
    if rows.size == 0:
        return 0, bg.shape[1] // 2, False
    return int(rows.max()), int(cols.mean()), True


def process_frame(spray_frame, background, px_per_mm=PX_PER_MM,
                  use_fractional=USE_FRACTIONAL, nozzle=None):
    """
    Process one spray frame against the non-spraying reference.

    Parameters
    ----------
    spray_frame, background : 2-D ndarray (any integer or float dtype)
    px_per_mm      : pixel-to-mm calibration.
    use_fractional : False -> G = I_bg - I_sp (paper); True -> G / I_bg.
    nozzle         : (lip_row, centre_col) from detect_nozzle(). Computed
                     here if None; pass it in to avoid repeating the
                     detection for every frame.

    Returns
    -------
    (angle_deg, edge_left, edge_right, std_row, g_star, outlier_frac),
    or None if spray_frame is None.

    angle_deg   : preliminary spray angle from a line fit over all valid
                  rows (not the reported angle; see module docstring).
    edge_left,
    edge_right  : boundary column per row in crop coordinates (NaN where
                  no valid boundary).
    std_row     : sigma*(Z) per row (Eq. 6); 0 where no valid boundary.
    g_star      : normalized uint16 image G* (Eq. 5).
    outlier_frac: fraction of cropped pixels flagged by the IQR fence.
    """
    if spray_frame is None:
        return None
    if spray_frame.ndim == 3:
        spray_frame = spray_frame[:, :, 0]
    sp = spray_frame.astype(np.float32)
    bg = background.astype(np.float32)

    # ------------------------------------------------------------------
    # 1. Geometric reference (Fig. 4a-c)
    # ------------------------------------------------------------------
    if nozzle is None:
        lip_row, centre_col, _ = detect_nozzle(background)
    else:
        lip_row, centre_col = nozzle

    # ------------------------------------------------------------------
    # 2. Crop: 50 mm transverse x 30 mm axial from the lip plane (Fig. 4d-e)
    # ------------------------------------------------------------------
    half_w = int(0.5 * CROP_WIDTH_MM * px_per_mm)
    y1 = lip_row
    y2 = min(bg.shape[0], int(lip_row + CROP_HEIGHT_MM * px_per_mm))
    x1 = max(0, centre_col - half_w)
    x2 = min(bg.shape[1], centre_col + half_w)

    bg_crop = bg[y1:y2, x1:x2]
    sp_crop = sp[y1:y2, x1:x2]

    # ------------------------------------------------------------------
    # 3. Background subtraction, G = I_bg - I_sp (Eq. 3)
    # ------------------------------------------------------------------
    g = bg_crop - sp_crop
    if use_fractional:
        # Fractional transmission complement, G / I_bg = 1 - I_sp / I_bg.
        # Removes the multiplicative backlight gain that subtraction leaves.
        # Dark background pixels carry no transmission information; the
        # divisor is clamped to 1 so they stay near zero.
        g = g / np.maximum(bg_crop, 1.0)

    # ------------------------------------------------------------------
    # 4. Outlier removal: lower-tail Tukey fence (Eq. 4), then linear
    #    interpolation between horizontal neighbours in the same row.
    # ------------------------------------------------------------------
    q1, q3 = np.percentile(g, [25, 75])
    is_outlier = g < (q1 - IQR_K * (q3 - q1))
    outlier_frac = float(np.count_nonzero(is_outlier)) / g.size if g.size else 0.0

    g[is_outlier] = np.nan
    for r in range(g.shape[0]):
        row = g[r]
        nans = np.isnan(row)
        if nans.any() and not nans.all():
            row[nans] = np.interp(np.flatnonzero(nans),
                                  np.flatnonzero(~nans), row[~nans])
    g[np.isnan(g)] = 0.0

    # ------------------------------------------------------------------
    # 5. Per-frame normalization to 16 bit (Eq. 5)
    # ------------------------------------------------------------------
    g_min, g_max = g.min(), g.max()
    if g_max - g_min == 0:
        g_star = np.zeros_like(g, dtype=np.uint16)
    else:
        g_star = ((g - g_min) / (g_max - g_min) * 65535).astype(np.uint16)

    # ------------------------------------------------------------------
    # 6. Boundary detection: peak-intensity rule (Fig. 6)
    #    Column of maximum G* in the left and right halves of each row.
    #    Both edges are in crop-column coordinates.
    # ------------------------------------------------------------------
    n_rows = g_star.shape[0]
    mid = g_star.shape[1] // 2
    left, right = g_star[:, :mid], g_star[:, mid:]

    left_arg = np.argmax(left, axis=1)
    right_arg = np.argmax(right, axis=1) + mid
    valid = (left.max(axis=1) > 0) & (right.max(axis=1) > 0) & (right_arg > left_arg)

    edge_left = np.full(n_rows, np.nan)
    edge_right = np.full(n_rows, np.nan)
    edge_left[valid] = left_arg[valid]
    edge_right[valid] = right_arg[valid]

    # Preliminary angle: line fit over all valid rows. Used only to bound a
    # conical region of interest; the reported angle is fitted from Z = 0
    # to Z_sigma',min after the ensemble analysis.
    if np.count_nonzero(valid) > MIN_FIT_ROWS:
        z = np.flatnonzero(valid)
        slope_l = np.polyfit(z, edge_left[valid], 1)[0]
        slope_r = np.polyfit(z, edge_right[valid], 1)[0]
        angle_deg = np.degrees(np.arctan(abs(slope_l))) + np.degrees(np.arctan(abs(slope_r)))
    else:
        angle_deg = 0.0

    # ------------------------------------------------------------------
    # 7. Row-wise standard deviation sigma*(Z) (Eq. 6)
    #    Population std of G* over X_L..X_R inclusive, n = X_R - X_L + 1.
    # ------------------------------------------------------------------
    std_row = np.zeros(n_rows)
    for r in np.flatnonzero(valid):
        xl, xr = int(edge_left[r]), int(edge_right[r])
        std_row[r] = np.std(g_star[r, xl:xr + 1])

    return angle_deg, edge_left, edge_right, std_row, g_star, outlier_frac


# Name used in earlier versions of this script.
upd_spr_analyz = process_frame


# ======================================================================
# Command-line driver
# ======================================================================
def _parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Per-frame processing for the sigma(Z) spray-angle "
                    "method (Fauzy & Wu, Results Eng. 2026).")
    p.add_argument("cine", type=Path, help="path to the .cine file of one run")
    p.add_argument("--bg-file", type=Path, default=None,
                   help="separate .cine file holding the non-spraying reference "
                        "(default: the reference is a frame of the spray file)")
    p.add_argument("--bg", type=int, default=BG_FRAME_INDEX,
                   help="index of the non-spraying reference frame, in the "
                        f"--bg-file if given (default {BG_FRAME_INDEX})")
    p.add_argument("--start", type=int, default=None,
                   help=f"first frame to process (default {FRAME_START}, "
                        "or 0 with --bg-file)")
    p.add_argument("--end", type=int, default=FRAME_END,
                   help="stop before this frame (default: end of file)")
    p.add_argument("--px-per-mm", type=float, default=PX_PER_MM,
                   help=f"pixel-to-mm calibration (default {PX_PER_MM})")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--raw", dest="fractional", action="store_false",
                      help="G = I_bg - I_sp (method used in the paper)")
    mode.add_argument("--fractional", dest="fractional", action="store_true",
                      help="G / I_bg (robustness check)")
    p.set_defaults(fractional=USE_FRACTIONAL)
    p.add_argument("--out", type=Path, default=None,
                   help="output folder (default: Results_<cine name>_<mode> "
                        "next to the .cine file)")
    return p.parse_args(argv)


def main(argv=None):
    args = _parse_args(argv)
    cine_path = args.cine
    if not cine_path.exists():
        raise SystemExit(f".cine file not found: {cine_path}")

    n_frames, height, width, read_frame, bulk_iter = _open_cine(cine_path)
    bg_path = args.bg_file or cine_path
    if args.bg_file is not None:
        if not bg_path.exists():
            raise SystemExit(f"reference .cine file not found: {bg_path}")
        n_bg, h_bg, w_bg, read_bg, _ = _open_cine(bg_path)
        if (h_bg, w_bg) != (height, width):
            raise SystemExit(f"reference file is {w_bg} x {h_bg} px but the spray "
                             f"file is {width} x {height} px")
    else:
        n_bg, read_bg = n_frames, read_frame
    if args.start is None:
        args.start = 0 if args.bg_file is not None else FRAME_START
    mode_name = "fractional" if args.fractional else "raw"
    print(f"Opening   : {cine_path}")
    print(f"  backend : {_CINE_BACKEND}")
    print(f"  frames  : {n_frames}  ({width} x {height} px)")
    print(f"  bg      : frame {args.bg} of {bg_path.name}")
    print(f"  mode    : {mode_name} "
          f"({'G / I_bg' if args.fractional else 'G = I_bg - I_sp'})")
    print(f"  scale   : {args.px_per_mm} px/mm")

    # ------------------------------------------------------------------
    # Frame range checks
    # ------------------------------------------------------------------
    if not 0 <= args.bg < n_bg:
        raise SystemExit(f"--bg {args.bg} is out of range [0, {n_bg - 1}] "
                         f"for {bg_path.name}")
    last = n_frames if args.end is None else min(args.end, n_frames)
    if not 0 <= args.start < last:
        raise SystemExit(
            f"--start {args.start} leaves no frames to process: the file has "
            f"{n_frames} frames (range end {last}). For a short file, set "
            f"--start, or give the reference in a separate file with --bg-file."
        )
    if args.bg_file is None and args.start <= args.bg < last:
        print(f"  warning : the reference frame {args.bg} lies inside the "
              f"processed range [{args.start}, {last})")

    # ------------------------------------------------------------------
    # Output paths
    # ------------------------------------------------------------------
    results_dir = args.out or cine_path.parent / f"Results_{cine_path.stem}_{mode_name}"
    image_dir = results_dir / "Processed_Images"
    summary_csv = results_dir / "Spray_Summary.csv"
    profiles_csv = results_dir / "Spray_Profiles.csv"
    image_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # Reference frame and nozzle geometry (computed once per run)
    # ------------------------------------------------------------------
    background = read_bg(args.bg)
    lip_row, centre_col, found = detect_nozzle(background)
    if found:
        print(f"  nozzle  : lip plane at row {lip_row}, centreline at column {centre_col}")
    else:
        print("  warning : no nozzle edges found in the reference frame; "
              "using the image top row and centre column")

    n_todo = last - args.start
    print(f"Processing frames [{args.start}, {last}) = {n_todo} frames")

    # ------------------------------------------------------------------
    # Main loop
    # ------------------------------------------------------------------
    t0 = time.time()
    n_done = 0
    outlier_sum = 0.0
    for i, frame in bulk_iter(args.start, last):
        png_path = image_dir / f"processed_{i:04d}.png"
        if png_path.exists():
            continue
        try:
            t_frame = time.time()
            result = process_frame(frame, background,
                                   px_per_mm=args.px_per_mm,
                                   use_fractional=args.fractional,
                                   nozzle=(lip_row, centre_col))
            if result is None:
                continue
            angle, edge_l, edge_r, std_row, g_star, outlier_frac = result
            outlier_sum += outlier_frac

            cv2.imwrite(str(png_path), g_star, [cv2.IMWRITE_PNG_COMPRESSION, 1])

            pd.DataFrame([{
                "Index": i,
                "CineFile": cine_path.name,
                "Angle": angle,
                "Outlier_Frac": round(outlier_frac, 6),
                "Proc_Time": round(time.time() - t_frame, 3),
            }]).to_csv(summary_csv, mode="a", index=False,
                       header=not summary_csv.exists())

            pd.DataFrame({
                "Image_Index": i,
                "Pixel_Y": np.arange(len(edge_l)),
                "Edge_Left": edge_l,
                "Edge_Right": edge_r,
                "Std_Dev": std_row,
            }).to_csv(profiles_csv, mode="a", index=False,
                      header=not profiles_csv.exists())

            n_done += 1
            if n_done % 100 == 0:
                elapsed = time.time() - t0
                rate = n_done / elapsed if elapsed > 0 else 0.0
                eta = (n_todo - n_done) / rate if rate > 0 else 0.0
                print(f"  [{i}] {n_done}/{n_todo} frames, "
                      f"{rate:.1f} frames/s, ETA {eta:.0f} s")
        except Exception as exc:
            print(f"Error at frame {i}: {exc}", file=sys.stderr)

    print(f"\nDone: {n_done} frames in {time.time() - t0:.1f} s.")
    if n_done:
        print(f"Mean outlier fraction (whole crop): {outlier_sum / n_done:.4%}")
    print(f"Outputs: {results_dir}")


if __name__ == "__main__":
    main()
