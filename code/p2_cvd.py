"""p2_cvd.py  Colour-vision deficiency simulation and colour-distance measures for the this study figure checks.

Purpose
  The earlier layout figure rules (review/journal_author_rules_2026-09-11_r2.md, section D, "Colour vision deficiency") ask that colour schemes
  stay readable for readers with colour vision deficiency. This module gives the figure style layer (p2_figstyle.py) and the figure
  checker (83_p2_fig_checks.py) a documented, reproducible way to check that:
    1. simulate(rgb, kind): what a colour looks like under protanopia, deuteranopia or tritanopia;
    2. simulate_png(path, out_dir): the same simulation applied to a rendered figure PNG (three files, one per deficiency), to be looked at
       the way the Coblis simulator would be used;
    3. pairwise_min_distance(colours, kind): the minimum perceptual distance between any two colours of a categorical set, under normal
       vision and under each simulated deficiency;
    4. colormap_adjacent_min_distance(cmap, n): the minimum distance between neighbouring levels of a colour map sampled at n levels.

Method (recorded here because the checker report cites it)
  Simulation: Machado, G. M., Oliveira, M. M. and Fernandes, L. A. F. (2009), A physiologically-based model for simulation of color
  vision deficiency, IEEE Transactions on Visualization and Computer Graphics, 15(6), 1291 to 1300, doi 10.1109/TVCG.2009.113. The
  3 x 3 matrices below are the severity 1.0 rows of the paper's supplementary table (the same values are carried by the colorspacious
  and daltonlens packages, neither of which is installed here). The matrices act on linear RGB: sRGB values are decoded with the IEC
  61966-2-1 transfer function, multiplied by the matrix, clipped to [0, 1] and re-encoded.
  Distance: CIEDE2000 (Sharma, G., Wu, W. and Dalal, E. N. (2005), The CIEDE2000 color-difference formula: implementation notes,
  supplementary test data, and mathematical observations, Color Research and Application, 30(1), 21 to 30, doi 10.1002/col.20070),
  computed between CIELAB coordinates (sRGB primaries, D65 white point, 2 degree observer). CIE76 (Euclidean CIELAB distance) is also
  available. selftest() checks the CIEDE2000 code on four published Sharma test pairs and the simulation on white, black and greys.

Thresholds (house values, not journal rules; the checker reports the measured numbers next to them)
  CATEGORICAL_PASS = 10.0   minimum CIEDE2000 between any two colours of a categorical set, under every simulated deficiency
  CATEGORICAL_WARN = 5.0    below PASS and at or above WARN the checker writes warn; below WARN it writes fail
  LEVELS_PASS = 3.0         minimum CIEDE2000 between neighbouring levels of a colour map sampled at 8 levels (7 gaps)

Inputs
  None on import. simulate_png reads one PNG.
Outputs
  simulate_png writes <out_dir>/<stem>_<kind>.png for the three deficiencies (never overwrites: an existing name gets _r2, _r3 ...).

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  import p2_cvd
  p2_cvd.selftest()
  rep = p2_cvd.categorical_report({"Black Sea": "#332288", ...})      # {kind: {"min_de": x, "pair": (name_i, name_j)}}
  rep = p2_cvd.colormap_report("batlow", n=8)                          # same shape, neighbouring levels
  python code/p2_cvd.py --selftest

Created 11 September 2026 (this study figure style layer, before any figure is drawn).
"""
import os
import sys
import numpy as np

KINDS = ("normal", "protanopia", "deuteranopia", "tritanopia")
CATEGORICAL_PASS, CATEGORICAL_WARN, LEVELS_PASS = 10.0, 5.0, 3.0
METHOD = {"simulation": "Machado, Oliveira and Fernandes (2009), doi 10.1109/TVCG.2009.113, severity 1.0 matrices on linear sRGB",
          "distance": "CIEDE2000 (Sharma, Wu and Dalal 2005, doi 10.1002/col.20070) in CIELAB, sRGB D65, 2 degree observer",
          "thresholds": {"categorical_pass": CATEGORICAL_PASS, "categorical_warn": CATEGORICAL_WARN, "levels_pass": LEVELS_PASS}}

# Machado et al. (2009) severity 1.0 matrices (rows: simulated R, G, B; columns: linear R, G, B)
MACHADO_2009 = {
    "protanopia": np.array([[0.152286, 1.052583, -0.204868],
                            [0.114503, 0.786281, 0.099216],
                            [-0.003882, -0.048116, 1.051998]]),
    "deuteranopia": np.array([[0.367322, 0.860646, -0.227968],
                              [0.280085, 0.672501, 0.047413],
                              [-0.011820, 0.042940, 0.968881]]),
    "tritanopia": np.array([[1.255528, -0.076749, -0.178779],
                            [-0.078411, 0.930809, 0.147602],
                            [0.004733, 0.691367, 0.303900]]),
}
# sRGB (IEC 61966-2-1) to CIE XYZ, D65
M_RGB2XYZ = np.array([[0.4124564, 0.3575761, 0.1804375],
                      [0.2126729, 0.7151522, 0.0721750],
                      [0.0193339, 0.1191920, 0.9503041]])
WHITE_D65 = np.array([0.95047, 1.00000, 1.08883])


# ------------------------------------------------------------------------------------------------ colour conversions
def to_rgb01(c):
    """Any matplotlib colour spec (hex, name, tuple) or an array of them to float RGB in [0, 1], alpha dropped."""
    from matplotlib.colors import to_rgba
    a = np.asarray(c)
    if a.dtype.kind in "US" or a.ndim == 0 or (a.ndim == 1 and a.dtype.kind in "US"):
        if a.ndim == 0:
            return np.asarray(to_rgba(c)[:3], dtype=np.float64)
        return np.asarray([to_rgba(x)[:3] for x in a], dtype=np.float64)
    a = np.asarray(a, dtype=np.float64)
    if a.shape[-1] == 4:
        a = a[..., :3]
    if a.max() > 1.0:
        a = a / 255.0
    return a


def srgb_to_linear(c):
    c = np.asarray(c, dtype=np.float64)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def linear_to_srgb(c):
    c = np.clip(np.asarray(c, dtype=np.float64), 0.0, 1.0)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * np.power(c, 1.0 / 2.4) - 0.055)


def simulate(rgb, kind):
    """Simulated appearance of sRGB colours (..., 3) in [0, 1] under kind in KINDS ('normal' returns a copy)."""
    rgb = np.asarray(rgb, dtype=np.float64)
    if kind == "normal":
        return rgb.copy()
    if kind not in MACHADO_2009:
        raise ValueError("kind must be one of %s, not %r" % (KINDS, kind))
    lin = srgb_to_linear(rgb)
    sim = lin @ MACHADO_2009[kind].T
    return linear_to_srgb(sim)


def rgb_to_lab(rgb):
    """sRGB (..., 3) in [0, 1] to CIELAB (D65, 2 degree observer)."""
    xyz = srgb_to_linear(np.asarray(rgb, dtype=np.float64)) @ M_RGB2XYZ.T
    t = xyz / WHITE_D65
    eps, kappa = (6.0 / 29.0) ** 3, (29.0 / 3.0) ** 3                                     # kappa = 903.3
    f = np.where(t > eps, np.cbrt(t), (kappa * t + 16.0) / 116.0)
    L = 116.0 * f[..., 1] - 16.0
    a = 500.0 * (f[..., 0] - f[..., 1])
    b = 200.0 * (f[..., 1] - f[..., 2])
    return np.stack([L, a, b], axis=-1)


def delta_e_76(lab1, lab2):
    return np.sqrt(np.sum((np.asarray(lab1) - np.asarray(lab2)) ** 2, axis=-1))


def delta_e_2000(lab1, lab2, kL=1.0, kC=1.0, kH=1.0):
    """CIEDE2000 colour difference, vectorised over leading dimensions (Sharma, Wu and Dalal 2005)."""
    lab1 = np.asarray(lab1, dtype=np.float64); lab2 = np.asarray(lab2, dtype=np.float64)
    L1, a1, b1 = lab1[..., 0], lab1[..., 1], lab1[..., 2]
    L2, a2, b2 = lab2[..., 0], lab2[..., 1], lab2[..., 2]
    C1, C2 = np.hypot(a1, b1), np.hypot(a2, b2)
    Cbar = 0.5 * (C1 + C2)
    G = 0.5 * (1.0 - np.sqrt(Cbar ** 7 / (Cbar ** 7 + 25.0 ** 7)))
    a1p, a2p = (1.0 + G) * a1, (1.0 + G) * a2
    C1p, C2p = np.hypot(a1p, b1), np.hypot(a2p, b2)
    h1p = np.where(C1p == 0, 0.0, np.degrees(np.arctan2(b1, a1p)) % 360.0)
    h2p = np.where(C2p == 0, 0.0, np.degrees(np.arctan2(b2, a2p)) % 360.0)
    dLp, dCp = L2 - L1, C2p - C1p
    prod0 = (C1p * C2p) == 0
    dh = h2p - h1p
    dhp = np.where(prod0, 0.0, np.where(np.abs(dh) <= 180.0, dh, np.where(dh > 180.0, dh - 360.0, dh + 360.0)))
    dHp = 2.0 * np.sqrt(C1p * C2p) * np.sin(np.radians(dhp / 2.0))
    Lbp, Cbp = 0.5 * (L1 + L2), 0.5 * (C1p + C2p)
    hsum = h1p + h2p
    hbp = np.where(prod0, hsum, np.where(np.abs(h1p - h2p) <= 180.0, 0.5 * hsum, np.where(hsum < 360.0, 0.5 * (hsum + 360.0), 0.5 * (hsum - 360.0))))
    T = (1.0 - 0.17 * np.cos(np.radians(hbp - 30.0)) + 0.24 * np.cos(np.radians(2.0 * hbp))
         + 0.32 * np.cos(np.radians(3.0 * hbp + 6.0)) - 0.20 * np.cos(np.radians(4.0 * hbp - 63.0)))
    dtheta = 30.0 * np.exp(-(((hbp - 275.0) / 25.0) ** 2))
    RC = 2.0 * np.sqrt(Cbp ** 7 / (Cbp ** 7 + 25.0 ** 7))
    SL = 1.0 + 0.015 * (Lbp - 50.0) ** 2 / np.sqrt(20.0 + (Lbp - 50.0) ** 2)
    SC = 1.0 + 0.045 * Cbp
    SH = 1.0 + 0.015 * Cbp * T
    RT = -np.sin(np.radians(2.0 * dtheta)) * RC
    tL, tC, tH = dLp / (kL * SL), dCp / (kC * SC), dHp / (kH * SH)
    return np.sqrt(tL ** 2 + tC ** 2 + tH ** 2 + RT * tC * tH)


# ------------------------------------------------------------------------------------------------ set measures
def pairwise_min_distance(colours, kind="normal", metric="ciede2000"):
    """(min distance, (i, j)) over all pairs of a list of colours, after simulating kind."""
    rgb = simulate(to_rgb01(list(colours)), kind)
    lab = rgb_to_lab(rgb)
    n = len(lab)
    if n < 2:
        return float("nan"), (None, None)
    best, pair = np.inf, (None, None)
    fn = delta_e_2000 if metric == "ciede2000" else delta_e_76
    for i in range(n):
        for j in range(i + 1, n):
            d = float(fn(lab[i], lab[j]))
            if d < best:
                best, pair = d, (i, j)
    return best, pair


def categorical_report(colours, kinds=KINDS, metric="ciede2000"):
    """colours: dict name -> colour, or list. Returns {kind: {"min_de": float, "pair": (name_i, name_j)}} plus "worst" and "verdict"."""
    names = list(colours.keys()) if isinstance(colours, dict) else ["c%d" % k for k in range(len(colours))]
    vals = list(colours.values()) if isinstance(colours, dict) else list(colours)
    out = {}
    for k in kinds:
        d, (i, j) = pairwise_min_distance(vals, k, metric)
        out[k] = {"min_de": round(d, 3), "pair": (names[i], names[j]) if i is not None else (None, None)}
    worst = min(out[k]["min_de"] for k in kinds)
    out["worst"] = round(worst, 3)
    out["verdict"] = "pass" if worst >= CATEGORICAL_PASS else ("warn" if worst >= CATEGORICAL_WARN else "fail")
    out["metric"] = metric
    return out


def colormap_levels(cmap, n=8):
    """n RGB levels of a matplotlib colour map (name or object), sampled at the centres of n equal bins."""
    import matplotlib
    cm = matplotlib.colormaps[cmap] if isinstance(cmap, str) else cmap
    x = (np.arange(n) + 0.5) / n
    return np.asarray(cm(x))[:, :3]


def colormap_adjacent_min_distance(cmap, n=8, kind="normal", metric="ciede2000"):
    rgb = simulate(colormap_levels(cmap, n), kind)
    lab = rgb_to_lab(rgb)
    fn = delta_e_2000 if metric == "ciede2000" else delta_e_76
    d = np.asarray([float(fn(lab[i], lab[i + 1])) for i in range(len(lab) - 1)])
    k = int(np.argmin(d))
    return float(d[k]), (k, k + 1)


def colormap_report(cmap, n=8, kinds=KINDS, metric="ciede2000"):
    out = {}
    for k in kinds:
        d, pair = colormap_adjacent_min_distance(cmap, n, k, metric)
        out[k] = {"min_de": round(d, 3), "pair": pair}
    worst = min(out[k]["min_de"] for k in kinds)
    out["worst"] = round(worst, 3)
    out["verdict"] = "pass" if worst >= LEVELS_PASS else "fail"
    out["n_levels"] = n
    out["metric"] = metric
    return out


# ------------------------------------------------------------------------------------------------ PNG simulation
def _fresh(path):
    stem, ext = os.path.splitext(path); k = 2
    while os.path.exists(path):
        path = "%s_r%d%s" % (stem, k, ext); k += 1
    return path


def simulate_png(path, out_dir, kinds=("protanopia", "deuteranopia", "tritanopia")):
    """Write one simulated PNG per deficiency next to each other in out_dir; returns {kind: written path}. dpi metadata is copied."""
    from PIL import Image
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(path))[0]
    with Image.open(path) as im:
        dpi = im.info.get("dpi")
        arr = np.asarray(im.convert("RGBA"), dtype=np.float64) / 255.0
    out = {}
    for k in kinds:
        sim = arr.copy()
        sim[..., :3] = simulate(arr[..., :3], k)
        img = Image.fromarray(np.round(sim * 255.0).astype(np.uint8), "RGBA")
        p = _fresh(os.path.join(out_dir, "%s_%s.png" % (stem, k)))
        img.save(p, dpi=dpi) if dpi else img.save(p)
        out[k] = p
    return out


# ------------------------------------------------------------------------------------------------ self-test
SHARMA_PAIRS = [   # (Lab1, Lab2, expected CIEDE2000), pairs 1, 7, 17 and 25 of Sharma, Wu and Dalal (2005), table 1
    ((50.0000, 2.6772, -79.7751), (50.0000, 0.0000, -82.7485), 2.0425),
    ((50.0000, 0.0000, 0.0000), (50.0000, -1.0000, 2.0000), 2.3669),
    ((50.0000, 2.5000, 0.0000), (73.0000, 25.0000, -18.0000), 27.1492),
    ((60.2574, -34.0099, 36.2677), (60.4626, -34.1751, 39.4387), 1.2644),
]


def selftest(verbose=True):
    """CIEDE2000 on four published pairs (tolerance 1e-3), greys unchanged by the simulation (tolerance 0.02), symmetry."""
    ok = True
    for l1, l2, exp in SHARMA_PAIRS:
        d = float(delta_e_2000(l1, l2)); d2 = float(delta_e_2000(l2, l1))
        good = abs(d - exp) < 1e-3 and abs(d - d2) < 1e-9
        ok &= good
        if verbose:
            print("  CIEDE2000 %s vs %s: %.4f (expected %.4f) %s" % (l1, l2, d, exp, "ok" if good else "MISMATCH"))
    greys = np.array([[0, 0, 0], [0.5, 0.5, 0.5], [1, 1, 1]], dtype=np.float64)
    for k in MACHADO_2009:
        dev = float(np.abs(simulate(greys, k) - greys).max())
        good = dev < 0.02
        ok &= good
        if verbose:
            print("  %s keeps greys within %.4f %s" % (k, dev, "ok" if good else "MISMATCH"))
    lab = rgb_to_lab(np.array([[1.0, 1.0, 1.0], [0.0, 0.0, 0.0]]))
    good = abs(lab[0, 0] - 100.0) < 1e-4 and abs(lab[1, 0]) < 1e-4 and np.abs(lab[:, 1:]).max() < 0.01
    ok &= good
    if verbose:
        print("  CIELAB white L = %.4f, black L = %.4f %s" % (lab[0, 0], lab[1, 0], "ok" if good else "MISMATCH"))
    return ok


if __name__ == "__main__":
    if "--selftest" in sys.argv or len(sys.argv) == 1:
        good = selftest()
        print("p2_cvd selftest %s" % ("passed" if good else "FAILED"))
        sys.exit(0 if good else 1)
