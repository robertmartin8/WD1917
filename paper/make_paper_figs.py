"""Regenerate the five manuscript figures from the accompanying measurements.

Run with Python, NumPy, SciPy, Matplotlib and Astropy. The transit CSV contains
inverse-variance means of the AGIS-used AL centroids of DR4 2052891361294411520
in the Golden Sample (time in TCB days since J2010.0, scan angle in radians,
positions and errors in mas). The PS1 FITS is the 240-pixel i stack cutout of
skycell 2143.065 at 289.74440696, +38.72175924 deg. GMOS uses Gemini exposure
N20090720S0062, extension 1. The contrast measurements accompany the parent project. Distant controls are
read from the source-level CSV. All simulations use fixed random seeds.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from matplotlib.patches import Circle
from scipy.optimize import minimize_scalar
from scipy.constants import c, h, k, parsec
from scipy.ndimage import map_coordinates
from scipy.signal import correlate2d
from scipy import stats

PAPER = Path(__file__).resolve().parent
DATA = PAPER.parent / "data"
OUTPUT = PAPER / "figs"
NAVY = "#1f4e79"
REFOCUS = 2018.921
SCALE = 1.28
plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.linewidth": 0.7,
        "axes.edgecolor": "black",
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "axes.grid": False,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.top": True,
        "ytick.right": True,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.size": 4,
        "ytick.major.size": 4,
        "xtick.minor.size": 2,
        "ytick.minor.size": 2,
        "lines.linewidth": 1.1,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "svg.fonttype": "path",
        "svg.hashsalt": "wd1917",
        "axes.formatter.useoffset": False,
    }
)


def data_table(name):
    return json.loads((DATA / name).read_text())


def save(fig, name):
    metadata = {"Date": None} if name.endswith(".svg") else {}
    fig.savefig(OUTPUT / name, dpi=450, metadata=metadata)
    plt.close(fig)


def fit(x, y, error):
    return np.linalg.lstsq(x / error[:, None], y / error, rcond=None)[0]


def annual(dt, scan, x5, x7, w, error):
    b5, b7 = fit(x5, w, error), fit(x7, w, error)
    year = dt + 2017.5
    after = year >= REFOCUS
    xstep = np.column_stack((x5, scan * after[:, None]))
    bstep = fit(xstep, w, error)
    # Apply one reference position, proper motion and parallax to data and models.
    reference = x5[:, :4] @ b5[:4] + x5[:, 4] * b7[4]
    times, values, errors, step_bins = [], [], [], []
    for start in np.arange(2014.5, 2020):
        sel = (year >= start) & (year < start + 1)
        design = scan[sel] / error[sel, None]
        times.append(year[sel].mean())
        values.append(fit(scan[sel], (w - reference)[sel], error[sel]))
        step_bins.append(fit(scan[sel], (xstep @ bstep - reference)[sel], error[sel]))
        errors.append(SCALE * np.sqrt(np.linalg.inv(design.T @ design).diagonal()))

    fig, axes = plt.subplots(2, 1, figsize=(6.3, 3.2), sharex=True)
    fig.subplots_adjust(left=0.14, right=0.985, bottom=0.15, top=0.89, hspace=0.09)
    t = np.linspace(dt.min(), dt.max(), 300)
    accent = "#8c2d19"
    for j, ax in enumerate(axes):
        ax.axvline(REFOCUS, color="0.45", ls=":", lw=0.8)
        smooth = b7[j] - b5[j] + t * (b7[j + 2] - b5[j + 2]) + 0.5 * t**2 * b7[j + 5]
        ax.plot(t + 2017.5, smooth, c=NAVY, label="Constant acceleration")
        ax.plot(
            times,
            np.array(step_bins)[:, j],
            ls="--",
            lw=0.9,
            marker="D",
            ms=5.5,
            mfc="white",
            color=accent,
            label="Refocus step (binned)",
        )
        ax.errorbar(
            times,
            np.array(values)[:, j],
            np.array(errors)[:, j],
            fmt="o",
            ms=3,
            color="black",
            capsize=2,
            elinewidth=0.8,
            label="Annual position",
        )
        ax.set_ylabel(["East (mas)", "North (mas)"][j])
    axes[1].set_xlabel("Epoch (yr)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=3)
    save(fig, "annual.svg")


def steps(dt, scan, x5, x7, w, error):
    year = dt + 2017.5

    def chi(x):
        return np.sum(((w - x @ fit(x, w, error)) / error) ** 2)

    # Boundaries are actual transit dates. Midpoints specify a partition only.
    indices = np.arange(6, len(year) - 2)
    left, right = year[indices - 1], year[indices]
    profile = [
        chi(np.column_stack((x5, scan * (year >= end)[:, None]))) for end in right
    ]
    best = np.argmin(profile)
    fig, ax = plt.subplots(figsize=(6.3, 1.70))
    fig.subplots_adjust(left=0.092, right=0.986, bottom=0.285, top=0.96)
    ax.stairs(profile, np.r_[left, right[-1]], baseline=None, color="black")
    ax.axhline(chi(x7), color=NAVY, lw=0.8)
    ax.axvline(REFOCUS, color="0.35", ls="--", lw=0.8)
    ax.plot(
        (left[best] + right[best]) / 2,
        profile[best],
        "o",
        ms=5,
        mec="black",
        mfc="white",
    )
    ax.set(
        xlabel="Epoch of position step (yr)",
        ylabel=r"Transit $\chi^2$",
        ylim=(118, 232),
    )
    save(fig, "step_epoch.svg")


def projected_companions(dt, scan, x5, w, error):
    """Importance-sample the Gaia + infrared-proxy posterior with drifting harmonics."""
    rng = np.random.default_rng(20261209)
    count = 120_000
    period = 10 ** rng.uniform(np.log10(4), np.log10(400), count)
    mass = 10 ** rng.uniform(np.log10(0.3), np.log10(75), count)
    ecc = rng.beta(1.12, 3.09, int(count * 1.15))
    ecc = ecc[ecc < 0.85][:count]
    phase = rng.uniform(0, 2 * np.pi, count)
    cos_i = rng.uniform(-1, 1, count)
    omega, node = rng.uniform(0, 2 * np.pi, (2, count))
    co, so, cn, sn = np.cos(omega), np.sin(omega), np.cos(node), np.sin(node)
    north_x, north_y = co * cn - so * sn * cos_i, -so * cn - co * sn * cos_i
    east_x, east_y = co * sn + so * cn * cos_i, -so * sn + co * cn * cos_i
    total_mass = 0.534 + mass / 1047.56
    relative = (period**2 * total_mass) ** (1 / 3) / 11.876
    primary = 1000 * relative * mass / (1047.56 * total_mass)
    psi = np.arctan2(scan[:, 0], scan[:, 1])
    harmonics = harmonic_terms(psi)
    sigma = SCALE * error
    design = np.column_stack((x5, harmonics, dt[:, None] * harmonics))
    q, _ = np.linalg.qr(design / sigma[:, None])
    log_weight = -0.5 * (np.maximum(0, mass - 12) / 5.6) ** 2
    east, north = np.empty(count), np.empty(count)
    epochs = np.r_[dt, 2027.55 - 2017.5]
    for start in range(0, count, 4000):
        sl = slice(start, start + 4000)
        mean = (phase[sl] + 2 * np.pi * epochs[:, None] / period[sl]) % (2 * np.pi)
        anomaly = mean.copy()
        for _ in range(7):
            anomaly -= (anomaly - ecc[sl] * np.sin(anomaly) - mean) / (
                1 - ecc[sl] * np.cos(anomaly)
            )
        x = np.cos(anomaly) - ecc[sl]
        y = np.sqrt(1 - ecc[sl] ** 2) * np.sin(anomaly)
        e = east_x[sl] * x + east_y[sl] * y
        n = north_x[sl] * x + north_y[sl] * y
        model = primary[sl] * (scan[:, :1] * e[:-1] + scan[:, 1:] * n[:-1])
        residual = (w[:, None] - model) / sigma[:, None]
        residual -= q @ (q.T @ residual)
        log_weight[sl] -= 0.5 * np.sum(residual**2, axis=0)
        east[sl], north[sl] = -relative[sl] * e[-1], -relative[sl] * n[-1]
    weights = np.exp(log_weight - log_weight.max())
    weights /= weights.sum()
    pa = np.degrees(np.arctan2(east, north)) % 360
    west = (pa >= 240) & (pa <= 315)
    middle = (period >= 12) & (period < 25)
    print(
        "2027.55 sector fractions:",
        weights[west].sum(),
        weights[(pa >= 210) & (pa <= 345)].sum(),
        weights[west & middle].sum() / weights[middle].sum(),
    )
    return east, north, weights


def orbits(dt, scan, x5, w, error):
    fig, axes = plt.subplots(1, 3, figsize=(6.3, 2.03))
    fig.subplots_adjust(left=0.085, right=0.986, bottom=0.22, top=0.9, wspace=0.48)
    for ax, period, span in zip(axes[:2], (8, 20), (0.4, 4.3)):
        phase = 2 * np.pi * dt / period
        x = np.column_stack(
            (x5, scan * np.cos(phase)[:, None], scan * np.sin(phase)[:, None])
        )
        coeff = fit(x, w, error)[5:].reshape(2, 2)
        for start, end, style, color in [
            (dt.min(), dt.max(), "-", "black"),
            (dt.max(), 2027.55 - 2017.5, "--", NAVY),
        ]:
            phi = 2 * np.pi * np.linspace(start, end, 400) / period
            east, north = (np.column_stack((np.cos(phi), np.sin(phi))) @ coeff).T
            ax.plot(east, north, style, c=color)
            if style == "--":
                ax.plot(east[-1], north[-1], "o", ms=3, mfc="white", mec=color)
        ax.set(
            xlim=(span, -span),
            ylim=(-span, span),
            aspect="equal",
            xlabel="East (mas)",
            title=f"Primary, $P={period}$ yr",
        )
    axes[0].set_ylabel("North (mas)")
    east, north, weights = projected_companions(dt, scan, x5, w, error)
    ax = axes[2]
    # Weighted area density; the plotted field is cropped but sector fractions use all draws.
    bins = np.linspace(-1.2, 1.2, 44)
    density, _, _ = np.histogram2d(east, north, bins=(bins, bins), weights=weights)
    ax.pcolormesh(bins, bins, np.sqrt(density.T), cmap="Greys", rasterized=True)
    for pa in np.radians([240, 315]):
        ax.plot([0, 2 * np.sin(pa)], [0, 2 * np.cos(pa)], color=NAVY, ls="--", lw=0.8)
    ax.plot(0, 0, "+", color=NAVY, ms=6)
    ax.set(
        xlim=(1.2, -1.2),
        ylim=(-1.2, 1.2),
        aspect="equal",
        xlabel="East (arcsec)",
        ylabel="North (arcsec)",
        title="Companion, 2027.55",
    )
    save(fig, "photocentre_orbits.svg")


def diagnostics(dt, x7, w, error):
    d = np.genfromtxt(
        DATA / "unfiltered_distant_controls.csv",
        names=True,
        delimiter=",",
        dtype=None,
        encoding="utf-8",
    )
    fig, (controls, hist) = plt.subplots(1, 2, figsize=(6.3, 2.2))
    fig.subplots_adjust(left=0.095, right=0.98, bottom=0.21, top=0.88, wspace=0.38)
    quality = (d["ruwe"] < 1.25) & (d["red7"] < 1.8)
    full = d["dc2_full"]
    for mask, color, label in [
        (~quality, "0.70", "Other controls"),
        (quality, NAVY, "Quality-matched"),
    ]:
        keep = mask & (full >= 20)
        controls.scatter(
            full[keep], d["dc2_early"][keep], color=color, s=5, label=label
        )
    early_mask = dt + 2017.5 <= 2019

    def gain(mask):
        q, _ = np.linalg.qr(x7[mask] / error[mask, None])
        return np.sum(((w[mask] / error[mask]) @ q[:, 5:]) ** 2)

    controls.plot(
        gain(slice(None)),
        gain(early_mask),
        "*",
        color="black",
        ms=8,
        label="WD 1917+386",
    )
    controls.plot([40, 40, 100, 40000], [0.008, 4, 10, 10], "--", color="black", lw=0.8)
    controls.set(
        xscale="log",
        yscale="log",
        xlabel=r"Full-arc $\Delta\chi^2$",
        ylabel=r"Early-arc $\Delta\chi^2$",
        xlim=(16, 40000),
        ylim=(0.008, 100000),
        title=f"Distant controls ($N = $ {len(d):,})",
    )
    controls.legend(loc="lower right", fontsize=7, labelspacing=0.15, handletextpad=0.1)
    hist.set_title("Constant-acceleration simulations")
    signal = x7[:, 5:] @ fit(x7, w, error)[5:]
    y = signal / error + np.random.default_rng(12345).normal(0, SCALE, (20000, len(dt)))

    def improvement(mask):
        # Last two orthogonal columns span acceleration after projecting out 5p.
        q, _ = np.linalg.qr(x7[mask] / error[mask, None])
        return np.sum((y[:, mask] @ q[:, 5:]) ** 2, axis=1)

    full = improvement(np.ones(len(dt), dtype=bool))
    early_mask = dt + 2017.5 <= 2019
    early = improvement(early_mask)[(full >= 75) & (full <= 125)]
    q_early, _ = np.linalg.qr(x7[early_mask] / error[early_mask, None])
    threshold = np.sum(((w[early_mask] / error[early_mask]) @ q_early[:, 5:]) ** 2)
    hist.hist(
        early,
        bins=np.arange(0, np.ceil(early.max() / 4) * 4 + 1, 4),
        histtype="step",
        color="black",
    )
    hist.axvline(threshold, ls="--", color=NAVY)
    hist.set(
        xlabel=r"Early-arc $\Delta\chi^2$", ylabel="Number of draws", xlim=(0, None)
    )
    print(f"Early-arc tail: {(early <= threshold).sum()} / {len(early)}")
    save(fig, "cadence_control.svg")


def radial_residual(im, radius):
    residual = im.copy()
    for i in range(int(radius.max()) + 1):
        sample = im[np.abs(radius - i) < 0.6]
        if np.isfinite(sample).sum() >= 5:
            residual[np.rint(radius) == i] -= np.nanmedian(sample)
    return residual


def image_plane(path, ext, centre):
    im, hdr = fits.getdata(path, ext, header=True)
    wcs = WCS(hdr, naxis=2)
    # Use the local Jacobian (east, north in arcsec per detector pixel).
    cx, cy = centre
    world = np.array(wcs.pixel_to_world_values([cx, cx + 1, cx], [cy, cy, cy + 1]))
    jac = (world[:, 1:] - world[:, 0, None]) * 3600
    jac[0] *= np.cos(np.deg2rad(world[1, 0]))
    scale = np.sqrt(abs(np.linalg.det(jac)))
    half = round(26 / scale)
    x0, y0 = round(cx) - half, round(cy) - half
    cut = im[y0 : y0 + 2 * half + 1, x0 : x0 + 2 * half + 1].astype(float)
    cx, cy = cx - x0, cy - y0
    yy, xx = np.indices(cut.shape)
    radius = np.hypot(xx - cx, yy - cy)
    cut -= np.nanmedian(cut[(radius * scale >= 18) & (radius * scale <= 26)])
    res = radial_residual(cut, radius)
    offsets = np.linspace(-16, 16, 321)
    east, north = np.meshgrid(-offsets, offsets)
    pix = np.linalg.solve(jac, np.array([east.ravel(), north.ravel()]))
    sky = map_coordinates(res, [pix[1] + cy, pix[0] + cx], order=1).reshape(east.shape)
    return sky, cut, res, radius * scale, (cx, cy), jac, (x0, y0)


def clean_ps1_annuli(plane, peaks, rows):
    """Check the peak in each annulus outside 3 arcsec of vetted field sources."""
    _, im, res, radius, (cx, cy), jac, (x0, y0) = plane
    y, x = np.indices(im.shape)
    dx, dy = x - cx, y - cy
    east, north = jac @ np.stack((dx.ravel(), dy.ravel()))
    pa = np.rad2deg(np.arctan2(east, north)).reshape(im.shape) % 360
    sector = (pa >= 240) & (pa <= 315)
    scale = np.sqrt(abs(np.linalg.det(jac)))
    for p in peaks:
        sector &= np.hypot(x + x0 - p["x"], y + y0 - p["y"]) * scale >= 3
    iy, ix = round(cy), round(cx)
    psf = im[iy - 7 : iy + 8, ix - 7 : ix + 8].copy()
    psf = np.maximum(0, psf - np.percentile(psf, 15))
    mf = correlate2d(np.nan_to_num(res), psf, mode="same")
    valid = []
    for row in rows:
        rho = row["sep_arcsec"]
        ann = abs(radius - rho) <= max(0.35, 0.2 * rho)
        median = np.median(mf[ann])
        sigma = 1.4826 * np.median(abs(mf[ann] - median))
        sample = mf[ann & sector]
        valid.append(sample.size > 0 and sample.max() - median < 5 * sigma)
    return valid


def blackbody_i(temp, radius):
    freq = c / 0.75e-6
    intensity = 2 * h * freq**3 / c**2 / np.expm1(h * freq / (k * temp))
    flux = np.pi * intensity * (radius * 6.957e8 / (11.876 * parsec)) ** 2
    return -2.5 * np.log10(flux / (3631e-26))


def imaging():
    limits = data_table("wd1917_western_wedge_search.json")
    ps = limits["ps1_stacks"]["i"]
    gmos = image_plane(
        DATA / "N20090720S0062.fits", 1, (542.47, 1166.70)
    )
    ps1 = image_plane(DATA / "ps1_i.fits", 0, (ps["cx"], ps["cy"]))
    fig = plt.figure(figsize=(6.3, 3.74))
    grid = fig.add_gridspec(
        2,
        2,
        height_ratios=(1.42, 1),
        left=0.11,
        right=0.98,
        bottom=0.13,
        top=0.94,
        hspace=0.34,
        wspace=0.12,
    )
    for idx, (plane, label) in enumerate([(gmos, "GMOS-N $g$"), (ps1, "PS1 $i$")]):
        ax = fig.add_subplot(grid[0, idx])
        sky = plane[0]
        sigma = 1.4826 * np.nanmedian(abs(sky - np.nanmedian(sky)))
        ax.imshow(
            sky,
            origin="lower",
            extent=(-16.05, 16.05, -16.05, 16.05),
            cmap="gray_r",
            vmin=-3 * sigma,
            vmax=6 * sigma,
            interpolation="nearest",
        )
        for pa in (240, 315):
            angle = np.deg2rad(pa)
            ax.plot(
                -np.sin(angle) * np.array([0.8, 16]),
                np.cos(angle) * np.array([0.8, 16]),
                ls="--",
                lw=0.7,
                color=NAVY,
            )
        if idx:
            jac = ps1[5]
            for p in ps["west_peaks_5sig"]:
                e, n = jac @ [p["x"] - ps["cx"], p["y"] - ps["cy"]]
                ax.add_patch(
                    Circle((-e, n), 3, fill=False, ls=":", lw=0.6, color="black")
                )
        ax.plot([-14, -9], [-13, -13], c="black", lw=1.3)
        ax.text(-11.5, -12.1, "5″", ha="center")
        for end, lab, pos in [((-8, 12), "N", (-8, 13)), ((-13, 7), "E", (-14.4, 6.5))]:
            ax.annotate(
                "",
                xy=end,
                xytext=(-8, 7),
                arrowprops={
                    "arrowstyle": "->",
                    "lw": 0.8,
                    "color": "black",
                    "shrinkA": 0,
                    "shrinkB": 0,
                },
            )
            ax.text(*pos, lab, ha="center", fontsize=8)
        ax.set(xlim=(-16, 16), ylim=(-16, 16), xticks=[], yticks=[])
        ax.set_title(label, fontsize=9, pad=4)
    ax = fig.add_subplot(grid[1, :])
    for name, rows, good, marker, color, style in [
        (
            "GMOS-N $g$",
            limits["gmos2009_30s_g"]["limits"],
            [r["max_snr_west"] < 5 for r in limits["gmos2009_30s_g"]["limits"]],
            "o",
            "black",
            "-",
        ),
        (
            "PS1 $i$",
            ps["limits"],
            clean_ps1_annuli(ps1, ps["west_peaks_5sig"], ps["limits"]),
            "s",
            NAVY,
            "--",
        ),
    ]:
        minimum = 1.5 if marker == "o" else 3
        x = np.array([r["sep_arcsec"] for r in rows])
        y = np.array([r["mag_5sig"] for r in rows])
        valid = (x >= minimum) & (x <= 15) & good
        print(name, "accepted radii:", x[valid])
        ax.plot(
            x,
            np.where(valid, y, np.nan),
            ls=style,
            marker=marker,
            color=color,
            ms=3.5,
            mfc="white" if marker == "s" else color,
            label=name,
        )
    for temp, rad, ls in [(3000, 0.009, ":"), (2500, 0.0056, "-.")]:
        ax.axhline(
            blackbody_i(temp, rad),
            ls=ls,
            color="0.30",
            lw=1,
            label=f"$i$ blackbody, {temp} K",
        )
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.00), ncol=4, columnspacing=1.0)
    ax.set(
        xlim=(1, 15.5),
        xlabel="Angular separation (arcsec)",
        ylabel=r"$5\sigma$ limit (AB mag)",
    )
    ax.invert_yaxis()
    save(fig, "western_imaging.png")


def harmonic_terms(psi):
    return np.column_stack(
        (np.cos(3 * psi), np.sin(3 * psi), np.cos(5 * psi), np.sin(5 * psi))
    )


def fit_statistics(dt, scan, x5, x7, d):
    """Reproduce the nested transit fits, profiling additive jitter in each model."""
    psi, y, err, colour = (d[k] for k in ("psi", "w", "e", "colour_factor_al"))
    post = (dt + 2017.5 >= REFOCUS)[:, None]
    h35 = harmonic_terms(psi)
    drift = np.column_stack((h35, dt[:, None] * h35))
    split = np.column_stack((h35, post * h35))
    step = post * scan

    def chi_and_profile(x, w, e):
        def objective(jitter):
            s = np.hypot(e, jitter)
            return np.sum(((w - x @ fit(x, w, s)) / s) ** 2 + 2 * np.log(s))

        chi = np.sum(((w - x @ fit(x, w, e)) / e) ** 2)
        solution = minimize_scalar(objective, bounds=(0, 1), method="bounded")
        return chi, min(solution.fun, objective(0))

    def compare(label, a, b, w, e):
        c0, l0 = chi_and_profile(a, w, e)
        c1, l1 = chi_and_profile(b, w, e)
        gain = c0 - c1
        dof = len(w) - b.shape[1]
        z_scale = stats.norm.isf(stats.chi2.sf(gain / SCALE**2, 2) / 2)
        z_f = stats.norm.isf(stats.f.sf((gain / 2) / (c1 / dof), 2, dof) / 2)
        dbic = l0 - l1 - 2 * np.log(len(w))
        print(
            f"{label:28s} {len(w):3d}  {gain:10.6f}  {z_scale:5.2f}  {z_f:5.2f}  {dbic:10.6f}"
        )

    print("Model                          N   delta chi2   z1.28    z_F   delta BIC")
    for name, terms in [
        ("Ordinary", ()),
        ("Static H", (h35,)),
        ("Drifting H", (drift,)),
        ("December step", (step,)),
        ("Split H", (split,)),
        ("Split H + step", (split, step)),
        ("Drifting H + step", (drift, step)),
    ]:
        for suffix, extra in [("", terms), (" + colour", (*terms, colour))]:
            compare(
                name + suffix,
                np.column_stack((x5, *extra)),
                np.column_stack((x7, *extra)),
                y,
                err,
            )
    colour_step = np.column_stack((colour, colour * post[:, 0]))
    compare("Chromaticity jump", np.c_[x5, colour_step], np.c_[x7, colour_step], y, err)
    early = dt + 2017.5 <= 2019
    compare("Early arc", x5[early], x7[early], y[early], err[early])
    compare(
        "Field subtracted",
        x5,
        x7,
        y - d["field_mas"],
        np.hypot(err, d["field_error_mas"]),
    )


def main():
    OUTPUT.mkdir(exist_ok=True)
    d = np.genfromtxt(DATA / "wd1917_transits.csv", names=True, delimiter=",")
    dt = (d["t_day"] - 2739.375) / 365.25
    scan = np.column_stack((np.sin(d["psi"]), np.cos(d["psi"])))
    x5 = np.column_stack((scan, dt[:, None] * scan, d["pf"]))
    x7 = np.column_stack((x5, 0.5 * dt[:, None] ** 2 * scan))
    w, error = d["w"], d["e"]
    fit_statistics(dt, scan, x5, x7, d)
    annual(dt, scan, x5, x7, w, error)
    steps(dt, scan, x5, x7, w, error)
    orbits(dt, scan, x5, w, error)
    diagnostics(dt, x7, w, error)
    imaging()


if __name__ == "__main__":
    main()
