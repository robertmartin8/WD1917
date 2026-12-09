#!/usr/bin/env python3
"""Regenerate media/wd1917_wobble.mp4 and media/wd1917_wobble_still.png
directly from data/wd1917_transits.csv.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch
import imageio.v2 as imageio
from PIL import Image

REPO = Path(__file__).resolve().parent.parent
DATA_CSV = REPO / "data" / "wd1917_transits.csv"
OUT_DIR = REPO / "media"
OUT_DIR.mkdir(exist_ok=True)

T_REF = 2739.375
SCALE = 1.28

d = np.genfromtxt(DATA_CSV, names=True, delimiter=",")
dt = (d["t_day"] - T_REF) / 365.25
yr = 2017.5 + dt
psi = d["psi"]
s, c = np.sin(psi), np.cos(psi)
pf = d["pf"]
w = d["w"]
err = d["e"]

x5 = np.column_stack([s, c, s * dt, c * dt, pf])
P_EX = 8.0
om = 2.0 * np.pi / P_EX
x8 = np.column_stack([x5, s * np.cos(om * dt), s * np.sin(om * dt), c * np.cos(om * dt), c * np.sin(om * dt)])


def wls(X, y, e):
    return np.linalg.lstsq(X / e[:, None], y / e, rcond=None)[0]


b5 = wls(x5, w, err)
b8 = wls(x8, w, err)
scan = np.column_stack([s, c])

res_bary = w - x5 @ b8[:5]
res_lin = w - x5 @ b5 - pf * (b8[4] - b5[4])


def orbit_bary_EN(t_yr):
    tau = np.asarray(t_yr) - 2017.5
    e = b8[5] * np.cos(om * tau) + b8[6] * np.sin(om * tau)
    n = b8[7] * np.cos(om * tau) + b8[8] * np.sin(om * tau)
    return e, n


def orbit_lin_E(t_yr):
    tau = np.asarray(t_yr) - 2017.5
    return (b8[0] - b5[0]) + tau * (b8[2] - b5[2]) + b8[5] * np.cos(om * tau) + b8[6] * np.sin(om * tau)


bin_labels = ["2015", "2016", "2017", "2018", "2019", "2020"]
pts = []
for st, lbl in zip(np.arange(2014.5, 2020), bin_labels):
    sel = (yr >= st) & (yr < st + 1.0)
    tm = float(yr[sel].mean())
    D = scan[sel] / err[sel, None]
    se = SCALE * np.sqrt(np.linalg.inv(D.T @ D).diagonal())
    xy_b = wls(scan[sel], res_bary[sel], err[sel])
    xy_l = wls(scan[sel], res_lin[sel], err[sel])
    pts.append(dict(label=lbl, t=tm, eb=float(xy_b[0]), nb=float(xy_b[1]),
                    el=float(xy_l[0]), se=float(se[0]), sn=float(se[1])))

t_start, t_end = float(yr.min()), float(yr.max())
t_dense = np.linspace(t_start, t_end, 400)
eb_dense, nb_dense = orbit_bary_EN(t_dense)
el_dense = orbit_lin_E(t_dense)
t_loop = np.linspace(t_end, t_start + P_EX, 220)
eb_loop, nb_loop = orbit_bary_EN(t_loop)

BG_FIG, BG_AX, SPINE, GRID = "#090f1d", "#0e172a", "#2a3b58", "#1a2842"
TXT_MAIN, TXT_SUB, TXT_DIM = "#f1f5f9", "#94a3b8", "#64748b"
CYAN, AMBER_SOFT, REFOCUS_COL = "#38bdf8", "#fbbf24", "#f472b6"
cmap_trail = LinearSegmentedColormap.from_list("gaia_time", ["#38bdf8", "#60a5fa", "#a78bfa", "#f59e0b"])

FPS, N_INTRO, N_SWEEP, N_HOLD, N_OUTRO = 30, 15, 165, 69, 15
N_TOTAL = N_INTRO + N_SWEEP + N_HOLD + N_OUTRO

sky_lbl_offsets = {
    "2015": (-0.012, +0.072, "center"),
    "2016": (-0.010, +0.064, "center"),
    "2017": (+0.072, +0.022, "right"),
    "2018": (+0.078, +0.024, "right"),
    "2019": (+0.056, -0.052, "right"),
    "2020": (-0.068, -0.044, "left"),
}

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.unicode_minus": False})
fig = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor=BG_FIG)
ax_sky = fig.add_axes([0.075, 0.145, 0.415, 0.665], facecolor=BG_AX)
ax_ts = fig.add_axes([0.565, 0.145, 0.395, 0.665], facecolor=BG_AX)


def style_axes():
    for ax in (ax_sky, ax_ts):
        ax.set_facecolor(BG_AX)
        for sp in ax.spines.values():
            sp.set_color(SPINE)
            sp.set_linewidth(1.1)
        ax.tick_params(colors=TXT_SUB, labelsize=10.5, length=5, width=1.0, direction="in", top=True, right=True)


def render_frame(fi):
    ax_sky.clear()
    ax_ts.clear()
    for txt in list(fig.texts):
        txt.remove()
    style_axes()

    if fi < N_INTRO:
        frac, intro_alpha, hold_alpha, fade_mult = 0.0, min(1.0, (fi + 1) / float(N_INTRO)), 0.0, 1.0
    elif fi < N_INTRO + N_SWEEP:
        frac, intro_alpha, hold_alpha, fade_mult = (fi - N_INTRO) / float(N_SWEEP - 1), 1.0, 0.0, 1.0
    elif fi < N_INTRO + N_SWEEP + N_HOLD:
        frac, intro_alpha, hold_alpha, fade_mult = 1.0, 1.0, min(1.0, (fi - (N_INTRO + N_SWEEP)) / 18.0), 1.0
    else:
        u_out = (fi - (N_INTRO + N_SWEEP + N_HOLD)) / float(N_OUTRO)
        frac, intro_alpha, hold_alpha, fade_mult = 1.0, 1.0, 1.0, max(0.0, 1.0 - u_out)

    t_now = t_start + frac * (t_end - t_start)
    eb_now, nb_now = orbit_bary_EN(t_now)
    el_now = float(orbit_lin_E(t_now))

    fig.text(0.075, 0.925, "WD 1917+386: Five Years of Unexplained Acceleration in Gaia DR4",
             color=TXT_MAIN, fontsize=17.5, fontweight="bold", ha="left", va="center")
    fig.text(0.075, 0.875, "Steady motion & parallax removed — Gaia tracks the white dwarf curving across the sky",
             color=TXT_SUB, fontsize=11.5, ha="left", va="center")
    fig.text(0.960, 0.905, f"Year  {t_now:6.1f}",
             color=AMBER_SOFT if t_now >= 2018.8 else CYAN,
             fontsize=17, fontweight="bold", family="DejaVu Sans Mono", ha="right", va="center",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#13203b", edgecolor=SPINE, linewidth=1.2))

    # Left panel
    ax_sky.set_xlim(0.42, -0.42)
    ax_sky.set_ylim(-0.33, 0.37)
    ax_sky.set_aspect("equal", adjustable="box")
    ax_sky.set_xlabel("East  ←   Sky Position Offset (mas)   →  West", color=TXT_MAIN, fontsize=11.5, labelpad=8)
    ax_sky.set_ylabel("North Offset (mas)", color=TXT_MAIN, fontsize=11.5, labelpad=6)
    ax_sky.set_title("2D Sky Wobble  (Example 8-yr Orbit Fit)", color=TXT_MAIN, fontsize=12.5, fontweight="bold", pad=10)

    for r_ring in (0.15, 0.30):
        th = np.linspace(0, 2 * np.pi, 180)
        ax_sky.plot(r_ring * np.cos(th), r_ring * np.sin(th), color=GRID, lw=0.9, ls=":", zorder=1)
    ax_sky.axhline(0, color=GRID, lw=1.0, ls="--", zorder=1)
    ax_sky.axvline(0, color=GRID, lw=1.0, ls="--", zorder=1)
    ax_sky.plot(0, 0, marker="+", color=TXT_SUB, ms=9, mew=1.5, zorder=3)
    ax_sky.text(-0.025, -0.028, "Center\nof mass", color=TXT_DIM, fontsize=8.4, ha="left", va="top", alpha=0.90)

    cx, cy, cl = 0.335, 0.268, 0.048
    ax_sky.annotate("", xy=(cx, cy + cl), xytext=(cx, cy), arrowprops=dict(arrowstyle="-|>", color=TXT_SUB, lw=1.1))
    ax_sky.annotate("", xy=(cx + cl, cy), xytext=(cx, cy), arrowprops=dict(arrowstyle="-|>", color=TXT_SUB, lw=1.1))
    ax_sky.text(cx, cy + cl + 0.010, "N", color=TXT_SUB, fontsize=9, ha="center", va="bottom", fontweight="bold")
    ax_sky.text(cx + cl + 0.012, cy, "E", color=TXT_SUB, fontsize=9, ha="right", va="center", fontweight="bold")

    sb_x0, sb_y = 0.375, -0.285
    ax_sky.plot([sb_x0, sb_x0 - 0.20], [sb_y, sb_y], color=TXT_MAIN, lw=2.2, solid_capstyle="butt", zorder=6)
    ax_sky.plot([sb_x0, sb_x0], [sb_y - 0.009, sb_y + 0.009], color=TXT_MAIN, lw=1.4, zorder=6)
    ax_sky.plot([sb_x0 - 0.20, sb_x0 - 0.20], [sb_y - 0.009, sb_y + 0.009], color=TXT_MAIN, lw=1.4, zorder=6)
    ax_sky.text(sb_x0, sb_y + 0.016, "0.20 mas  (≈ 37 cm on the Moon)", color=TXT_SUB, fontsize=8.6, ha="left", va="bottom")

    loop_alpha = np.clip((frac - 0.20) / 0.45, 0.0, 1.0) * fade_mult
    if loop_alpha > 0.01:
        ax_sky.plot(eb_loop, nb_loop, color=TXT_DIM, lw=1.3, ls="--", alpha=0.50 * loop_alpha, zorder=2)

    if hold_alpha > 0.01:
        ax_sky.text(-0.385, -0.285, "Dashed = example continuation\n(exact period not yet pinned down)",
                    color=TXT_DIM, fontsize=8.2, ha="right", va="bottom", alpha=0.90 * hold_alpha * fade_mult)

    r_now = np.hypot(eb_now, nb_now)
    if r_now > 0.04 and frac > 0.05:
        ux, uy = -eb_now / r_now, -nb_now / r_now
        arr_len = min(0.14, 0.55 * r_now)
        ax_sky.add_patch(FancyArrowPatch((eb_now, nb_now), (eb_now + arr_len * ux, nb_now + arr_len * uy),
                                         arrowstyle="-|>,head_length=7,head_width=4.5",
                                         color=AMBER_SOFT, lw=1.9, alpha=0.82 * fade_mult, zorder=6))

    m_trail = t_dense <= t_now
    if np.sum(m_trail) >= 2:
        et, nt = eb_dense[m_trail], nb_dense[m_trail]
        tt = (t_dense[m_trail] - t_start) / (t_end - t_start)
        segs = np.stack([np.column_stack([et[:-1], nt[:-1]]), np.column_stack([et[1:], nt[1:]])], axis=1)
        for lw, al, zo in [(7.5, 0.22 * fade_mult, 3), (2.8, 0.96 * fade_mult, 4)]:
            lc = LineCollection(segs, cmap=cmap_trail, norm=plt.Normalize(0, 1), linewidths=lw, alpha=al, zorder=zo)
            lc.set_array(tt[:-1])
            ax_sky.add_collection(lc)

    for p in pts:
        if t_now >= p["t"] - 0.10:
            pa = np.clip((t_now - (p["t"] - 0.10)) / 0.24, 0.0, 1.0) * fade_mult
            col = cmap_trail((p["t"] - t_start) / (t_end - t_start))
            ax_sky.errorbar(p["eb"], p["nb"], xerr=p["se"], yerr=p["sn"], fmt="o", color=col, ecolor=col,
                            elinewidth=1.4, capsize=3, ms=6.6, mec="#f8fafc", mew=1.1, alpha=0.95 * pa, zorder=7)
            ox, oy, ha = sky_lbl_offsets[p["label"]]
            ax_sky.text(p["eb"] + ox, p["nb"] + oy, p["label"], color=TXT_MAIN, fontsize=9.6, fontweight="bold",
                        ha=ha, va="center", alpha=0.95 * pa, zorder=8)

    wd_alpha = intro_alpha * fade_mult
    star_col = cmap_trail(frac)
    ax_sky.scatter([eb_now], [nb_now], s=420, color=star_col, alpha=0.16 * wd_alpha, edgecolors="none", zorder=9)
    ax_sky.scatter([eb_now], [nb_now], s=180, color=star_col, alpha=0.35 * wd_alpha, edgecolors="none", zorder=9)
    ax_sky.scatter([eb_now], [nb_now], s=62, color="#ffffff", alpha=0.98 * wd_alpha, edgecolors=star_col, linewidths=1.5, zorder=10)

    # Right panel
    ax_ts.set_xlim(2014.55, 2020.45)
    ax_ts.set_ylim(-0.275, 0.195)
    ax_ts.set_xlabel("Observation Year  (Gaia DR4)", color=TXT_MAIN, fontsize=11.5, labelpad=8)
    ax_ts.set_ylabel("East–West Offset  Δα*  (mas)", color=TXT_MAIN, fontsize=11.5, labelpad=6)
    ax_ts.set_title("East–West Departure from Straight Line", color=TXT_MAIN, fontsize=12.5, fontweight="bold", pad=10)

    ax_ts.text(2014.70, 0.176, "↑ East", color=TXT_DIM, fontsize=9.2, ha="left", va="top", fontweight="bold")
    ax_ts.text(2014.70, -0.255, "↓ West", color=AMBER_SOFT, fontsize=9.2, ha="left", va="bottom", fontweight="bold", alpha=0.88)
    ax_ts.axhline(0, color=TXT_DIM, lw=1.2, ls="--", zorder=2)
    ax_ts.text(2017.55, 0.008, "No-planet straight line", color=TXT_DIM, fontsize=8.8, ha="center", va="bottom")

    if t_now >= 2018.70:
        ra = np.clip((t_now - 2018.70) / 0.35, 0.0, 1.0) * fade_mult
        ax_ts.axvline(2018.921, color=REFOCUS_COL, lw=1.3, ls=":", alpha=0.85 * ra, zorder=2)
        ax_ts.text(2018.84, 0.176, "Gaia refocus\n(Dec 2018)", color=REFOCUS_COL, fontsize=8.8, ha="right", va="top", alpha=0.92 * ra)

    if np.sum(m_trail) >= 2:
        ts_t, ts_e = t_dense[m_trail], el_dense[m_trail]
        tt = (ts_t - t_start) / (t_end - t_start)
        segs_ts = np.stack([np.column_stack([ts_t[:-1], ts_e[:-1]]), np.column_stack([ts_t[1:], ts_e[1:]])], axis=1)
        for lw, al, zo in [(7.0, 0.22 * fade_mult, 3), (2.8, 0.96 * fade_mult, 4)]:
            lc = LineCollection(segs_ts, cmap=cmap_trail, norm=plt.Normalize(0, 1), linewidths=lw, alpha=al, zorder=zo)
            lc.set_array(tt[:-1])
            ax_ts.add_collection(lc)

    for p in pts:
        if t_now >= p["t"] - 0.10:
            pa = np.clip((t_now - (p["t"] - 0.10)) / 0.24, 0.0, 1.0) * fade_mult
            col = cmap_trail((p["t"] - t_start) / (t_end - t_start))
            ax_ts.errorbar(p["t"], p["el"], yerr=p["se"], fmt="o", color=col, ecolor=col,
                           elinewidth=1.5, capsize=3.5, ms=6.8, mec="#f8fafc", mew=1.1, alpha=0.96 * pa, zorder=7)

    ax_ts.scatter([t_now], [el_now], s=260, color=star_col, alpha=0.25 * wd_alpha, edgecolors="none", zorder=8)
    ax_ts.scatter([t_now], [el_now], s=58, color="#ffffff", alpha=0.98 * wd_alpha, edgecolors=star_col, linewidths=1.5, zorder=9)

    if hold_alpha > 0.01:
        ax_ts.text(2017.15, -0.155, "Curved pull toward West\nJWST observes Summer 2027",
                   color=TXT_MAIN, fontsize=9.5, fontweight="bold", ha="center", va="center",
                   alpha=0.96 * hold_alpha * fade_mult,
                   bbox=dict(boxstyle="round,pad=0.40", facecolor="#13203b", edgecolor=AMBER_SOFT, linewidth=1.2, alpha=0.94 * hold_alpha * fade_mult),
                   zorder=10)

    fig.text(0.50, 0.032, "Data: 90 Gaia DR4 transits of WD 1917+386 (d = 38.8 ly), 6 annual bins with 1σ calibrated uncertainties",
             color=TXT_DIM, fontsize=9.5, ha="center", va="center")

    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()


if __name__ == "__main__":
    mp4_path = OUT_DIR / "wd1917_wobble.mp4"
    still_path = OUT_DIR / "wd1917_wobble_still.png"
    with imageio.get_writer(
        str(mp4_path),
        fps=FPS,
        codec="libx264",
        quality=None,
        output_params=["-pix_fmt", "yuv420p", "-crf", "17", "-movflags", "+faststart"],
    ) as writer:
        for i in range(N_TOTAL):
            rgb = render_frame(i)
            writer.append_data(rgb)
            if i == N_INTRO + N_SWEEP + 25:
                Image.fromarray(rgb).save(still_path)
    plt.close(fig)
    print(f"Wrote {mp4_path} and {still_path}")
