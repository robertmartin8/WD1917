# An Astrometric Anomaly in WD 1917+386: Companion Constraints and Calibration Tests

**Author:** Robert Martin (Independent Researcher · [github.com/robertmartin8](https://github.com/robertmartin8))  
**Preprint:** [`paper/wd1917_paper.pdf`](paper/wd1917_paper.pdf)

---

## Summary

A constant-acceleration fit to the Gaia DR4 epoch astrometry of the cool, metal-polluted helium-atmosphere white dwarf **WD 1917+386** (EGGR 375, Gaia DR4 `2052891361294411520`, $d = 11.88\text{ pc}$, $G = 14.49$, $T_{\mathrm{eff}} = 5743\text{ K}$, $M_{\mathrm{WD}} = 0.534\,M_\odot$) yields a westward photocentre acceleration of **$0.088 \pm 0.012\text{ mas yr}^{-2}$** at position angle **$284^\circ \pm 7^\circ$** across 90 Golden Sample transits spanning 2014.83–2020.02 ($\Delta\chi^2 = 97.0$, $6.5\text{–}7.4\sigma$, $\Delta\mathrm{BIC} = 40.9$).

Key findings and calibration checks in the paper:
- **Robust to field subtraction & free pseudocolour:** Subtracting the mean displacement of 112 co-scanned quiet field stars leaves $\Delta\chi^2 = 90.4$ ($\Delta\mathrm{BIC} = 39.8$). Fitting free pseudocolour (`colour_factor_al`) yields $\Delta\chi^2 = 98.5$ ($\Delta\mathrm{BIC} = 42.0$), and allowing a chromaticity shift at refocus leaves $\Delta\chi^2 = 95.1$.
- **Late-arc timing & December 2018 refocus:** Most of the acceleration leverage comes from the final 19 transits after Gaia's documented 3 December 2018 refocus (where ESA reset PSF/LSF calibrations in both fields). Allowing both a refocus position step and drifting $(3\psi, 5\psi)$ scan-angle harmonics leaves $\Delta\chi^2 = 10.3$ ($2.0\text{–}2.6\sigma$, $\Delta\mathrm{BIC} = 0.4$; $11.0$ and $\Delta\mathrm{BIC} = 1.1$ with free pseudocolour; $10.4$ with independent per-telescope refocus steps). In converged ensemble MCMC orbital posteriors, acceptable Keplerian orbits reproduce $\Delta\chi^2_{\mathrm{early}} \le 4.82$ in $11.8\%$ of plain draws and $2.8\%$ under drifting harmonics, with joint early-arc and opposing FoV-split rates of $1.43\%$ and $0.30\%$ (versus $0.007\%$ for constant acceleration, $0.048\%$ for a common refocus step, and $0.13\%$ for independent per-telescope steps).
- **Cadence- & quality-matched distant controls (`N = 4,387` parent sample) + high-PM controls (`N = 578`):** From an acceleration-unfiltered sample of **4,387 distant stars** ($2,237$ at $|b| > 20^\circ$ plus $2,150$ matched to the target's Galactic latitude $8^\circ \le |b| \le 16^\circ$), among **1,879 cadence- and quality-matched controls** ($N \ge 80$, $\mathrm{RUWE} < 1.25$, $\chi^2_{\mathrm{red},7} < 1.8$), **$0/1,879$** exhibit a December 2018 step above $0.22\text{ mas}$ ($\Delta\chi^2_{\mathrm{step}} \ge 40$, $\chi^2_{\mathrm{step}} \le \chi^2_7 + 15$), where **$74.0\%$** of injected $0.277\text{ mas}$ steps are recovered (efficiency-corrected 95% upper limit **$0.22\%$**). Dropping the $\chi^2_{\mathrm{red},7}$ cut gives $2/2,029$ at $\Delta\chi^2_{\mathrm{step}} \ge 60$ and $\Delta\chi^2_{\mathrm{early}} \le 10$ ($56.8\%$ recovery; efficiency-corrected upper limit $0.55\%$). Among **578 high-proper-motion stars** ($\mu \ge 100\text{ mas yr}^{-1}$), $0/444$ with $\mathrm{RUWE} < 1.25$ show a comparable late signal ($<0.7\%$ uncorrected).
- **Imaging, infrared, & upcoming tests:** Gaia pixel windows ($0.051 \pm 0.052\%$ vs. $0.389\%$ needed), unobstructed 2009 GMOS-N $g$ imaging along the 2019–2020 track ($g > 22.0$, $<0.12\%$ flux), Pan-STARRS1 $i$, Gemini ‘Alopeke speckle, and NEOWISE-R ($23.2/28.8\,M_{\mathrm{J}}$ at 10 Gyr for matched $+0.5\text{ dex}$ Bobcat + Flame Skimmer; $12.6\text{–}20.5\,M_{\mathrm{J}}$ solar) exclude stellar and massive brown-dwarf companions. Advancing allowed orbits to July 2027 shows JWST Cycle 5 GO 9579 (MIRI F1500W) should search the full $360^\circ$ field (only $34\%$ of orbits remain in the western $240^\circ\text{–}315^\circ$ sector), while Gaia DR5 will test continued orbital curvature directly.

![WD 1917+386 5-year Gaia DR4 sky wobble](media/wd1917_wobble_still.png)

---

## Repository Contents

```text
.
├── paper/
│   ├── wd1917_paper.pdf                 # Compiled 8-page Letter (5-page main + 3-page Appendix A)
│   ├── wd1917_paper.typ                 # Typst manuscript source
│   ├── references.bib                   # Bibliography
│   ├── apj.csl                          # ApJ citation style
│   ├── make_paper_figs.py               # Reproduces all 5 manuscript figures into paper/figs/
│   └── figs/                            # Pre-rendered publication figures (4 vector SVGs + 450 dpi PNG)
├── scripts/
│   ├── reproduce_tables.py              # Reproduces Table 1, Table A1 (fixed & free colour), and control counts
│   └── make_wobble_animation.py         # Reproduces media/wd1917_wobble.mp4
├── data/
│   ├── wd1917_transits.csv              # 90 Gaia DR4 transits + field common mode + colour_factor_al
│   ├── unfiltered_distant_controls.csv  # 4,387 acceleration-unfiltered distant controls (high-lat + 8-16° lat)
│   ├── high_pm_controls.csv             # 578 high-proper-motion controls (μ >= 100 mas/yr)
│   ├── ps1_i.fits                       # Pan-STARRS1 i-band stack cutout (skycell 2143.065)
│   ├── N20090720S0062.fits              # Archival 2009 Gemini GMOS-N g acquisition frame
│   ├── wd1917_prepub_recomp.json        # Positive control (HD 100623 B) & reference tables
│   └── wd1917_western_wedge_search.json # Western-sector contrast limits
└── media/
    ├── wd1917_wobble.mp4                # 8.8s looping 2D sky-wobble animation (1280x720 H.264)
    ├── wd1917_wobble_still.png          # High-resolution animation keyframe
    └── wd1917_diagnostics_card.png      # Positive control & Dec 2018 refocus comparison graphic
```

---

## Quick Reproduction

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Reproduce Table 1, Table A1 (fixed & free pseudocolour), and control counts
python scripts/reproduce_tables.py

# 2. Regenerate all 5 manuscript figures into paper/figs/
python paper/make_paper_figs.py

# 3. Recompile the PDF from Typst source
python -c "import pathlib, typst; p = pathlib.Path('paper'); (p/'wd1917_paper.pdf').write_bytes(typst.compile(p/'wd1917_paper.typ', root=p))"
```

## License

Code and manuscript source are released under the [MIT License](LICENSE). Archival astronomical data retain their respective observatory/archive terms.
