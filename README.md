# An Astrometric Anomaly in WD 1917+386: Companion Constraints and Calibration Tests

**Author:** Robert Martin (Independent Researcher · [github.com/robertmartin8](https://github.com/robertmartin8))  
**Preprint:** [`paper/wd1917_paper.pdf`](paper/wd1917_paper.pdf)

## Summary

**WD 1917+386** (EGGR 375, Gaia DR4 `2052891361294411520`) is a cool, metal-polluted, helium-atmosphere white dwarf at $d = 11.88\text{ pc}$ ($G = 14.49$, $T_{\mathrm{eff}} = 5743\text{ K}$, $M_{\mathrm{WD}} = 0.534\,M_\odot$).

A constant-acceleration fit to its Gaia DR4 epoch astrometry (90 Golden Sample transits, 2014.83–2020.02) yields a westward photocentre acceleration of $0.088 \pm 0.012\text{ mas yr}^{-2}$ at position angle $284^\circ \pm 7^\circ$ ($\Delta\chi^2 = 97.0$, $6.5\text{–}7.4\sigma$, $\Delta\mathrm{BIC} = 40.9$).

![WD 1917+386 5-year Gaia DR4 sky wobble](media/wd1917_wobble_still.png)

The paper tests that signal against calibration systematics, control samples, and imaging limits.

### Model tests

| Model | $\Delta\chi^2$ | $\Delta\mathrm{BIC}$ |
| --- | --- | --- |
| Constant acceleration | 97.0 | 40.9 |
| Field common mode subtracted (112 co-scanned quiet stars) | 90.4 | 39.8 |
| Free pseudocolour (`colour_factor_al`) | 98.5 | 42.0 |
| Chromaticity shift at refocus | 95.1 | |
| Refocus position step + drifting $(3\psi, 5\psi)$ scan-angle harmonics | 10.3 | 0.4 |
| … with free pseudocolour | 11.0 | 1.1 |
| … with independent per-telescope refocus steps | 10.4 | |

### December 2018 refocus

- Most of the acceleration leverage comes from the final 19 transits, taken after Gaia's documented 3 December 2018 refocus, when ESA reset the PSF/LSF calibrations in both fields.
- Allowing both a refocus step and drifting harmonics reduces the signal to $\Delta\chi^2 = 10.3$ ($2.0\text{–}2.6\sigma$).
- In converged ensemble MCMC orbital posteriors, acceptable Keplerian orbits reproduce $\Delta\chi^2_{\mathrm{early}} \le 4.82$ in 11.8% of plain draws and 2.8% under drifting harmonics.
- Joint early-arc and opposing FoV-split rates are 1.43% and 0.30%, versus 0.007% for constant acceleration, 0.048% for a common refocus step, and 0.13% for independent per-telescope steps.

### Control samples

- **Distant controls.** The parent sample is 4,387 acceleration-unfiltered distant stars: 2,237 at $|b| > 20^\circ$ plus 2,150 matched to the target's Galactic latitude ($8^\circ \le |b| \le 16^\circ$).
  - Of 1,879 cadence- and quality-matched controls ($N \ge 80$, $\mathrm{RUWE} < 1.25$, $\chi^2_{\mathrm{red},7} < 1.8$), none shows a December 2018 step above $0.22\text{ mas}$ ($\Delta\chi^2_{\mathrm{step}} \ge 40$, $\chi^2_{\mathrm{step}} \le \chi^2_7 + 15$).
  - 74.0% of injected $0.277\text{ mas}$ steps are recovered, giving an efficiency-corrected 95% upper limit of 0.22%.
  - Dropping the $\chi^2_{\mathrm{red},7}$ cut gives 2/2,029 at $\Delta\chi^2_{\mathrm{step}} \ge 60$ and $\Delta\chi^2_{\mathrm{early}} \le 10$ (56.8% recovery; efficiency-corrected upper limit 0.55%).
- **High-proper-motion controls.** Of 578 stars with $\mu \ge 100\text{ mas yr}^{-1}$, 0/444 with $\mathrm{RUWE} < 1.25$ show a comparable late signal (<0.7% uncorrected).

### Imaging and infrared limits

Together these exclude stellar and massive brown-dwarf companions:

- **Gaia pixel windows:** $0.051 \pm 0.052\%$ of the white dwarf flux, against the 0.389% a moving blend would need.
- **GMOS-N $g$ (2009):** unobstructed along the 2019–2020 track, $g > 22.0$ (<0.12% flux).
- **Pan-STARRS1 $i$** and **Gemini ‘Alopeke speckle.**
- **NEOWISE-R:** $23.2/28.8\,M_{\mathrm{J}}$ at 10 Gyr for matched $+0.5\text{ dex}$ Bobcat + Flame Skimmer; $12.6\text{–}20.5\,M_{\mathrm{J}}$ solar.

### Upcoming tests

- **JWST Cycle 5 GO 9579** (MIRI F1500W) should search the full $360^\circ$ field: advancing the allowed orbits to July 2027 leaves only 34% in the western $240^\circ\text{–}315^\circ$ sector.
- **Gaia DR5** will test continued orbital curvature directly.

## Repository contents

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
│   └── make_wobble_animation.py         # Reproduces media/wd1917_wobble.mp4 and the still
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

## Reproduction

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

# 4. (Optional) Regenerate the wobble animation and still into media/
pip install imageio imageio-ffmpeg
python scripts/make_wobble_animation.py
```

## License

Code and manuscript source are released under the [MIT License](LICENSE). Archival astronomical data retain their respective observatory/archive terms.
