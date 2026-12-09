#let title = [An Astrometric Anomaly in WD 1917+386: Companion Constraints and Calibration Tests]
#set document(title: title, author: "Robert Martin")
#set page(paper: "us-letter", margin: (x: 1.1in, y: 1in), numbering: "1")
#set text(font: "New Computer Modern", size: 11pt, lang: "en")
#set par(justify: true, leading: .65em, spacing: .65em, first-line-indent: 1.4em)
#set heading(numbering: "1")
#show heading.where(level: 1): set text(size: 13pt)
#show heading: set block(above: 12pt, below: 5pt)
#show heading: set par(first-line-indent: 0pt)
#set cite(style: "apj.csl")
#set figure(gap: 5pt)
#show figure: set block(above: 10pt, below: 10pt)
#show figure.caption: set text(size: 9.5pt)
#show figure.caption: set par(leading: .65em, first-line-indent: 0pt)
#show figure.caption: set align(left)
#show figure.where(kind: table): set figure.caption(position: top)
#show table: set text(size: 9.5pt)
#show table: set par(first-line-indent: 0pt, justify: false)
#let unit = $"mas yr"^(-2)$
#let mj = $M_"J"$
#let fits-table(names, rows) = table(
  columns: (1fr,) + (auto,) * (names.len() - 1),
  align: (left,) + (right,) * (names.len() - 1),
  stroke: none, inset: (x: 5pt, y: 2.4pt),
  table.hline(stroke: .7pt), ..names, table.hline(stroke: .4pt),
  ..rows.flatten(), table.hline(stroke: .7pt),
)
#let plate(file, cap) = figure(image("figs/" + file, width: 100%), caption: cap)
#align(center)[
  #set par(first-line-indent: 0pt, leading: .65em)
  #text(size: 16pt, weight: "bold", hyphenate: false, title)
  #v(10pt)
  #text(size: 11.5pt)[Robert Martin]
  #v(3pt)
  #text(size: 10pt)[_Independent Researcher_ · #link("https://github.com/robertmartin8")[`github.com/robertmartin8`]]
  #v(4pt)
  #text(size: 10pt)[December 2026]
]
#v(10pt)
#align(center)[*Abstract*]
#v(5pt)
#pad(x: 15pt)[
  #set par(first-line-indent: 0pt)
  A constant-acceleration fit to the Gaia DR4 epoch astrometry of WD 1917+386, a cool metal-polluted white dwarf at 11.88 pc, yields a westward photocentre acceleration of $0.088 plus.minus 0.012$ #unit at position angle $284 degree plus.minus 7 degree$. Across 90 transits, acceleration improves the single-star fit by $Delta chi^2=97.0$ ($6.5$–$7.4 sigma$, $Delta "BIC"=41$). Most of the improvement comes from the final 19 transits, after Gaia's 3 December 2018 refocus. Allowing a position step at refocus and drifting scan-angle harmonics reduces the improvement to $Delta chi^2=10.3$ ($2.0$–$2.6 sigma$, $Delta "BIC"=0.4$), although that model also absorbs 72%–81% of an injected orbital signal. Among 1,879 cadence- and quality-matched distant controls ($N>=80$, $"RUWE"<1.25$, $chi^2_("red",7)<1.8$) drawn from 4,387 stars spanning high and target-matched Galactic latitudes, 0/1,879 exhibits a December 2018 step above 0.22 mas ($Delta chi^2_"step">=40$, $chi^2_"step"<=chi^2_7+15$), where 74.0% of injected 0.277 mas steps are recovered (approximate 95% upper limit 0.22%, or $approx 0.6$ expected in a 262-star search); one quality-matched control (DR4 406172140902767616) shows a similarly late-concentrated acceleration without a competitive refocus step. The astrometry leaves any companion mass poorly determined. Scheduled JWST Cycle 5 imaging can search across the surrounding field, while Gaia DR5 will provide a longer-baseline test of continued curvature.
]
#v(4pt)
= Introduction

A nearby white dwarf can reveal a companion through its gravitational pull long after the companion has cooled below optical detection limits @sanderson2022. When the observing baseline covers only part of an orbit, the principal observable is a change in the proper motion of the white dwarf. Its interpretation depends on when Gaia sampled the motion and how well the image centroid follows the star. A processing error accounted for the apparent DR3 orbit of WD 0141−675 @knownissues @sahlmann2025. Infrared imaging also challenged the Hipparcos companion interpretation for van Maanen 2 @makarov2004 @farihi2004. The DR4 epoch measurements resolve orbital curvature even over a partial arc in Wolf 489 @kervella2026.

WD 1917+386 (EGGR 375, Gaia DR4 2052891361294411520) has $G=14.49$ and a catalogue solution with a time derivative of acceleration. We identified it in a search of approximately 262 bright nearby white dwarfs. An earlier public deposit interprets the same DR4 acceleration as a candidate unseen companion and states a prediction for DR5 @madeiros2026. Magnesium absorption in the ultraviolet identifies a cool, helium-atmosphere DZ star. We adopt an effective temperature of 5743 K and a mass of $0.534 M_sun$ @obrien2026. Its Gaia arc, from 2014.83 to 2020.02, includes an interval over which a continuous bend and a discontinuity in position give similar displacements. We use the individual transits to compare those trajectories and the astrometry of other stars to measure how often a discontinuity of this size occurs.

A nearby binary provides a check on the direction recovered from such data. For HD 100623 B, a white dwarf of similar brightness, the measured acceleration points at $310.6 degree plus.minus 6.9 degree$. Its K0 V primary lies $15.24″$ away at $308.4 degree$. For WD 1917+386 the unknown orbital period introduces a further uncertainty in relating the DR4 direction to the present position of a companion.

= The transit trajectory

We combine the 766 along-scan centroids used in the DR4 global solution into 90 Golden Sample transits with inverse-variance weights. We use barycentric times relative to J2017.5, circular mean scan angles and the published parallax factors. Adding east and north acceleration to position, proper motion and parallax reduces $chi^2$ from 224.0 to 127.0 for 83 residual degrees of freedom @arenou2026. The acceleration lies $110 degree$ from the proper motion, with 94% of its amplitude transverse to any perspective acceleration.

#plate("annual.svg", [East and north displacements relative to the five-parameter position and proper motion, at the parallax of the accelerating fit. Black points give annual estimates and marginal $1 sigma$ errors at fixed reference trajectory. The solid acceleration curve gives $chi^2=127.0$. Diamonds joined by dashes give the pure step ($chi^2=136.4$) projected through the same scans and bins. The 2018.5–2019.5 bin straddles the refocus (dotted line).]) <fig:annual>

We hold the published effective wavenumber fixed in the baseline fits. Free pseudocolour adds a linear coefficient of #raw("colour_factor_al") @kervella2026. The ordinary acceleration improvement becomes $Delta chi^2=98.5$ and $Delta "BIC"=42.0$. Allowing the coefficient to change at the refocus gives $Delta chi^2=95.1$. With split or drifting harmonics and a step it gives $Delta chi^2=14.7$ or 11.0, respectively (Table A1).

We scale the transit errors by 1.28, near the 84th percentile of the scatter for 94 quiet white dwarfs at similar magnitude. Table 1 also gives the result for an error scale estimated from the target ($F$ test). Acceleration reduces the fitted jitter from 73 to 40 $mu$as. Noise shared within each visibility period gives $5.9 sigma$.

#figure(kind: table, caption: [Acceleration tests. The field correction subtracts the mean offset of quiet stars observed in the same field of view. BIC uses independently fitted jitter.], fits-table(
  ([Fit], [$N$], [$Delta chi^2$], [$z_(1.28)$], [$z_F$], [$Delta "BIC"$]),
  (([Ordinary], [90], [97.0], [7.40], [6.55], [40.9]),
   ([Field correction], [90], [90.4], [7.13], [6.47], [39.8]),
   ([Through 2019.0], [71], [4.8], [1.20], [1.37], [−4.7]),
   ([Drifting H + refocus step], [90], [10.3], [2.02], [2.32], [0.4]))
)) <tab:main>

= The refocus and the early arc

The first 71 transits, through 2019.0, give $Delta chi^2=4.82$ for acceleration. The last 19 bring it to 97.0. On 3 December 2018, between transits 70 and 71, Gaia refocused both telescopes. ESA reset the point- and line-spread function calibration solutions for both fields of view at that epoch #cite(<dr4doc>, supplement: [§3.3.5.4, Table 3.2]). A source-specific residual in the calibrated centroids could imitate orbital motion. A 0.277 mas position step at refocus fits the annual positions closely (Fig. 1).

#plate("step_epoch.svg", [Transit $chi^2$ for a position step at each of 82 partitions. A step at refocus (dashed line) gives 136.4. The minimum (circle) is 128.5 near 2019.11, close to the 127.0 for smooth acceleration (horizontal line).]) <fig:step>

An asymmetric image can introduce harmonics of the scan angle $psi$ into its centroid @holl2023. We fit sine and cosine terms in $3psi$ and $5psi$ (H) and allow their coefficients to drift linearly as the star moves $1.3″$ over the DR4 interval. The target's static K35 amplitude (0.072 mas in $5p+$H, falling to 0.052 mas after removing acceleration) sits near the centre of the 179 quiet white dwarfs (57th and 49th percentiles; median 0.056 mas). With both drift and a refocus step, acceleration gives $F(2,73)=4.12$ ($p=0.020$), $2.6 sigma$ with free jitter and $Delta "BIC"=0.4$. However, injecting true signals at this cadence shows strong collinearity: drift plus step absorbs 72% of a noiseless $0.088$ #unit constant acceleration (median $Delta chi^2=29.0$, 4.1% $<=10.3$ with noise) and 81% of an 8-year circular orbit (median 20.1, 15.7% $<=10.3$).

Among 179 quiet white dwarfs within 30 pc, 22 match the target in magnitude and colour. For drift plus step, 1/22 exceed the target's formal $Delta chi^2$ and 2/22 its $F$ statistic (5/179 and 8/179 overall). The ordinary-fit cut $Delta chi^2<30$ selects quiet stars and precludes estimating the incidence of large refocus jumps from this sample.

We therefore also examine an acceleration-unfiltered parent sample of 4,387 distant stars ($G=13.8$–15.2, $B_P-R_P=0.45$–0.85, $-1<pi.alt<1.5$ mas): 2,237 at $abs(b)>20 degree$ and 2,150 matched to the target's Galactic latitude ($8 degree<=abs(b)<=16 degree$, bracketing $b=+11.65 degree$). Among 3,405 quality-matched controls ($"RUWE"<1.25$, $chi^2_("red",7)<1.8$), 1/3,405 passes $Delta chi^2>=60$ (and 90) with at least 90% of the improvement arising after 2019.0 and $Delta chi^2_"early"<=10$ (DR4 406172140902767616, where a refocus step fits 19.5 worse in $chi^2$ than smooth acceleration; Appendix A). No control passing these late-signal cuts also satisfies $chi^2_"step"<=chi^2_7+15$ (a criterion that includes steps fitting better than acceleration; 2/3,405 and 0/3,405 at $Delta chi^2>=40$; Fig. A2).

Because recovery of an injected 0.277 mas December 2018 step under the full late-acceleration cuts is incomplete across all cadences (21.6% at $Delta chi^2>=40$ and 3.6% at $Delta chi^2>=90$), we calibrate step incidence directly on the 1,879 cadence-matched controls ($N>=80$). Testing for a December 2018 step with amplitude $>=0.22$ mas, $Delta chi^2_"step">=40$ and $chi^2_"step"<=chi^2_7+15$ (with $chi^2_("red",7)<1.8$ reapplied after injection) recovers 74.0% of randomly oriented injected 0.277 mas steps (250 trials) and finds 0/1,879 observed controls, giving an approximate 95% upper limit of 0.22% ($N_"eff"=1,390$, or $approx 0.6$ expected in 262 stars) on such disturbances in this control population. Dropping the $chi^2_("red",7)$ cut ($N>=80$, $"RUWE"<1.25$) gives 2/2,029 controls at $Delta chi^2_"step">=60$ and $Delta chi^2_"early"<=10$ (56.8% recovery; efficiency-corrected rate 0.17%, 95% upper limit 0.55%, or $approx 0.45$ expected in 262 stars at the point estimate). Across 578 high-proper-motion stars ($mu>=100$ mas yr⁻¹ at $G=13.8$–15.2), 0/444 with $"RUWE"<1.25$ (uncorrected 95% bound $<0.7$%; 0/219 also with $chi^2_("red",7)<1.8$) pass $Delta chi^2>=60$ with $>=90$% after 2019.0 and $Delta chi^2_"early"<=10$.

At the observed cadence, only 6/13,453 constant-acceleration simulations (0.045%) with $75<=Delta chi^2_"full"<=125$ give $Delta chi^2_"early"<=4.82$. Empirically, 5/66 distant controls (7.6%) with $75<=Delta chi^2_"full"<=125$ have $Delta chi^2_"early"<=4.82$ (1/7 quality-matched). The full arc favours jerk by $Delta chi^2=31.3$, though omitting the first eight transits reduces that improvement to 7.2. In approximate ensemble Monte Carlo posterior checks (Appendix A), roughly 12% of qualifying plain-model draws and 3% of drifting-harmonic draws reproduce $Delta chi^2_"early"<=4.82$. Separately, the two fields of view recover consistent refocus step vectors (0.298 mas at $285.7 degree$ versus 0.261 mas at $296.3 degree$; 2D consistency $p=0.334$), yet prefer opposite models (step by $-13.1$ in $chi^2$ in the preceding field, acceleration by $+13.7$ in the following field). The combined early-arc and field-of-view structure remains unusual under both the orbital and step models tested (joint rates #box[$approx 1.4$%] plain and #box[$approx 0.3$%] drifting H, versus 0.007% constant acceleration, 0.05% common step and 0.13% independent per-telescope steps), suggesting that neither simplified description fully accounts for the observed pattern.

= Companion constraints and observational tests

For a dark companion at separation $r$ with sky projection $r_perp$, the projected gravitational acceleration is $G m_c r_perp slash r^3$. At 11.88 pc the measured angular acceleration gives
#set math.equation(numbering: "(1)")
$ m_c = 0.0277 M_"J" (r_perp / "AU")^2 (r/r_perp)^3. $ <eq:mass>
This instantaneous relation approximates the transit fit when the acceleration changes little over the baseline. At fixed phase, eccentricity and viewing geometry, the observable constrains $m_c slash a^2$, where $a$ is the orbital semimajor axis. Across $0.1$–$75 M_"J"$, the binned profile likelihood from Gaia and GMOS spans only $-2 Delta ln L <= 2.4$ for the full 90 transits (Full-90) and $<=0.5$ on omitting the eight before 2015.25 (Cut-82). Figure A1 illustrates the range of orbital scales compatible with the short arc.

Independent constraints come from the field around the star. A moving optical blend fitted to the Gaia trajectory would require 0.389% of the white dwarf flux. Gaia pixel windows give $0.051 plus.minus 0.052$% on that track. The 562 nm Gemini ‘Alopeke frames constrain point sources at sampled radii of $0.15″$–$0.90″$. In a 2009 Gemini North GMOS $g$ acquisition exposure, registration to 29 Gaia stars with a cubic distortion solution and differential chromatic refraction places the target $+2.2 plus.minus 6.1$ mas east and $+0.1 plus.minus 6.9$ mas north of its extrapolated linear trajectory. The white dwarf is unsaturated at 5,720 ADU in this unflattened exposure taken through thin cloud. The western sector of the image gives limits at $1.5″$–$10″$. Along the unobstructed sky track traversed by the white dwarf during 2019.0–2020.0 ($2.4″$–$2.6″$ south of its 2009 position), the same exposure shows no source above $g=22.0$ (flux ratio $<0.12$%, $5 sigma$); a very red contaminant near $G approx 20.5$ could still sit near or fainter than $g approx 22$, so the Gaia $G$-band pixel-window fit provides the primary moving-blend bound. Pan-STARRS1 reaches $i>19.2$ at $3″$ and $i>21$ at sampled radii of $5″$–$15″$ outside resolved field sources (Fig. A3). 

In 484 NEOWISE-R exposures over 21 visits, the weighted mean $W 1-W 2=-0.019$ mag is consistent with the pure-helium photospheric colour of $-0.026$ mag. A neighbour at $6.9″$ lies in the beam. We adopt a 0.03 mag systematic floor in addition to the 0.0065 mag visit uncertainty. At 10 Gyr, Sonora Bobcat evolution and Flame Skimmer atmospheres, both at $+0.5$ dex with vertical mixing, give $2 sigma$ and $3 sigma$ upper limits of 23.2 and 28.8 #mj. Solar models give 12.6–20.5 #mj across significance levels and mixing assumptions @marley2021 @mang2026.

Conditional on a bound dark companion, we adopt log-uniform priors on mass (0.3–75 #mj) and period (4–400 yr), isotropic orientations and a Beta(1.12, 3.09) eccentricity distribution truncated at $e<0.85$ @kipping2013. With drifting harmonics, the 2009 GMOS position and the matched 10 Gyr infrared models, the median and 16th–84th percentiles are $0.92 med [0.40,5.25]$ #mj for Full-90 and $2.72 med [0.74,9.57]$ #mj for Cut-82. Removing eight transits shifts the median by a factor of three.

A separate Full-90 calculation isolates the effect of a December step using Gaia and a smooth approximation to the infrared cap (Appendix A). Including the step gives $P=54 med [12,193]$ yr and $m_c=1.31 med [0.43,6.45]$ #mj. The step absorbs curvature that otherwise favours short periods. The remaining mass interval largely reflects the priors and infrared constraint. A short-period solution would also place the companion close to the progenitor. For a 6–10 yr orbit, the present semimajor axis is 2.7–3.8 AU. Adiabatic expansion from a roughly solar-mass progenitor would imply an initial orbit near 1–2 AU, where giant-branch engulfment becomes important @mustill2012.

JWST Cycle 5 GO 9579 includes EGGR 375 in a nearby-white-dwarf imaging survey selected before DR4 @go9579. Advancing the no-step, drifting-harmonic orbits to July 2027 (2027.55) leaves only 34% of the posterior in the western $240 degree$–$315 degree$ sector and 51% in $210 degree$–$345 degree$. Among 12–25 yr orbits, only 6% remain in the narrower sector and 81% lie east of the star (Fig. A1). The MIRI F1500W search should cover the full $360 degree$ field. At an assumed resolved sensitivity of 1 $mu$Jy outside $0.40″$, the Flame Skimmer models reach approximately 2–3.5 #mj at 4–10 Gyr. A second epoch can establish common proper motion for a resolved candidate @mullally2024 @mullally2026. Gaia DR5 can test for further curvature even for a companion below the imaging sensitivity.

WD 1917+386 exhibits an unusual astrometric signal ($Delta chi^2=97.0$) that is compatible with orbital motion, while a source-specific calibration explanation remains competitive ($Delta "BIC"=0.4$ fixed colour, 1.1 free colour, under drifting harmonics and a refocus step). Control samples contain few analogous fitted signatures, with an efficiency-corrected 95% upper limit of 0.22% for target-sized refocus steps among cadence- and quality-matched distant stars, though incomplete recovery and environment differences limit any direct false-positive rate for this star. Scheduled JWST Cycle 5 imaging and the longer Gaia DR5 baseline will test the companion interpretation independently.

#heading(numbering: none)[Acknowledgements and data availability]
AI coding and analysis assistants were used under the author's direction for data retrieval, exploratory modelling, numerical verification and manuscript drafting; the author takes full responsibility for the analysis and conclusions. The Gaia Archive identifies the target as DR4 2052891361294411520. The Gemini archive holds GMOS-N exposure N20090720S0062, and the Pan-STARRS1 cutout is from skycell 2143.065. NEOWISE-R exposures are available through IRSA. The reproduction package comprises the transit table, the 4,387-star distant control and 578-star high-proper-motion tables, FITS cutouts and scripts for all tables and figures. The repository address is #box(link("https://github.com/robertmartin8/WD1917")[https://github.com/robertmartin8/WD1917]).

#heading(numbering: none)[References]
#{
  set text(size: 9.2pt)
  set par(first-line-indent: 0pt, leading: .54em, spacing: .50em)
  bibliography("references.bib", title: none, style: "apj.csl")
}

#pagebreak()
#counter(figure.where(kind: table)).update(0)
#counter(figure.where(kind: image)).update(0)
#set figure(numbering: n => [A#n])
#heading(numbering: none)[Appendix A. Transit fits, orbital predictions and controls]

Each pair of fits shares the same nuisance terms. For two acceleration components, $p=exp[-(Delta chi^2) slash (2 times 1.28^2)]$ at fixed scale. The $F$ test divides half the improvement by the larger model's reduced $chi^2$. Significances are local, two-sided Gaussian equivalents. For the Bayesian information criterion, $Delta "BIC"=2 Delta ln L-2 ln N$, each fit has free jitter @sahlmann2026.

#figure(kind: table, caption: [Improvement on adding acceleration to 90 transits. H denotes four scan-angle harmonics. Split coefficients are independent on either side of the refocus. Each column pair compares a fixed wavenumber with a fitted pseudocolour.], fits-table(
  ([Nuisance terms], [$Delta chi^2$ fixed], [$Delta chi^2$ free], [$Delta "BIC"$ fixed], [$Delta "BIC"$ free]),
  (([Ordinary], [97.0], [98.5], [40.9], [42.0]),
   ([Static H], [52.1], [53.5], [25.8], [27.3]),
   ([Drifting H], [32.1], [32.9], [17.0], [17.8]),
   ([December step], [21.2], [22.7], [6.1], [7.4]),
   ([Split H], [23.8], [25.6], [9.9], [11.6]),
   ([Split H + December step], [11.9], [14.7], [1.3], [4.0]),
   ([Drifting H + December step], [10.3], [11.0], [0.4], [1.1]))
)) <tab:grid>

The preceding field prefers a step ($chi^2=62.4$) to acceleration (75.5), while the following field prefers acceleration (45.8 versus 59.5). Allowing independent December 2018 steps in the two telescopes gives $chi^2=132.8$ (a gain of 3.6 over a common step for two extra parameters), with consistent step vectors of 0.298 mas at $285.7 degree$ (preceding) and 0.261 mas at $296.3 degree$ (following; 2D difference $chi^2=2.19$, $p=0.334$ at $1.28 times$ scaling), and leaves $Delta chi^2=10.4$ for acceleration over drifting harmonics. Across the ensemble posterior predictive draws conditioned on $75<=Delta chi^2_"full"<=125$, an opposing field-of-view split at least as extreme as observed ($-13.1$ versus $+13.7$) occurs in $approx 3.9$% of plain-model draws and $approx 1.1$% of drifting-harmonic draws, with joint early-arc and field-split rates of $approx 1.4$% and $approx 0.3$%, compared with 0.007% for constant acceleration, 0.048% for a common refocus step and 0.13% for independent per-telescope steps. The combined K35 scan-angle amplitude is 0.072 mas on our 90 transits; with the stricter non-single-star selection (698 centroids, 85 transits), it matches the DR4 #raw("spurious_signal") catalogue value of 0.089 mas and gives $Delta chi^2=106.3$ for ordinary acceleration, or 11.1 with drift and a step.

For the GMOS-constrained fits, colour weighting reduces the effective sample sizes from 11,429 and 39,918 to 9,233 and 28,684 for Full-90 and Cut-82. Using solar evolution tracks with metal-rich atmospheres gives $0.94 med [0.40,5.58]$ and $2.84 med [0.75,10.26]$ #mj. At solar composition, mixing at $K_(z z)=10^9$ cm² s⁻¹ gives caps of 16.6 and 20.5 #mj ($2 sigma$ and $3 sigma$). Equilibrium gives 12.6 and 15.7 #mj.

For the step-inclusive comparison and sky-position map we draw 120,000 orbits at fixed $M_"WD"=0.534 M_sun$, fitting the Gaia scans with an infrared penalty $-2 ln L_"IR"=[max(0,(m_c slash M_"J"-12)/5.6)]^2$ set by the metal-rich caps. For drifting H, adding the step shifts the median from 18.6 to 53.6 yr and from 1.01 to 1.31 #mj (effective sample sizes 421 and 3,720). For the cadence and field-of-view predictive diagnostics we run a 64-walker affine-invariant ensemble sampler (1,200 production steps after 800 burn-in). Estimating integrated autocorrelation time $tau$ across the walker ensemble gives $N_"eff"=N_"walkers" N_"steps" slash tau approx 218$ (plain) and $approx 240$ (drifting H), corresponding to only 3.4–3.8 estimated autocorrelation times per walker; these predictive frequencies are therefore approximate diagnostics rather than formally converged tail probabilities. Split-half early-arc estimates differ by at most 1.3 percentage points (12.5% versus 11.2% plain; 2.5% versus 3.1% drifting H), and 2027.55 western fractions remain consistent (35.4% in $240 degree$–$315 degree$, 53.5% in $210 degree$–$345 degree$ for drifting H).

#plate("photocentre_orbits.svg", [Left and centre show circular fits to the stellar photocentre at two fixed periods. Solid arcs span DR4, dashed arcs end at 2027.55 (open circles). Right shows the companion relative to the star for the drifting-H posterior without a step. Darker bins contain more probability (square-root stretch). Dashed rays bound the western sector. The field spans $plus.minus 1.2″$. Sector fractions include all separations. East is left in all panels.]) <fig:orbits>

All control samples require at least 40 transits, including six or more after refocus, and at least 20 early transits for the distant and high-proper-motion sets. Quiet white dwarfs also satisfy the quality cuts ($"RUWE"<1.25$, $chi^2_("red",7)<1.8$). The distant sample combines 2,237 high-latitude stars ($abs(b)>20 degree$; 0/1,760 quality-matched pass $Delta chi^2>=40$ with $>=90$% late and $Delta chi^2_"early"<=10$) with 2,150 target-latitude stars ($8 degree<=abs(b)<=16 degree$; 1/1,645 passes at 60 and 2/1,645 at 40). The sole target-latitude quality-matched hit above 60, DR4 406172140902767616 ($b=-11.4 degree$, $N=84$, $chi^2_("red",7)=1.24$ versus 1.53 for WD 1917+386), provides a direct comparison: it gives $Delta chi^2=102.5$ (versus 97.0), $Delta chi^2_"early"=4.1$ (versus 4.8), a best step at 2019.23 fitting within 2.3 of $chi^2_7=95.2$ (versus 2019.11 within 1.5 of 127.0), a December 2018 step at 114.7 ($+19.5$ worse than $chi^2_7$, versus $+9.4$), acceleration preference in both fields ($+1.4$ and $+21.3$), and $Delta chi^2=17.6$ after drifting harmonics and a step (versus 10.3). Cadence-matched injection recovery adds a 0.277 mas step at 2018.921 with uniform random position angle to 250 clean controls with $N>=80$ ($Delta chi^2<30$, $chi^2_("red",7)<1.8$) and reapplies all detection and quality cuts after injection.

#plate("cadence_control.svg", [Left, full- and early-arc acceleration improvements for distant stars with $Delta chi^2_"full">=20$. Dashed lines bound the late-signal region below and to the right. The target (star) lies inside it. Right, early-arc results for 13,453 constant-acceleration draws selected by full-arc strength. The dashed line marks 4.82. Simulations use the observed scans and independent Gaussian noise at 1.28 times the transit errors.]) <fig:diagnostics>

#plate("western_imaging.png", [Archival $32″$ fields after subtraction of the azimuthal profile, north up and east left. Dashed rays bound the western sector, dotted circles the $3″$ field-source masks. Below are injection-corrected $5 sigma$ point-source limits ($sigma=1.4826$ MAD) at sampled radii with western residuals below threshold. The blackbody loci at 3000 and 2500 K assume radii of 0.0090 and 0.0056 $R_sun$ at 11.88 pc.]) <fig:imaging>
