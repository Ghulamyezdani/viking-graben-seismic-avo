# Amplitude-Preserving Seismic Processing and AVO Analysis, North Viking Graben

*Md Ghulam Yezdani, BS-MS Exploration Geophysics, IIT Kharagpur. December 2026*

**Summary.** I processed a real 2D marine seismic line from raw shot records to a time-migrated section. I then ran eight versions of the processing to see how far the amplitude-versus-offset (AVO) result depends on processing choices. I tuned the processing at one well and tested it once at a second well.

- Removing multiples was the step that mattered most. It raised the match with Well A from 0.14 to 0.41 in correlation, and the blind match at Well B from 0.29 to 0.44. With deconvolution as well, the blind match reached 0.49.
- Along a 12 km reflector near the Base Cretaceous, Radon demultiple alone caused 87 % of the variation in AVO gradient between workflows. All eight workflows agreed on the direction of the AVO trend at 61 % of locations.
- The AVO gradient itself was **not** confirmed by the wells. Its correlation with the well prediction at Well B was close to zero. I therefore do not use these AVO results to claim hydrocarbons.

# Chapter 1: Project introduction

## What is the project?

A seismic survey sends sound into the ground and records the echoes. The echo from a rock boundary changes in strength as the distance between source and receiver grows. This change is called **amplitude variation with offset (AVO)**. It depends on the rocks and fluids on both sides of the boundary, so companies use it to look for oil and gas.

I took the raw recordings of one real survey line in the North Sea and processed them myself. I then asked a simple question: **if a careful geophysicist makes slightly different processing choices, does the AVO answer stay the same?**

## What problem am I trying to solve?

Marine data contain **multiples**. These are echoes that bounce more than once, usually between the sea surface and the seabed. They arrive on top of the real echoes from deep rocks. Multiples change the apparent AVO, and the processing used to remove them can change it too. An AVO anomaly may come from the processing and not from the rock.

## Why did I choose it?

I had worked with field seismic, gravity, magnetics and machine learning, but not with reflection seismic processing. I wanted a project that starts from raw records, uses real wells to check the answer, and makes me explain uncertainty.

## Industry relevance

Processing companies must show that their work preserves amplitudes. Interpreters must decide whether an anomaly is worth drilling. This project connects the two jobs.

## Objectives

1. Process the line from raw shots to a migrated image while protecting amplitudes.
2. Change three processing choices one at a time, giving eight workflows.
3. Predict the seismic response from well logs, tune at Well A and test blind at Well B.
4. Map where the AVO result is stable and where it depends on processing.
5. Interpret the main structure.

## Main limitations

It is one 2D line with two wells. Well B has missing logs at important depths. The AVO gradient was not validated. Chapter 9 gives the full list.

# Chapter 2: Theoretical background

## 2.1 Seismic reflection

**Simple definition.** An echo from a boundary between two rocks.

**Physical principle.** A wave is partly reflected where acoustic impedance changes. Impedance is velocity multiplied by density.

$$R_0=\frac{\rho_2V_2-\rho_1V_1}{\rho_2V_2+\rho_1V_1}$$

**Example.** If impedance rises from 6.0 to 6.6 (in 10⁶ kg/m²s), R = 0.6/12.6 = 0.048. About 5 % of the wave amplitude is reflected.

**Why it matters here.** Everything I measure is a small reflection of this kind, so a small processing error matters.

## 2.2 Shot gather, CMP gather and fold

A **shot gather** is all the traces from one shot. A **common-midpoint (CMP) gather** collects traces from many shots that share the same midpoint. The number of traces is the **fold**.

$$\mathrm{fold}=\frac{N_{\mathrm{channels}}\times\Delta g}{2\,\Delta s}=\frac{120\times25}{2\times25}=60$$

**Why it matters.** A CMP gather shows the same point in the ground at many offsets, which is exactly what AVO needs.

## 2.3 Normal moveout (NMO) and velocity analysis

**Simple definition.** Far traces record an echo later than near traces. NMO correction removes this delay.

$$t(x)=\sqrt{t_0^2+\frac{x^2}{V^2}}$$

**Example.** For t₀ = 2.0 s, V = 2,150 m/s and x = 2,000 m, t = 2.206 s, so the delay is 206 ms.

**Velocity analysis** tries many velocities and measures how well the gather lines up. The measure is **semblance**, which is 1 for perfect alignment and near 0 for noise.

$$S=\frac{\sum_t\left(\sum_i a_i\right)^2}{N\sum_t\sum_i a_i^2}$$

**Why it matters.** If V is slightly wrong, the echo is not flat, and the amplitude read at a fixed time is wrong at far offsets. This damages the gradient.

## 2.4 Multiples

**Simple definition.** Echoes with extra bounces. In 375 m of water, one extra bounce adds about 2 × 375 / 1,480 = 0.51 s.

**Key property.** A multiple spends more time in shallow, slow layers. At the same arrival time it has a lower velocity than a primary, so after NMO it still curves downwards while the primary is flat.

## 2.5 Parabolic Radon transform

**Simple definition.** A way of sorting energy in a gather by its curvature.

After NMO, an event with residual moveout q follows a parabola:

$$t(x)=\tau+q\left(\frac{x}{x_{\max}}\right)^2$$

I describe each gather as a sum of parabolas. Curved ones (q above a **cut**) are multiples. I model them and subtract them. For each frequency the model m is found by damped least squares:

$$\mathbf{m}=\left(\mathbf{L}^{H}\mathbf{L}+\varepsilon\mathbf{I}\right)^{-1}\mathbf{L}^{H}\mathbf{d}$$

**Example.** At t₀ = 2.0 s a primary with V = 2,150 m/s is flat. A multiple with V = 1,800 m/s is still about 190 ms late at 3,237 m, far beyond my 60 ms cut.

**Weakness.** At near offsets, flat and curved events look alike, so some primary energy can be removed. My synthetic test measured this (Section 5.7).

## 2.6 Deconvolution

**Simple definition.** A filter that shortens the pulse and removes short echoes that repeat regularly.

**Predictive deconvolution** predicts the part of a trace that can be guessed from earlier samples, then removes it. The prediction filter f solves the normal equations, where r is the autocorrelation and α is the gap:

$$\sum_{j}f_j\,r_{i-j}=r_{i+\alpha}$$

**Example.** A 60 ms ringing with alternating sign disappears because each repeat can be predicted from the one before.

## 2.7 Geometrical spreading

A wave gets weaker as it spreads. In a layered earth, amplitude falls roughly as 1/(t V²), so I multiply by tV²/V₀². Without this, deep and far echoes would look too weak.

## 2.8 AVO: the Zoeppritz and Shuey equations

The exact strength of a reflection at angle θ is given by the **Zoeppritz equations**. They need P velocity, S velocity and density on both sides. For moderate angles they simplify to:

$$R(\theta)\approx A+B\sin^2\theta$$

**A, the intercept,** is the reflection at zero angle. **B, the gradient,** says how it changes with angle. B is sensitive to S velocity and therefore to fluid, because gas lowers P velocity but hardly changes S velocity.

**Example.** With A = 0.08 and B = −0.12, the reflection at 30° is 0.08 − 0.12 × 0.25 = 0.05. It weakens with angle.

**Offset to angle.** I use

$$\sin\theta=\frac{V_{\mathrm{int}}}{V_{\mathrm{rms}}}\,\frac{x}{\sqrt{x^2+V_{\mathrm{rms}}^2t_0^2}}$$

## 2.9 Well tie and synthetic seismogram

Well logs measure velocity and density in the borehole. I use them to calculate the reflections that the rocks should produce, then combine these with a seismic pulse. The result is a **synthetic**. Comparing it with the real data is a **well tie**, and it tells me whether my processing kept the true signal.

## 2.10 Migration

**Simple definition.** Moving echoes to their correct positions.

A point in the ground gives a curved echo called a **diffraction**. **Kirchhoff migration** adds up data along that curve and puts the energy at the point. For half-offset h and distance u from the output point:

$$t=\sqrt{\frac{t_0^2}{4}+\frac{(u-h)^2}{V^2}}+\sqrt{\frac{t_0^2}{4}+\frac{(u+h)^2}{V^2}}$$

**Why it matters.** Faults and steep layers become sharp only after migration.

## 2.11 Resolution

The thinnest bed that can be separated is about a quarter of a wavelength: V/(4f). For V = 2,900 m/s and f = 30 Hz this is 24 m. The 15 m gas zone at the top of the Well A reservoir is thinner than this.

## 2.12 Factorial experiment

**Simple definition.** Test every combination of several on/off choices. With three choices there are 2³ = 8 runs. Comparing averages shows the effect of each choice and whether choices interact. It is more informative than changing settings at random.

# Chapter 3: Dataset explanation

## Source

The data are **Mobil AVO Viking Graben Line 12**. Mobil released them for a 1994 Society of Exploration Geophysicists (SEG) workshop on seismic inversion [1]. I downloaded them from the SEG open-data storage. The terms repeated on the Zenodo copy say the workshop data are in the public domain [2].

## Geological setting

The North Viking Graben is part of the North Sea rift. In the Jurassic, the crust stretched and broke into tilted blocks. Later, Cretaceous and younger sediments covered them. The boundary between the two is a major **unconformity**, meaning a surface where older layers were eroded before younger ones were laid down. The main reservoirs are Jurassic sandstones below it.

## Parameters

I read all values below from the file headers, unless a source is given.

| Parameter | Value | Meaning |
|---|---|---|
| Shots | 1,001 (field records 3 to 1003) | Air-gun firings |
| Channels | 120 per shot | Receivers in the streamer |
| Traces | 120,120 | 1,001 × 120 |
| Shot and channel spacing | 25 m and 25 m | Sampling along the line |
| Offsets | 262 to 3,237 m | Nearest and farthest receiver |
| Sampling | 4 ms, 1,500 samples | 6 s record; frequencies up to 125 Hz |
| CMPs | 2,142, spaced 12.5 m | About 26.8 km of midpoints |
| Fold | 60 | Traces per midpoint |
| Source and receiver depth | 6 m and 10 m | Control the "ghost" echoes from the sea surface |
| Format | SEG-Y, IBM 4-byte numbers | Needs conversion |

## Wells

The download contains wells named 4 and 5, but papers use the names A and B. I matched them by velocity. Well 4 has the velocity profile that a published figure shows for Well A at CMP 808, and well 5 matches Well B at CMP 1572. When I compared the Well A synthetic with data every 20 CMPs, the best match was also at CMP 808.

![fig08_well_logs](../07_Figures_and_Visualisations/fig08_well_logs.png)

*Figure 1. Well logs around the reservoir. Depth increases downwards. At Well A, gamma ray rises sharply at about 1,965 m (a shale) and density falls at 1,985 m, where gas and then oil appear. At Well B, P velocity and S velocity are missing from about 2,675 to 3,185 m, and density is missing above 2,749 m.*

**What cannot be concluded.** The logs describe a few centimetres around the borehole. The seismic wave averages over tens of metres.

## Data quality

- There are no invalid values and no dead traces.
- Eleven shot positions are missing, which leaves small gaps in some gathers.
- Shot strength varies by about 5 % and channel sensitivity by about 9 % (standard deviation around the local trend).
- Useful signal lies between about 7 and 75 Hz.
- Multiples are very strong. Below 2 s they dominate the near offsets.

![fig02_raw_data](../07_Figures_and_Visualisations/fig02_raw_data.png)

*Figure 2. Left: one raw shot record. Right: the nearest channel for all shots. The vertical axis is two-way time and grey shades show amplitude after a simple gain. The strong slanting energy on the left is the direct and refracted wave. The many nearly parallel curved events below it are mostly multiples. On the right, an event deepening from left to right can be seen between 2 and 3 s, partly hidden by flat multiples.*

# Chapter 4: Project planning

**Initial idea.** I first considered land processing, impedance inversion and fault mapping. Land lines had no wells to check the result. Inversion of already stacked data would skip the processing I wanted to learn. Fault mapping has no independent check.

**Why this approach.** This line has raw shots, two wells and a manageable size of 750 MB.

**What others have done.** Lumley and co-authors at Stanford balanced amplitudes, suppressed multiples and studied AVO on this line [3]. Madiba and McMechan inverted it for impedance [4]. Macedo compared wavelet methods for its well ties [5]. I do not claim to be the first to process it. My contribution is the controlled comparison of eight workflows, with one well kept for a blind test.

**How the work was done.** I used an AI assistant (Claude) to write and run the code and to draft this report. The scientific choices are explained here so that each can be checked and defended.

**Expected result.** I expected multiple removal to matter most. I also hoped the gradient would match at the wells. The first was confirmed and the second was not.

![fig01_workflow](../07_Figures_and_Visualisations/fig01_workflow.png)

*Figure 3. The full workflow. Blue boxes are the same in every run. Orange boxes are the three choices switched on or off.*

| Workflow | Balancing | Deconvolution | Radon |
|---|---|---|---|
| 1 | No | No | No |
| 2 | Yes | No | No |
| 3 | No | Yes | No |
| 4 | Yes | Yes | No |
| 5 | No | No | Yes |
| 6 | Yes | No | Yes |
| 7 | No | Yes | Yes |
| 8 | Yes | Yes | Yes |

# Chapter 5: Complete methodology

## 5.1 Reading and checking the data

- **What and why.** I converted IBM numbers to normal floating point, read the headers and checked every trace, because processing hides problems instead of fixing them.
- **How.** `vg_io.py` reads the file directly. The file size matches 120,120 traces of 1,500 samples exactly.
- **Alternative.** Libraries such as segyio do the same. I used it for writing the final SEG-Y files.
- **Limitation.** The text header is an empty template, so acquisition details come only from the trace headers.

## 5.2 Band-pass and signature correction

- **What.** I kept 7 to 75 Hz with smooth edges, and used the supplied far-field signature to make the pulse symmetrical (**zero phase**).
- **Why.** A zero-phase pulse peaks at the reflector time, so amplitudes are easier to pick and tie.
- **How.** The filter changes only the phase. It uses the source signature and the receiver ghost for 10 m depth.
- **Alternative.** Full signature deconvolution also flattens the spectrum, but it raises noise near the ghost notches.
- **Limitation.** The correction assumes vertical travel. The remaining phase was estimated at Well A.

![fig03_spectrum_signature](../07_Figures_and_Visualisations/fig03_spectrum_signature.png)

*Figure 4. Left: average amplitude spectrum. The horizontal axis is frequency and the vertical axis is strength in decibels. Deconvolution (green) lifts the 20–60 Hz range. Right: the supplied source signature (blue) and its zero-phase version (orange), which is symmetrical around time zero except for a small bubble near 110 ms.*

## 5.3 Spreading correction

- **What and why.** I multiplied by tV² to undo the loss from wavefront spreading. After NMO, I corrected the velocity term so that it follows zero-offset time.
- **Alternative.** Automatic gain control makes pretty sections but destroys AVO, so I did not use it.
- **Limitation.** I did not correct for absorption (Q). The supplied Q tables are about 90 to 200, so far offsets lose slightly more high frequency than near ones.

## 5.4 Choice 1: shot and channel balancing

- **What.** I estimated a strength factor for each shot and each channel and removed only the parts that depart from a smooth trend.
- **Why.** A weak channel is an instrument effect. A smooth change along the line may be geology, and a smooth change with offset may be AVO. I left both untouched.
- **Alternative.** Full surface-consistent scaling corrects more, but could remove real AVO.

![fig04_balancing](../07_Figures_and_Visualisations/fig04_balancing.png)

*Figure 5. Left: shot-strength anomalies along the line. Right: channel anomalies by offset. The vertical axes are in percent. Some channels are 15 to 25 % weak.*

## 5.5 Choice 2: predictive deconvolution

- **What.** A 32 ms gap and a 240 ms filter, with 1 % added white noise for stability.
- **Why.** It shortens the pulse and removes short ringing, such as the bubble.
- **How.** One filter is designed for each shot from all its traces. Because every offset gets the same filter, relative amplitudes with offset are kept.
- **Limitation.** It cannot remove the 0.5 s water-layer multiples, which are longer than the filter. Radon does that.

## 5.6 Velocity analysis

- **What.** I picked velocities automatically every 20 CMPs (250 m), then smoothed them.
- **How.** The picks follow the path of highest semblance, within −3 % to +14 % of the velocities implied by the wells. I repeated the picking after removing multiples.
- **Problem and fix.** In my first attempt the path was too stiff and picked velocities between primaries and multiples, so primaries curved upwards. I relaxed the smoothness and raised the lower limit. The events became flat.
- **Alternative.** Manual picking on every gather is standard. Automatic picking is repeatable, but needs the wells as a guide.

![fig06_velocity](../07_Figures_and_Visualisations/fig06_velocity.png)

*Figure 6. Left and centre: semblance near the wells. Dark blue means good alignment. The orange line is my pick and the white dashed line is the velocity from the well. Right: the velocity model, with contours in m/s. Velocity increases with time, and the contours deepen to the right as the basin deepens.*

## 5.7 Choice 3: Radon demultiple

- **What.** I removed energy with more than 60 ms of curvature at the farthest offset.
- **Alternatives.** F-k filtering is weaker at near offsets. Surface-related multiple elimination (SRME) needs no velocity, but needs near-offset reconstruction and careful subtraction. Radon suits this line because primaries and multiples have clearly different velocities.
- **Choosing the cut.** I tested cuts at Well A only.

| Radon cut | none | 40 ms | 60 ms | 80 ms | 100 ms | 130 ms |
|---|---|---|---|---|---|---|
| Correlation at Well A | 0.12 | 0.44 | 0.41 | 0.37 | 0.35 | 0.33 |
| Gradient lost on a synthetic primary | 0 % | 28 % | 18 % | 10 % | 6 % | 1 % |

A smaller cut removes more multiples but also damages the true gradient. I chose 60 ms as a compromise. This is my judgement, and another geophysicist could reasonably choose 80 ms.

![fig05_synthetic_radon](../07_Figures_and_Visualisations/fig05_synthetic_radon.png)

*Figure 7. SYNTHETIC data, used only to test the code. Left: true amplitude (dashed), amplitude contaminated by a multiple (orange) and after Radon (blue). Radon repairs the far offsets well, but leaves near offsets about 20 to 30 % low. Right: the percentage of the true gradient that Radon removes from a clean primary.*

![fig07_radon_gathers](../07_Figures_and_Visualisations/fig07_radon_gathers.png)

*Figure 8. Gathers at the wells after deconvolution, before Radon, after Radon, and the energy removed. The horizontal axis is offset. Flat events are primaries and downward curves are multiples. At Well A almost nothing flat is visible before Radon. The blank strip at Well B comes from missing shots.*

## 5.8 AVO fitting

- **What.** I averaged five neighbouring CMPs and fitted R = A + B sin²θ at every time sample.
- **How.** I used only angles from 5° to 30°. The simple equation fails at larger angles, and refracted noise dominates the far offsets.
- **Alternative.** The three-term equation needs angles beyond 40°, which are too noisy here.

## 5.9 Well synthetics and the blind test

1. I averaged the logs to 1 ms steps with the Backus method, which respects wave physics in thin layers.
2. I calculated exact Zoeppritz reflections for every offset.
3. At Well A, I estimated the pulse shape from the data, then fitted one phase, one time shift and one scale.
4. I **froze** the pulse, phase and scale and applied them at Well B. I allowed only a time shift within ±20 ms, because each well has its own time-depth table.
5. I compared the result with correlations at deliberately wrong time shifts of 60 to 140 ms, to see what chance can produce.

**Filling gaps at Well B.** No density log exists above 2,749 m, so I used Gardner's relation (density from velocity), fitted at Well A. Short gaps in S velocity were filled with a straight-line fit to P velocity at Well B. I did not test below 2.48 s, because P velocity is missing there.

## 5.10 Kirchhoff migration

- **What.** I migrated each of the 60 offset groups separately, allowing dips up to 35°.
- **How.** The weights are chosen so that a flat reflector keeps the same amplitude at every offset. In a synthetic test the variation with offset was below 2 %.
- **Alternatives.** Depth migration handles strong sideways velocity changes better, but needs a depth velocity model.
- **Decision.** Unmigrated gathers tied Well A better (0.43 against 0.31), so I used them for the main AVO comparison. I used the migrated data for structure and as a check.

## 5.11 Stability analysis

I tracked the strong, continuous reflector just above the unconformity from CMP 951 to 1921. My first automatic pick followed the weaker unconformity trough and jumped to other events, so I changed to the clearer reflector and guided it with control points. I then measured A and B on it in all eight workflows.

The workflow for one run, in short form:

```
read shots -> band-pass, zero-phase, spreading gain
if balancing:     multiply by shot and channel factors
if deconvolution: apply one prediction filter per shot
sort to CMP -> NMO with the same velocity model
if Radon:         model curved events, subtract them
fit A and B -> compare with wells -> measure along the reflector
```

# Chapter 6: Code and implementation

| File | What it does |
|---|---|
| `download_data.py` | Downloads the original files and checks them against saved checksums |
| `vg_io.py` | Reads SEG-Y, headers and well files |
| `processing.py` | Filters, deconvolution, balancing, NMO, semblance, Radon, migration |
| `pipeline.py` | Joins the steps and defines the eight workflows |
| `velocity.py` | Guided velocity picking |
| `wells.py` | Zoeppritz equations, synthetics and well ties |
| `tune_well_a.py` | Tests Radon cuts at Well A |
| `run_workflows.py` | Runs the workflows on the full line and fits AVO |
| `validate_wells.py` | Tie at Well A and blind test at Well B |
| `stability.py` | Tracks the reflector and measures the effect of each choice |
| `figures.py` | Draws every figure |
| `test_synthetic.py` | Checks the code against known answers |

**Libraries.** NumPy (arrays), SciPy (filters and linear algebra), Numba (fast loops), segyio (SEG-Y output), Matplotlib (figures).

**Important functions.** `predictive_decon`, `nmo`, `semblance`, `RadonDemultiple` and `kirchhoff_offset` in `processing.py`; `rpp` (exact reflection coefficient) and `tie` in `wells.py`; `avo_fit` in `run_workflows.py`.

**To reproduce.** Follow `README.md`, which lists the commands in order. The run needs about 12 GB of free disk space and 8 GB of memory.

| Problem | Likely cause and fix |
|---|---|
| File not found: `seismic.segy` | Run `download_data.py` first |
| Out of memory | Run one workflow at a time |
| First run is slow | Numba compiles the loops once; later runs are faster |
| Different numbers after a change | Delete the `work` folder so that old intermediate files are not reused |

# Chapter 7: Results and interpretation

## 7.1 Well validation

![fig10_blind_validation](../07_Figures_and_Visualisations/fig10_blind_validation.png)

*Figure 9. Correlation between real gathers and log-based synthetics for each workflow. Longer bars are better. The black mark is the 95th percentile obtained at deliberately wrong time shifts. Well A was used for tuning and Well B was the blind test.*

| Workflow | Well A | Well B (blind) | Gradient only, Well B |
|---|---|---|---|
| 1: none | 0.14 | 0.29 | 0.10 |
| 3: deconvolution | 0.12 | 0.35 | 0.02 |
| 5: Radon | 0.41 | 0.44 | −0.04 |
| 7: deconvolution + Radon | 0.41 | 0.49 | −0.05 |
| 8: all three | 0.43 | 0.49 | 0.00 |

- **Observed.** Radon gives the largest improvement at both wells. Deconvolution helps at Well B but not at Well A. Balancing changes little.
- **Observed.** The ranking found at Well A held at Well B, which is what the blind test was designed to check.
- **Observed.** The gradient does not match at Well B in any unmigrated workflow. On migrated data it rises to 0.26, which is still weak.
- **What cannot be concluded.** A correlation of 0.49 is a moderate tie. It shows that the processed data contain the right reflections. It does not show that small amplitude differences are correct. The amplitude scale also did not transfer: Well B data are about 2.4 times stronger, relative to the synthetic, than Well A.

![fig09_well_ties](../07_Figures_and_Visualisations/fig09_well_ties.png)

*Figure 10. Gathers from workflow 1, workflow 8 and the synthetic, limited to 5–30°. The right-hand panels compare average traces. At Well A, multiples cover everything in workflow 1, while workflow 8 shows flat events near 1.68, 1.84, 1.89, 2.00 and 2.10 s. At Well B, strong events at 1.80 and 2.41 s are matched. The strong synthetic event at 1.9 s at Well B is not seen in the data. It lies between gaps in the S-velocity log, so filled values may have caused it.*

## 7.2 Stacked sections

![fig11_stacks](../07_Figures_and_Visualisations/fig11_stacks.png)

*Figure 11. Stacks of the 5–30° range along the whole line for workflows 1 and 8. The horizontal axis is CMP number (12.5 m each) and the vertical axis is two-way time. After processing, flat background energy above the deep reflector is reduced and the events are sharper. Stacking alone already weakens many multiples, so the change is less dramatic than on the gathers.*

## 7.3 Effect of each processing choice

![fig14_factorial](../07_Figures_and_Visualisations/fig14_factorial.png)

*Figure 12. Share of the variation between the eight workflows explained by each choice, measured along the near-Base Cretaceous reflector.*

Radon explains 84 % of the variation in intercept and 87 % in gradient. Deconvolution explains 7 to 8 %, and balancing about 2 %.

![fig13_avo_along_horizon](../07_Figures_and_Visualisations/fig13_avo_along_horizon.png)

*Figure 13. Intercept and gradient along the reflector. Each colour is the average of four workflows, and the shaded band is their range. The bands are narrow, so workflows within a group agree. The two groups differ clearly in places, such as CMP 1040–1130 and 1780–1850.*

Without Radon, the median ratio B/A is about −1.9 to −2.1. With Radon it is −0.2 to −0.5. Multiples add extra energy at near offsets, which makes amplitude appear to fall quickly with angle. Removing them reduces this effect. Part of the change is also Radon damage: the synthetic test showed an 18 % loss of true gradient at this cut. I cannot separate the two exactly on real data.

A 2 % change in velocity moved the median B/A from −0.27 to −0.46 (slower) or −0.75 (faster). This is a large change for a small error, and it is one reason to treat the gradient with care.

## 7.4 AVO stability map

![fig15_stability_map](../07_Figures_and_Visualisations/fig15_stability_map.png)

*Figure 14. Colours show how many of the eight workflows give an amplitude that grows with angle, drawn only where reflections are strong. Dark blue (0) and dark orange (8) mean full agreement. Pale colours mean that the answer depends on processing. The black line is the tracked reflector.*

Along the tracked reflector (971 locations, 12.1 km):

- All eight workflows agree on the direction of the trend at **61 %** of locations. At 49 % amplitude falls with angle, and at 12 % it grows.
- At the other 39 %, the direction depends on processing.
- Within the four Radon workflows, agreement rises to 87 %.

**Interpretation.** Places where all workflows agree are *robust to these three choices*. They are not automatically correct, because all eight share the same velocities, spreading correction and geometry.

## 7.5 Structural interpretation

![fig12_migration_interpretation](../07_Figures_and_Visualisations/fig12_migration_interpretation.png)

*Figure 15. Migrated section without and with my interpretation. Green is the tracked reflector. Dashed orange lines are possible faults, marked where reflections stop or shift.*

- **Observation.** A strong double reflector deepens from about 2.1 s near Well A to about 2.75 s at the right end. Below it, layers dip more steeply to the right and are cut off upwards.
- **Interpretation.** This is an angular unconformity near the Base Cretaceous, above tilted older rocks. It fits the known rift history.
- **Observation.** On the left, a strong pair of reflectors at 2.3 to 2.4 s ends sharply near CMP 440. Other breaks occur near CMP 960, 1090 and 1735.
- **Interpretation.** These are possible faults. The one near CMP 440 is the clearest.
- **What cannot be concluded.** One 2D line cannot give the true direction or dip of a fault. I did not have another line to check them.

At Well A the logs show gas from about 1,985 m, at about 1.98 s. The reflector there is weak and broken, close to the top of the structure. I do not claim a direct hydrocarbon indicator from the seismic data.

# Chapter 8: Alternative methods and critical evaluation

| Decision | Alternative | Advantage of the alternative | Why I did not use it |
|---|---|---|---|
| Dataset | Stratton 3D (Texas) | 3D and many wells | Several times larger; land noise adds a separate problem |
| Dataset | Poland Line 001 | Good land practice | No wells listed |
| Demultiple | SRME | Does not need velocity separation | Needs near-offset reconstruction; good next step |
| Demultiple | High-resolution Radon | Less damage to near offsets | More parameters; good next step |
| Velocity | Manual or tomographic | Follows geology in more detail | Automatic picks are repeatable for all runs |
| Imaging | Prestack depth migration | Better near faults | Needs a depth model |
| AVO | Three-term or elastic inversion | Uses more physics | The simple gradient was not yet validated |
| Validation | More wells | Real statistics | Only two wells have the full logs |

**With more time or data,** I would add high-resolution Radon and SRME as further workflows, correct small residual moveout before AVO, correct for Q, and use the third well, for which only a time-depth and Q table is supplied.

# Chapter 9: Final conclusions

**Completed.** I took 120,120 raw traces to a prestack time-migrated section, ran eight controlled workflows, tied two wells and mapped AVO stability.

**Main findings.**

1. Multiple removal was the most important choice for the well tie and for AVO.
2. The improvement found at Well A also appeared at Well B, which was not used for tuning.
3. All eight workflows agreed on the AVO direction at 61 % of the reflector.
4. The gradient was not validated by the wells, so it should not be used here to predict fluids.

**What I learned.** A section can look good while its gradient is unreliable. A blind test is more useful than another tuning round.

**Limitations.**

- One 2D line, so energy from the side cannot be handled.
- Two wells, and one has filled density and S-velocity values. The test window at Well B relies on Gardner density.
- Moderate well ties, with an amplitude scale that did not transfer.
- Radon removes part of the true near-offset signal.
- No correction for absorption, anisotropy or angle-dependent ghosts.
- Unmigrated gathers were used for the main AVO comparison, although layers dip in places.
- Only three choices were tested. Different velocity methods or Radon designs could change the numbers.

**Practical value.** Before using an AVO anomaly in a drilling decision, a team can repeat this check: run a few reasonable workflows and trust only what survives.

# Chapter 10: References

1. Keys, R. G. and Foster, D. J. (eds), 1998. *Comparison of Seismic Inversion Methods on a Single Real Data Set.* SEG Open File Publications No. 4. doi:10.1190/1.9781560802082. (Cited as the data source; I did not have access to the full book.)
2. Mobil AVO Viking Graben Line 12, data record. Zenodo. https://zenodo.org/records/23481108
3. Lumley, D., Nichols, D., Ecker, C., Rekdal, T. and Berlioux, A. *Amplitude-preserved processing and analysis of the Mobil AVO data set.* Stanford Exploration Project, report SEP-84. https://sepwww.stanford.edu/data/media/public/docs/sep84/david1/paper_html/index.html
4. Madiba, G. B. and McMechan, G. A., 2003. Processing, inversion, and interpretation of a 2D seismic data set from the North Viking Graben, North Sea. *Geophysics*, 68(3), 837–848. doi:10.1190/1.1581036. (Abstract only.)
5. Macedo, I., 2015. Master's dissertation on seismic wavelet estimation and well ties. Federal University of Pará. https://repositorio.ufpa.br/server/api/core/bitstreams/28c0654d-940e-420a-9515-83af91dacf63/content
6. SEG Wiki. *Processing sequence for AVO analysis.* https://wiki.seg.org/wiki/Processing_sequence_for_AVO_analysis
7. SEG Wiki. *Open data.* https://wiki.seg.org/wiki/Open_data
8. *Velocity model estimation* page scan supplied with the dataset (`Mobil_migration_well_logs.pdf`), used to match well names.
9. Software: NumPy, SciPy, Numba, Matplotlib, segyio (open source).

The standard equations in Chapter 2 (moveout, Zoeppritz, two-term AVO, Gardner, Backus, Radon and Kirchhoff) are textbook methods. I wrote my own code for them and tested it on synthetic data.
