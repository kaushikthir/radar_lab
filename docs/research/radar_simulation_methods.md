# Radar simulation: methods, fidelity, validation, tools, workflow

Research note, 2026-12-08. Scope: what the field does, so a W-band (76–77 GHz) FMCW rotating maritime radar simulator can be judged against it. Primary sources are linked inline. "Unverified" means the claim could not be checked against the owning source. "Secondary" means only a summary or excerpt was reachable.

---

## Key takeaways

- **The taxonomy most papers use** has three levels: ideal (ground truth), phenomenological/statistical, and physical (ray tracing or EM). Data-driven models form a fourth branch. Models are also classified by input/output level: object list, detections, or raw signal ([Magosi et al. 2022](https://doi.org/10.3390/s22155693); [Schlager et al. 2020](https://doi.org/10.4271/12-03-03-0018)). There is no accepted quantitative fidelity scale. ASAM only started a project in 2026 to define OSI fidelity levels per use case, and named raw radar waveform data as a current gap ([ASAM workshop](https://www.asam.net/conferences-events/detail/proposal-workshop-asam-osi-for-high-fidelity-sensor-simulation/)).
- **Commercial "physics-based" radar simulation is SBR on GPU.** GO ray bouncing is combined with PO currents, plus PTD/UTD/creeping-wave corrections (Ansys HFSS SBR+, Ansys RTR) or PO+MEC+GO/UTD (Remcom WaveFarer). Ansys reports about 12 ms per frame on GPU against more than 10 h for CPU SBR+ on one automotive scene ([NVIDIA GTC 2020 slides](https://developer.download.nvidia.com/video/gputechconf/gtc/2020/presentations/s21966-ultra-fast-radar-simulation-for-radar-system-design-and-automotive-applications.pdf)). Full-wave methods (MoM/MLFMM/FDTD/FEM) are used for antennas, radomes and canonical references, not whole scenes.
- **The closest published analogue to this simulator is RadaRays** ([Mock et al. 2023/2025](https://arxiv.org/abs/2310.03505)). It ray-traces a rotating Navtech FMCW radar on Embree or OptiX, with a Gazebo plugin, fitted BRDF materials, and validation against real polar images using SSIM and mutual information. Two other models of Navtech-class radars from real data are learned: [Weston et al. 2020](https://arxiv.org/abs/2011.14389) (CTS350-X) and [Radar Fields, Borts et al. 2024](https://arxiv.org/abs/2405.04662) (CIR-DEV).
- **Measured-PSF convolution is an established shortcut.** It reproduces the radar's response without modelling its internal signal processing. [RadSimReal (Bialer & Haitman, CVPR 2024)](https://openaccess.thecvf.com/content/CVPR2024/html/Bialer_RadSimReal_Bridging_the_Gap_Between_Synthetic_and_Real_Data_in_CVPR_2024_paper.html) measures the PSF on a corner reflector, and detectors trained on its output performed comparably to detectors trained on real data. ASVSim does the same for marine radar, but without sea clutter ([Lesy et al. 2025](https://arxiv.org/abs/2506.22174)).
- **Sea clutter at W-band is poorly covered by standard σ0 models.** Among the models MATLAB ships, only GIT and APL claim validity up to 100 GHz. NRL, Hybrid and TSC stop at 35 GHz ([MATLAB `seareflectivity`](https://www.mathworks.com/help/radar/ref/seareflectivity.html)). Measured 94 GHz littoral clutter is spike-dominated: modal NRCS is about −48/−26/−12 dB for Bragg/burst/whitecap at 1–3° grazing ([Rahman et al. 2022](https://doi.org/10.1109/RadarConf2248738.2022.9764262)), with long-tailed distributions at high range resolution ([Stove et al. 2014](https://doi.org/10.1109/RADAR.2014.7060308)).
- **Validation in the automotive literature is distribution-based, not pixel-based.** Common metrics are Jensen–Shannon divergence on KDEs of detection errors ([Magosi et al. 2022](https://doi.org/10.3390/en15072545), [2023](https://doi.org/10.3390/s23063227)), Gaussian Wasserstein distance ([Ngo et al. 2021](https://arxiv.org/abs/2106.08372)), and the area-metric-based DVM, which reports bias in dB plus shape ([Elster et al. 2023](https://doi.org/10.3390/app132011405)). These are paired with canonical-target ladders (sphere, then corner reflector, then vehicle) and with task-level ("implicit") evaluation.
- **Published quantitative validation of maritime radar image simulators against real recordings is nearly absent.** What exists is qualitative ([Li et al. 2025](https://doi.org/10.3390/jmse13020348)), explicitly deferred ([ASVSim](https://arxiv.org/abs/2506.22174)), or limited to clutter statistics in HIL target generators (KS test vs IPIX data; secondary, [R&S slides](https://in.bgu.ac.il/en/engn/ece/radar/Radar2017/Documents/Dr.%20Steffen%20Heuel%20-%20Radar%20Environment%20RF%20Generation.pdf)).
- **Credibility frameworks share the same core.** They require a declared intended use, data/input pedigree, verification, validation against a referent, uncertainty characterization and robustness, and traceability. Examples are [NASA-STD-7009B](https://standards.nasa.gov/sites/default/files/standards/NASA/B/1/NASA-STD-7009B-Final-3-5-2024.pdf) (2024), [DoDI 5000.61](https://www.esd.whs.mil/Portals/54/Documents/DD/issuances/dodi/500061p.pdf) (2024), and the SET Level Credible Simulation Process ([Ahmann et al. 2022](https://ecp.ep.liu.se/index.php/modelica/article/download/572/542)). None of them prescribes radar-specific metrics.

---

## 1. Radar simulation methods

### 1.1 Abstraction-level taxonomy

| Class | What is modelled | Typical output | Cost | Typical use | Source |
|---|---|---|---|---|---|
| Ideal / ground truth | FoV gating of true objects, no sensor errors | Object list | Negligible | Function logic, early V-model | [Magosi 2022](https://doi.org/10.3390/s22155693); [arXiv 2008.11568](https://arxiv.org/pdf/2008.11568) |
| Phenomenological / probabilistic | Effects reproduced by their *result* (Pd, false alarms, noise, resolution, occlusion), not their physics | Detections/objects | Low | Coverage analysis, tracker/fusion testing, X-in-the-loop | [Magosi 2022](https://doi.org/10.3390/s22155693); [MATLAB `radarDataGenerator`](https://www.mathworks.com/help/radar/ref/radardatagenerator-system-object.html) |
| Semi-physical / hybrid | Radar equation, antenna pattern, propagation factor, plus statistical RCS and error models fitted to measurements | Detections | Low–medium, real time | Real-time HIL with a measured-sensor match | [Magosi & Eichberger 2023](https://doi.org/10.3390/s23063227) |
| Physical, ray-based | GO/SBR propagation with PO/BRDF scattering, multipath, materials | Power maps, range-Doppler, raw IF/I-Q, or detections after CFAR | Medium–high; real time on GPU | Sensor design, DSP stimulation, edge cases | [Hirsenkorn et al. 2017](https://portal.fis.tum.de/en/publications/a-ray-launching-approach-for-modeling-an-fmcw-radar-system/); [Ansys AVxcelerate datasheet](https://ansys.synopsys.com/content/dam/resource-center/datasheet/ansys-avxcelerate-sensors-datasheet.pdf) |
| Physical, full-wave | Maxwell solved numerically (MoM/MLFMM/FDTD/FEM) | Fields, RCS, antenna patterns | Very high | Antennas, radomes, canonical references | [Feko overview](https://help.altair.com/feko/topics/feko/user_guide/introduction/overview_feko_c.htm) |
| Scattering-centre | Target as a sparse set of point scatterers | Detections/raw | Low | Real-time target models | [Magosi 2022](https://doi.org/10.3390/s22155693) |
| Data-driven / learned | Mapping learned from recordings (GAN, cycle-consistency, neural fields) | Raw/image | Training is costly; inference is cheap | Sensor-specific realism and data augmentation | [Weston 2020](https://arxiv.org/abs/2011.14389); [Fidelis 2023](https://arxiv.org/abs/2308.02632); [Borts 2024](https://arxiv.org/abs/2405.04662) |

Alternative naming schemes:
- **Holder's I/O naming.** Input is an object list (O) or a rendering (R). Output is objects (O), detections (D) or raw (R), giving labels such as OIOO and RIDO. Summarized in [Magosi 2022](https://doi.org/10.3390/s22155693).
- **IPG CarMaker.** Ideal / HiFi / RSI (Raw Signal Interface). RSI "deliver[s] only the raw information that an actual sensor would" (secondary; IPG FAQ PDF via search excerpt, original link now 404).
- **Schlager et al. 2020.** Low / medium / high fidelity. Low fidelity is geometric, with object lists in and out. High fidelity is rendering-based and outputs raw data ([abstract](https://doi.org/10.4271/12-03-03-0018); the medium-fidelity definition is unverified).
- **On the label itself.** Calling ray tracing "high fidelity" is a qualitative judgement that does not necessarily hold for radar ([Magosi 2022](https://doi.org/10.3390/s22155693), discussing Ngo et al.).

### 1.2 Output level: detection, power/image, or signal

| Level | Content | Examples |
|---|---|---|
| Detection / point cloud | Range, azimuth, elevation, radial velocity, RCS after CFAR | Omniverse RTX radar ("Each detection can report range or position, radial velocity, azimuth, elevation, and radar cross section"; [docs](https://docs.omniverse.nvidia.com/kit/docs/omni.sensors.nv.radar/latest/radar_extension.html)); [DRIVE Sim](https://developer.nvidia.com/blog/?p=70950); CARLA ([docs](https://carla.readthedocs.io/en/latest/ref_sensors/)) |
| Reflection / ray list (channel impulse response) | Per-path signal strength, time of flight, Doppler shift, angles | ASAM OSI `RadarSensorView::Reflection` (`signal_strength` [dB], `time_of_flight`, `doppler_shift`, `source_horizontal/vertical_angle`; [OSI ref](https://opensimulationinterface.github.io/osi-antora-generator/asamosi/latest/gen/structosi3_1_1RadarSensorView_1_1Reflection.html)); dSPACE AURELION CIR output ([product page](https://www.dspace.com/en/pub/home/products/sw/experimentandvisualization/aurelion_sensor-realistic_sim.cfm)) |
| Power / intensity image (range–azimuth, PPI) | Received power per range–azimuth cell | RadaRays polar image ([arXiv 2310.03505](https://arxiv.org/abs/2310.03505)); RadSimReal; ASVSim |
| Signal (IF/ADC, I/Q, range-Doppler cube) | Beat signal per chirp and channel, before DSP | Ansys RTR: "either preprocessed range doppler map or I/Q complex data" ([datasheet](https://ansys.synopsys.com/content/dam/resource-center/datasheet/ansys-avxcelerate-sensors-datasheet.pdf)); Hirsenkorn 2017 (up to IF signal); MATLAB `radarTransceiver` + `clutterGenerator` ([coastal example](https://www.mathworks.com/help/radar/ug/simulate-a-coastal-surveillance-radar.html)); RadarSimPy ([repo](https://github.com/radarsimx/radarsimpy)) |

The Omniverse RTX radar shows a hybrid of these levels. Ray contributions populate a range-velocity-azimuth-elevation datacube. In `FAST` mode they are binned directly. In `WAVEFORM` mode they are processed with the configured waveform, "which can add sampling and Fourier-transform effects". CFAR then extracts detections ([docs](https://docs.omniverse.nvidia.com/kit/docs/omni.sensors.nv.radar/latest/radar_extension.html)).

### 1.3 Electromagnetic solution methods

At 77 GHz, λ ≈ 3.9 mm, so a 30 m vessel is about 7,700 λ long. Whole-ship full-wave solutions are out of reach, and asymptotic (high-frequency) methods dominate.

| Method | Principle | Captures | Misses / limits | Origin / reference |
|---|---|---|---|---|
| **MoM** | Integral equation for surface currents, solved as a dense matrix | Exact within discretization; coupling | Dense O(N²) memory, so small objects only | [Feko solver docs](https://help.altair.com/feko/topics/feko/user_guide/introduction/overview_feko_c.htm) |
| **MLFMM** | Multilevel fast multipole acceleration of MoM | Large PEC/dielectric bodies (aircraft scale at lower frequency) | Still λ-limited; O(N log N) scaling is the standard result (unverified against the paper text) | [Song, Lu, Chew 1997](https://doi.org/10.1109/8.633855) |
| **FDTD** | Time-domain Yee grid | Broadband, inhomogeneous media, antennas, radomes | Volume meshing; staircasing | [openEMS](https://docs.openems.de/intro.html) (GPLv3); Remcom XFdtd |
| **FEM** | Frequency-domain volume mesh | Complex materials, antenna/radome detail | Volume meshing | Ansys HFSS (FEM is the "gold standard" SBR+ is compared to; [Ansys blog](https://www.ansys.com/blog/new-hfss-sbr-technology-in-ansys-2021-r2)) |
| **PO** | Kirchhoff tangent-plane currents on lit facets, radiated by surface integral | Specular and near-specular backscatter of large bodies | No multiple bounce, shadowing or diffraction in basic form; best near specular directions | POFACETS (calculation "does not included multiple reflections, shadowing, or diffractions"; [File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/50602-pofacets4-3)) |
| **GO / SBR** | Dense ray grid bounced by GO; PO integration at exit or hit points | Multi-bounce (dihedral/trihedral, cavities, multipath) | Ray density and convergence; no edge diffraction unless added | [Ling, Chou, Lee 1989](https://doi.org/10.1109/8.18706) |
| **GTD / UTD** | Diffracted rays from edges; uniform coefficients valid at shadow and reflection boundaries | Edge diffraction, shadow-boundary transitions | Canonical geometries; polygonal plates | Keller 1962 GTD (not re-checked); [Kouyoumjian & Pathak 1974](https://doi.org/10.1109/PROC.1974.9651) |
| **PTD / MEC** | Fringe or equivalent edge currents added to PO | Edge contributions on top of PO | Mostly first order | Ufimtsev PTD (not re-checked); Remcom uses MEC "to supplement PO surface integral" ([EuMW 2021 slides](https://www.remcom.com/hubfs/Blog%20Images/Remcom_Realism_Auto_Radar_Drive_Scenario_Modeling.pdf)) |
| **Hybrids** | Full-wave near the antenna, asymptotic for the platform | Installed antennas, antenna on large platform | Coupling bookkeeping | Feko hybrids MoM/PO, MLFMM/PO, MoM/LE-PO, MoM/RL-GO, MoM/UTD ([Altair 2020 deck](https://vcdn.altair.com/rl/forum/uploads/2020/10/AltairFeko_Antenna_Modeling_Simulation_Methods_Oct2020-1.pdf)) |

Production SBR is itself a hybrid. HFSS SBR+ combines GO multi-bounce with PO, a PTD wedge correction and creeping waves, and uses UTD "to augment GO rays and to extend PTD to multiple bounces". Since 2021 R2 it supports dielectric volumes with Snell refraction, used for fascia and radomes ([Ansys blog](https://www.ansys.com/blog/new-hfss-sbr-technology-in-ansys-2021-r2); [SBR+ brief](https://www.ANSYS.com/content/dam/resource-center/application-brief/ansys-sbr-plus.pdf)). Feko's documentation states that its UTD solver with polygons is "well suited to ships at radar frequencies" but less suited to curved objects such as cars ([Feko UTD](https://help.altair.com/feko/topics/feko/user_guide/solver_solution_methods/utd_feko_c.htm)).

### 1.4 GPU / real-time approaches

| System | Approach | Performance claim | Source |
|---|---|---|---|
| Hirsenkorn et al. 2017 (TUM) | GO ray launching with antenna pattern and divergence, up to IF signal; OptiX | Real time; "comparable to recorded measurements" | [IRS 2017](https://portal.fis.tum.de/en/publications/a-ray-launching-approach-for-modeling-an-fmcw-radar-system/) |
| Ansys RTR (AVxcelerate) | GPU SBR from HFSS; dielectric/roughness; MIMO; micro-Doppler | About 12 ms/frame vs more than 10 h on CPU SBR+ (two-car scene, GV100, 2020) | [GTC 2020](https://developer.download.nvidia.com/video/gputechconf/gtc/2020/presentations/s21966-ultra-fast-radar-simulation-for-radar-system-design-and-automotive-applications.pdf); [datasheet](https://ansys.synopsys.com/content/dam/resource-center/datasheet/ansys-avxcelerate-sensors-datasheet.pdf) |
| NVIDIA DRIVE Sim / Omniverse RTX radar | Ray-traced, time-aware rays (per-ray timestamp for Doppler), BSDF materials for multipath, then CFAR | HIL-capable detections | [NVIDIA blog 2023](https://developer.nvidia.com/blog/?p=70950) |
| RadaRays | Rotating FMCW; Embree (CPU) or OptiX (GPU) via Rmagine; BRDF; up to 4 reflections | 10.2 ms/image (RTX 2070S), 39.3 ms (Ryzen 3800X) at 400 azimuths | [arXiv 2310.03505](https://arxiv.org/html/2310.03505v2) |
| Ray-metadata IF synthesis | Per-ray metadata used to synthesize IF signals for range, Doppler and arbitrary antenna positions | n/a | [arXiv 2305.14176](https://discovery.ucl.ac.uk/10181906/1/2305.14176.pdf) |

### 1.5 Automotive-77 GHz–specific themes

- **Near-field effects.** At 77 GHz, near-field conditions invalidate far-field RCS. WaveFarer's PO therefore makes no far-field assumption and uses spherical-wave incidence ([Remcom EuMW 2021](https://www.remcom.com/hubfs/Blog%20Images/Remcom_Realism_Auto_Radar_Drive_Scenario_Modeling.pdf)).
- **Multipath ghosts and separability.** Guardrail mirror ghosts are kinematically plausible and fool trackers ([MATLAB example](https://www.mathworks.com/help/driving/ug/radar-ghost-multipath.html)). Multipath, separability and RCS sensitivity were the measured challenges in [Holder et al. 2018](https://doi.org/10.1109/ITSC.2018.8569423).
- **Micro-Doppler.** Wheel micro-Doppler is modelled in Ansys RTR ([datasheet](https://ansys.synopsys.com/content/dam/resource-center/datasheet/ansys-avxcelerate-sensors-datasheet.pdf)) and in [Magosi & Eichberger 2023](https://doi.org/10.3390/s23063227). Pedestrian limbs are modelled in WaveFarer.
- **Fascia and radome.** Handled by dielectric SBR regions in HFSS ([Ansys](https://www.ansys.com/blog/new-hfss-sbr-technology-in-ansys-2021-r2)).
- **Ground reflection.** A two-ray ground-reflection propagation factor is used even in semi-physical real-time models ([Magosi & Eichberger 2023](https://doi.org/10.3390/s23063227)).

### 1.6 Maritime specifics

**σ0 (mean reflectivity) models, per MATLAB's implementation table** ([`seareflectivity`](https://www.mathworks.com/help/radar/ref/seareflectivity.html)):

| Model | Grazing | Frequency | Origin cited |
|---|---|---|---|
| NRL | 0.1–60° | 0.5–35 GHz | Gregers-Hansen & Mital 2012 (NRL/MR/5310-12-9346); fitted to minimize mean absolute dB deviation from Nathanson's tables ([2012 record](https://manuscript.isc.ac/Inventory/49/1311760.htm)) |
| APL | 0.1–10° | **1–100 GHz** | Reilly, McDonald, Dockery 1997 |
| GIT | 0.1–10° | **1–100 GHz** | Horst, Dyer, Tuley 1978 (IEE Conf. Antennas & Propagation; full text not reached) |
| Hybrid | 0.1–30° | 0.5–35 GHz | MATLAB cites Antipov 1998 |
| TSC | 0.1–90° | 0.5–35 GHz | MATLAB cites Antipov 1998 |
| Nathanson | 0.1–60° | 0.3–36 GHz | Nathanson et al. 2004 |
| Sittrop, RRE, Masuko | X/Ka only | ≤ 40 GHz | Ward, Watts, Tough 2006; Masuko 1986 |

The NRL model was introduced partly because GIT "does not always agree" with the Nathanson database ([Gregers-Hansen & Mital 2009](https://bvbvf1.bib-bvb.de/vufind/PrimoRecord/cdi_ieee_primary_4977006)).

**Amplitude statistics.**
- **K-distribution.** The compound (texture × speckle) model and its K-distribution come from [Ward 1981](https://doi.org/10.1049/el:19810394). The reference text is [Ward, Tough & Watts, *Sea Clutter* (IET, 2nd ed.)](https://dx.doi.org/10.1049/pbra025e).
- **KA-distribution.** Middleton's "bunched Class A" generalizes K to model spikes explicitly ([Middleton 1999, IEEE JOE](https://scilit.com/publications/40670cffc46ceeef6fc8ab84bdb7a267); abstract only).
- **Pareto and Pareto+noise.** These model long tails without an explicit spike component (secondary, via search excerpts of the [AESS sea clutter tutorial PDF](https://arpi.unipi.it/bitstream/11568/1028382/4/AESS_sea_clutter_tutorial_v6.pdf), which was 403 on fetch).
- **Open problems.** Robust models spanning all sea conditions and geometries remain an open problem ([Watts & Rosenberg 2022, IET RSN, doi:10.1049/rsn2.12272](https://doi.org/10.1049/rsn2.12272); abstract via search).

**W-band measurements** (no peer-reviewed 77 GHz low-grazing-angle clutter statistics were found):
- **Stove, Robertson, Macfarlane 2014.** 94 GHz littoral clutter, SAFIRE radar. Peak about −22 dB at sea state 3 and 2° grazing, concentrated at breaking crests. Mean near −30 dB. Long-tailed distributions at high range resolution. Circular polarization gives similar peaks but much lower means ([doi:10.1109/RADAR.2014.7060308](https://doi.org/10.1109/RADAR.2014.7060308)).
- **Rahman, Vattulainen, Robertson 2022.** 24 and 94 GHz radars, 1–3° grazing. Returns were sea-spike-dominated. At 94 GHz the modal NRCS was −48/−26/−12 dB for Bragg/burst/whitecap, and the noise-equivalent floor was −65 dB ([doi:10.1109/RadarConf2248738.2022.9764262](https://doi.org/10.1109/RadarConf2248738.2022.9764262)).
- **St Andrews G-band paper (2023).** States that no phenomenological low-grazing-angle sea clutter data exist above W-band ([PDF](https://research-repository.st-andrews.ac.uk/bitstream/10023/29434/1/2023_IRC_conference_paper_v2_3.pdf); secondary, search excerpt, as the PDF exceeded the fetch limit).
- **Xu et al. 2025.** 77 GHz sea NRCS, but at **near-nadir** incidence (0–16°), not grazing. Quasi-specular and GO4 models match up to about 12° ([Remote Sens. 17(1):116](https://doi.org/10.3390/rs17010116)).

**Physics-based sea scattering.** The two-scale model combines a Kirchhoff (specular) large-scale term with tilted Bragg scattering. Its spectral-cutoff choice is weakly justified. The small-slope approximation covers the Kirchhoff, intermediate and Bragg regimes in one framework ([Waves in Random Media 2001, NOAA PSL copy](https://psl.noaa.gov/psd3/multi/ocean/img/WRM_2001.pdf); authors not re-checked). A signal-level alternative generates a spectral sea surface (e.g. `seaSpectrum`) for geometric shadowing and applies an empirical σ0 with speckle, as in [MATLAB's maritime PPI example](https://www.mathworks.com/help/radar/ug/simulate-maritime-radar-ppi.html).

**Ship RCS.**
- **Empirical formula.** Skolnik's 1974 formula, σ ≈ 52·f^½·D^{3/2} (m², f in MHz, D in kilotons), relates RCS to frequency and displacement ([IEEE TAES 10(2)](https://manuscript.isc.ac/Inventory/49/1121399.htm)). The constants are from secondary quotations. Reported errors versus measured ships are 7–17 dB ([arXiv 2607.21745](https://arxiv.org/pdf/2607.21745), secondary).
- **PO in Feko.** Used for ship echo synthesis at 9 GHz ([Li et al. 2025](https://doi.org/10.3390/jmse13020348)).
- **Feko UTD.** Recommended for ships ([Feko docs](https://help.altair.com/feko/topics/feko/user_guide/solver_solution_methods/utd_feko_c.htm)).

**Sea-surface multipath.** The over-sea propagation factor (Blake-style, with sea-water permittivity and roughness) is a standard way to add the Lloyd's-mirror lobing removed by a pure free-space model ([MATLAB `radarpropfactor`](https://www.mathworks.com/help/radar/ref/radarpropfactor.html), citing Blake 1970 NRL 7098 and Barton 2013).

---

## 2. High-fidelity indicators

### 2.1 Effects that the literature uses as fidelity markers

| Effect | Why it matters | Who models it / evidence |
|---|---|---|
| Multipath and ghosts (incl. double bounce) | Ghosts and fading; dominant automotive challenge | [Holder 2018](https://doi.org/10.1109/ITSC.2018.8569423); dSPACE "multipath raytracing for… ghost targets" ([product page](https://www.dspace.com/en/pub/home/products/sw/experimentandvisualization/aurelion_sensor-realistic_sim.cfm)); RadaRays notes missing Navtech double reflections as a limitation ([arXiv](https://arxiv.org/html/2310.03505v2)) |
| Separability / resolution / PSF | Merging of close targets; sidelobes | Separation tests in [DRIVE Sim validation](https://developer.nvidia.com/blog/?p=70950); measured PSF in [RadSimReal](https://openaccess.thecvf.com/content/CVPR2024/html/Bialer_RadSimReal_Bridging_the_Gap_Between_Synthetic_and_Real_Data_in_CVPR_2024_paper.html) |
| Antenna pattern incl. sidelobes | Azimuth smearing, sidelobe clutter | [Magosi 2023](https://doi.org/10.3390/s23063227); Radar Fields uses azimuth and elevation patterns ([arXiv](https://arxiv.org/html/2405.04662v2)); MATLAB PPI example includes clutter over 16× beamwidth "to include some sidelobe returns" |
| RCS aspect dependence and fluctuation | "Sudden RCS changes", fluctuation over azimuth | [Magosi 2022 survey](https://doi.org/10.3390/s22155693); Poisson scatterer RCS model in [Magosi 2023](https://doi.org/10.3390/s23063227); Swerling I–IV ([Swerling 1960](https://doi.org/10.1109/TIT.1960.1057561)) |
| Material / EM properties | Dielectric, roughness, BRDF/BSDF | Ansys RTR (dielectric "up to surface roughness"); Omniverse non-visual materials; RadaRays fitted BRDF |
| Noise and clutter statistics | False alarms, CFAR behaviour | Thermal noise + CFAR in [Magosi 2023](https://doi.org/10.3390/s23063227); Omniverse CFAR; sea clutter K/KA/Pareto (§1.6) |
| Doppler and micro-Doppler, incl. aliasing | Velocity measurement, classification | [DRIVE Sim](https://developer.nvidia.com/blog/?p=70950) reproduced aliasing at 80 km/h; Ansys and WaveFarer micro-Doppler |
| Occlusion / shadowing | Vessels hidden behind waves or other vessels | [Magosi 2023](https://doi.org/10.3390/s23063227); sea-surface shadowing in [MATLAB PPI example](https://www.mathworks.com/help/radar/ug/simulate-maritime-radar-ppi.html) |
| Signal-level output | Lets the real DSP chain run, so FFT, windowing, interference and quantization appear naturally | Ansys RTR I/Q, IPG RSI, dSPACE raw data. ASAM flags radar raw waveform as missing from OSI ([workshop](https://www.asam.net/conferences-events/detail/proposal-workshop-asam-osi-for-high-fidelity-sensor-simulation/)) |
| Receiver saturation | Saturated returns near strong targets | Listed as RadaRays future work ([arXiv](https://arxiv.org/html/2310.03505v2)) |

### 2.2 Fidelity classification schemes

| Scheme | Levels | Basis | Source |
|---|---|---|---|
| Schlager et al. 2020 | Low / medium / high | Input, output, modelling principle; mapped to V-model phases | [SAE IJ CAV 3(3)](https://doi.org/10.4271/12-03-03-0018) |
| Holder I/O | O/R input × O/D/R output | Interfaces | via [Magosi 2022](https://doi.org/10.3390/s22155693) |
| Magosi et al. 2022 | Operational / functional / technical / individual | Complexity along V-model | [Sensors 22:5693](https://doi.org/10.3390/s22155693) |
| IPG CarMaker | Ideal / HiFi / RSI | Output and processing chain | IPG FAQ (secondary; original 404) |
| ASAM OSI (proposed 2026) | Per-use-case fidelity levels; decomposition into subcomponents and required physical effects | Interfaces and effects | [ASAM](https://www.asam.net/conferences-events/detail/proposal-workshop-asam-osi-for-high-fidelity-sensor-simulation/) |
| ProSTEP SmartSE | Credibility levels CL1–CL4, from trend behaviour up to virtual V&V | Decision criticality | [White paper](https://www.prostep.org/fileadmin/prod-pay-download-8c1d/WhitePaper_SmartSE_Simulation-Credibility-Assessment_2025_V7.0_FIINAL_Titel.pdf) (secondary via search excerpt) |
| DNV-ST-0033 (maritime training simulators) | Simulator classes (A…D, S), aimed at "physical and behavioural realism"; 2025 revision aligned with ISO 5476 | Training tasks | [DNV news 2025](https://www.dnv.com/news/2025/dnv-revises-maritime-simulator-standard-to-support-safer-and-more-adaptable-training/); radar-specific clauses not verified |

---

## 3. Validation methods

### 3.1 Validation ladder used in practice

1. **Canonical targets vs theory or full-wave.** WaveFarer: PEC sphere far-zone RCS at 77 GHz, −20.94 dBsm vs −21.05 dBsm theory. It also compares received power vs range against RCS + radar equation, and a corner reflector at 24 GHz against FDTD ([Remcom EuMW 2021](https://www.remcom.com/hubfs/Blog%20Images/Remcom_Realism_Auto_Radar_Drive_Scenario_Modeling.pdf)).
2. **Complex target vs measurement.** WaveFarer compares a high-range-resolution profile at 94 GHz (8 GHz bandwidth) against NHTSA vehicle measurements (Buller et al. 2013, DOT HS 811 817) and reports "good agreement for key RCS peaks" (same source). Magosi 2023 assesses RCS with the Euro NCAP Global Vehicle Target procedure ([Sensors 23:3227](https://doi.org/10.3390/s23063227)).
3. **Corner reflectors in a digital twin of the test site.** DRIVE Sim used reflectors of 15.71 and 4.79 dBsm and three scenarios. (a) 1,211 grid positions, compared through Gaussian-fitted error histograms of range, azimuth and RCS. (b) Separation capability. (c) Doppler at 10/40/80 km/h ([NVIDIA 2023](https://developer.nvidia.com/blog/?p=70950)). Deviations were traced to unknown CFAR parameters and to ego-pose error.
4. **Measurement repeatability as the ceiling on achievable agreement.**
   - Corner-cube repeat runs: d_bias spread 0.045 dB in the region of interest.
   - Remounting on a different day: up to 15 dB d_bias at the FoV edge.
   - Whole-scene detection comparisons were dominated by clutter and judged unsuitable.
   - Rain and object pose change results more than repetition does.
   ([Elster, Staab, Peters 2023](https://doi.org/10.3390/app132011405))
5. **Real-scene distribution comparison** (§3.2).
6. **Task-level (implicit) evaluation.** Downstream tracker, detector or odometry performance on simulated vs real data ([Ngo et al. 2021](https://arxiv.org/abs/2106.08372); [RadSimReal](https://openaccess.thecvf.com/content/CVPR2024/html/Bialer_RadSimReal_Bridging_the_Gap_Between_Synthetic_and_Real_Data_in_CVPR_2024_paper.html); RadaRays odometry with YETI/CFEAR: 5.94 cm/m on DCC).

### 3.2 Metrics

| Metric | Applied to | Example |
|---|---|---|
| Jensen–Shannon divergence/distance on KDEs | Detection position and velocity deviations | [Magosi 2022 (Energies)](https://doi.org/10.3390/en15072545): IPG RSI vs ARS-308 gave 25–65 % untuned. [Magosi 2023](https://doi.org/10.3390/s23063227): own model beat CarMaker RSI on most JSD metrics |
| Gaussian Wasserstein distance + point-count error | Per-feature range, azimuth, Doppler distributions | [Ngo et al. 2021](https://arxiv.org/abs/2106.08372) |
| Area validation metric / DVM (d_bias, d_CAVM, in dB) | CDF of received power in an ROI | [Roy & Oberkampf 2011](https://www.aoe.vt.edu/content/dam/aoe_vt_edu/people/faculty/cjroy/Publications-Articles/VVUQ-CMAME.Final-Accepted-FIGURES.pdf); [Elster 2023](https://doi.org/10.3390/app132011405); [Elster dissertation 2024](https://tuprints.ulb.tu-darmstadt.de/28962/1/Dissertation_Elster_20241222.pdf) |
| KS test | Clutter amplitude distributions | Generated clutter vs IPIX 1993 data, KS passed in 83 % of cases (secondary, [R&S slides](https://in.bgu.ac.il/en/engn/ece/radar/Radar2017/Documents/Dr.%20Steffen%20Heuel%20-%20Radar%20Environment%20RF%20Generation.pdf)) |
| RMSE + envelope comparison | Maritime clutter envelopes | [UiTM study](https://ir.uitm.edu.my/id/eprint/149115/) (secondary, search excerpt) |
| SSIM, mutual information | Time-synchronized real vs simulated polar radar images | RadaRays: SSIM 0.42 vs 0.16 for a lidar-like baseline (DCC). Materials fitted by minimizing MIS ([arXiv](https://arxiv.org/html/2310.03505v2)) |
| Fréchet Inception Distance | GAN raw-chirp realism | [Fidelis 2023](https://arxiv.org/abs/2308.02632) |
| Gaussian fits of error histograms | Range, azimuth, RCS errors on reflectors | [DRIVE Sim](https://developer.nvidia.com/blog/?p=70950) |

**Metric selection criteria.** Rosenberger et al. list seven criteria a validation metric should meet. They include being intuitive, applicable to deterministic and non-deterministic data, quantitative and objective, and accounting for uncertainty ([Rosenberger et al. 2019](https://www.tu-braunschweig.de/fileadmin/Redaktionsgruppen/Institute_Fakultaet_5/IFR/Dateien_EFS/Publikationen/TowardsAGenerallyAccepted.pdf); restated in a [2024 Springer review](https://link.springer.com/article/10.1007/s41104-024-00143-5), whose body was paywalled). A zero area metric under epistemic uncertainty means "no evidence of disagreement", not agreement ([OSTI 1146321](https://www.osti.gov/servlets/purl/1146321)). Magosi 2022 notes that quantitative overall radar-model fidelity evaluation "remains unsolved".

### 3.3 Published maritime validations against real data

| Work | Sensor | Validation |
|---|---|---|
| RadaRays 2023/25 | Navtech CIR (land: MulRan, Oxford) | SSIM/MI, odometry. Notes missing double reflections and car material guesses |
| Weston et al. 2020 | Navtech CTS350-X (Oxford Radar RobotCar) | Task-level: segmentation trained on sim within 4 pp of real |
| Li et al. 2025 | Marine X-band | Visual only, against simulators and a real radar ([JMSE 13:348](https://doi.org/10.3390/jmse13020348)) |
| ASVSim 2025 | Marine (lidar-based + PSF) | None. "quantitative radar signal fidelity requires validation against real marine radar recordings" is future work ([arXiv](https://arxiv.org/html/2506.22174)) |
| R&S target/clutter generator | Navigation radar HIL | KS vs IPIX (secondary) |

No peer-reviewed quantitative PPI-level validation of a maritime radar simulator was found.

### 3.4 Credibility / VV&A frameworks

| Framework | Core content relevant here | Source |
|---|---|---|
| NASA-STD-7009B (2024) | Splits credibility into M&S Capability factors (Data Pedigree, Verification, Validation, Development Technical Review, Process/Product Management) and M&S Results factors (Use Assessment, Input Pedigree, Uncertainty Characterization, Results Robustness, Use/Analysis Technical Review, Process/Product Mgmt). Defines referent, calibration ("tuning"), aleatory and epistemic uncertainty | [standards.nasa.gov PDF](https://standards.nasa.gov/sites/default/files/standards/NASA/B/1/NASA-STD-7009B-Final-3-5-2024.pdf) |
| DoDI 5000.61 (2024) | V&V across the lifecycle; accreditation for a specific intended use; VV&A Recommended Practices Guide | [esd.whs.mil](https://www.esd.whs.mil/Portals/54/Documents/DD/issuances/dodi/500061p.pdf) (summary via search) |
| ASME VVUQ | Is "the accuracy and uncertainty of the simulation results sufficient for the needs of the intended use" | [ASME module](https://asme.org/getmedia/b4d3aa6c-a8c0-4b77-a181-b6b38006cb96/VVUQ-Intro-Module-Part-1-Credibility.pdf) |
| Oberkampf & Roy VV&UQ | Model-form uncertainty from validation metrics, numerical error treated as epistemic | [CMAME 2011](https://www.aoe.vt.edu/content/dam/aoe_vt_edu/people/faculty/cjroy/Publications-Articles/VVUQ-CMAME.Final-Accepted-FIGURES.pdf) |
| SET Level Credible Simulation Process | Phased process framework (Heinkel & Steinkirchner 2022, Bosch/PROSTEP tech. rep.). SSP Traceability metadata; continuous credibility assessment in CI | [Ahmann et al. 2022](https://ecp.ep.liu.se/index.php/modelica/article/download/572/542) |
| ASAM OSI / OSMP | Interface and FMU packaging of sensor models (not credibility per se) | [OSI docs](https://opensimulationinterface.github.io/osi-documentation) |
| UL 4600 | Goal-based safety case. If simulation displaces road testing, "simulation models, tool quality… [become] much more critical" | [Koopman & Laplante 2023](https://users.ece.cmu.edu/~koopman/pubs/Koopman2023_UL4600_Safety_Case.pdf) |
| ISO 21448 (SOTIF), ISO 26262-8 | SOTIF scenario coverage of sensor limitations; tool confidence levels and qualification | **Unverified**: standards are paywalled; only secondary summaries ([Siemens white paper](https://www.plm.automation.siemens.com/media/global/fr/Siemens%20SW%20Delivering%20safe%20automated%20driving%20systems%20White%20Paper_tcm55-81235.pdf)) |
| IEC 62388 / IMO MSC.192(79) | Shipborne radar performance and test methods. Relevant as a source of maritime test scenarios, not simulator validation | [IEC webstore](https://webstore.iec.ch/en/publication/6967) |

---

## 4. Tools

### 4.1 Tool landscape

| Tool | Method | Output level | Notes | Licence |
|---|---|---|---|---|
| Ansys HFSS SBR+ | GO/PO SBR + PTD + UTD + creeping waves; dielectric vSBR+ | RCS, installed antennas, scene returns | Ships and platforms supported; GPU claim of 100× (vendor) | Commercial ([brief](https://www.ANSYS.com/content/dam/resource-center/application-brief/ansys-sbr-plus.pdf)) |
| Ansys AVxcelerate Sensors (RTR) | GPU SBR | I/Q or range-Doppler; C API; HIL | 24/77/138 GHz, MIMO, micro-Doppler | Commercial ([datasheet](https://ansys.synopsys.com/content/dam/resource-center/datasheet/ansys-avxcelerate-sensors-datasheet.pdf)) |
| Altair Feko | MoM, MLFMM, FDTD, FEM, PO, LE-PO, RL-GO, UTD + hybrids | RCS, fields | UTD "well suited to ships" | Commercial ([docs](https://help.altair.com/feko/topics/feko/user_guide/introduction/overview_feko_c.htm)) |
| Altair WinProp | Radio propagation | — | Radar features not verified | Commercial |
| Remcom WaveFarer (+ XFdtd) | PO (near-field, spherical incidence) + MEC + GO/UTD; diffuse scattering | Raw returns, range-Doppler | ≥ 79 GHz; validation ladder published | Commercial ([press](https://remcom.com/press-releases/remcom-announces-wavefarer-automotive-radar-simulation-software-for-drive-test-scenarios); [EuMW](https://www.remcom.com/hubfs/Blog%20Images/Remcom_Realism_Auto_Radar_Drive_Scenario_Modeling.pdf)) |
| MATLAB Radar Toolbox | `radarDataGenerator` (statistical detections, ghosts up to 3 bounces); `radarTransceiver` + `clutterGenerator` + `seaSurface` (signal-level I/Q); 9 σ0 models | Detections or I/Q | Maritime PPI and coastal examples use fixed-RCS cuboid ships | Commercial ([docs](https://www.mathworks.com/help/radar/ref/radardatagenerator-system-object.html)) |
| IPG CarMaker | Ideal / HiFi / RSI (GPU ray tracing) | Objects, detections, raw | RSI validated with Magna; untuned RSI vs ARS-308 JSD 25–65 % | Commercial |
| dSPACE AURELION radar | Ray tracing, radar materials, multipath, adaptive ray launching | CIR, raw, detections, objects | NXP raw-data cooperation (2022) | Commercial ([page](https://www.dspace.com/en/pub/home/products/sw/experimentandvisualization/aurelion_sensor-realistic_sim.cfm)) |
| NVIDIA Omniverse / Isaac RTX radar, DRIVE Sim | Ray-traced WPM, datacube, CFAR | Detections (+ vendor UDP transcoder) | Validated on corner reflectors | NVIDIA SDK; licence terms not verified ([docs](https://docs.omniverse.nvidia.com/kit/docs/omni.sensors.nv.radar/latest/radar_extension.html)) |
| CARLA | Raycast cone | Velocity, azimuth, altitude, depth | No RCS, material or noise parameters | MIT ([repo](https://github.com/carla-simulator/carla); [docs](https://carla.readthedocs.io/en/latest/ref_sensors/)) |
| Gazebo (gz-sensors) | — | — | **No native radar sensor** (sensor headers checked on `main`) | Apache-2.0 ([repo](https://github.com/gazebosim/gz-sensors)) |
| RadaRays (ROS) | Rotating FMCW ray tracing via Rmagine (Embree/OptiX) | Polar image | Gazebo plugin; Navtech-validated | BSD-3-Clause ([repo](https://github.com/uos/radarays_ros)) |
| Sionna RT | Differentiable ray tracer (Mitsuba 3 / Dr.Jit) | Paths, CIR | Gradients for materials and antenna patterns. Radio-focused; ISAC motivation | Apache-2.0 ([Hoydis et al. 2023](https://arxiv.org/abs/2303.11103); [repo](https://github.com/NVlabs/sionna-rt)) |
| openEMS | FDTD (C++, Octave/Python) | Fields, NF2FF | Antenna and radome references | GPLv3 ([docs](https://docs.openems.de/intro.html)) |
| POFACETS | Facet PO | Mono/bistatic RCS | No multiple bounce, shadowing or diffraction | Free MATLAB ([NPS](https://faculty.nps.edu/jenn); [FEX](https://www.mathworks.com/matlabcentral/fileexchange/50602-pofacets4-3)) |
| RadarSimPy | Transceiver model + ray tracing (per frame/pulse/sample), C++/CUDA backend | Baseband | Backend licence not checked | GPL-3.0 wrapper ([repo](https://github.com/radarsimx/radarsimpy)) |

### 4.2 Techniques for refining a twin from real data

| Technique | Example | What is learned / fitted |
|---|---|---|
| Measured PSF | RadSimReal: PSF from a stationary corner reflector replaces unknown DSP | Sensor response |
| Parameter fitting on image metrics | RadaRays: grid search of BRDF parameters (wall, glass, metal) minimizing MIS vs real images | Material parameters |
| Measurement-calibrated semi-physical model | Magosi 2023: on-road tests with RTK-GPS ground truth; error models derived from measurements | Noise, RCS and error distributions |
| Differentiable ray tracing | Sionna RT learns radio materials by gradient descent ([Hoydis 2023](https://arxiv.org/abs/2303.11103)) | Materials, patterns |
| Point-target calibration chain | DLR: simulate a non-ideal point target through the full chain, then point-target analysis ([Döring et al. 2012](https://elib.dlr.de/74806/1/2012_EUSAR_PT-SAR-Simulator_Doering_r3.pdf)) | Radiometric calibration |
| Adversarial / cycle-consistent sensor model | Weston 2020 on Navtech CTS350-X; unaligned real data | Full sim-to-radar mapping |
| GAN raw-data generation | Fidelis 2023 (16 chirps; FID) | Raw chirps incl. background noise |
| Neural fields with a physics forward model | Radar Fields: explicit FMCW power model (antenna pattern) + neural occupancy/reflectance, trained on raw Navtech CIR-DEV data | Scene geometry and reflectance |
| Learned measurement model on ray tracing | Scheel et al., used in Ngo 2021's comparison (secondary) | Detection generation |
| One-shot noise-floor alignment | [arXiv 2601.17871](https://arxiv.org/abs/2601.17871v1) (search excerpt only; unverified) | Noise floor |

No published "physics model + learned residual correction" for radar images was found as a distinct method.

---

## 5. General approach to radar simulation development

This is a synthesis of the sources above. Each step names the source that motivates it. Points without a source are marked as recommendations.

1. **Declare the intended use first, and derive fidelity from it.** Credibility is judged against the decision supported ([ASME VVUQ](https://asme.org/getmedia/b4d3aa6c-a8c0-4b77-a181-b6b38006cb96/VVUQ-Intro-Module-Part-1-Credibility.pdf); [NASA-STD-7009B](https://standards.nasa.gov/sites/default/files/standards/NASA/B/1/NASA-STD-7009B-Final-3-5-2024.pdf); DoDI 5000.61 "specific intended use"). ASAM's OSI fidelity work also sets fidelity per use case.
2. **Decompose the model into effect modules with defined interfaces.** Examples: Magosi 2023 builds a modular semi-physical model; ASAM proposes decomposing sensor models into subcomponents and physical effects; OSI separates the ray/reflection interface from the sensor model. Being able to toggle each effect is what makes per-effect validation possible.
3. **Validate bottom-up.** Start with canonical targets (sphere, corner reflector) against theory and full-wave, then complex targets against measurement, then controlled reflector scenes in a digital twin of the test site, then real scenes, then task-level evaluation (Remcom ladder; DRIVE Sim; Ngo explicit/implicit layers).
4. **Quantify measurement repeatability before setting acceptance thresholds.** Use ROI-restricted comparisons and count checks, and report bias and shape separately ([Elster 2023](https://doi.org/10.3390/app132011405)).
5. **Choose metrics against explicit criteria** (Rosenberger's seven). Prefer distributional metrics with physical units (DVM d_bias in dB), and treat the metric value as epistemic uncertainty in predictions ([Roy & Oberkampf 2011](https://www.aoe.vt.edu/content/dam/aoe_vt_edu/people/faculty/cjroy/Publications-Articles/VVUQ-CMAME.Final-Accepted-FIGURES.pdf)).
6. **Keep calibration and validation data separate.** NASA-STD-7009B defines calibration as "tuning" toward a referent, distinct from validation. Track input and data pedigree.
7. **Make credibility evidence continuous and traceable.** Run the evaluation in CI and record SSP-Traceability-style metadata ([Ahmann et al. 2022](https://ecp.ep.liu.se/index.php/modelica/article/download/572/542)). Recommendation: fix RNG seeds for stochastic clutter and speckle, and version every configuration alongside results.
8. **Characterize uncertainty and robustness.** Run sensitivity analysis of results to inputs and parameters (NASA "Results Robustness" and "Uncertainty Characterization" factors; Magosi 2022 cites sensitivity analysis of radar model parameters by Ngo et al.).

---

## 6. Relevance to a W-band maritime scanning-radar simulator

### 6.1 Component-by-component mapping

| Component of current model | Where it sits in the field | What higher-fidelity work adds | Fitting validation |
|---|---|---|---|
| Host-engine ray hits (Gazebo/Embree) → geometry, occlusion | Same substrate as RadaRays (Embree/OptiX, Gazebo plugin) and ASVSim (ray casting) | Multi-bounce (RadaRays up to 4 reflections; Navtech double reflections are the documented miss); BRDF/BSDF materials | Time-synchronized polar images: SSIM/MI in ROI masks (RadaRays) |
| Per-vessel aspect RCS tables (sector-averaged) | Scattering-centre/phenomenological RCS, like semi-physical automotive models | Intra-sector fluctuation (Swerling, Poisson-scatterer RCS as in Magosi 2023); spatial extent across range cells; near-field effects at short range (Remcom). SBR+PO tables are the standard physical source (HFSS SBR+, Feko, WaveFarer) | Canonical PO vs analytic (sphere, plate, trihedral); per-aspect amplitude distributions from recordings (JSD/area metric) |
| Antenna pattern | Standard in all physical and semi-physical models | Elevation pattern interacting with the sea surface (±8° beam on MAS10 datasheet) | Azimuth spread of an isolated point target vs real |
| Free-space radar equation | Standard baseline | Over-sea propagation factor (Lloyd's mirror, roughness; `radarpropfactor`), the usual maritime multipath step | SNR vs range on a corner reflector or buoy against recordings |
| Measured range PSF / Hann FFT response | Same idea as RadSimReal's measured PSF and ASVSim's PSF convolution; a recognised substitute for signal-level simulation | Full IF/ADC simulation (Hirsenkorn, Ansys RTR, MATLAB `radarTransceiver`) only if DSP stages (interference, quantization, phase noise) matter | Range profile of an isolated reflector: mainlobe width and sidelobe levels |
| Sea clutter: GIT σ0 + compound-K | Textbook maritime approach (Ward 1981; GIT among the few σ0 models claimed valid to 100 GHz) | W-band data show spike-dominated, multi-mechanism clutter (Bragg/burst/whitecap). Spike-explicit models (KA, K+spike) or Pareto tails; texture spatial/temporal correlation; wave shadowing via a spectral surface | Amplitude CDF/CCDF per range band vs real (KS, JSD, Wasserstein, area metric); mean NRCS vs grazing angle against Stove 2014 / Rahman 2022 levels |
| Thermal noise | Standard | — | Noise-only regions: level and distribution vs real |
| 8-bit intensity mapping | Sensor-specific output stage | Saturation and compression (RadaRays future work) | Histogram of 8-bit values in matched ROIs |
| Removed: multipath, Doppler, weather | Multipath is the top automotive fidelity marker; maritime multipath is mainly the sea-surface propagation factor plus vessel–water double bounce | — | — |

### 6.2 Observations

- **The pipeline is a recognised hybrid.** Physical geometry is combined with a phenomenological RCS, sensor response and clutter, and it is close to RadSimReal and RadaRays in structure. In the field's terms it sits between "phenomenological" and "physical ray-based", at power/image output level.
- **Directly comparable prior art uses Navtech-class radars.** RadaRays, Weston 2020 and Radar Fields all model rotating Navtech FMCW sensors, so their metrics (SSIM/MI on polar images, task-level odometry or segmentation) transfer directly.
- **The sea clutter model is the least anchored piece at 77 GHz.** Only GIT/APL nominally extend to 100 GHz, and there are no peer-reviewed 77 GHz low-grazing-angle statistics. The nearest data are the 94 GHz St Andrews measurements and the reader's own recordings.
- **Validation methods that fit a non-coherent, image-output scanning radar:**
  - corner-reflector SNR-vs-range and PSF checks;
  - ROI-restricted DVM / JSD on intensity distributions, with repeatability measured first;
  - clutter CCDF comparison per range band;
  - SSIM/MI on synchronized polar frames as an image-level summary.
  
  Detection-level metrics from automotive work (point-cloud JSD) apply only after a CFAR/detector stage.

---

## 7. Gaps and unverified items

- ISO 21448, ISO 26262-8, UL 4600, IEC 62388 and DNV-ST-0033: full texts are paywalled or were not reached. Only secondary summaries were used, and clause-level claims are not made.
- The Schlager 2020 medium-fidelity definition, the IPG FAQ (404) and the Springer 2024 metric review body (paywall) were not read in full.
- GIT (Horst 1978), KA (Middleton 1999), Skolnik 1974 and the AESS sea clutter tutorial: original full texts were not reached. Constants and claims are from abstracts or secondary quotations.
- No peer-reviewed 77 GHz low-grazing sea clutter statistics were found, and no quantitative PPI-level validation of a maritime radar simulator was found.
- The Ansys GPU timing is from a 2020 vendor talk. Vendor accuracy claims (HFSS SBR+ "approach the gold-standard", 100× GPU) were not independently validated.

---

## References

1. Magosi Z.F., Li H., Rosenberger P., Wan L., Eichberger A. (2022). A Survey on Modelling of Automotive Radar Sensors for Virtual Test and Validation of Automated Driving. *Sensors* 22(15):5693. https://doi.org/10.3390/s22155693
2. Magosi Z.F., Eichberger A. (2023). A Novel Approach for Simulation of Automotive Radar Sensors Designed for Systematic Support of Vehicle Development. *Sensors* 23(6):3227. https://doi.org/10.3390/s23063227
3. Magosi Z.F., Wellershaus C., Tihanyi V.R., Luley P., Eichberger A. (2022). Evaluation Methodology for Physical Radar Perception Sensor Models Based on On-Road Measurements. *Energies* 15(7):2545. https://doi.org/10.3390/en15072545
4. Schlager B. et al. (2020). State-of-the-Art Sensor Models for Virtual Testing of ADAS/AD Functions. *SAE IJ CAV* 3(3). https://doi.org/10.4271/12-03-03-0018
5. Holder M., Rosenberger P., Winner H. et al. (2018). Measurements revealing Challenges in Radar Sensor Modeling for Virtual Validation of Autonomous Driving. IEEE ITSC. https://doi.org/10.1109/ITSC.2018.8569423
6. Ngo A., Bauer M.P., Resch M. (2021). A Multi-Layered Approach for Measuring the Simulation-to-Reality Gap of Radar Perception for Autonomous Driving. IEEE ITSC. https://arxiv.org/abs/2106.08372
7. Elster L., Staab J.P., Peters S. (2023). Making Automotive Radar Sensor Validation Measurements Comparable. *Appl. Sci.* 13(20):11405. https://doi.org/10.3390/app132011405
8. Elster L. (2024). Enhancing Radar Model Validation Methodology for Virtual Validation of Automated Driving Functions. Dissertation, TU Darmstadt. https://tuprints.ulb.tu-darmstadt.de/28962/1/Dissertation_Elster_20241222.pdf
9. Rosenberger P. et al. (2019). Towards a Generally Accepted Validation Methodology for Sensor Models – Challenges, Metrics, and First Results. https://www.tu-braunschweig.de/fileadmin/Redaktionsgruppen/Institute_Fakultaet_5/IFR/Dateien_EFS/Publikationen/TowardsAGenerallyAccepted.pdf
10. Oberkampf W.L., Roy C.J. (2011). A comprehensive framework for verification, validation, and uncertainty quantification in scientific computing. *CMAME*. https://www.aoe.vt.edu/content/dam/aoe_vt_edu/people/faculty/cjroy/Publications-Articles/VVUQ-CMAME.Final-Accepted-FIGURES.pdf
11. Ling H., Chou R.-C., Lee S.-W. (1989). Shooting and bouncing rays: calculating the RCS of an arbitrarily shaped cavity. *IEEE TAP* 37(2):194–205. https://doi.org/10.1109/8.18706
12. Kouyoumjian R.G., Pathak P.H. (1974). A uniform geometrical theory of diffraction for an edge in a perfectly conducting surface. *Proc. IEEE* 62(11):1448–1461. https://doi.org/10.1109/PROC.1974.9651
13. Song J., Lu C.-C., Chew W.C. (1997). Multilevel fast multipole algorithm for electromagnetic scattering by large complex objects. *IEEE TAP* 45(10):1488–1493. https://doi.org/10.1109/8.633855
14. Swerling P. (1960). Probability of detection for fluctuating targets. *IRE Trans. Inf. Theory* 6(2):269–308. https://doi.org/10.1109/TIT.1960.1057561
15. Ward K.D. (1981). Compound representation of high resolution sea clutter. *Electron. Lett.* 17(16):561–563. https://doi.org/10.1049/el:19810394
16. Ward K.D., Tough R.J.A., Watts S. *Sea Clutter: Scattering, the K Distribution and Radar Performance*, 2nd ed., IET. https://dx.doi.org/10.1049/pbra025e
17. Middleton D. (1999). New physical-statistical methods and models for clutter and reverberation: the KA-distribution and related probability structures. *IEEE JOE*. https://scilit.com/publications/40670cffc46ceeef6fc8ab84bdb7a267
18. Gregers-Hansen V., Mital R. (2012). An Improved Empirical Model for Radar Sea Clutter Reflectivity. NRL/MR/5310-12-9346; IEEE record https://manuscript.isc.ac/Inventory/49/1311760.htm
19. Horst M.M., Dyer F.B., Tuley M.T. (1978). Radar Sea Clutter Model. Int. Conf. Antennas & Propagation (IEE Pub. 169). Full text not reached.
20. Watts S., Rosenberg L. (2022). Challenges in radar sea clutter modelling. *IET RSN* 16(9):1403–1414. https://doi.org/10.1049/rsn2.12272
21. Stove A.G., Robertson D.A., Macfarlane D.G. (2014). Littoral sea clutter returns at 94 GHz. Radar 2014. https://doi.org/10.1109/RADAR.2014.7060308
22. Rahman S., Vattulainen A., Robertson D.A. (2022). Amplitude characteristics of littoral sea clutter data at K-band and W-band. IEEE RadarConf'22. https://doi.org/10.1109/RadarConf2248738.2022.9764262
23. Xu Q. et al. (2025). Characterization of 77 GHz Radar Backscattering from Sea Surfaces at Low Incidence Angles. *Remote Sens.* 17(1):116. https://doi.org/10.3390/rs17010116
24. Skolnik M.I. (1974). An Empirical Formula for the Radar Cross Section of Ships at Grazing Incidence. *IEEE TAES* 10(2):292. https://manuscript.isc.ac/Inventory/49/1121399.htm
25. Li C., Yang X., Ren H., Li S., Feng X. (2025). Marine Radar Target Ship Echo Generation Algorithm and Simulation Based on Radar Cross-Section. *JMSE* 13(2):348. https://doi.org/10.3390/jmse13020348
26. Hirsenkorn N. et al. (2017). A ray launching approach for modeling an FMCW radar system. IRS 2017. https://portal.fis.tum.de/en/publications/a-ray-launching-approach-for-modeling-an-fmcw-radar-system/
27. Mock A., Magnusson M., Hertzberg J. (2023/2025). RadaRays: Real-time Simulation of Rotating FMCW Radar for Mobile Robotics via Hardware-accelerated Ray Tracing. https://arxiv.org/abs/2310.03505 (IEEE RA-L DOI 10.1109/LRA.2025.3531689 listed on arXiv page)
28. Bialer O., Haitman Y. (2024). RadSimReal: Bridging the Gap Between Synthetic and Real Data in Radar Object Detection With Simulation. CVPR 2024. https://openaccess.thecvf.com/content/CVPR2024/html/Bialer_RadSimReal_Bridging_the_Gap_Between_Synthetic_and_Real_Data_in_CVPR_2024_paper.html
29. Weston R., Parker Jones O., Posner I. (2020). There and Back Again: Learning to Simulate Radar Data for Real-World Applications. https://arxiv.org/abs/2011.14389
30. Fidelis E.C. et al. (2023). Generation of Realistic Synthetic Raw Radar Data for Automated Driving Applications using GANs. https://arxiv.org/abs/2308.02632
31. Borts D. et al. (2024). Radar Fields: Frequency-Space Neural Scene Representations for FMCW Radar. SIGGRAPH 2024. https://arxiv.org/abs/2405.04662
32. Lesy B. et al. (2025). ASVSim (AirSim for Surface Vehicles). https://arxiv.org/abs/2506.22174
33. Hoydis J. et al. (2023). Sionna RT: Differentiable Ray Tracing for Radio Propagation Modeling. https://arxiv.org/abs/2303.11103
34. Lehnen M., Montebaur M., Elsaeid A. (2023). Validating NVIDIA DRIVE Sim Radar Models. NVIDIA Technical Blog. https://developer.nvidia.com/blog/?p=70950
35. NVIDIA. Omniverse Radar Extension docs. https://docs.omniverse.nvidia.com/kit/docs/omni.sensors.nv.radar/latest/radar_extension.html
36. Ansys. AVxcelerate Sensors datasheet. https://ansys.synopsys.com/content/dam/resource-center/datasheet/ansys-avxcelerate-sensors-datasheet.pdf ; HFSS SBR+ 2021 R2 blog https://www.ansys.com/blog/new-hfss-sbr-technology-in-ansys-2021-r2 ; NVIDIA GTC 2020 S21966 slides https://developer.download.nvidia.com/video/gputechconf/gtc/2020/presentations/s21966-ultra-fast-radar-simulation-for-radar-system-design-and-automotive-applications.pdf
37. Remcom. Skidmore G. (2021). Increasing Realism in Auto Radar Drive Scenario Simulation (EuMW 2021). https://www.remcom.com/hubfs/Blog%20Images/Remcom_Realism_Auto_Radar_Drive_Scenario_Modeling.pdf ; WaveFarer press release (2018) https://remcom.com/press-releases/remcom-announces-wavefarer-automotive-radar-simulation-software-for-drive-test-scenarios
38. Altair Feko documentation: overview https://help.altair.com/feko/topics/feko/user_guide/introduction/overview_feko_c.htm ; UTD https://help.altair.com/feko/topics/feko/user_guide/solver_solution_methods/utd_feko_c.htm
39. MathWorks: `seareflectivity` https://www.mathworks.com/help/radar/ref/seareflectivity.html ; `radarDataGenerator` https://www.mathworks.com/help/radar/ref/radardatagenerator-system-object.html ; `radarpropfactor` https://www.mathworks.com/help/radar/ref/radarpropfactor.html ; Maritime PPI example https://www.mathworks.com/help/radar/ug/simulate-maritime-radar-ppi.html ; Coastal surveillance example https://www.mathworks.com/help/radar/ug/simulate-a-coastal-surveillance-radar.html
40. dSPACE AURELION. https://www.dspace.com/en/pub/home/products/sw/experimentandvisualization/aurelion_sensor-realistic_sim.cfm
41. CARLA sensors reference. https://carla.readthedocs.io/en/latest/ref_sensors/
42. ASAM OSI: RadarSensorView::Reflection https://opensimulationinterface.github.io/osi-antora-generator/asamosi/latest/gen/structosi3_1_1RadarSensorView_1_1Reflection.html ; high-fidelity workshop https://www.asam.net/conferences-events/detail/proposal-workshop-asam-osi-for-high-fidelity-sensor-simulation/
43. NASA-STD-7009B (2024). Standard for Models and Simulations. https://standards.nasa.gov/sites/default/files/standards/NASA/B/1/NASA-STD-7009B-Final-3-5-2024.pdf
44. DoDI 5000.61 (2024). DoD Modeling and Simulation VV&A. https://www.esd.whs.mil/Portals/54/Documents/DD/issuances/dodi/500061p.pdf
45. Ahmann M., Le V.T., Eichenseer F., Steimann F., Benedikt M. (2022). Towards Continuous Simulation Credibility Assessment. Modelica Conf. https://ecp.ep.liu.se/index.php/modelica/article/download/572/542 (cites Heinkel H.-M., Steinkirchner K. (2022), Credible Simulation Process Framework, Bosch/PROSTEP tech. rep.)
46. Koopman P., Laplante P. (2023). UL 4600: What to Include in an Autonomous Vehicle Safety Case. *IEEE Computer* 56(5):101–104. https://users.ece.cmu.edu/~koopman/pubs/Koopman2023_UL4600_Safety_Case.pdf
47. Döring B.J. et al. (2012). Point-target SAR simulator paper, EUSAR 2012 (exact title not verified; content per search excerpt). https://elib.dlr.de/74806/1/2012_EUSAR_PT-SAR-Simulator_Doering_r3.pdf
48. openEMS docs https://docs.openems.de/intro.html ; POFACETS https://www.mathworks.com/matlabcentral/fileexchange/50602-pofacets4-3 ; RadarSimPy https://github.com/radarsimx/radarsimpy ; RadaRays ROS https://github.com/uos/radarays_ros ; gz-sensors https://github.com/gazebosim/gz-sensors ; Sionna RT https://github.com/NVlabs/sionna-rt
49. Navtech MAS10 technical data sheet V1.5 (reference sensor parameters). https://navtechradar.com/wp-content/uploads/2025/04/MAS10-TECHNICAL-DATA-SHEET-A4-V1.5.pdf
