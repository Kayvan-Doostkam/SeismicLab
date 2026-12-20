![SeismicLab 4.2 — Kayvan Doostkam](docs/images/banner.png)

# SeismicLab 4.2

![Python](https://img.shields.io/badge/Python-3.11-347ca5) ![Code license](https://img.shields.io/badge/Code-MIT-217361)

Compare three hypothetical ten-story shear buildings under one horizontal acceleration history. Local browser panel, English by default; select فارسی for Persian. Plot and video captions remain English.

[راهنمای فارسی](README_FA.txt) · [Data provenance and terms](DATA_SOURCES.md) · [MIT](LICENSE)

[Theory](docs/THEORY.md) · [Numerical checks](docs/VALIDATION.md) · [Interface](docs/images/interface.png) · [Peak drift](docs/images/peak_drift.png) · [Citation](CITATION.cff) · [Changes](CHANGELOG.md)

<p align="center"><img src="docs/images/demo.gif" width="432" alt="Synthetic motion: three ten-story shear models in a rotating view"></p>

The animation uses [synthetic input](examples/synthetic_motion.csv), not a historical earthquake. Compare the three responses, not the safety of real buildings. Motion is visually amplified.

## Quick start from a terminal

From the extracted project directory in a writable location:

```sh
python -m pip install -r requirements.txt
python SeismicLab4.py
```

Conda alternative: `conda env create -f environment.yml` then `conda activate seismiclab` and `python SeismicLab4.py`. For an existing Spyder installation, follow the instructions below instead.

## First run in Spyder

1. Extract all files into a writable directory. Use Python 3.11. In the Spyder IPython console run `%pip install numpy scipy Pillow imageio-ffmpeg` and restart the kernel. Alternatively use `python -m pip install -r requirements.txt` in your Python environment.
2. Open `SeismicLab4.py`, press F5 and keep Spyder running. If necessary copy the printed http://127.0.0.1 address. Use one tab. The synthetic preview works offline after setup.
3. Optional: open **Station records**, review [terms](DATA_SOURCES.md), then confirm the download. Progress counts completed attempts, not bytes. Check each file's status. Retry missing files or use `download_records.py` as a CLI fallback. Only then select Recorded motion. No station data is bundled.
4. Choose a motion and preview it. Shading marks the interval between 5% and 95% of cumulative Arias intensity. PGA is the largest absolute acceleration in g. Pick a view and optionally MP4. For a quick video try 10×. Speed changes playback only and can hide peaks.
5. Select Run analysis & save. The stage-weighted percentage is not a time estimate. Wait for 100% and the path. Use Exit before rerunning F5. If interrupted, disregard folders without READY.txt. For export failures check disk space, write permissions and imageio-ffmpeg; try images only.

## Input choices

Raw uses one component, not an event-wide intensity. Scaling multiplies the entire history by target PGA / original PGA without changing time. The Mw option uses a simplified median PGA estimate (Bindi et al. 2014, Rhyp, strike-slip, https://doi.org/10.1007/s10518-013-9525-5). Enter horizontal distance and depth in km, Vs30 in m/s. The 4–7.6 software limit applies to the estimator, not direct playback of Tohoku. This does not simulate a site-specific earthquake. Synthetic mode uses enveloped band-pass noise; keep the seed fixed to reproduce a scenario.

Import a four-header-line AT2 in g or uniform CSV headed `time_s,ag_g` (seconds, g). Use 10–150000 samples, dt 0.001–0.05 s, duration ≤400 s, file ≤6 MB. No automatic baseline correction or free-vibration tail. Each run uses the same motion for A/B/C. Repeat for another record.

## Interpretation

A = RC frame, B = steel frame, C = steel BRB frame. These labels represent assumed parameters, not calibrated designs. stories.csv runs bottom to top: tonnes, MN/m, MN and post-yield stiffness ratio. Story height 3.2 m. Ten translational DOFs, bilinear kinematic hardening, fixed initial-modal damping (5%), average-acceleration Newmark with Newton iteration. No torsion, strength degradation, P-Delta, fracture or collapse model. Perspective is illustrative. Do not infer damage, compliance or real system rankings.

In `results/<timestamp>/` inspect checks.txt first. Review time-step sensitivity if the maximum drift-envelope difference exceeds 1% of the largest finer-step drift or any yield flag changes. Agreement does not validate physics. READY.txt indicates file checks only. run.json, motion.csv and stories.csv document inputs. Histories include relative displacements, interstory drift ratios (%) and base shear. story_results.csv summarizes peaks; events.csv reports first crossings, not code limits. Amber means previously yielded. peak_frame.png shows one instant; peak_drift.png combines maxima from potentially different instants. Optional comparison.mp4 is portrait 1080×1350.

## Reproduce the demo

Use Synthetic motion, seed 42, PGA 0.35 g, 30 seconds, rise 4 s, fall 12 s, band center 2 Hz. Select Rotating, MP4 and 5× playback. Compare [the reference log](docs/checks.txt). The GIF is a reduced excerpt. For identical input samples across library versions import the example CSV instead.

## Sources and licensing

El Centro: OpenSees Peknold example. Kobe and Sendai: Japan Meteorological Agency NS data. Loma Prieta: secondary FEMA P695 collection mirror, **not independently matched to PEER samples**. See DATA_SOURCES.md and download_records.py for exact links. MIT covers original code and UI only. Fonts: see assets/OFL-*.txt. Do not publish third-party motions or derived histories without checking rights. Run `python -m unittest discover -s tests` from the project directory for smoke tests.
