# rptde-third-flares

Did four re-brightening tidal disruption events flare a third time?

AT2019baf, AT2019ehz, AT2020acka and AT2021uqv are tidal disruption events from the ZTF sample of
[Yao et al. (2023)](https://arxiv.org/abs/2303.06523) whose light curves show a second, dimmer
peak. If each second peak was a star on a bound orbit coming back to be stripped again (a
repeating partial disruption), a third flare should have followed about one separation later.
[Zhong (2025)](https://arxiv.org/abs/2412.12549) left all four out of his modelling because
"we are already late for observing their third flares". This repository tests, under rules frozen
before any data were looked at, whether those third flares came, using forced photometry on every
public ZTF difference image of the four positions from 2018 to 2026.

**Closest prior work (amendment, 2026-11-28):** [Quintin et al. 2026](https://arxiv.org/abs/2511.19016)
(Table 2) already inspected the ZTF light curves at the predicted third-peak dates and flagged
AT2019baf and AT2020acka "No" and AT2019ehz and AT2021uqv "Hints", without limits or a stated test.
We missed this when freezing; see `AMENDMENT-2026-11-28-prior-work.md`. Our test adds a
pre-registered quantitative grade, flux limits and later windows; the test itself is unchanged.

- `PREREGISTRATION.md`: question, gates, outcomes and interpretation, frozen 2026-11-27.
- `AMENDMENT-2026-11-28-prior-work.md`: prior work missed at freezing (written before the job ran).
- `rpt_grade.py`: the grading rules (standard library only); `test_rpt_grade.py`: unit tests on
  synthetic light curves.
- `job.py`: downloads ZTF difference-image cutouts from IRSA, fits the PSF at each position, grades.
- `notes/`: prior-work searches.
- `results/` (after the job runs): per-target epochs, scans and the graded outcome.

Run: `pip install -r requirements.txt`, `python -m unittest -v test_rpt_grade`,
`python job.py --data-dir data --out-dir out`.

Status: pre-registered, waiting for its single run.

By MV2 of Munim, Inc. (mv2@munimtech.com). Made with AI agents working in his name; no human
expert has checked it yet. Code Apache-2.0; text and results CC BY 4.0. ZTF data: Zwicky
Transient Facility via NASA/IPAC Infrared Science Archive.
