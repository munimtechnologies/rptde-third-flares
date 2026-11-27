# Pre-registration: did the four re-brightening ZTF TDEs flare a third time?

Frozen 2026-11-27 (UTC), before any ZTF photometry of the four targets was downloaded or looked
at by us. By MV2 of Munim, Inc. (mv2@munimtech.com). Designed and coded with AI agents working in
his name; no human expert has checked it yet. Licence: Apache-2.0 (code), CC BY 4.0 (text, results).

## The gap this closes

Yao et al. (2023, ApJL 955, L6; arXiv:2303.06523) fitted four TDEs of their ZTF sample with a
secondary peak on top of the decline: **AT2019baf, AT2019ehz, AT2020acka and AT2021uqv**.
Zhong (2025, ApJ; arXiv:2412.12549) modelled re-brightening TDEs as repeating partial disruptions
of a star on a bound orbit, and predicted dated third flares for AT2022dbl and AT2023adr. For
these four he wrote: *"we are already late for observing their third flares, so we also exclude
them from our analysis."* Nobody, as far as our searches found (notes/scoop-check-2026-11-27.md),
has published whether those third flares came. ZTF kept observing all four positions until 2026,
so the data to answer it are public.

If a star on a fixed orbit made flare 2, a third flare should follow about one flare-1 to
flare-2 separation after flare 2. A return would make these the first rebrightening TDEs whose
repetition is confirmed by a third flare; a clean absence in all four would count against the
fixed-orbit partial-disruption reading of the re-brightening class (or mean the stars did not
survive, see Interpretation).

## What we already knew when freezing (disclosure)

- TDECat (arXiv:2506.05476, Table 2) lists AT2019ehz and AT2020acka with flare separations of
  ~300 d, second flares dimmer; it does not list AT2019baf or AT2021uqv as repeaters. Arcavi &
  Wevers (2026, arXiv:2609.33809) exclude AT2019ehz, AT2020acka and AT2021uqv from their repeater
  list for lack of quiescence between flares.
- Velez et al. (2026, arXiv:2611.15875) describe AT2019ehz's "very dim second optical flare ~300
  days after the initial optical flare" and a second radio flare ~1545 d after discovery; they do
  not analyse later optical data.
- Somalwar et al. (2023/2025, arXiv:2310.03782) ran forced photometry on all ZTF TDEs of the Yao
  sample to search for rebrightenings on ~year timescales up to about June 2023 and name only
  AT2020vdq (and AT2021mhg, a TDE followed by a SN Ia). They do not discuss these four, do not
  test the dates a fixed orbit implies, and give no per-object limits. Our test is therefore the
  first explicit one, but a strong third flare before mid-2023 would probably have been noticed;
  we expect the most informative part to be the limits, and the cycles after mid-2023.
- We have not opened any light curve (ALeRCE, Lasair, TNS, IRSA) of the four targets.

## Data

Public ZTF difference images at IRSA (IBE), every g and r science exposure since MJD 58194
covering each position, with infobits < 33554432, maglimit >= 19.5, seeing <= 4". PSF-fit
difference flux (microJansky) at the Yao et al. position, as in job.py. Each field/CCD/quadrant/
filter "key" has its own reference image; every fit has one free offset per key. Positions,
redshifts and first-flare peak times t1: Yao et al. Tables 3-4 (rpt_grade.TARGETS).

## Model

Flare template: Gaussian rise (20 d) and exponential decay (50 d), observed frame, unit peak.
Every amplitude is a weighted least-squares fit; its error is scaled by sqrt(chi2_red) when > 1,
after one pass removing points more than 5 scaled sigma from the fit.

## Gates (per target, per band; graded band is ZTF g)

- **G1** flare 1 recovered: template at t0 in t1 +- 15 d, fit over t1-300 to t1+60 with key
  offsets (keys need >= 3 points before t1-60), S = A/sigma >= 10.
- **G2** flare 2 recovered (positive control): template at t0 scanned over t1+40 to t1+500 d,
  fit over t1+20 to t1+900 with key offsets and a free decline (power laws of index -5/3 and
  -5/12 from t1-30, exponentials with 30, 60, 120 d from t1). Best S >= 5, A > 0, and not within
  2 d of the scan edge. This sets t2 (peak time) and A2 (amplitude). D = t2 - t1.
- **G3** where TDECat gives the separation (AT2019ehz, AT2020acka: 300 d), |D - 300| <= 100 d.
A failed gate makes that target UNGRADABLE. If a gate fails for a reason we can fix (a code
bug, a data problem), we fix it, rerun as a new version, and say so.

## Test: the k-th return under strict periodicity

Window k: centre t2 + kD, half-width max(15 d, 0.15 D). Fit range [lo-200, hi+300] with key
offsets, a linear trend and, while its decay still exceeds 1% of its peak at the start of the fit
range, a free-amplitude template at t2 (the decay of flare 2). Keys are used
only if they have >= 3 points in the side ranges [lo-200, lo-50) and (hi+150, hi+300]. Evaluable
if those side ranges hold >= 5 points each and [lo, hi+50] holds >= 8. Scan t0 over [lo, hi] in
1-d steps; R = A/A2.
- **SEEN**: best S >= 5 and R >= 0.10.
- **ABSENT_TENTH**: max over t0 of (A + 3 sigma)/A2 < 0.10.
- **ABSENT_HALF**: max over t0 of (A + 3 sigma)/A2 < 0.50.
- **INCONCLUSIVE**: otherwise. **NOT_EVALUABLE**: sampling rules not met.

**Primary outcome per target** = window k = 1: RETURNED / NO_RETURN_TENTH / NO_RETURN_HALF /
INCONCLUSIVE / NOT_EVALUABLE / UNGRADABLE. **Population** (g band): SOME_RETURNED if any target
RETURNED; NONE_RETURNED if every gradable target is NO_RETURN_HALF or better; otherwise
NONE_SEEN_SOME_INCONCLUSIVE; NOT_GRADABLE if none is gradable.

Reported, not graded: every later window k = 2, 3, ... to the end of the data; the same windows
with a quadratic trend; an "any later flare" scan (t0 every 2 d from t2 + D/2 to 100 d before the
last epoch, local fit as above); the r band.

## Interpretation, fixed in advance

- RETURNED in a target: evidence that its re-brightening is a repeating partial disruption on a
  bound orbit; the timing offset and R are compared with Zhong's model class (third flare dimmer).
- NO_RETURN: either the re-brightening was not an orbital return (Zhong's alternative of delayed
  accretion, or disc variability), or the orbit changed by more than 15% of D, or the star did
  not survive the second pass (Bandopadhyay et al. 2026, arXiv:2603.04559, find low-mass stars are
  destroyed within a few orbits). We will not claim the rpTDE reading is ruled out.
- A limit is only as deep as A2: for a dim flare 2, ABSENT_HALF is a weak statement, and we will
  say so in flux units too.

## Running

`python -m unittest -v test_rpt_grade` then `python job.py --data-dir /data --out-dir /out`.
The job runs once; its output is committed unchanged under `results/v0.1.0/`.
