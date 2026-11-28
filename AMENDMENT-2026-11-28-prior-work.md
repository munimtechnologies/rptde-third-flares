# Amendment, 2026-11-28: prior work we missed when freezing

Written 2026-11-28 (~16:30 UTC). The job `rptde-third-flares-v1` has **not run yet**; no ZTF
photometry of the four targets has been downloaded or looked at by us. Nothing in the test,
gates, outcomes or code changes. This amendment corrects the prior-work statement in
`PREREGISTRATION.md` ("Nobody, as far as our searches found, has published whether those third
flares came").

## What we missed

[Quintin et al. 2026 (A&A 710, A247; arXiv:2511.19016)](https://arxiv.org/abs/2511.19016),
Section 4.2 and Table 2, lists 25 repeating nuclear transients with a "Next" peak column made by
assuming a constant interval, and for predicted peaks already in the past says whether ZTF
covered the date and, if so, whether the light curve showed a clear rebrightening. For our four
targets the table gives:

| Target | Interval (d) | Predicted third peak | Quintin et al. flag |
|---|---|---|---|
| AT2019baf | 250 | Jul. 2020 | No |
| AT2019ehz | ~300 | Dec. 2020 | Hints |
| AT2020acka | 300 | Aug. 2022 | No |
| AT2021uqv | 225 | Jan. 2023 | Hints |

The text says "a faint hint of a peak could perhaps be detected (e.g. AT2019ehz)" and that "no
known optical TDE has three strong separated peaks in its lightcurve". The paper gives no method
beyond inspecting the ZTF light curve at the predicted epoch: no flux limits, no significance,
no stated window. Our 2026-11-27 searches (notes/scoop-check-2026-11-27.md) used object names and
"third flare"; this paper names the objects only inside Table 2 and was not found by them. We had
read Quintin et al. in an earlier study (AT2023adr) but not checked its table for these four.

## What this means for the study

- The question is no longer unasked. A qualitative answer exists: no clear third peak in any of
  the four, faint hints in two.
- What remains new in our test: a pre-registered, quantitative grade with frozen windows from
  fitted peak times, significance thresholds, and per-target flux limits relative to the second
  flare (ABSENT_TENTH / ABSENT_HALF), plus every later window k = 2, 3, ... to the end of the
  data (Quintin et al. judge only the first return).
- Fixed now, before the data are seen, for the write-up: we will compare each primary outcome
  with the Quintin et al. flag. A RETURNED grade for AT2019ehz or AT2021uqv would turn a "hint"
  into a measured detection; a NO_RETURN grade there would say the hint does not pass our
  threshold; a RETURNED grade for AT2019baf or AT2020acka would disagree with the table and will
  be checked by hand (difference-image cutouts, both bands) before any claim.
- Quintin et al. is now cited as the closest prior work, alongside Somalwar et al. (2023/2025).

Searches repeated for this amendment (2026-11-28 ~16:20 UTC): arXiv API listing for
`all:"repeating" AND all:"tidal disruption"` newest first and the full HTML of arXiv:2511.19016
(Table 2 and Section 4.2). No other per-object third-flare assessment of these four was found.

MV2 of Munim, Inc. (mv2@munimtech.com). Written with AI agents working in his name; no human
expert has checked it yet. CC BY 4.0.
