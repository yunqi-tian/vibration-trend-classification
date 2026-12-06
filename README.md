# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/yunqi-tian/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/yunqi-tian/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, winner takes all).

`main.py` (Python 3.13, standard library only, no network, deterministic)
reads every `*.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) — one UTF-8
JSON line `{"timestamps": [...], "values": [...]}` — and writes one
`{"label": ..., "onset_time": ...}` JSON line per file to
`MAKEFUN_OUTPUT_DIR` (default `/output`) with the same stem.

## Method

1. **Active vs inactive:** in log space, the low inactive floor is a cluster
   far below the active level, so the largest log-gap in the lower part of
   the sorted values (guarded against mistaking a big step for a floor)
   splits floor readings out. Rules A/B (fewer than 15 active readings, or
   an active span under 14 days) are applied on the active readings.
2. **Glitches:** an isolated reading far from agreeing neighbours is
   ignored for levels (but kept for the A/B counts and spans).
3. **Baseline:** the densest narrow cluster among the earliest active
   readings (falling back to a trimmed median when a strong cycle spreads
   the window); noise is judged from successive differences and from the
   one-sided wander of rolling medians, so transients and cycles do not
   inflate it.
4. **Change detection:** the earliest index whose next seven same-segment
   readings are clearly elevated *and* stay elevated later (so a brief
   restart transient is not a departure). Windows never straddle a long
   inactive gap. Onset is refined to the first reading whose centred
   5-point median is elevated, with a local pre-onset baseline re-check
   and a re-anchor step that skips a spurious early noise crest.
5. **Classification:** a confirmed change needs >=6 pre-onset readings
   spanning >=10 days and >=7 post-onset readings spanning >=14 days,
   otherwise it is `insufficient_data` (rules C / ambiguous zone). A
   confirmed change is a `spike_recovery` if the post-onset level ends
   well below its peak (with a restart-transient guard), a
   `sustained_rise` if the middle third of the post-onset span keeps
   climbing into the last third, otherwise `step_stable`. Anything else
   is `no_change`.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

## Results

Passes all 8 public examples (labels and onsets within the checker's
±4-day bracket), and 61/72 synthetic cases covering every label, rules
A/B/C, and glitch / restart-transient / gap / weekly-cycle effects
(the remaining synthetic misses are onset estimates on very slow
0.02 log/day rises, where the departure only becomes detectable days
after the true onset). A 30,000-point case runs in ~0.2 s, well inside
the 1.2 s cap.
