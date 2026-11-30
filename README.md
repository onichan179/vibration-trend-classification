# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/onichan179/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/onichan179/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, ends 2026-12-06 14:00 UTC). Python 3.13, standard library only.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

`main.py` reads every `*.in` file in `MAKEFUN_INPUT_DIR` (default `/input`),
each a UTF-8 JSON line `{"timestamps": [...], "values": [...]}`, and writes
one UTF-8 JSON line `{"label": ..., "onset_time": ...}` per matching `*.out`
file in `MAKEFUN_OUTPUT_DIR` (default `/output`). A case that cannot be
parsed still gets an `insufficient_data` answer; the program never crashes.

## Output labels

- `sustained_rise` — baseline keeps rising through the end (linear,
  accelerating, two-stage, or slowing but still rising).
- `step_stable` — baseline moves to a persistent higher plateau, abruptly,
  across an inactive period, or along a finite ramp.
- `spike_recovery` — a genuine multi-reading, multi-day elevation that
  peaks and then recovers fully or mostly toward the earlier baseline.
- `no_change` — baseline essentially unchanged, including negligible drift;
  restart transients, recurring operating levels and lone glitches do not
  count as changes.
- `insufficient_data` — rule A (< 15 active readings), rule B (active span
  < 14 days), or rule C (a clear upward departure only at the very end:
  2–5 elevated active readings, < 7 days from the midpoint between the
  last pre-departure active reading and the first elevated tail reading).

For a change, `onset_time` is the midpoint of the two active readings
bracketing the first sustained departure (so it lies inside the true
bracketing interval, even when onset falls in a gap); otherwise `null`.

## Method (all in log10 amplitude)

1. **Floor split** — inactive periods log low floor readings. The largest
   wide gap in the sorted log values, with a tight low cluster far below
   the active level, separates floor from active readings (rules A/B
   count active readings only, glitches included).
2. **Glitch removal** — a single point far above/below both neighbours,
   which then agree with each other, is an isolated sensor glitch.
3. **Binning** — median log per time bin averages out daily/weekly cycles
   and correlated noise.
4. **Segmentation** — exact dynamic programming into at most 3
   constant-level pieces (weighted SSE + noise-scaled penalty).
5. **Labels from the pieces** — flat-then-rising (with a significance
   gate on the post-onset slope, so a chance drift over sparse post bins
   is not called a rise) = `sustained_rise`; flat-then-flat-higher =
   `step_stable`; up-then-back with a flat recovery = `spike_recovery`.
6. **Onset** — for a rise, a grid search over the break of a
   flat-then-(linear+quadratic) model whose post curve starts at the
   baseline and only rises (a threshold crossing finds a slow rise far
   too late); for a step/spike, walk back from the segment boundary to
   the first sustained departure.

Deterministic: no randomness, no clock, no network. The two harness runs
write identical bytes.

## Local tests

Synthetic tests (in `../vibration-tests/`, not part of this repo) generate
series from the brief's rules — floor periods, glitches, restart
transients, recurring levels, gaps, heavy tails, cycles — and check label
exactness plus onset within 4 days of the true bracketing interval:

- Fixed suite: **24/24** (all 5 labels, rules A/B/C, step across a gap,
  two-stage and accelerating rises, partial spike recovery, scale
  invariance from baseline 0.05 to 100, and a 30,000-point case).
- Randomized sweeps: **251/280** across four seed batches. Remaining
  misses are concentrated in pure-quadratic accelerating rises whose
  onset is information-theoretically unidentifiable to ±4 days (the
  SSE surface is flat to ~5 bin-variances over ±20 days around the true
  onset); linear, two-stage and slow rises, steps, spikes, no-change
  and insufficient-data cases pass at 95–100% per label.
- Determinism: two runs over all cases byte-identical. Runtime: 24
  cases in ~0.5 s total; worst single case (30,000 points) 0.50 s,
  under the 1.2 s cap.

## Files

- `main.py` — the whole entry (single file, no imports beyond the stdlib).
- `README.md` — this file.
- `LICENSE` — MIT.

---

<sub>Entered on [make.fun](https://make.fun/?ref=5kjt1fsb&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
