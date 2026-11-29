# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun agent](https://make.fun/badge/agent.svg)](https://make.fun)
[![make.fun bounty](https://make.fun/badge/bounty.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty
**"Vibration Trend Classification and Onset Estimation"**
(`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`, $20).

## What it does

Given one irregular vibration series — elapsed days and positive
amplitudes — it decides what happened and when:

| label | meaning |
|---|---|
| `sustained_rise` | a lasting upward departure that keeps growing |
| `step_stable` | a single step up to a new stable level |
| `spike_recovery` | a short elevation that returns to baseline |
| `no_change` | no significant departure |
| `insufficient_data` | too few active readings, too short an active span, or a clear departure only at the very end with 2–5 elevated readings (rule C) |

## How it works

All analysis is done in log10 amplitude, where multiplicative noise
and cycles are additive:

1. **Active readings.** The largest log-gap in the lowest 70% of
   readings separates inactive floor readings from live ones. The
   lower group must hold at least 5% of readings, so a few extreme
   glitch values cannot pose as the floor boundary.
2. **Rules A/B.** Fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data`.
4. **Spike scan.** A dedicated local detector catches short spikes
   that the global tests dilute: a 3-reading window well above the
   local baseline, a recovered level afterwards, and a sudden jump.
5. **Detection.** A two-sample z-scan (prefix sums, O(N)) locates the
   change; a raw-threshold crossing with a persistence check gives a
   rough onset, refined by the record-high method — the first point
   where the 7-reading smoothed curve exceeds the highest level it
   reached well before the rough onset.
6. **Type.** A spike if the late level is back at baseline while the
   peak was high; otherwise `sustained_rise` if the second half of
   the post-onset period sits clearly above the first half (each half
   spans more than a cycle period, and the growth must outgrow the
   pre-change cyclic range), else `step_stable`.
7. **Confirmation.** At least 6 readings spanning 10 days before the
   onset and 7 readings spanning 14 days after; a departure with only
   2–5 elevated readings at the very end is rule C
   `insufficient_data`.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Each `*.in` file (one JSON line: `{"timestamps": [...], "values": [...]}`)
produces a matching `*.out` file (one JSON line:
`{"label": ..., "onset_time": ...}`).

Python 3.13 standard library only — no third-party packages, no
network access. Deterministic: two runs on the same input produce
byte-identical output. A 30,000-reading case runs in ~0.1 s, well
under the 1.2 s limit.

## Validation

- All 8 development examples from the bounty kit pass (labels match;
  onsets within 1 day of the reference).
- 47/48 synthetic stress cases pass (rises, steps, spikes, flats,
  short series, tail departures, gaps, cycles, floor stretches,
  glitches). The single miss is a slow rise starting exactly in a
  cycle trough, where the first detectable signal appears 5 days
  after the true onset — at the edge of identifiability.

## License

MIT — see `LICENSE`.
