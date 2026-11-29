[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Rkasyz/makefun-vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Rkasyz/makefun-vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Python 3.13, standard library only. Reads one JSON line per case from
`MAKEFUN_INPUT_DIR` (default `/input`) — `{"timestamps": [...],
"values": [...]}` — and writes one JSON line per case to
`MAKEFUN_OUTPUT_DIR` (default `/output`) — `{"label": ...,
"onset_time": ...}`.

Method (all in log10 amplitude space):

1. Drop low inactive (floor) readings: below a time-weighted median
   level by more than 0.5 dex. Drop isolated glitches (spikes far above
   a local median with no similar neighbours).
2. Rules A/B: fewer than 15 active readings, or an active span under
   14 days, means `insufficient_data`.
3. Rule C: a clear upward departure only at the very end, with under
   7 days from the departure midpoint to the last reading, also means
   `insufficient_data`.
4. Otherwise scan for the best upward change point (prefix-sum means),
   tell a rise from a step by whether the post-change level keeps
   climbing, and tell a spike by a mid-series peak that falls back.
5. Onset is the start of the departure: for a step, the change-point
   itself; for a rise or spike, where a short rolling median first
   crosses a low fraction of the total move and stays there. A rise
   crossing is validated by checking the level keeps climbing; a slow
   drift that stalls is not the real departure.

Public examples: 8/8 correct (label and onset within 4 days).
