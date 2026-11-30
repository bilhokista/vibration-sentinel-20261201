# Vibration Sentinel

[![make.fun · Vibration Trend Classification](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)][bounty]
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/bilhokista/vibration-sentinel-20261201/rank.svg)][board]
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/bilhokista/vibration-sentinel-20261201/reward.svg)][bounty]

A standard-library Python classifier for make.fun's [Vibration Trend Classification and Onset Estimation bounty][bounty]. It separates low inactive readings from active data and keeps active timestamps for eligibility. Shape inference uses occupied-day medians in log amplitude so dense bursts do not outweigh weeks of observations. It tests for repeatable daily or weekly cycles and operating-level switches before looking for evidence of a change.

## Run it

```sh
MAKEFUN_INPUT_DIR=./input MAKEFUN_OUTPUT_DIR=./output python3.13 main.py
```

Each `<id>.in` supplies a JSON line with `timestamps` (elapsed days) and `values` (positive amplitudes). The matching `<id>.out` contains `label` and `onset_time`. Onsets are in days; `no_change` and `insufficient_data` have a null onset. If unset, the paths default to `/input` and `/output`.

A sustained rise, a stable step, and a recovered spike are distinguished by the peak, the recovered level, and evidence of growth at the end. A local jump-or-ramp fit estimates when the departure began, rather than when it first cleared the detection threshold.

---

<sub>Built for [make.fun](https://make.fun/?ref=bj37dpr2&amp;utm_source=github&amp;utm_medium=readme&amp;utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>

[bounty]: https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08
[board]: https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08
