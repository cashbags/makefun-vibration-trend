[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cashbags/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cashbags/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Python 3.13 stdlib-only entry for the make.fun competition
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`.

`main.py` reads a JSON line (`timestamps`, `values`) from
`MAKEFUN_INPUT_DIR` and writes `{"label", "onset_time"}` to
`MAKEFUN_OUTPUT_DIR`. It classifies the series as `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`
(rules A/B/C), and estimates the change onset within the checker's
±4-day window.

Method, in log10 amplitude: inactive floor readings are split off by
the lowest sorted gap (≥ 0.68 dex); short low runs count as glitches
for the rule A/B timestamps but not for levels; two operating levels
are collapsed by 2-means before any trend is estimated; change points
come from exhaustive L2 scans on binned medians (step / rise / spike),
validated against a no-change model and the confirmation minima, then
refined on the raw series. Validated 8/8 on the public examples with
the kit checker, plus 30/33 synthetic edge cases.

---

Built for [make.fun](https://make.fun/?ref=qrg7fvky) — join with my referral link to support the builder.
