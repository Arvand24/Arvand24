# Pan-Tompkins R-Peak Detector (from scratch)

A step-by-step implementation of the classic Pan-Tompkins QRS detection algorithm for ECG, evaluated against a simple fixed-threshold detector. Detecting R peaks is the first step for heart rate, heart-rate variability and arrhythmia analysis.

![pipeline](pipeline.png)

## Pipeline
1. **Band-pass 5-15 Hz** (Butterworth, zero-phase): keeps QRS energy, removes baseline drift and most noise.
2. **Five-point derivative**: emphasises the steep slopes of the QRS.
3. **Squaring**: makes everything positive and amplifies large slopes.
4. **Moving-window integration (150 ms)**: merges each QRS into one broad bump.
5. **Adaptive thresholds**: running estimates of signal-peak and noise-peak levels set the threshold, which updates after every peak. Includes a 200 ms refractory period, a T-wave check (slope comparison) and search-back with a lower threshold when a beat seems to be missing.
6. **Refinement**: the integrator lags the QRS, so the R peak is located as the maximum in the band-passed signal just before the detected bump.

Only the filter design and application use SciPy; every other step is plain NumPy.

## Evaluation
Synthetic ECG (known R positions; P, Q, R, S, T waves, heart-rate variability, baseline drift, 50 Hz hum, white and muscle-like noise). 120 s per test, 360 Hz, a detection counts as correct within 150 ms of the true beat. "PT" = this implementation, "simple" = band-pass plus a fixed threshold at 50% of the maximum.

**A) Increasing noise**
| White / muscle noise | PT sens / PPV | Simple sens / PPV |
|---|---|---|
| 0.05 / 0.00 | 100% / 100% | 100% / 100% |
| 0.10 / 0.10 | 100% / 100% | 100% / 100% |
| 0.15 / 0.15 | 100% / 98.6% | 100% / 100% |
| 0.20 / 0.20 | 100% / 93.9% | 100% / 100% |
| 0.25 / 0.30 | 100% / 53.1% | 97.8% / 97.8% |

**B) Slowly changing beat amplitude (low noise)**
| Amplitude drift | PT sens / PPV | Simple sens / PPV |
|---|---|---|
| 0.00 | 100% / 100% | 100% / 100% |
| 0.50 | 100% / 100% | 64.8% / 100% |
| 0.70 | 95.7% / 100% | 56.1% / 100% |
| 0.85 | 74.8% / 100% | 52.5% / 100% |

## Findings
- **Adaptive thresholds win when amplitude changes.** A fixed threshold misses small beats (sensitivity drops to about 52-65%), while Pan-Tompkins follows the signal level.
- **Pan-Tompkins loses in very heavy, stationary noise.** Noise peaks start to look like beats and the adaptive threshold drifts down, so false positives rise (PPV 53% at the highest noise). The fixed threshold is better there because this synthetic noise never changes in level. Real recordings change in both ways, which is why real systems add extra rules.
- Neither detector is "best" in general; the right choice depends on the kind of signal quality problems expected.

## Complexity
All steps are O(N) in the number of samples N (filtering, derivative, squaring, integration, one pass over peaks).

## Run
```
python experiment.py          # tables above
python plot_pipeline.py       # creates pipeline.png
python -c "import test_pan_tompkins as t; [getattr(t,n)() for n in dir(t) if n.startswith('test_')]"
python run_mitdb.py           # real MIT-BIH data (needs internet and wfdb)
```

## Real data (to do)
`run_mitdb.py` evaluates the detector on MIT-BIH Arrhythmia Database records. It could not be run when this project was created (no internet), so the results above are synthetic only. Run it, fix any API errors, and add the real sensitivity and PPV per record here:

| Record | Sensitivity | PPV | Notes |
|---|---|---|---|
| (fill in) | | | |

## Limitations
- Synthetic data is cleaner and more regular than real ECG: no ectopic beats, no changing morphology, no electrode motion artefacts.
- Single-lead only; thresholds follow the original paper's constants and are not tuned.
- Heavy noise breaks the adaptive threshold (see findings).
- Not a medical device.

## What I learned
(Write 3-4 sentences in your own words: what each stage does, why the adaptive threshold helps and where it fails, what you would try next.)
