import numpy as np
from pan_tompkins import (derivative, local_maxima, evaluate, detect_r_peaks,
                          moving_window_integration)
from synthetic_ecg import synthetic_ecg

FS = 360


def test_derivative_of_ramp_is_constant():
    d = derivative(np.arange(50, dtype=float), fs=1)
    assert np.allclose(d[10:40], 1.0)


def test_local_maxima():
    assert list(local_maxima(np.array([0, 2, 1, 3, 3, 0]))) == [1, 3]


def test_moving_window_preserves_area_roughly():
    x = np.zeros(200); x[100] = 1.0
    y = moving_window_integration(x, fs=100, window_s=0.1)   # window of 10 samples
    assert abs(y.sum() - 1.0) < 1e-9


def test_evaluate_counts():
    r = evaluate([100, 205, 500], [100, 200, 300], fs=100, tolerance_s=0.1)
    assert (r["TP"], r["FP"], r["FN"]) == (2, 1, 1)


def test_clean_signal_perfect():
    ecg, ref = synthetic_ecg(60, FS, noise=0.02, seed=1)
    r = evaluate(detect_r_peaks(ecg, FS), ref, FS)
    assert r["sensitivity"] == 1.0 and r["ppv"] == 1.0


def test_amplitude_drift_still_detected():
    ecg, ref = synthetic_ecg(60, FS, noise=0.05, amp_drift=0.5, seed=2)
    r = evaluate(detect_r_peaks(ecg, FS), ref, FS)
    assert r["sensitivity"] > 0.98 and r["ppv"] > 0.98


def test_flat_noise_gives_few_detections_or_none():
    rng = np.random.default_rng(0)
    peaks = detect_r_peaks(0.01 * rng.standard_normal(10 * FS), FS)
    assert len(peaks) < 10 * 5   # not more than ~5 per second even for noise
