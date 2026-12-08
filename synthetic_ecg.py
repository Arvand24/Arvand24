"""Synthetic ECG with known R-peak positions, for testing without real data."""
import numpy as np


def _gauss(t, mu, sigma, amp):
    return amp * np.exp(-((t - mu) ** 2) / (2 * sigma ** 2))


def synthetic_ecg(duration_s=60, fs=360, hr=70, hrv=0.05, seed=0,
                  baseline=0.3, powerline=0.1, noise=0.05, muscle=0.0,
                  amp_drift=0.0):
    """Returns (ecg, r_peak_indices). Noise levels are in mV-like units.
    amp_drift in [0,1): slow change of beat amplitude (1 +/- amp_drift), as when
    electrode contact or posture changes."""
    rng = np.random.default_rng(seed)
    n = int(duration_s * fs)
    t = np.arange(n) / fs
    ecg = np.zeros(n)
    r_idx = []
    beat_t = 0.5
    while beat_t < duration_s - 0.5:
        r_idx.append(int(beat_t * fs))
        gain = 1 + amp_drift * np.sin(2 * np.pi * beat_t / 40.0)
        for mu, sig, amp in [(-0.20, 0.025, 0.15),   # P
                             (-0.04, 0.010, -0.15),  # Q
                             (0.00, 0.012, 1.00),    # R
                             (0.04, 0.012, -0.25),   # S
                             (0.28, 0.045, 0.30 + 0.2 * rng.random())]:  # T
            ecg += gain * _gauss(t, beat_t + mu, sig, amp)
        beat_t += (60.0 / hr) * (1 + hrv * rng.standard_normal())
    ecg += baseline * np.sin(2 * np.pi * 0.3 * t)             # breathing drift
    ecg += powerline * np.sin(2 * np.pi * 50 * t)             # mains hum
    ecg += noise * rng.standard_normal(n)                     # white noise
    if muscle:
        ecg += muscle * np.convolve(rng.standard_normal(n), np.ones(3) / 3, "same")
    return ecg, np.array(r_idx)
