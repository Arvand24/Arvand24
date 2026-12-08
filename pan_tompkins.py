"""Pan-Tompkins QRS (R-peak) detector, implemented step by step.

Pipeline: band-pass 5-15 Hz -> derivative -> squaring -> moving-window
integration -> adaptive thresholds (signal/noise peak estimates) with a
200 ms refractory period, T-wave check and search-back.
Only the filter design/application uses SciPy; every other step is plain NumPy.
"""
import numpy as np
from scipy.signal import butter, filtfilt


def bandpass(x, fs, low=5.0, high=15.0, order=2):
    b, a = butter(order, [low / (fs / 2), high / (fs / 2)], btype="band")
    return filtfilt(b, a, x)


def derivative(x, fs):
    """Five-point derivative from the original paper (scaled by fs)."""
    k = np.array([-1, -2, 0, 2, 1]) / 8.0
    return np.convolve(x, k[::-1], mode="same") * fs


def moving_window_integration(x, fs, window_s=0.150):
    w = max(1, int(round(window_s * fs)))
    return np.convolve(x, np.ones(w) / w, mode="same")


def local_maxima(x):
    """Indices i with x[i-1] < x[i] >= x[i+1]."""
    return np.where((x[1:-1] > x[:-2]) & (x[1:-1] >= x[2:]))[0] + 1


def detect_r_peaks(ecg, fs):
    """Return sample indices of detected R peaks."""
    ecg = np.asarray(ecg, dtype=float)
    bp = bandpass(ecg, fs)
    d = derivative(bp, fs)
    sq = d ** 2
    mwi = moving_window_integration(sq, fs)

    peaks = local_maxima(mwi)
    refractory = int(0.200 * fs)
    t_wave_zone = int(0.360 * fs)
    half_win = int(0.075 * fs)

    # initialise thresholds on the first 2 seconds
    init = mwi[: int(2 * fs)]
    spki, npki = 0.25 * init.max(), 0.5 * init.mean()
    thr1 = npki + 0.25 * (spki - npki)

    qrs, qrs_slopes, rr = [], [], []
    candidates = []  # rejected peaks kept for search-back

    def slope_at(i):
        lo, hi = max(0, i - half_win), min(len(d), i + half_win)
        return np.max(np.abs(d[lo:hi]))

    def accept(i):
        nonlocal spki, thr1
        if qrs:
            rr.append(i - qrs[-1])
        qrs.append(i)
        qrs_slopes.append(slope_at(i))
        spki = 0.125 * mwi[i] + 0.875 * spki
        thr1 = npki + 0.25 * (spki - npki)

    for i in peaks:
        if mwi[i] > thr1:
            if qrs and i - qrs[-1] < refractory:
                continue                       # too close to previous beat
            if qrs and i - qrs[-1] < t_wave_zone and slope_at(i) < 0.5 * qrs_slopes[-1]:
                npki = 0.125 * mwi[i] + 0.875 * npki   # T wave, not a QRS
                thr1 = npki + 0.25 * (spki - npki)
                continue
            accept(i)
        else:
            npki = 0.125 * mwi[i] + 0.875 * npki
            thr1 = npki + 0.25 * (spki - npki)
            candidates.append(i)

        # search-back: no beat for 166% of the mean RR -> use a lower threshold
        if qrs and len(rr) >= 2 and i - qrs[-1] > 1.66 * np.mean(rr[-8:]):
            thr2 = 0.5 * thr1
            back = [c for c in candidates if qrs[-1] + refractory < c < i and mwi[c] > thr2]
            if back:
                accept(max(back, key=lambda c: mwi[c]))
        candidates = [c for c in candidates if c > (qrs[-1] if qrs else 0)]

    # refine: the integrator lags the QRS, so look for the R peak just before it
    win = int(round(0.150 * fs))
    refined = []
    for i in qrs:
        lo, hi = max(0, i - win), min(len(bp), i + half_win)
        refined.append(lo + int(np.argmax(np.abs(bp[lo:hi]))))
    refined = np.array(sorted(set(refined)), dtype=int)
    return refined


def simple_threshold_detector(ecg, fs):
    """Baseline for comparison: band-pass, then fixed threshold + peak spacing."""
    bp = bandpass(ecg, fs)
    thr = 0.5 * np.max(np.abs(bp))
    pk = local_maxima(np.abs(bp))
    out, last = [], -10 * fs
    for i in pk:
        if np.abs(bp[i]) > thr and i - last > int(0.2 * fs):
            out.append(i); last = i
    return np.array(out, dtype=int)


def evaluate(detected, reference, fs, tolerance_s=0.150):
    """Match detections to reference beats within a tolerance.
    Returns dict with TP, FP, FN, sensitivity, PPV (precision) and F1."""
    tol = tolerance_s * fs
    det, ref = np.asarray(detected), np.asarray(reference)
    used = np.zeros(len(det), dtype=bool)
    tp = 0
    for r in ref:
        if len(det) == 0:
            break
        j = np.argmin(np.abs(det - r))
        if abs(det[j] - r) <= tol and not used[j]:
            used[j] = True
            tp += 1
    fp, fn = len(det) - tp, len(ref) - tp
    sens = tp / (tp + fn) if tp + fn else 0.0
    ppv = tp / (tp + fp) if tp + fp else 0.0
    f1 = 2 * sens * ppv / (sens + ppv) if sens + ppv else 0.0
    return dict(TP=tp, FP=fp, FN=fn, sensitivity=sens, ppv=ppv, f1=f1)
