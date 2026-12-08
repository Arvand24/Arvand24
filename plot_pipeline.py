"""Save a figure of every Pan-Tompkins stage for 6 seconds of synthetic ECG."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pan_tompkins import bandpass, derivative, moving_window_integration, detect_r_peaks
from synthetic_ecg import synthetic_ecg

FS = 360
ecg, ref = synthetic_ecg(30, FS, noise=0.10, muscle=0.1, seed=4)
bp = bandpass(ecg, FS); d = derivative(bp, FS); sq = d ** 2
mwi = moving_window_integration(sq, FS)
det = detect_r_peaks(ecg, FS)
seg = slice(5 * FS, 11 * FS)
t = np.arange(len(ecg)) / FS

fig, ax = plt.subplots(5, 1, figsize=(8, 9), sharex=True)
for a, y, name in zip(ax, [ecg, bp, d, sq, mwi],
                      ["Raw ECG (noise, drift, 50 Hz)", "Band-pass 5-15 Hz",
                       "Derivative", "Squared", "Moving-window integration"]):
    a.plot(t[seg], y[seg], lw=0.8); a.set_ylabel(name, fontsize=7)
ax[0].plot(t[det], ecg[det], "rv", ms=5, label="detected R")
ax[0].plot(t[ref], ecg[ref], "g.", ms=4, label="true R"); ax[0].legend(loc="upper right", fontsize=7)
ax[0].set_xlim(5, 11); ax[-1].set_xlabel("time (s)")
fig.tight_layout(); fig.savefig("pipeline.png", dpi=130)
print("saved pipeline.png")
