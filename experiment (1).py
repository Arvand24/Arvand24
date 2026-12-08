"""Pan-Tompkins vs a simple fixed-threshold detector on synthetic ECG
(known R-peak positions, 120 s, 360 Hz, 150 ms matching tolerance)."""
from pan_tompkins import detect_r_peaks, simple_threshold_detector, evaluate
from synthetic_ecg import synthetic_ecg

FS = 360


def row(label, ecg, ref):
    a = evaluate(detect_r_peaks(ecg, FS), ref, FS)
    b = evaluate(simple_threshold_detector(ecg, FS), ref, FS)
    print(f"{label:<22}| PT sens {a['sensitivity']*100:6.2f}%  PPV {a['ppv']*100:6.2f}% "
          f"| simple sens {b['sensitivity']*100:6.2f}%  PPV {b['ppv']*100:6.2f}%")


print("A) Increasing noise (white / muscle-like)")
for noise, muscle in [(0.05, 0), (0.10, 0.10), (0.15, 0.15), (0.20, 0.20), (0.25, 0.30)]:
    ecg, ref = synthetic_ecg(120, FS, noise=noise, muscle=muscle, seed=4)
    row(f"noise {noise:.2f}/{muscle:.2f}", ecg, ref)

print("\nB) Slowly changing beat amplitude (low noise)")
for drift in (0.0, 0.5, 0.7, 0.85):
    ecg, ref = synthetic_ecg(120, FS, noise=0.05, amp_drift=drift, seed=5)
    row(f"amplitude drift {drift:.2f}", ecg, ref)
