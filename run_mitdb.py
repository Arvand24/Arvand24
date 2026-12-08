"""Run the detector on real MIT-BIH Arrhythmia Database records (needs internet and `pip install wfdb`).
NOTE: written from the wfdb documentation and NOT run by the author of this file's first version
(no internet was available). Check it, fix any API errors, and record your real results in README.md.
"""
import numpy as np
import wfdb
from pan_tompkins import detect_r_peaks, evaluate

BEAT_SYMBOLS = set("NLRBAaJSVrFejnE/fQ")      # annotation symbols that are beats
RECORDS = ["100", "101", "103", "105", "106", "119", "200", "207", "219", "228"]

tot = dict(TP=0, FP=0, FN=0)
for rec in RECORDS:
    record = wfdb.rdrecord(rec, pn_dir="mitdb", channels=[0])
    ann = wfdb.rdann(rec, "atr", pn_dir="mitdb")
    fs = record.fs
    ecg = record.p_signal[:, 0]
    ref = np.array([s for s, sym in zip(ann.sample, ann.symbol) if sym in BEAT_SYMBOLS])
    res = evaluate(detect_r_peaks(ecg, fs), ref, fs)
    for key in tot: tot[key] += res[key]
    print(rec, f"sens={res['sensitivity']*100:.2f}%  ppv={res['ppv']*100:.2f}%  FP={res['FP']} FN={res['FN']}")
sens = tot["TP"] / (tot["TP"] + tot["FN"]); ppv = tot["TP"] / (tot["TP"] + tot["FP"])
print(f"TOTAL sens={sens*100:.2f}%  ppv={ppv*100:.2f}%")
