#!/usr/bin/env python3
"""
summarize.py: compare ArchIE red wolf calls across coyote reference panels
(AL / AL+IL / all four coyotes) for set1 and set2. Run from the repository root:

    python3 coyote_ref/summarize.py

Writes coyote_ref/summary/:
  per_sample.tsv     per sample x coyote panel: mean prob + fraction of
                     haplotype-windows called red wolf at FPR 1/2/5%
  called_fpr0.05.tsv wide: one row per sample, one column per coyote panel,
                     plus the earlier AL-only run of that sample (other panel)
  agreement.tsv      window-level agreement of AL+IL and all4 with AL, per sample
                     (same call at 5% FPR; Spearman of the probabilities)
  models.tsv         per model: AUC, threshold/recall at 5% FPR, fit to real data
  summary.md         the tables above as markdown
Missing runs are skipped, so it can be rerun as jobs finish.
"""
import gzip
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

os.chdir(Path(__file__).resolve().parent.parent)
H = Path("coyote_ref")
OUT = H / "summary"
PANELS = ["set1", "set2"]
COYS = {"al": "AL", "alil": "AL+IL", "all4": "AL+FL+IL+OH"}
CALLS = ["call_fpr0.01", "call_fpr0.02", "call_fpr0.05"]
# earlier AL-only runs (different focal panels), for reference
EARLIER = {"rw_hist_safe_53g": "historical+SAFE", "rw_museum_early_53g": "museum early",
           "rw_museum_late_53g": "museum late", "rw_museum_all_53g": "museum all"}


def run_name(panel, coy):
    return "rw_%s_%s_53g" % (panel, coy)


def calls_path(name, kind):
    base = H / "results" / name / "calls" if name.startswith("rw_set") else Path("results") / name / "calls"
    return base / ("%s.%s" % (name, kind))


def read_per_sample(name):
    p = calls_path(name, "per_sample.tsv")
    return pd.read_csv(p, sep="\t", dtype={"sample": str}) if p.exists() else None


def read_windows(name):
    p = calls_path(name, "windows.tsv.gz")
    if not p.exists():
        return None
    return pd.read_csv(p, sep="\t", dtype={"sample": str},
                       usecols=["sample", "hap", "chrom", "start", "prob", "call_fpr0.05"])


def model_row(panel, coy):
    md = H / "models" / ("%s_%s_53g" % (panel, coy))
    row = {"panel": panel, "coyote_ref": COYS[coy]}
    s = md / "thresholds.summary.tsv"
    if s.exists():
        d = pd.read_csv(s, sep="\t").iloc[0]
        row.update(n_focal_haps=int(d["n_focal_haps"]), auc=round(d["auc"], 3))
    r = md / "thresholds.recommended_by_fpr.tsv"
    if r.exists():
        d = pd.read_csv(r, sep="\t").set_index("target_fpr")
        row.update(thr_fpr0_05=round(d.loc[0.05, "threshold"], 3), recall_fpr0_05=round(d.loc[0.05, "recall"], 3))
    f = md / "fit" / "fit_summary.txt"
    if f.exists():
        txt = f.read_text()
        m = re.search(r"mean KS ([0-9.]+)", txt)
        row["fit_mean_ks"] = float(m.group(1)) if m else np.nan
        m = re.search(r"L1 \(all-derived bin excluded\): ([0-9.]+)", txt)
        row["fit_sfs_l1"] = float(m.group(1)) if m else np.nan
        m = re.search(r"all features\s+([0-9.]+)", txt)
        row["fit_adv_auc_all"] = float(m.group(1)) if m else np.nan
    return row


def md_table(df):
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join("" if pd.isna(v) else (f"{v:.3f}" if isinstance(v, float) else str(v))
                                       for v in r.values) + " |")
    return "\n".join(lines)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    long, agree, wide_parts = [], [], []

    earlier = {}
    for name, label in EARLIER.items():
        ps = read_per_sample(name)
        if ps is not None:
            for _, r in ps.iterrows():
                earlier.setdefault(r["sample"], ("%.3f" % r["call_fpr0.05"], label))

    for panel in PANELS:
        wins = {}
        for coy, label in COYS.items():
            ps = read_per_sample(run_name(panel, coy))
            if ps is None:
                print("missing: %s" % run_name(panel, coy))
                continue
            ps.insert(0, "coyote_ref", label)
            ps.insert(0, "panel", panel)
            long.append(ps)
            wins[coy] = read_windows(run_name(panel, coy))
        if "al" in wins:
            for coy in ("alil", "all4"):
                if coy not in wins:
                    continue
                m = wins["al"].merge(wins[coy], on=["sample", "hap", "chrom", "start"], suffixes=("_al", "_x"))
                if len(m) != len(wins["al"]):
                    print("WARNING %s %s: %d of %d windows matched" % (panel, coy, len(m), len(wins["al"])))
                for s, g in m.groupby("sample", sort=False):
                    a, b = g["call_fpr0.05_al"], g["call_fpr0.05_x"]
                    both = ((a == 1) & (b == 1)).sum()
                    agree.append({"panel": panel, "sample": s, "vs_AL": COYS[coy],
                                  "same_call_fpr0.05": round((a == b).mean(), 4),
                                  "jaccard_rw_fpr0.05": round(both / max(((a == 1) | (b == 1)).sum(), 1), 4),
                                  "AL_only_rw": round(((a == 1) & (b == 0)).mean(), 4),
                                  "other_only_rw": round(((a == 0) & (b == 1)).mean(), 4),
                                  "spearman_prob": round(spearmanr(g["prob_al"], g["prob_x"])[0], 4)})

    if not long:
        print("no runs finished yet")
        return
    long = pd.concat(long, ignore_index=True)
    long.to_csv(OUT / "per_sample.tsv", sep="\t", index=False)

    wide = long.pivot_table(index=["panel", "sample"], columns="coyote_ref", values="call_fpr0.05", sort=False)
    wide = wide[[c for c in COYS.values() if c in wide.columns]].reset_index()
    wide["earlier_AL_run"] = [earlier.get(s, ("", ""))[0] for s in wide["sample"]]
    wide["earlier_panel"] = [earlier.get(s, ("", ""))[1] for s in wide["sample"]]
    wide.to_csv(OUT / "called_fpr0.05.tsv", sep="\t", index=False)

    models = pd.DataFrame([model_row(p, c) for p in PANELS for c in COYS])
    models.to_csv(OUT / "models.tsv", sep="\t", index=False)
    agree = pd.DataFrame(agree)
    if len(agree):
        agree.to_csv(OUT / "agreement.tsv", sep="\t", index=False)

    with open(OUT / "summary.md", "w") as fh:
        fh.write("# ArchIE red wolf calls by coyote reference panel\n\n")
        fh.write("Fraction of haplotype-windows called red wolf at 5% FPR (each model's own "
                 "calibrated threshold). `earlier_AL_run` = the same sample in an earlier AL-only "
                 "run with a different focal panel.\n\n")
        for panel in PANELS:
            fh.write("## %s\n\n" % panel)
            fh.write(md_table(wide[wide["panel"] == panel].drop(columns="panel")) + "\n\n")
            if len(agree):
                fh.write(md_table(agree[agree["panel"] == panel].drop(columns="panel")) + "\n\n")
        fh.write("## Models\n\n" + md_table(models) + "\n")
    print((OUT / "summary.md").read_text())


if __name__ == "__main__":
    main()
