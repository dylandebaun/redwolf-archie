# ArchIE red wolf calls by coyote reference panel

Run 2026-12-10. The question: how do the red wolf call sets change when
the coyote reference panel is ALcoy only (as in all published runs), ALcoy + ILcoy,
or all four coyotes?

## Runs

| run | focal panel | coyote reference | focal / ref haps |
|---|---|---|---|
| `rw_set1_al_53g` | set1 | ALcoy | 20 / 2 |
| `rw_set1_alil_53g` | set1 | ALcoy, ILcoy | 20 / 4 |
| `rw_set1_all4_53g` | set1 | ALcoy, FLcoy, ILcoy, OHcoy | 20 / 8 |
| `rw_set2_al_53g` | set2 | ALcoy | 28 / 2 |
| `rw_set2_alil_53g` | set2 | ALcoy, ILcoy | 28 / 4 |
| `rw_set2_all4_53g` | set2 | ALcoy, FLcoy, ILcoy, OHcoy | 28 / 8 |

- **set1**: 1022, 1023, 1024, 1025, 7006, 17018, 17033, 17679, 9044, CL5480.
  The request listed "7066"; the VCF has no such sample, so 7006 is used.
- **set2**: the 13 historical (1975) wolves + Cru301, Cru792 (SAFE), without CL5480.

## What changes between runs, and what doesn't

Each run has its own model. The number of reference haplotypes changes three
features (minimum distance to the reference, S\*, private SNPs), so each model is
trained on simulations with that many coyote haplotypes. Within a focal panel,
everything else is the same: the phased haplotypes, demography and simulation seed.

- **Phasing.** Every run uses the coyote haplotypes from `rw_hist_safe_53g`, where
  all four coyotes were phased together. set2 also reuses that run's red wolf
  haplotypes; CL5480 was phased with the others and is dropped afterwards. For
  set1, the red wolves were phased once (`results/phasing_set1/`) with the 1975,
  SAFE and museum wolves plus 9044, then reduced to the 10 focal samples.
- **Demography.** Both panels use `simulations/config/final_53g.yaml`, except:
  - set2: admixture fraction 0.48 and no time shift, as in `final_53g`.
  - set1: admixture fraction 0.35, as in `museum_all_53g`. Event times move 5.22
    generations closer, which is (1975 − 1954.1) / 4. The year 1954.1 is the mean
    collection year of the 9 dated samples. 9044 has no year on file, and any year
    between 1935 and 1979 would change the shift by less than 0.6 generations.

## Results

Tables: `summary/summary.md` (also `called_fpr0.05.tsv`, `agreement.tsv`,
`models.tsv`, `per_sample.tsv`). In short, at 5% FPR:

- set2: AL+IL changes each sample by -0.03 to +0.01 relative to AL; all four
  coyotes by -0.02 to +0.06 (most +0.01 to +0.03). The ranking holds.
- set1: every sample rises from AL to AL+IL (+0.03 to +0.10, largest for 9044)
  and by a further 0.00 to 0.04 with all four coyotes.
- Per-sample totals hide changes in the segments themselves. AL+IL gives the
  same call as AL in 86-90% of haplotype-windows (9044: 83%); all four coyotes
  in 76-84% (9044: 73%).
- More reference haplotypes give a more sensitive model: test-set AUC rises from
  0.958 to 0.983 (set2) and from 0.975 to 0.992 (set1), and recall at 5% FPR
  from 0.81 to 0.92 (set2) and from 0.89 to 0.96 (set1). That accounts for part
  of the rise in calls. Fit to the real data is similar for all six models.

## Caveats

- **9044** is in set1 as requested, but earlier QC excluded it: it is catalogued
  RW × dog and is nearly a dog genetically (`RESULTS.md`, section 3). ArchIE's
  positive class is "not from the coyote lineage", so dog segments tend to be
  called red wolf: 9044 is called red wolf in 45-59% of windows, which most
  likely reflects dog ancestry.
  Because ArchIE's features compare each haplotype with the others in the panel,
  9044 can also affect the calls for the other 9 samples.
- **FLcoy** has a red-wolf-type mitogenome. If it also carried red wolf nuclear
  ancestry, adding it to the reference would remove red wolf variants from the
  "private" set and lower the calls. The all-coyote panel calls more red wolf
  than AL+IL for every sample, so the results don't show that effect.
- The simulations treat all reference coyotes as one panmictic population.
- chrX is scored like the autosomes, as in the earlier runs.

## Files

| path | contents |
|---|---|
| `make_configs.py` | writes the taxa lists (`../taxa/rw_set1*.txt`, `rw_set2.txt`, `coyote_al_il.txt`) and every config |
| `configs/real/`, `configs/sim/` | real-data and simulation configs (generated; edit `make_configs.py` instead) |
| `submit.sh` | submits everything with dependencies |
| `results/<run>/calls/` | per-window and per-sample calls (`apply_model.R` output) |
| `models/<model>/` | thresholds, `sim_meta.json`, `fit/` (simulated vs real features); the trained model and simulated data are not in git |
| `summarize.py` → `summary/` | per-sample comparison across coyote panels, window agreement with AL, model metrics |

To rerun: `python3 coyote_ref/make_configs.py && bash coyote_ref/submit.sh`
from the repository root. This needs the phased VCFs of `rw_hist_safe_53g`
(`results/rw_hist_safe_53g/vcfs/`, stages 0-3 of `config/rw_hist_safe_53g.yaml`).
Rerun the summary alone with `python3 coyote_ref/summarize.py`.
