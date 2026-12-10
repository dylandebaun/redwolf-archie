#!/bin/bash
# submit.sh: coyote reference-panel comparison (see make_configs.py for the
# panels). Run on the login node from the repository root:
#
#   python3 coyote_ref/make_configs.py && bash coyote_ref/submit.sh
#
# Jobs:
#   set1 phasing (stages 1-3, red wolf panel only; config rw_set1_phasing_53g)
#   per run (6): link phased VCFs -> stages 4-5 -> stage 6 array (39 chr)
#                sims train || test -> train.sh -> stage 8 (apply) ; check_fit.py
#   summary (summarize.py) after everything (afterany)
# Coyote haplotypes for every run, and red wolf haplotypes for set2, are the
# phased VCFs of rw_hist_safe_53g (linked, not copied or modified).
# Everything is written under coyote_ref/.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
H=coyote_ref
BASE="${CONDA_BASE:-/home/ddebaun/mendel-nas1/miniconda3}"
PY="${BASE}/bin/python3"
RBIN="${BASE}/envs/archie/bin"
R=$PWD
L=$H/logs
mkdir -p "$L"
export CONDA_BASE="$BASE"
HS=$R/results/rw_hist_safe_53g/vcfs
P1=$R/$H/results/phasing_set1/vcfs

for f in "$HS"/{redwolf,coyote}_phased_ALL.vcf.gz{,.tbi}; do [[ -s "$f" ]] || { echo "missing $f" >&2; exit 1; }; done

# ---- set1 phasing: 1975 + SAFE + museum + 9044, red wolf species only ----
jph=$(sbatch --parsable -J cr_phase_set1 -c 8 --mem=64G -t 24:00:00 -o "$L/%x_%j.out" \
      --export=ALL,CONFIG=$H/configs/real/rw_set1_phasing_53g.yaml,STAGES="1 2 3" scripts/run_archie_real.sh)
echo "set1 phasing (stages 1-3): $jph"

LAST=()
for panel in set1 set2; do
  for coy in al alil all4; do
    name=rw_${panel}_${coy}_53g; sim=${panel}_${coy}_53g
    rcfg=$H/configs/real/$name.yaml; scfg=$H/configs/sim/$sim.yaml
    out=$H/results/$name; md=$H/models/$sim
    mkdir -p "$out/vcfs"
    # phased inputs; stage 4 writes its own *.analysis.vcf.gz next to them
    rwsrc=$HS; [[ $panel == set1 ]] && rwsrc=$P1
    for ext in vcf.gz vcf.gz.tbi; do
      ln -sfn "$rwsrc/redwolf_phased_ALL.$ext" "$out/vcfs/redwolf_phased_ALL.$ext"
      ln -sfn "$HS/coyote_phased_ALL.$ext" "$out/vcfs/coyote_phased_ALL.$ext"
    done
    dep=""; [[ $panel == set1 ]] && dep="-d afterok:$jph"
    EXP="ALL,CONFIG=$rcfg"   # SIM_META only for stage 8: the sim jobs rewrite it when they start

    # real data: merge + Eigenstrat (4-5), features per chromosome (6)
    jp=$(sbatch --parsable -J "cr_prep_$sim" $dep -c 2 --mem=16G -t 8:00:00 -o "$L/%x_%j.out" \
          --export="$EXP,STAGES=4 5" scripts/run_archie_real.sh)
    js=$(sbatch --parsable -J "cr_stats_$sim" -d afterok:$jp --array=1-39 -c 1 --mem=8G -t 12:00:00 \
          -o "$L/%x_%A_%a.out" --export="$EXP,STAGES=6" scripts/run_archie_real.sh)

    # model: simulations (n_ref from the real config) -> fit + calibrate
    SIMC="cd $R && $PY simulations/simulate_archie.py run --config $scfg --workers 8"
    j1=$(sbatch --parsable -J "cr_simtr_$sim" -c 8 --mem=8G -t 12:00:00 -o "$L/%x_%j.out" --wrap "$SIMC --set train")
    j2=$(sbatch --parsable -J "cr_simte_$sim" -c 8 --mem=4G -t 4:00:00 -o "$L/%x_%j.out" --wrap "$SIMC --set test")
    j3=$(sbatch --parsable -J "cr_train_$sim" -d afterok:$j1:$j2 -c 1 --mem=8G -t 4:00:00 -o "$L/%x_%j.out" \
          --wrap "cd $R && export PATH=$BASE/bin:$RBIN:\$PATH && bash simulations/train.sh $scfg")

    # apply (stage 8 -> $out/calls/) ; fit of the simulations to the real windows
    j4=$(sbatch --parsable -J "cr_apply_$sim" -d afterok:$j3:$js -c 1 --mem=16G -t 4:00:00 -o "$L/%x_%j.out" \
          --export="$EXP,SIM_META=$md/sim_meta.json,STAGES=8" scripts/run_archie_real.sh)
    j5=$(sbatch --parsable -J "cr_fit_$sim" -d afterok:$j1:$js -c 2 --mem=8G -t 4:00:00 -o "$L/%x_%j.out" \
          --wrap "cd $R && $PY simulations/check_fit.py --config $scfg --real $out/data/window_stats")
    LAST+=("$j4" "$j5")
    printf "%-18s prep %s -> stats %s | sims %s/%s -> train %s | apply %s ; fit %s\n" \
      "$sim" "$jp" "$js" "$j1" "$j2" "$j3" "$j4" "$j5"
  done
done

deps=$(IFS=:; echo "${LAST[*]}")
jsum=$(sbatch --parsable -J cr_summary -d "afterany:$deps" -c 1 --mem=16G -t 2:00:00 -o "$L/%x_%j.out" \
       --wrap "cd $R && $PY $H/summarize.py")
echo "summary (after all, afterany): $jsum"
