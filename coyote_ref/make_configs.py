#!/usr/bin/env python3
"""
make_configs.py: coyote reference-panel comparison for ArchIE red wolf calls.

Two focal panels x three coyote reference panels = 6 runs. Each run needs its
own model: the number of reference haplotypes changes the features
(min. distance to the reference, S*, private SNPs), so the simulations use the
same number of coyote haplotypes as the real reference panel.

  focal panels
    set1  1022, 1023, 1024, 1025, 7006, 17018, 17033, 17679, 9044, CL5480
          (10 samples, 20 haps; "7066" in the request = 7006, the only match)
    set2  13 historical (1975) + Cru301, Cru792 (SAFE), without CL5480
          (14 samples, 28 haps)
  coyote reference panels
    al    ALcoy                          (2 haps; = the published runs)
    alil  ALcoy, ILcoy                   (4 haps)
    all4  ALcoy, FLcoy, ILcoy, OHcoy     (8 haps)

Only the reference panel differs between the three runs of a panel: same
phased haplotypes, same demography, same simulation seed.

Writes (run from the repository root):
  taxa/rw_set1.txt, taxa/rw_set1_phasing.txt, taxa/rw_set2.txt, taxa/coyote_al_il.txt
  coyote_ref/configs/real/rw_<panel>_<coy>_53g.yaml   real-data track
  coyote_ref/configs/real/rw_set1_phasing_53g.yaml    Beagle phasing for set1 (stages 1-3)
  coyote_ref/configs/sim/<panel>_<coy>_53g.yaml       simulations + model

    python3 coyote_ref/make_configs.py && bash coyote_ref/submit.sh
"""
import os

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
H = "coyote_ref"

HIST_1975 = ["CL5494", "rw75114", "CL5485", "rw75092", "CL5487", "rw75154", "rw75032",
             "rw76047", "rw75014", "rw75157", "rw76046", "CL5479", "CL5480"]
SAFE = ["Cru301", "Cru792"]
SET1 = ["1022", "1023", "1024", "1025", "7006", "17018", "17033", "17679", "9044", "CL5480"]
SET2 = SAFE + [s for s in HIST_1975 if s != "CL5480"]

COYOTES = {  # tag: (taxa file, samples, description)
    "al":   ("coyote_bama.txt",  ["ALcoy"], "ALcoy (Alabama)"),
    "alil": ("coyote_al_il.txt", ["ALcoy", "ILcoy"], "ALcoy + ILcoy (Alabama, Illinois)"),
    "all4": ("coyote.txt",       ["ALcoy", "FLcoy", "ILcoy", "OHcoy"], "all four coyotes (AL, FL, IL, OH)"),
}

# Collection years (generation time 4 yr, model time 0 = 1975, as in the museum models).
YEARS = {"1022": 1935, "1023": 1935, "1024": 1935, "1025": 1935, "7006": 1956,
         "17018": 1971, "17033": 1972, "17679": 1973, "CL5480": 1975}
# 9044 has no collection year on file; set1's mean year uses the other 9.
# Any year 1935-1979 for 9044 would move the shift by < 0.6 generations.
set1_mean_year = sum(YEARS.values()) / len(YEARS)
SET1_SHIFT = round((1975 - set1_mean_year) / 4, 2)

PANELS = {
    "set1": dict(
        samples=SET1, taxa="rw_set1.txt", phasing="rw_set1_phasing.txt",
        desc="1022, 1023, 1024, 1025 (1935), 7006 (1956), 17018, 17033, 17679 (1971-73), "
             "9044 (catalogued RW x dog), CL5480 (1975)",
        admix=0.35, shift=SET1_SHIFT,
        admix_note="as museum_all_53g: between the best fits for the 1935-56 (0.30) and 1965-79 (0.40) museum wolves",
        shift_note="(1975 - %.1f mean collection year of the 9 dated samples) / 4-yr generations" % set1_mean_year,
        phased_from=H + "/results/phasing_set1/vcfs",
        phasing_note="phased once for all three coyote panels (config rw_set1_phasing_53g.yaml): "
                     "1975 + SAFE + all museum wolves + 9044, then reduced to the 10 focal samples",
    ),
    "set2": dict(
        samples=SET2, taxa="rw_set2.txt", phasing="rw1975safe.txt",
        desc="13 historical (1975) + Cru301, Cru792 (SAFE), without CL5480",
        admix=0.48, shift=0.0,
        admix_note="published estimate, as final_53g (historical + SAFE)",
        shift_note="no shift: model time 0 = 1975, as final_53g",
        phased_from="results/rw_hist_safe_53g/vcfs",
        phasing_note="phased haplotypes reused from rw_hist_safe_53g (the 15 historical + SAFE wolves, "
                     "CL5480 included, phased together), then reduced to the 14 focal samples",
    ),
}


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    print("wrote " + path)


def write_list(name, samples):
    write(os.path.join("taxa", name), "".join(s + "\n" for s in samples))


def yaml_list(samples, comment):
    lines = ['  - "%s"' % s for s in samples]
    lines[-1] = lines[-1].ljust(34) + "# " + comment
    return "\n".join(lines)


REAL = """\
# =============================================================================
# {name}: ArchIE real-data track, coyote reference-panel comparison
# (coyote_ref/make_configs.py writes this file; edit that script instead).
# Focal panel {panel}: {desc}
#   -> {n} samples, {nf} haplotypes.
# Reference panel: {coy_desc} -> {nr} haplotypes.
# Phasing: {phasing_note}.
# The model comes from coyote_ref/configs/sim/{sim}.yaml.
# Paths are relative to the repository root.
# =============================================================================

experiment:
  name: {name}

master_vcf_raw: /mendel-nas1/ddebaun/RedWolf/RedWolfProject_53genomes_geno10_maf1.vcf.gz
master_vcf: data/RedWolfProject_53genomes_geno10_maf1.canfam31.vcf.gz
reference_fasta: /mendel-nas1/ddebaun/RedWolf/canfam31_plusY.fa.gz
recomb_map_dir: /mendel-nas1/ddebaun/RedWolf/dog_recomb/beagle_maps
taxa_dir: taxa
out_dir: {out_dir}
model_dir: {model_dir}

species:
  coyote:  {coy_taxa}
  redwolf: {rw_taxa}
merge_order: [redwolf, coyote]

# phased together with the species panel, dropped before the merge (stage 4)
phasing_only_taxa:
  coyote: coyote.txt
  redwolf: {rw_phasing}

admixed_samples:
{admixed}
reference_samples:
{reference}

window_size: 50000
step: 50000

chromosomes: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19,
              20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36,
              37, 38, X]

conda_envs:
  bcftools: genome-assembly
  beagle: redwolf
  archie: archie
  plot: tspop
"""

SIM = """\
# =============================================================================
# {sim}: ArchIE training simulations, coyote reference-panel comparison
# (coyote_ref/make_configs.py writes this file; edit that script instead).
# Focal panel {panel} ({nf} haps) with {nr} reference coyote haps ({coy_desc}),
# matched to coyote_ref/configs/real/{name}.yaml.
# Demography as simulations/config/final_53g.yaml (see simulations/README.md)
# except: admixture_fraction {admix} ({admix_note});
# event times moved closer by {shift} generations ({shift_note}).
# The three coyote panels of one focal panel differ only in the number of
# reference haplotypes.
# =============================================================================

experiment:
  name: {sim}
real_config: coyote_ref/configs/real/{name}.yaml
out_dir: {model_dir}

sim:
  ms_bin: archie/ArchIE/msmodified/ms
  template: simulations/templates/rw_collapse_outgroup.tmpl
  nreps_train: 10000
  nreps_test: 1000
  seed: 1
  workers: 8
  N0: 60000
  mu: 4.0e-9
  recomb_rate: 8.0e-9
  theta_gamma_shape: 6

demography:
  admixture_fraction: {admix}
  Ne_rw_recent: 2000
  Ne_rw_hist: 15000
  Ne_rwextinct: 60
  Ne_coyote: 60000
  Ne_anc: 84000
  Ne_outgroup: 120000
  t_collapse: {t_collapse}
  t_admix: {t_admix}
  t_rwextinct: {t_admix}
  t_rwmerge: {t_rwmerge}
  t_rw_coyote: {t_rw_coyote}
  t_outgroup: {t_outgroup}

polarization:
  by_outgroup: true

features:
  drop_all_derived_bin: true

calibration:
  target_fpr: [0.01, 0.02, 0.05]
  include_inbetween: false
"""


def t(gen, shift):
    v = round(gen - shift, 2)
    return int(v) if v == int(v) else v


def main():
    write_list("rw_set1.txt", SET1)
    with open("taxa/rw_phasing_all.txt") as fh:
        phase_all = [l.strip() for l in fh if l.strip()]
    write_list("rw_set1_phasing.txt", phase_all + [s for s in SET1 if s not in phase_all])
    write_list("rw_set2.txt", SET2)
    write_list("coyote_al_il.txt", COYOTES["alil"][1])

    for panel, p in PANELS.items():
        for coy, (coy_taxa, coy_samples, coy_desc) in COYOTES.items():
            name, sim = "rw_%s_%s_53g" % (panel, coy), "%s_%s_53g" % (panel, coy)
            nf, nr = 2 * len(p["samples"]), 2 * len(coy_samples)
            v = dict(name=name, sim=sim, panel=panel, desc=p["desc"], n=len(p["samples"]), nf=nf, nr=nr,
                     coy_desc=coy_desc, coy_taxa=coy_taxa, rw_taxa=p["taxa"], rw_phasing=p["phasing"],
                     phasing_note=p["phasing_note"], out_dir="%s/results/%s" % (H, name),
                     model_dir="%s/models/%s" % (H, sim),
                     admixed=yaml_list(p["samples"], "%d samples -> n_focal_haps = %d" % (len(p["samples"]), nf)),
                     reference=yaml_list(coy_samples, "%d sample(s) -> n_ref_haps = %d" % (len(coy_samples), nr)),
                     admix=p["admix"], admix_note=p["admix_note"], shift=p["shift"], shift_note=p["shift_note"],
                     t_collapse=t(100, p["shift"]), t_admix=t(19, p["shift"]), t_rwmerge=t(24, p["shift"]),
                     t_rw_coyote=t(18750, p["shift"]), t_outgroup=t(50000, p["shift"]))
            write("%s/configs/real/%s.yaml" % (H, name), REAL.format(**v))
            write("%s/configs/sim/%s.yaml" % (H, sim), SIM.format(**v))

    # set1 phasing: redwolf panel only (the coyotes are linked in from rw_hist_safe_53g)
    p = PANELS["set1"]
    v = dict(name="rw_set1_phasing_53g", sim="(none)", panel="set1", desc=p["desc"], n=len(SET1),
             nf=2 * len(SET1), nr=2, coy_desc="ALcoy (placeholder; this config only runs stages 1-3)",
             coy_taxa="coyote_bama.txt", rw_taxa="rw_set1.txt", rw_phasing="rw_set1_phasing.txt",
             phasing_note="this config phases the red wolf panel only (STAGES=\"1 2 3\")",
             out_dir="%s/results/phasing_set1" % H, model_dir="%s/models/none" % H,
             admixed=yaml_list(SET1, "10 samples"), reference=yaml_list(["ALcoy"], "placeholder"))
    txt = REAL.format(**v).replace("species:\n  coyote:  coyote_bama.txt\n  redwolf: rw_set1.txt\nmerge_order: [redwolf, coyote]",
                                   "species:\n  redwolf: rw_set1.txt\nmerge_order: [redwolf]")
    txt = txt.replace("phasing_only_taxa:\n  coyote: coyote.txt\n", "phasing_only_taxa:\n")
    assert "coyote:  coyote_bama" not in txt and "  coyote: coyote.txt" not in txt
    txt = txt.replace("# The model comes from coyote_ref/configs/sim/(none).yaml.\n", "")
    write("%s/configs/real/rw_set1_phasing_53g.yaml" % H, txt)
    print("set1 time shift: %.2f generations (mean year %.1f)" % (SET1_SHIFT, set1_mean_year))


if __name__ == "__main__":
    main()
