# Fine-mapped Alzheimer's disease GWAS signals and AlphaGenome Atlas predictions: analysis code

The scripts fine-map 75 regions of an Alzheimer's disease GWAS (Bellenguez et al. 2022, stage I summary statistics,
GWAS Catalog GCST90027158) with SuSiE-RSS, score every SNV with the AlphaGenome Atlas, and compute the values
reported for the fine-mapped signals: the candidates of each signal, the agreement of predictions (class of molecular
feature, gene, class of cells or tissues, direction of the effect on expression) among candidates, the relation of
predicted effects to association strength within loci, the same analyses in a larger GWAS (GCST90704647) and in
further regions, and comparisons with fine-mapped brain cell-type eQTLs, GTEx v8 and a microglial reporter assay.

The repository holds code only. It holds no data, no result files and no figures, and figures are not drawn by this
code: the scripts write the values that the figures and tables show. **AlphaGenome Atlas scores are not distributed
here and have to be obtained from the AlphaGenome Atlas** (see *AlphaGenome Atlas scores and other lookups*).

## Layout

Each folder `exp1x` holds `scripts/`; its scripts write to `exp1x/results/`, which is created on first use. The folder
structure has to be kept, because many scripts read parts of other scripts by relative path (the wrappers of `exp1l`
run scripts of `exp1e`–`exp1k` with single lines replaced).

| Path | Content |
|---|---|
| `scripts/` | Regions, LD and covariates (`s01`, `s02`, `s31`); SuSiE-RSS (`s14`, `s15`) |
| `exp1b/scripts/` | SuSiE-RSS for the 25 additional regions (`b02`) |
| `exp1e/scripts/` | Annotation queries (`e04`, `e12`, `f03`); list of regions (`e13`); feature classes and association within loci (`e02`, `e05`); classes of cells and tissues (`e07`, `e08`, `e14`); reporter assay (`e09`); direction profiles (`e11`, `e15`); sub-threshold regions (`f01`, `f01b`, `f04`) |
| `exp1f/scripts/` | Reference values and sensitivity analyses of the within-locus association (`a01`, `a02`); locus-level class analysis (`b01`, `b02`, `c01`); SNV-level tables of example loci (`d01`) |
| `exp1h/scripts/` | Locus names (`h00`); signal-level table and overlap with eQTL credible sets (`h01`); microglial eQTLs (`h02`) |
| `exp1i/scripts/` | Predicted gene and predicted class across the candidates of a signal; GTEx (`i01`) |
| `exp1j/scripts/` | PIP product of variants shared with eQTL credible sets (`j01`, `j02`); larger GWAS (`j03`–`j06`) |
| `exp1k/scripts/` | Within-locus association in subsets of regions (`k01`); direction profiles within signals (`k02`); classes for cell types that have tracks (`k03`); distance to the transcription start site (`k04`) |
| `exp1l/scripts/` | Weights of candidates, PIP against SuSiE alpha (`l01`–`l06`); the analyses for the signals of the regions in which fine-mapping converged (`m00`–`m19`); `l_common.py` is shared |
| `exp1m/scripts/` | Within-locus correlations over the loci at which they are defined (`n01`–`n05`); `n_common.py` is shared |
| `exp1n/scripts/` | Signal and candidate tables, counts by signal group, counts for credible sets without the lead, SNV-level summaries (`o01`–`o04`) |
| `paper/` | Values of the signal-gene pairs that share a variant with an eQTL credible set (`make_eqtl_pair_table.py`) |

Each script begins with what it computes, reads and writes.

## Order of the analyses

Scripts are run from their own folder in the order below. A script named with arguments is run once for each.

| Step | Scripts |
|---|---|
| Regions and SNVs; LD and covariates | `scripts/s01`; `scripts/s31`; `scripts/s02` |
| Fine-mapping | `scripts/s14` → `scripts/s15` (`P0`); `exp1b/b02`; `exp1l/l01` |
| Annotations of the 75 regions (Atlas scores have to be in place) | `exp1e/e04`, `e12` |
| List of regions | `exp1e/e13` |
| Feature classes and association within loci | `exp1e/e02`, `exp1e/e05`; `exp1f/a01`, `exp1f/a02` |
| Sub-threshold regions | `exp1e/f01` → `f01b` → `f03` → `exp1e/f04` |
| Classes of cells and tissues | `exp1e/e07`, `exp1e/e14`, `exp1f/c01`; `exp1e/e08`, `exp1f/b01`, `exp1f/b02` |
| Reporter assay | `exp1e/e09` |
| Signals and their candidates | `exp1h/h00` → `exp1h/h01` → `exp1h/h02` → `exp1i/i01` |
| Direction of effect | `exp1e/e11`, `exp1e/e15`; `exp1k/k02` |
| Example loci | `exp1f/d01` |
| Comparison with eQTLs | `exp1j/j01` → `exp1j/j02`; `exp1k/k03`, `exp1k/k04` |
| Larger GWAS | `exp1j/j03` → `exp1j/j04` → `exp1j/j05`, `exp1j/j06`; `exp1k/k01` |
| Weights of candidates | `exp1l/l02` → `l03 pip`, `l03 alpha`, `l03b` → `l04 pip`, `l04 alpha` → `l05 pip`, `l05 alpha` → `l06` |
| Signals of the regions in which fine-mapping converged | `exp1l/m00` → `m01 pip`, `m01 alpha` → `m02 pip`, `m02 alpha` → `m03 pip`, `m03 alpha` → `m04`, `m05`, `m06 s83`, `m06 s95`, `m07`, `m09`, `m10 s83`, `m10 s95`, `m11 <e08\|e09\|e11\|b01\|b02> <s95\|s83>`, `m12` → `m15`, `m16` → `m17`, `m18`, `m19` |
| Loci with a constant class score | `exp1m/n01` → `n02`, `n02b` → `n03` → `n04` → `n05` |
| Signal tables and counts | `paper/make_eqtl_pair_table.py`; `exp1n/o01` → `exp1n/o02`; `exp1n/o03`; `exp1n/o04` |

`s95` means all 95% credible sets and `s83` the credible sets of the regions in which SuSiE-RSS converged (the analysed
signals); `pip` and `alpha` name the weight of a candidate. `m01`–`m03`, `m06` and `m09`–`m11` run an earlier script
with replaced lines. Values for the analysed signals are under `exp1l/results/part2/`. The within-locus correlation is
undefined at a locus where a class score does not vary; `exp1m/n05` writes copies of the affected result files, with
the same layout, under `exp1m/results/mirror/`, and these copies hold the reported values.

## Where the reported values come from

Paths are relative to the repository; `part2/` stands for `exp1l/results/part2/` and `mirror/` for
`exp1m/results/mirror/`.

| Values | Script | Output |
|---|---|---|
| Results: signals, candidates and groups of signals | `exp1n/o01`, `o02` | `exp1n/results/o01_signals.csv`, `exp1n/results/o02_counts.json` |
| Results: agreement among candidates (class, gene, direction) | `exp1l/m01 pip`, `m02 pip`, `m03 pip`, `m18` | `part2/h01_pip/m01_numbers.json`, `part2/i01_pip/m02_numbers.json`, `part2/k02_pip/m03_numbers.json`, `part2/m18_neff_strata.json` |
| Results: association within loci | `exp1m/n02`, `n03`, `n04`, `n05` | `exp1m/results/n02_numbers.json`, `exp1m/results/n03_rho_ci.csv`, `exp1m/results/n04_oracle.json`, `mirror/` |
| Results: comparison with eQTLs (gene, class, direction) | `exp1j/j01`; `exp1l/m05`, `m06 s83`, `m07`, `m15`, `m16`, `m19` | `exp1j/results/j01_numbers.json`; `part2/m05_numbers.json`, `part2/k03_s83/m06_numbers.json`, `part2/m07_numbers.json`, `part2/m15_converging.json`, `part2/m16_picalm.json`, `part2/m19_picalm_extra.json` |
| Results: larger GWAS | `exp1j/j05`, `j06`; `exp1l/m04` | `exp1j/results/j05_numbers.json`, `mirror/exp1j/results/j06_numbers.json`; `part2/m04_numbers.json` |
| Other values quoted in the text and the supplement | `exp1l/m17`, `l06`, `m12` | `part2/m17_s1text.json`, `exp1l/results/l06_numbers.json`, `part2/m12_numbers.json` |
| Table 1 | `exp1n/o01` | `exp1n/results/o01_single_candidate_signals.csv` |
| Table 2 | `paper/make_eqtl_pair_table.py`; `exp1n/o01` (candidates) | `paper/eqtl_pair_table.json`; `exp1n/results/o01_eqtl_pairs.csv` |
| Table S1 | `exp1e/e13`; `exp1h/h00` | `exp1e/results/e13_loci_s3/loci75_table_S3.csv`; `exp1h/results/h00_locus_names.csv` |
| Table S2 | `exp1n/o01` | `exp1n/results/o01_multi_candidate_signals.csv` |
| Table S3 | `exp1f/c01`; `exp1e/e14` | `exp1f/results/c01_numbers.json`; `exp1e/results/e14_f1_strata/f1_strata_table.csv` |
| Table S4 | `exp1e/f01` | `exp1e/results/e8/e8_loci.csv` |
| Table S5 | `exp1l/m11 e09 s83`, `m11 e09 s95` | `part2/e09_s83/e09_mpra_lead.txt`, `part2/e09_s95/e09_mpra_lead.txt` |
| Table S6 | `exp1e/e05` | `exp1e/results/e05_locus_table.csv` |
| Table S7 | `exp1l/l02`, `m01 pip`, `m02 pip`; `exp1j/j05` | `exp1l/results/l02_signal_weights.csv`; `part2/h01_pip/h01_signals.csv`, `part2/i01_pip/i01_signals.csv`; `exp1j/results/j05_signals.csv` |
| Table S8 | `exp1l/m03 pip`, `m11 e11 s83`, `m11 e11 s95` | `part2/k02_pip/m03_numbers.json`, `part2/e11_s83/e11_direction.txt`, `part2/e11_s95/e11_direction.txt` |
| Table S9 | `exp1e/e15`; `exp1n/o03` | `exp1e/results/e15_secondary_cs/posthoc_secondary_cs.csv`; `exp1n/results/o03_secondary_cs_counts.csv` |
| Table S10 | `exp1m/n05` (copy of the output of `exp1k/k01`) | `mirror/exp1k/results/k01_numbers.json` |
| Table S11 | `exp1j/j01`; `exp1l/m05`, `m07` | `exp1j/results/j01_pairs.csv`; `part2/m05_units.csv`, `part2/m07_direction_pairs.csv` |
| Table S12 | `exp1l/m05` | `part2/m05_sets.csv` |
| Table S13 | `exp1l/m06 s83`, `m06 s95`; `exp1h/h02`; `exp1j/j02`; `exp1k/k03` | `part2/k03_s83/m06_numbers.json`, `part2/k03_s95/k03_confusion.csv`; `exp1h/results/h02_numbers.json`; `exp1j/results/j02_numbers.json`; `exp1k/results/k03_numbers.json` |
| Data S1 | `exp1n/o01` | `exp1n/results/o01_signals.csv`, `o01_candidates.csv`, `o01_eqtl_overlaps.csv`, `o01_larger_gwas.csv`, `o01_direction.csv`, `o01_fine_mapping.csv` |
| Figure 1 | `exp1n/o01`, `o02` | `exp1n/results/o01_signals.csv`, `exp1n/results/o02_counts.json` |
| Figures 2, S3 and S7 | `exp1l/m01 pip`, `m02 pip`, `m03 pip`, `m04`, `m18`; `exp1h/h00`; `exp1f/d01` | `part2/h01_pip/h01_signals.csv`, `part2/h01_pip/m01_numbers.json`, `part2/i01_pip/i01_signals.csv`, `part2/i01_pip/m02_numbers.json`, `part2/k02_pip/k02_signals.csv`, `part2/k02_pip/m03_numbers.json`, `part2/m04_numbers.json`, `part2/m18_neff_strata.json`, `part2/m18_signals_other.csv`; `exp1h/results/h00_locus_names.csv`; `exp1f/results/fig_data/locus_L016.csv` |
| Figures 3 and S14 | `exp1l/m05` | `part2/m05_sets.csv`, `part2/m05_units.csv` |
| Figure 4 | `exp1j/j01`; `exp1l/m06 s83`, `m16`, `m19`; `paper/make_eqtl_pair_table.py` | `exp1j/results/j01_pairs.csv`; `part2/k03_s83/m06_numbers.json`, `part2/k03_s83/m06_passing_overlaps.csv`, `part2/m16_picalm.json`, `part2/m19_picalm_extra.json`; `paper/eqtl_pair_table.json` |
| Figure S1 | `exp1e/e02`; `exp1f/a02`; `exp1m/n05` (`exp1f/a01`); `exp1n/o04` | `exp1e/results/e02_tests.txt`; `exp1f/results/a02_numbers.json`; `mirror/exp1f/results/a01_numbers.json`; `exp1n/results/o04_numbers.json` |
| Figure S2 | `exp1e/e02` | `exp1e/results/e02_locus.csv` |
| Figure S4 | `exp1j/j05`; `exp1l/m01 pip`, `m04` | `exp1j/results/j05_signals.csv`; `part2/h01_pip/h01_signals.csv`, `part2/m04_numbers.json` |
| Figure S5 | `exp1l/m11 b01 s83`, `m11 b02 s83`, `m01 pip`, `m04` | `part2/b01_s83/b01_lead_labels.csv`, `part2/b01_s83/b01_numbers.json`, `part2/b02_s83/b02_null_means.npz`, `part2/b02_s83/b02_power_fine.json`, `part2/h01_pip/h01_signals.csv`, `part2/h01_pip/m01_numbers.json`, `part2/m04_numbers.json` |
| Figure S6 | `exp1l/m01 pip`, `m02 pip`, `m18` | `part2/h01_pip/m01_numbers.json`, `part2/i01_pip/m02_numbers.json`, `part2/m18_neff_strata.json` |
| Figure S8 | `exp1e/e11`; `exp1n/o04` | `exp1e/results/e11_direction.txt`; `exp1n/results/o04_minority_sign.csv`, `exp1n/results/o04_numbers.json` |
| Figure S9 | `exp1l/m03 pip`, `m11 e11 s83`; `exp1e/e15` | `part2/k02_pip/m03_numbers.json`, `part2/e11_s83/e11_direction.txt`; `exp1e/results/e15_secondary_cs/e15_secondary_cs.txt` |
| Figure S10 | `exp1e/e15`; `exp1l/m00`, `m11 e11 s83`; `exp1f/d01`; `exp1h/h00` | `exp1e/results/e15_secondary_cs/posthoc_secondary_cs.csv`; `exp1l/out_P0_83/` under the data root, `part2/e11_s83/e11_snp_class.csv`; `exp1f/results/fig_data/trem2_profiles.csv`; `exp1h/results/h00_locus_names.csv` |
| Figure S11 | `exp1m/n05` (`exp1f/a01`, `exp1e/f04`, `exp1j/j06`, `exp1l/m09`) | `mirror/exp1f/results/a01_numbers.json`, `mirror/exp1e/results/e8/e8_tests.txt`, `mirror/exp1j/results/j06_numbers.json`, `mirror/exp1l/results/part2/m09_rho_ci.csv` |
| Figure S12 | `exp1m/n05` (`exp1f/a01`, `exp1e/f04`, `exp1j/j06`, `exp1k/k01`, `exp1l/m10 s83`); `exp1l/m04`; `exp1n/o04` | `mirror/exp1f/results/a01_numbers.json`, `mirror/exp1e/results/e8/e8_tests.txt`, `mirror/exp1j/results/j06_numbers.json`, `mirror/exp1k/results/k01_numbers.json`, `mirror/exp1l/results/part2/a01_s83/a01_numbers.json`; `part2/m04_numbers.json`; `exp1n/results/o04_score_by_decile.csv` |
| Figure S13 | `exp1j/j01`; `paper/make_eqtl_pair_table.py` | `exp1j/results/j01_pairs.csv`; `paper/eqtl_pair_table.json` |
| Figure S15 | `exp1l/m05` | `part2/m05_sets.csv` |
| Figure S16 | `exp1f/d01` | `exp1f/results/fig_data/locus_L022.csv` |
| Figure S17 | `exp1l/m06 s83`, `m01 pip`, `m04`; `exp1h/h02`; `exp1j/j01`, `j02`; `exp1k/k03` | `part2/k03_s83/k03_confusion.csv`, `part2/k03_s83/k03_numbers.json`, `part2/k03_s83/m06_numbers.json`, `part2/h01_pip/h01_signals.csv`, `part2/m04_numbers.json`; `exp1h/results/h02_numbers.json`; `exp1j/results/j01_pairs.csv`, `exp1j/results/j02_numbers.json`; `exp1k/results/k03_numbers.json` |
| Figure S18 | `exp1l/m07` | `part2/m07_direction_pairs.csv`, `part2/m07_numbers.json` |

## AlphaGenome Atlas scores and other lookups

Because AlphaGenome output is subject to the terms of use of AlphaGenome, this repository holds neither the scores nor
code that queries them. To run the analyses, obtain the data sets below yourself from the AlphaGenome Atlas
(https://alphagenome.google), in accordance with its terms of use, and store them under the data root in the layout
given. Variants are on GRCh38, written `chr:pos:REF>ALT`; a track is identified by `name|strand` of the track metadata.

| Set | Scores | Variants | Stored under the data root |
|---|---|---|---|
| A | `DNASE`, `CHIP_HISTONE`, `CAGE`, `RNA_SEQ` | SNVs of the first 50 regions (`work/locus_snps_annot.parquet`) | `work/atlas/<locus>.parquet` |
| B | `DNASE`, `CHIP_HISTONE`, `CAGE` | as A | `work/atlas_s3/<locus>.parquet` |
| C | `AVI_SCORE`, `AVI_SCORE_FEATURE_IMPORTANCE` | SNVs of the 75 regions (`exp1b/snp_table.parquet`) | `exp1e/part_<k>.parquet` |
| D | `AVI_SCORE_MODEL_FEATURES` | as C | `exp1e/mf/part_<k>.parquet` |
| E | `RNA_SEQ`, `SPLICE_JUNCTIONS`, `SPLICE_SITE_USAGE` (quantiles) | as C | `exp1e/ct/` |
| F | `RNA_SEQ` (signed quantiles) | Selected variants of the 75 regions (below) | `exp1e/signed/` |
| G | `AVI_SCORE_MODEL_FEATURES` | SNVs of the sub-threshold regions (`exp1e8/snv_list.parquet`, written by `exp1e/f01b`; set A before set B) | `exp1e8/mf/part_<k>.parquet` |

Pseudocode. A variant whose reference base does not match is left out; `scores(V, S)` stands for the Atlas scores of
the variants `V` for the scorers `S` (variant × track; one row per variant and gene for gene-level scorers).

```
# A  (context = pattern in biosample_name, case-insensitive)
contexts = {myeloid:  "CD14-positive monocyte|macrophage|monocyte",  neuron: "neuron",  astrocyte: "astrocyte",
            negative: "fibroblast|keratinocyte|skeletal muscle|hepatocyte|^liver"}
modalities = DNASE; H3K27ac and H3K4me1 (CHIP_HISTONE, by histone_mark); CAGE; RNA (RNA_SEQ)
negative_m = per modality, as many negative tracks as there are myeloid tracks, drawn without replacement
             (numpy default_rng(20260924), in the order of the modalities above)
write results/context_tracks.csv: scorer, modality, context, n_tracks
for each locus, variants in parts of 100:
    X = |raw score| of scores(part, [DNASE, CHIP_HISTONE, CAGE, RNA_SEQ])
    for each modality m and context c (the four contexts and negative_m):
        column "<m>_<c>"    = max of X over the tracks of m in c          (over genes too, for RNA)
        column "RNA_<c>_gene" = gene at that maximum                        (RNA only)
    write atlas_variant, the columns above, locus

# B
contexts = {myeloid: as in A,  liver: "hepatocyte|^liver|liver$|HepG2",  nonliver: "fibroblast|keratinocyte|skeletal muscle"}
modalities = DNASE; H3K27ac; H3K4me1; CAGE
liver_m, nonliver_m = per modality, as many tracks as there are myeloid tracks (all, if fewer), drawn without
                      replacement (numpy default_rng(20260926); modality by modality, liver before nonliver)
write results/context_tracks_s3.csv: modality, context, n
for each locus, variants in parts of 100:
    column "<m>_<c>" = max |raw score| over the tracks of m in c, for c in liver, nonliver, liver_m, nonliver_m
    write atlas_variant, the columns above, locus

# C, D, G  (unique variants in the order of the table; files of 10,000 variants, k = 0000, 0001, ...)
C: atlas_variant, avi (raw AVI_SCORE), avi_q (its quantile), fi_<feature> (AVI_SCORE_FEATURE_IMPORTANCE, one per feature)
D, G: atlas_variant, mf_<feature> (AVI_SCORE_MODEL_FEATURES, one per feature)

# E  (unique variants in the order of the table; files of 5,000 variants)
write tracks_<scorer>.csv = track metadata of each of the three scorers
Q = |quantile| of RNA_SEQ, tracks in the order of the track metadata
rna_<k>.npz:          Q = max of Q over genes (variant × track, float16), variant = the variants of the file
rna_meta_<k>.parquet: atlas_variant, q = largest |quantile| over tracks and genes, tr = index of that track,
                      gene = that gene, raw = raw score at that track and gene
spl_<k>.parquet:      for variants with splicing scores: atlas_variant, one column per SPLICE_JUNCTIONS track
                      ("0", "1", ...) = max |quantile| over SPLICE_JUNCTIONS and SPLICE_SITE_USAGE rows of the
                      track with the same name|strand (float16), gene = gene at the largest value

# F
D = SNVs of work/locus_snps_annot.parquet and work/rep25/snps_annot.parquet, unique by atlas_variant
cs = variants in a credible set (work/s2/out_P0/*_pip.csv, work/s2_rep25/out_P0/*_pip.csv; column cs not empty)
rng = numpy default_rng(20261001)
for each locus (sorted by name), SNVs sorted by chi2, descending:
    k = max(5, round(0.01 × number of SNVs))
    role: "lead;" for the first SNV, "cs;" if in cs, "top1;" for the first k (concatenated in this order)
    add 80 of the remaining SNVs (all, if fewer) drawn without replacement, role "random;"
write variants.parquet: atlas_variant, locus, role (unique by atlas_variant)
in files of 2,000 variants (part_000.npz, ...):
    Q = signed quantile of RNA_SEQ (rows = variant × gene, columns = tracks in the order of the track metadata; float16)
    variant, gene = the variant and gene of each row
```

Other lookups:

| Script | Service | Stored |
|---|---|---|
| `scripts/s02`, `scripts/s31`, `exp1e/f01` | Ensembl REST, `overlap/region` (protein-coding genes) | `tss_cache.json` under the data root |
| `scripts/s31` | GWAS Catalog REST, associations of GCST90027158 | `work/rep25/loci.csv` |
| `exp1e/e04`, `exp1e/f03` | Ensembl REST, `vep/homo_sapiens/region` and `overlap/region` (exons) | `exp1e/annot/`, `exp1e8/annot/` |
| `exp1e/e04`, `exp1e/e12`, `exp1e/e07` | GTEx portal API v2, single-tissue eQTLs and sQTLs (`gtex_v8`) | `exp1e/annot/gtex.parquet`; `exp1e/results/e12_gtex/`; `exp1e/results/e07_cs_gtex_tissue.csv` |
| `exp1e/e13` | Ensembl REST, `overlap/region`; GWAS Catalog REST v2 | `exp1e/results/e13_loci_s3/_cache_*.json` |

Ensembl was queried at release 116 and GTEx at version 8. `work/gene_biotypes.csv` (Ensembl REST, `POST lookup/id`,
biotype of each Ensembl gene ID; columns `gene_id`, `biotype`) has no script here.

## Inputs

The scripts read their inputs from a data root, which they assume to be `D:/AD_GWAS_Atlas_data/`; change that path to
run elsewhere.

| Under the data root | Content | Source |
|---|---|---|
| `sumstats/GCST90027158_buildGRCh38.tsv.gz` | Stage I summary statistics of Bellenguez et al. 2022 | GWAS Catalog, GCST90027158 |
| `exp3r/raw/GCST90704647.tsv.gz` | Summary statistics of the larger GWAS | GWAS Catalog, GCST90704647 |
| `ref_1000G/`, `tools/plink2.exe` | 1000 Genomes Project genotypes (GRCh38) and plink2 | 1000 Genomes Project; plink2 |
| `work/eur.keep`, `work/loci_eur.*` | The 525 unrelated European samples of the panel and their genotypes in the first 50 regions | plink2 (command below) |
| `ref/gencode.v46.annotation.gtf.gz` | Gene annotation | GENCODE v46 |
| `exp3s/raw/ADSP_FunGen_xQTL/v1/` | Fine-mapped eQTLs of brain cell types | ADSP FunGen-xQTL portal, https://xqtl.niagads.org |
| `mpra/` | Allelic activity tables of the reporter assays | The publications of the assays |
| `work/atlas/`, `work/atlas_s3/`, `exp1e/part_*.parquet`, `exp1e/mf/`, `exp1e/ct/`, `exp1e/signed/`, `exp1e8/mf/` | AlphaGenome Atlas scores | Obtained from the AlphaGenome Atlas (see above) |
| `exp1b/snp_table.parquet` | The SNVs whose Atlas scores and annotations are needed: columns `atlas_variant` (`chr:pos:REF>ALT`) and `locus` | The SNVs of `work/locus_snps_annot.parquet` (`s02`) followed by those of `work/rep25/snps_annot.parquet` (`s31`); no script here writes it |
| `exp1e/annot/`, `exp1e8/annot/` | Variant consequences, distance to exon boundaries, GTEx v8 eQTL and sQTL status | Queried by `e04`, `f03` |
| `work/gene_biotypes.csv` | Biotype of each Ensembl gene ID | Ensembl REST (see above) |
| other files under `work/`, `exp1e8/`, `exp1j/`, `exp1l/` | Written by `s01`, `s02`, `s14`, `s15`, `s31`, `b02`, `f01`, `f01b`, `j03`, `j04`, `l01`, `m00` | – |

Genotypes of the first 50 regions:

```
plink2 --pgen ref_1000G/all_hg38.pgen --pvar ref_1000G/all_hg38_noannot.pvar.zst --psam ref_1000G/hg38_corrected.psam \
       --keep work/eur.keep --extract range work/loci_ranges.txt --snps-only just-acgt --max-alleles 2 --maf 0.005 \
       --set-all-var-ids chr@:#:$r:$a --new-id-max-allele-len 10 --make-pgen --out work/loci_eur
```

(`work/loci_ranges.txt` is written by `s01`); `s31` and `f01` run the same command for their regions.

## Scripts marked `# [public version]`

| Script | Difference from the code as run |
|---|---|
| `scripts/s31_rep25_prep.py` | A track-level Atlas query at the end of the script is removed |
| `paper/make_eqtl_pair_table.py` | Only the values file is written |

## Environment

- Windows 11; Python 3.13.5 with the packages in `requirements.txt`
- R 4.1.3 with susieR 0.12.35
- plink2 v2.0.0-a.7.8, kept as `tools/plink2.exe` under the data root

Random seeds are fixed in each script. Text outputs of most scripts are in Korean.

## License

The code is released under the MIT License (`LICENSE`). The license covers this code only, not the data sources above,
which keep their own terms of use.
