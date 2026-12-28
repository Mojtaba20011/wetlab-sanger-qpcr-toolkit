# Study Design & Pre-Registration Template (`wetlab-sanger-qpcr-toolkit`)

> **Status:** Complete & Self-Audited — All Stages `01` through `05` executed and locked via `src/reconcile_numbers.py` (`H1`, `H2`, `H3` all **`ROBUST`**; `30/30` verified files, `16,685,683` bytes / `15.91 MB`; `pytest 19/19 PASS`). Full 64-character SHA-256 hashes are recorded in [`results/tables/input_checksums.csv`](../results/tables/input_checksums.csv).

---

## 1. Primary Source & Provenance Lock

| Pillar | Dataset / Source | Primary Identifier / Repo | Key Files | Bytes | SHA-256 (12-char prefix) |
|---|---|---|---|---:|---|
| **Pillar 1 — RT-qPCR (Clinical)** | Vermeulen et al. (2009) / Ruijter et al. (2013) neuroblastoma benchmark (`59` targets + `5` refs, `366` cDNA samples, 5-point `10×` std curve, `NTC`) | `ramiromagno/vermeulen` (`PMID: 22975077` / `DOI: 10.1016/j.ymeth.2012.08.011`; orig. `PMID: 19515614` / `10.1016/S1470-2045(09)70154-8`) | `amplification_curves.csv.gz` · `reactions.csv.gz` · `samples.csv.gz` · `targets.csv.gz` | `13,885,560` · `79,429` · `963` · `315` | `e61f28f50c65` · `5594f8368983` · `6090e71f1677` · `550af70c1999` |
| **Pillar 1 — RT-qPCR (RDML)** | Official RDML Consortium sample plates (`std`, `ntc`, `unkn`, melt curves) | `PCRuniversum/RDML` & `ramiromagno/rdml` | `lc96_bACTXY.rdml` · `BioRad_qPCR_melt.rdml` · `stepone_std.rdml` · `QPCRCourseApril2015_plate_1_.rdml` · `1507AA03.rdml` | `379,603` · `74,510` · `8,740` · `61,184` · `74,520` | `9a5003b333fd` · `33a7fa6982a4` · `d05f9b83584e` · `779efc67f91e` · `915b43193cf7` |
| **Pillar 2 — Sanger (Synthego ICE)** | WT vs. edited indel phase-shift, knock-in, low-quality trace & batch sheet | `synthego-open/ice` (`ice/tests/test_data/`) | `good_example_control.ab1` · `good_example_edited.ab1` · `donor_example_control.ab1` · `donor_example_knockin.ab1` · `low_quality_control.ab1` · `batch_example.xlsx` | `169,741` · `170,165` · `209,831` · `212,915` · `222,838` · `38,419` | `84d3cf3eb10d` · `21610476aac8` · `73f52b7eee7a` · `6df68a858212` · `ba7ebee3ab58` · `c74d1e336c77` |
| **Pillar 2 — Sanger (`sangerseqR`)** | Heterozygous double-peak / indel chromatogram (Hill et al. 2014, *Poly Peak Parser*) | `jonathonthill/sangerseqR` (`inst/extdata/`) | `heterozygous.ab1` | `328,003` | `d672d6172685` |
| **Pillar 2 — Sanger (`tracy`)** | Paired forward/reverse traces + reference (Rausch et al. 2020) | `galaxyproject/tools-iuc` (`tools/tracy/test-data/`) | `input1_f.ab1` · `input1_r.ab1` · `reference1.fasta` | `317,727` · `315,062` · `2,575` | `2f0a4b6659e6` · `6aea88bfe5eb` · `53d594662a7c` |
| **Pillar 3 — RefSeq & Pseudogenes** | `PTEN`, `PTENP1`, `GAPDH`, `GAPDHP1/63/72`, `TP53` (GenBank `.gb` with exon coordinates + `.fasta`) | NCBI RefSeq E-utilities (`nuccore`) | `PTEN_NM_000314.8.gb/.fasta` · `PTENP1_NR_023917.1.gb/.fasta` · `GAPDH_NM_002046.7.gb/.fasta` · `GAPDHP1_NG_001123.6.fasta` · `GAPDHP63_NG_006998.4.fasta` · `GAPDHP72_NG_009329.4.fasta` · `TP53_NM_000546.6.gb/.fasta` | `35,305`/`8,730` · `13,677`/`4,085` · `25,502`/`1,408` · `1,221` · `1,608` · `1,614` · `37,805`/`2,628` | `1cc9aa20c292`/`f27375948baf` · `8ca85f57b32a`/`03b69d45b569` · `1b4db78af5aa`/`24e5b384b19e` · `816698c7f95b` · `0f4a26f33177` · `915c2e516cda` · `c14355676c07`/`b29a603f664c` |

Full source URLs, exact byte counts, magic-byte validation (`OK` for all 30 files), and 64-character `SHA-256` digests are stored in [`results/tables/input_checksums.csv`](../results/tables/input_checksums.csv).

---

## 2. Pre-Registered Hypotheses & Planned Counterfactual Audits

| Hypothesis | Test Plan | Naive Pitfall (Baseline) | Forensic Audit Standard | Verdict |
|---|---|---|---|---|
| **H1 — Efficiency & Reference Gene Bias in RT-qPCR** | Compare naive `2^(-ΔΔCt)` against **Pfaffl efficiency-corrected** quantification using `geNorm` mRNA refs (with/without `ALUsq`) + `GTEx v10` 54-tissue check + RDML audit. | Assumes `E = 100%` (`slope = -3.32`) and treats `ALUsq`/`GAPDH` as universally stable. | `MIQE pass = 51/64`; `ALUsq` fails (`E=568.8%`, `R²=0.655`, `NTC_FAIL Cq=22.94`); naive `2^(-ΔΔCt)` shows `11.88%` median p95 error (max `44.79%` `NTRK1`); `GTEx v10`: `HMBS` `5.7×` vs `GAPDH` `44.6×` dynamic range; `500`-iter null FPR `0.95%`. | **`ROBUST`** |
| **H2 — Sanger `.ab1` Quality & Heterozygosity Forensics** | Parse raw `DATA9`–`DATA12` channels (`FWO_1`), **Mott trimming** (`p=0.05`/`0.01`), `IUPAC` het-peak ratios, upstream-plateau **indel phase-shift** changepoint, Cas9 cut-site accuracy & `tracy` alignment. | Uses raw untrimmed consensus or naive `Qmed < 25` QC (which falsely rejects real heterozygous indels). | Separates `4` `INDEL_PHASE_SHIFT` (`good_example_edited` `-3 bp`, `donor_example_knockin` `+4 bp` from Cas9 cut; `heterozygous`; `input1_r`) from `low_quality_control` (`GLOBAL_LOW_QUALITY_FAIL`); `tracy` error drops `1.91% → 0.20% → 0.00%` (`input1_f`); `0.00%` null FP (`500×8`). | **`ROBUST`** |
| **H3 — Anti-Pseudogene Primer Specificity** | Audit 9-pair panel (`PTEN`/`PTENP1`, `GAPDH`/`GAPDHP1/63/72`, `TP53`) with `primer3-py`, Ensembl `MANE Select` introns, `3'`-end mismatches & `gnomAD` v4 (`3,413` exonic variants) + `26`-junction scan & `500`-draw CDS null. | Relies on exon-exon junction spanning alone (`gDNA` protection only). | `87.5%` (`PTEN`) & `76.6%` (`GAPDH`) of junction oligos still have `0 mm` in `3'`-5nt vs. processed pseudogenes; random CDS null cross-amps `97.6%` (`PTEN`) & `95.8%` (`GAPDH`); **`3/9`** rescued pairs pass 4 independent gates (+ composite Overall; `206` gnomAD hits mapped). | **`ROBUST`** |

---

## 3. Non-Overstated Claim & Exclusion Rules

- No synthetic or fabricated datasets may be presented as empirical wet-lab findings; if synthetic stress-tests are ever used for unit testing (`pytest`), they must be strictly labeled as `SYNTHETIC_UNIT_TEST`.
- Failed wells (`Ct` technical replicate spread above threshold, `NTC` amplification, or `No-RT` gDNA contamination) must be documented in Stage `01` metadata forensics before any fold-change calculation.
- Final verdicts will follow the 4-tier non-overstated standard once executed (`ROBUST`, `CONDITIONAL`, `FRAGILE`, or `REFUTED`).
