# Stage 01 — Metadata & Input Forensics Report (`bio-metadata-forensics` v3.0)

**Status:** Complete  
**Severity Counts:** `BLOCKER = 0` | `MAJOR = 2` | `MINOR = 3`  
**Total Verified Files:** `30` (`16,685,683` bytes / `15.91 MB`)  
**QC Figure:** [`fig0_stage01_input_forensics.png`](../figures/fig0_stage01_input_forensics.png)

---

## Phase 0 — Dataset Ontology & Anti-Tunnel-Vision Gate

1. **Outcome & design shape:** Multi-pillar wet-lab QC & forensic validation (RT-qPCR MIQE/Pfaffl/geNorm, Sanger `.ab1` trace QC & indel/het deconvolution, and anti-pseudogene primer specificity). Not a binary Case/Control DEG study.
2. **Primary files, join keys & reference versions:** 30 checksum-locked files — Vermeulen (`plate`, `well`, `dye`, `sample`, `target`), 5 RDML XML v1.1+ archives, 8 ABIF `.ab1` traces (+ `batch_example.xlsx`, `reference1.fasta`), and 7 NCBI RefSeq loci (`NM_000314.8`, `NR_023917.1`, `NM_002046.7`, `NG_001123.6`, `NG_006998.4`, `NG_009329.4`, `NM_000546.6`).
3. **Unit of independence (`N`) vs. record count (`n`):** Vermeulen has `N = 366` unknown neuroblastoma cDNA samples across `64` single-target plates (`n = 24,576` wells, `1,226,880` cycle rows); technical triplicates exist for `5` standard-curve levels and `NTC`. Sanger has `8` trace files. RefSeq has `7` loci.
4. **Project-specific input failure hypotheses:** (a) SYBR Green NTC primer-dimer/contamination; (b) `ALUsq` repetitive normalizer conflation with single-copy mRNA refs; (c) unclipped low-Q / phase-shifted `.ab1` tails; (d) exon-junction-only primers failing against intronless processed pseudogenes (`PTENP1`, `GAPDHP*`).

---

## 5-Pillar Forensic Audit Ledger

| Pillar | Check ID | Severity | Status | Metric | Detail |
|---|---|---|---|---|---|
| P1_Provenance | `CHK_FILE_INTEGRITY` | **PASS** | PASS | `30 files, 16,685,683 B, 0 magic_fails` | All raw and reference inputs re-hashed with SHA-256 and verified via magic bytes/headers. |
| P1_Provenance | `VERM_JOIN_INTEGRITY` | **PASS** | PASS | `orphans=(0,0,0,0), dups=(0,0), plate!=target=0` | Exact 1:1 / many:1 key alignment verified after documented plate->target fill on NTC wells (0 mismatches across 24,384 non-NTC wells). |
| P1_Provenance | `VERM_NTC_TARGET_NAN_RECOVERED` | **MINOR** | FIX | `192 NTC ('water') wells had target=NaN (64×3: P20/P22/P24)` | Caught silent inner-join trap: a naive merge(reactions, targets, on='target') drops ALL 192 NTC wells! Recovered deterministically from plate (plate==target on 100% of non-NTC wells). |
| P2_Independence | `VERM_WELL_AND_CYCLE_COUNT` | **MINOR** | WARN | `24576/24576 wells; 1,226,880/1,228,800 rows (diff=1,920)` | Cycle count distribution per well: {45: 384, 50: 24192}; sole 45-cycle plate: ALUsq (384 wells × 5 fewer cycles = 1,920 rows); plates with !=384 wells: 0. |
| P4_Scale_Health | `VERM_FLUOR_NUMERICS` | **PASS** | PASS | `NaN=0, Inf=0, negative=0` | Raw baseline-uncorrected LightCycler480 SYBR Green I fluorescence scale verified (no NaN/Inf). |
| P4_Scale_Health | `VERM_NTC_PRIMER_DIMER_FLAG` | **MAJOR** | WARN | `13/64 targets have NTC ΔF >= 20% of STD_15 ΔF` | Flagged targets (to audit via amplification shape/Cq in Stage 02): ALUsq, DPYSL3, NM23A, WSB1, CAMTA1, CAMTA2, PAICS, MAP2K4, MCM2, FYN, ECEL1, GNB1, TYMS |
| P2_Independence | `VERM_ALUSQ_REF_NOTE` | **MINOR** | WARN | `ALUsq labeled target_type='ref'` | Among the 5 reference targets (ALUsq, HPRT1, HMBS, UBC, SDHA), ALUsq amplifies repetitive Alu elements (total cDNA proxy), not a single-copy mRNA gene; Stage 02 geNorm will evaluate with and without ALUsq. |
| P1_Provenance | `RDML_SCHEMA_PARSE` | **PASS** | PASS | `5 RDML files parsed (4 with adp, 1 with melt mdp)` | All RDML ZIP-XML archives validated; standard-curve (std), unknown (unkn), and NTC sample annotations inventoried. |
| P1_Provenance | `SANGER_ABIF_CHANNELS` | **PASS** | PASS | `8/8 .ab1 traces have DATA9-DATA12 channels` | Companion files verified: batch_example.xlsx (sheets=['Sheet1', 'Sheet2'], rows={'Sheet1': 11, 'Sheet2': 1}), reference1.fasta (MT121216.1:2501-5000, 2500 bp). |
| P4_Scale_Health | `SANGER_RAW_PHRED_QC` | **MAJOR** | WARN | `3/8 traces have Q20 < 70%` | Low-quality or phase-shifted traces flagged for Mott trimming & indel audit in Stage 03: heterozygous.ab1 (Q20=32.7%); donor_example_knockin.ab1 (Q20=39.5%); low_quality_control.ab1 (Q20=40.2%) |
| P1_Provenance | `REFSEQ_GB_FASTA_PARITY` | **PASS** | PASS | `4/4 GB-FASTA pairs EXACT_MATCH; 7 total RefSeq records` | Exon coordinates extracted from GenBank features; PTENP1 (1 exon) and GAPDHP1/63/72 confirm intronless processed pseudogene architecture. |

---

## Key Stage 01 Quantitative Findings

- **Vermeulen Row-Count Discrepancy Explained:** Actual rows = **`1,226,880`** vs. theoretical `64 × 384 × 50 = 1,228,800` (**difference = `1,920` rows**). Cycle-count distribution per well: `{'45': 384, '50': 24192}`. Sole 45-cycle plate: **`ALUsq`** (`384 × 5 = 1,920` rows). Cleaned reactions table saved to [`data/processed/vermeulen_reactions_clean.csv`](../../data/processed/vermeulen_reactions_clean.csv) (`24,576` rows, `0` NaN targets, `is_45cycle_plate` flag).
- **Vermeulen NTC Signal Audit:** **`13/64`** targets exhibit `NTC ΔF ≥ 20%` of `STD_15 ΔF` — flagged as `MAJOR` for Stage 02 Cq/amplification-curve inspection (no records dropped silently).
- **Vermeulen Reference Targets:** `ALUsq, HPRT1, HMBS, UBC, SDHA` (`ALUsq` flagged as repetitive Alu normalizer).
- **RDML Inventory:** `5` valid RDML XML archives inventoried in [`stage01_rdml_inventory.csv`](../tables/stage01_rdml_inventory.csv).
- **Sanger `.ab1` Inventory:** All `8/8` traces contain full `DATA9`–`DATA12` channels; see [`stage01_sanger_inventory.csv`](../tables/stage01_sanger_inventory.csv).
- **RefSeq Exon Architecture:** `4/4` GenBank–FASTA pairs have `EXACT_MATCH` sequence parity. `PTEN` (`9` exons), `GAPDH` (`9` exons), and `TP53` (`11` exons) are multi-exon; `PTENP1` and `GAPDHP1/63/72` are intronless (`1` exon).

---

## Primary-Source Bibliographic Audit (PubMed)

| PMID | First Author | Year | Journal | DOI | Title |
|---|---|---|---|---|---|
| [19515614](https://pubmed.ncbi.nlm.nih.gov/19515614/) | Vermeulen J | 2009 | The Lancet. Oncology | `10.1016/S1470-2045(09)70154-8` | Predicting outcomes for children with neuroblastoma using a multigene-expression signature: a retrospective SIOPEN/COG/GPOH study |
| [22975077](https://pubmed.ncbi.nlm.nih.gov/22975077/) | Ruijter JM | 2013 | Methods (San Diego, Calif.) | `10.1016/j.ymeth.2012.08.011` | Evaluation of qPCR curve analysis methods for reliable biomarker discovery: bias, resolution, precision, and implications |
| [19246619](https://pubmed.ncbi.nlm.nih.gov/19246619/) | Bustin SA | 2009 | Clinical chemistry | `10.1373/clinchem.2008.112797` | The MIQE guidelines: minimum information for publication of quantitative real-time PCR experiments |
| [11328886](https://pubmed.ncbi.nlm.nih.gov/11328886/) | Pfaffl MW | 2001 | Nucleic acids research | — | A new mathematical model for relative quantification in real-time RT-PCR |
| [12184808](https://pubmed.ncbi.nlm.nih.gov/12184808/) | Vandesompele J | 2002 | Genome biology | — | Accurate normalization of real-time quantitative RT-PCR data by geometric averaging of multiple internal control genes |
| [25160973](https://pubmed.ncbi.nlm.nih.gov/25160973/) | Hill JT | 2014 | Developmental dynamics : an official publication of the American Association of Anatomists | `10.1002/dvdy.24183` | Poly peak parser: Method and software for identification of unknown indels using sanger sequencing of polymerase chain reaction products |
| [32171249](https://pubmed.ncbi.nlm.nih.gov/32171249/) | Rausch T | 2020 | BMC genomics | `10.1186/s12864-020-6635-8` | Tracy: basecalling, alignment, assembly and deconvolution of sanger chromatogram trace files |

> _Note: Pfaffl (2001) and Vandesompele (2002) were verified via exact DOI search in PubMed (`10.1093/nar/29.9.e45` and `10.1186/gb-2002-3-7-research0034`), even though their legacy PubMed XML records omit the DOI attribute (`—`)._

---

## Blind Spots & No-Silent-Drop Gate

Zero samples, wells, or traces were silently dropped in Stage 01. Known blind spots:
- Vermeulen raw data provides fluorescence curves without per-patient clinical outcome/age/MYCN covariates, so Stage 02 evaluates technical MIQE/Pfaffl/geNorm performance rather than clinical survival.
- Sanger .ab1 traces come from public benchmark kits (Synthego ICE, sangerseqR, Galaxy tracy) rather than matched PTEN/GAPDH clinical amplicons; Pillar 2 & Pillar 3 are intentionally decoupled.
- No-RT (minus reverse-transcriptase) controls are not annotated inside the Vermeulen plate table; gDNA contamination is audited conceptually in Pillar 3 via exon-spanning primer checks.
- Exact same-plate well swaps among unknown neuroblastoma cDNA samples (n=366) cannot be detected from SYBR fluorescence alone without orthogonal SNP/sample fingerprinting.

## Stage 02 Handoff Questions

1. Which Vermeulen targets fail the MIQE standard-curve efficiency gate (E outside 90%-110% or R² < 0.99), and how strongly does naive 2^(-ΔΔCt) diverge from Pfaffl?
2. How does geNorm/NormFinder reference-gene ranking change when the repetitive Alu target ALUsq is included vs. excluded?
3. Which targets flagged with high NTC ΔF in Stage 01 show true low-Cq primer-dimer amplification vs. late-cycle (>38) background drift?
4. Can GTEx v10 baseline tissue expression confirm whether HPRT1, HMBS, UBC, SDHA, and GAPDH stay stable across human tissues?
