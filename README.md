# Sleep-duration analysis pipeline

A reproducible pipeline for identifying and interpreting Genomic SEM sleep-duration loci from FUMA outputs.

## Progress tracker

### Completed

- [x] Reorganized and locally stored the GenomicSEM, Dashti, Austin-Zimmerman, and Portas FUMA exports under `input/fuma/`.
- [x] Added Git ignore rules for large/private FUMA exports and local documentation.
- [x] Added FUMA export QC for locus, independent-SNP, and lead-SNP counts.
- [x] Compared all 93 GenomicSEM genomic risk loci with Dashti, Austin-Zimmerman, and Portas using the 250-kb FUMA locus-merging convention.
- [x] Identified 25 GenomicSEM loci that did not overlap any component GWAS locus under the selected rule.
- [x] Added GWAS Catalog overlap summaries for GenomicSEM loci.
- [x] Added novel-locus gene mapping and MAGMA prioritization output.
- [x] Added MAGMA gene-set, tissue-expression, and functional-summary extraction.
- [x] Added normalized ANNOVAR annotation counts and proportions.
- [x] Produced the meeting-ready final novel-locus and gene table.
- [x] Produced PNG and PDF presentation figures for locus novelty, association counts, Manhattan-style loci, genes, and annotations.
- [x] Annotated novel genomic-risk loci in the factor Manhattan-style plot with their representative lead-SNP rsIDs (or genomic identifiers when no rsID is available).
- [x] Quantified independent-SNP and lead-SNP density within genomic risk loci for GenomicSEM and Dashti.
- [x] Created an additional local note documenting the Dashti chromosome 17 export-count reconciliation discrepancy.
- [x] Added Wynton SGE job scripts and summary-statistic conversion for GCTB; the reference matrix and analysis runs still need to be completed.

### Remaining or needs validation

- [ ] Verify the Dashti locus 74 independent-SNP count discrepancy between `IndSigSNPs.txt` and `GenomicRiskLoci.txt` with the original FUMA job/configuration or rerun/export.
- [ ] Confirm the 250-kb overlap convention is appropriate for the letter and final presentation; retain both exact and flanked overlap evidence.
- [ ] Review the automated novel-locus gene list and remove/non-prioritize non-protein-coding or weakly supported candidates where appropriate.
- [ ] Perform final biological interpretation of significant MAGMA gene sets and tissue-expression results.
- [ ] Verify ANNOVAR plot categories against the normalized annotation summary and presentation plots.
- [ ] Compare significant GenomicSEM loci with known insomnia loci and GWAS results.
- [ ] Build the 1000 Genomes Phase 3 EUR reference matrix and run/interpret GCTB SNP heritability for SleepFactor and the three component GWASs on Wynton.
- [ ] Add standard errors and confidence intervals for GCTB estimates.
- [ ] Run genetic-correlation and MR analyses for the sleep-factor trait, keeping outputs separate from Long COVID.
- [ ] Explore SuperGNOVA or other complementary genetic-correlation methods if needed.
- [ ] Prepare concise manuscript/letter text and final slide/table wording.

## Planned pipeline stages

1. QC FUMA exports.
2. Compare GenomicSEM loci with Dashti, Austin-Zimmerman, and Portas FUMA loci.
3. Compare candidate-specific loci with the GWAS Catalog.
4. Prioritize mapped and MAGMA-supported genes.
5. Summarize FUMA functional and pathway results.
6. QC ANNOVAR annotation categories and plots.
7. Join final meeting deliverables.
8. Generate presentation figures, including locus-count and SNP-density analyses.

GCTB heritability jobs for Wynton are isolated under `hpc/`. Wynton uses SGE (`qsub` with `#$` directives), not Slurm. Wynton currently accepts only public P1-P2 data and is scheduled to stop accepting jobs on January 31, 2027.

## Usage

Place FUMA exports under `input/fuma/`. The factor pipeline automatically uses the highest-numbered directory matching `SleepDuration_Factor_FUMA_job*`; when job `782486` is added, it will be selected automatically. Source GWAS exports can remain explicitly configured in `config/analysis.yaml`.

The repository intentionally excludes FUMA exports, GWAS summary-statistic files, LD/reference resources, generated output tables, figures, and workbooks. Add the required inputs locally; Git ignores their contents while retaining the input-directory placeholders. Do not force-add private, restricted, or large research data.

Install the Python dependencies before running the pipeline:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The LDtrait workbook and plotting utilities are maintained under `scripts/` and use local LDtrait exports/workbooks as inputs; keep those inputs and generated figures under the ignored `output/` directory. The standalone R analysis scripts require `data.table`, `ggplot2`, `eulerr`, `openxlsx`, and `UpSetR` as applicable.

```bash
python3 scripts/run_pipeline.py
```

This runs every local analysis stage and archives the result tables, figures, and supplementary workbook under `results_archive/YYYY-MM-DD/<FUMA job>/`. The current working copies are also left in their normal locations. Snakemake remains available for rebuilding individual targets with:

```bash
snakemake --cores 8
```

### GCTB heritability on Wynton

The Wynton workflow uses GCTB's summary-statistic SBayesS model. The four input files are expected in the parent `YueSleep` directory (or in the directory set by `YUESLEEP_ROOT`):

| Trait | Summary-statistic file | N used |
| --- | --- | ---: |
| SleepFactor | `LocusBlend/SleepFactor_LocusBlend.b37.tsv.gz` | 460,003 |
| Dashti | `Dashti2019slepdur.chrall.CPRA_b37.tsv.gz` | 446,118 |
| Austin-Zimmerman short sleep | `AustinZimmerman2023_ShortSleep.b37.chrall.tsv.gz` | 539,349 |
| Portas | `PortasL2026_SleepDuration.b37.chrall.tsv.gz` | 80,013 |

These N values are the values configured in the corresponding FUMA job metadata. They should be checked against the source studies before interpreting estimates.

The FUMA jobs specify a 1000 Genomes Phase 3 European panel. A public alternative is the GCTB-hosted [UKB EUR HapMap3 sparse-LD reference](https://cnsgenomics.com/data/GCTB/ukbEURu_imp_v3_HM3_n50k.chisq10.zip), a roughly 5.7-GB download. This is UK Biobank-derived rather than 1000 Genomes, so confirm that this reference and its HapMap3 variant coverage are appropriate for the analysis. The matrix must include matching `.ldm.sparse.info` and `.ldm.sparse.bin` files.

```bash
mkdir -p /path/to/shared/reference/gctb
cd /path/to/shared/reference/gctb
curl -fL --retry 5 \
  -o ukbEURu_imp_v3_HM3_n50k.chisq10.zip \
  https://cnsgenomics.com/data/GCTB/ukbEURu_imp_v3_HM3_n50k.chisq10.zip
unzip -l ukbEURu_imp_v3_HM3_n50k.chisq10.zip | head -30
unzip ukbEURu_imp_v3_HM3_n50k.chisq10.zip
```

Extract the archive on Wynton into project/shared storage with enough space; do not extract it into this Git repository. Then set the paths and submit one trait at a time:

```bash
export YUESLEEP_ROOT=/path/on/wynton/YueSleep
export GCTB_BIN=/path/to/gctb
export GCTB_LDM=/path/to/reference/ukbEURu_imp_v3_HM3_n50k.chisq10.ldm.sparse
export GCTB_REF_FREQ=/path/to/matching/reference.frq

bash hpc/submit_gctb.sh sleepfactor
bash hpc/submit_gctb.sh dashti
bash hpc/submit_gctb.sh austin_short
bash hpc/submit_gctb.sh portas
```

`GCTB_LDM` is the prefix ending in `.ldm.sparse`; the corresponding `.info` and `.bin` files must exist. The current submission scripts also require a matching PLINK frequency file at `GCTB_REF_FREQ`, particularly to provide allele frequencies when converting SleepFactor summary statistics. Confirm whether the public archive contains usable matching frequencies; otherwise, the scripts need a frequency source before the jobs can run. Once configured, the job converts each source file to GCTB `.ma` format, then runs `gctb --sbayes S --ldm ... --gwas-summary ...`. Results are written under `results/gctb/`, including GCTB's `.parRes` parameter results.

The source GWAS files are large external files and are not copied to Wynton by these scripts. Transfer them to Wynton first and set `YUESLEEP_ROOT` to their location. Install or build GCTB on Wynton before submitting the jobs.
