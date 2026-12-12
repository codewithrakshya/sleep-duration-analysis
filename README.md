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

The Wynton workflow uses GCTB's summary-statistic SBayesS model with the SGE `qsub` workflow in `hpc/`. Put the GWAS file(s) for the trait(s) you plan to analyze under `input/gwas_summary_statistics/` in this repository. This input directory is git-ignored. Each submission processes only the selected trait; for SleepFactor alone, only `SleepFactor_LocusBlend.b37.tsv.gz` is required. The other component-GWAS files are optional and are only needed if you also want estimates for those traits.

| Trait | Summary-statistic file | FUMA-configured N* |
| --- | --- | ---: |
| SleepFactor | `SleepFactor_LocusBlend.b37.tsv.gz` | 460,003 |
| Dashti | `Dashti2019slepdur.chrall.CPRA_b37.tsv.gz` | 446,118 |
| Austin-Zimmerman short sleep | `AustinZimmerman2023_ShortSleep.b37.chrall.tsv.gz` | 539,349 |
| Portas | `PortasL2026_SleepDuration.b37.chrall.tsv.gz` | 80,013 |

*These values are from the corresponding local FUMA `params.config` files; they are not independently verified study sample sizes. SleepFactor uses its configured value; the component-GWAS converters use per-variant `N`/`SS` when present and fall back to the configured value otherwise.

The FUMA settings use a 1000 Genomes Phase 3 European panel. The public GCTB [UK Biobank EUR HapMap3 sparse-LD archive](https://cnsgenomics.com/data/GCTB/ukbEURu_imp_v3_HM3_n50k.chisq10.zip) is structurally compatible with GCTB SBayesS, and its UKB European ancestry makes it a plausible European reference proxy. It is not the same cohort or LD panel as 1000 Genomes, so it is not an exact match to the FUMA settings; report the reference used and prefer a sensitivity analysis with the intended 1000 Genomes panel if exact panel consistency matters.

The archive contains both `ukbEURu_imp_v3_HM3_n50k.chisq10.ldm.sparse.info` and `.ldm.sparse.bin`. The `.info` file includes the matrix's `A1`, `A2`, and `A2Freq` columns; `A2Freq` is the frequency of the matrix's second allele. There is no separate frequency file in the archive and no external PLINK `.frq` file is needed. The converter matches variants by SNP ID and allele pair (accepting either allele order), uses the matrix frequency aligned to each GWAS effect allele, and skips absent IDs or incompatible allele pairs while reporting their counts. It writes GCTB's documented `.ma` columns `SNP A1 A2 freq b se p N`, where `A1` is the effect allele and `freq` is its frequency. `eur_w_ld_chr` is LDSC LD-score data, not a GCTB matrix.

The archive is about 5.73 GB compressed; its sparse `.bin` expands to about 10.18 GB and the `.info` to about 219 MB. Keep both the archive and extracted files outside this Git repository and allow at least 20 GB free for download plus extraction.

#### Transfer data from your Mac

Run these commands in a **Mac terminal**, not in a Wynton `dev`/compute shell. Wynton's published SSH example uses `log2.wynton.ucsf.edu`; outside the UCSF network, connect to the UCSF VPN or complete Wynton's SSH two-factor authentication. The `/Users/...` paths below exist only on the Mac.

```bash
WYNTON_SSH='rakshyasharma@log2.wynton.ucsf.edu'
WYNTON_PROJECT='/wynton/group/andrews/users/rakshyasharma/sleep-duration-analysis'

ssh "$WYNTON_SSH" "mkdir -p '$WYNTON_PROJECT/input/gwas_summary_statistics'"
rsync -avP \
  /Users/rakshyasharma/YueSleep/LocusBlend/SleepFactor_LocusBlend.b37.tsv.gz \
  "$WYNTON_SSH:$WYNTON_PROJECT/input/gwas_summary_statistics/"
rsync -avP \
  /Users/rakshyasharma/YueSleep/Dashti2019slepdur.chrall.CPRA_b37.tsv.gz \
  /Users/rakshyasharma/YueSleep/AustinZimmerman2023_ShortSleep.b37.chrall.tsv.gz \
  /Users/rakshyasharma/YueSleep/PortasL2026_SleepDuration.b37.chrall.tsv.gz \
  "$WYNTON_SSH:$WYNTON_PROJECT/input/gwas_summary_statistics/"
```

The repository is already cloned at `/wynton/group/andrews/users/rakshyasharma/sleep-duration-analysis`. If setting it up on another Wynton account, clone it **after SSHing to Wynton**:

```bash
git clone https://github.com/codewithrakshya/sleep-duration-analysis.git \
  /wynton/group/andrews/users/rakshyasharma/sleep-duration-analysis
```

#### Download and submit on Wynton

SSH to Wynton first, then run the following there. Do not run these Wynton paths in a Mac terminal.

```bash
cd /wynton/group/andrews/users/rakshyasharma/sleep-duration-analysis
REFDIR=/wynton/group/andrews/users/rakshyasharma/gctb_reference
mkdir -p "$REFDIR"
df -h "$REFDIR"
curl -fL --retry 5 \
  -o "$REFDIR/ukbEURu_imp_v3_HM3_n50k.chisq10.zip" \
  https://cnsgenomics.com/data/GCTB/ukbEURu_imp_v3_HM3_n50k.chisq10.zip
unzip -tq "$REFDIR/ukbEURu_imp_v3_HM3_n50k.chisq10.zip"
unzip -n "$REFDIR/ukbEURu_imp_v3_HM3_n50k.chisq10.zip" -d "$REFDIR"

GCTB_ROOT="$HOME/software/gctb-2.5.1"
mkdir -p "$GCTB_ROOT"
curl -fL --retry 3 \
  -o "$GCTB_ROOT/gctb_2.5.1_Linux.zip" \
  https://cnsgenomics.com/software/gctb/download/gctb_2.5.1_Linux.zip
unzip -o "$GCTB_ROOT/gctb_2.5.1_Linux.zip" -d "$GCTB_ROOT"
export GCTB_BIN="$GCTB_ROOT/gctb_2.5.1_Linux/gctb"
chmod +x "$GCTB_BIN"
test -x "$GCTB_BIN"

export GWAS_SUMSTATS_DIR="$PWD/input/gwas_summary_statistics"
export GCTB_LDM="$REFDIR/ukbEURu_imp_v3_HM3_n50k.chisq10.ldm.sparse"

# Submit one trait first, then check its output before submitting the others.
bash hpc/submit_gctb.sh sleepfactor
qstat -u "$USER"

# After confirming the first run, submit the remaining traits individually:
bash hpc/submit_gctb.sh dashti
bash hpc/submit_gctb.sh austin_short
bash hpc/submit_gctb.sh portas
```

`GCTB_LDM` is the prefix ending in `.ldm.sparse`; the matching `.info` and `.bin` files must exist. The workflow uses the official Linux GCTB 2.5.1 binary and SGE `qsub`/`#$` directives, not Slurm. GCTB writes the posterior SNP-heritability estimate as `hsq` in each `results/gctb/<trait>.parRes` file.

Wynton's last day for job submission is January 31, 2027, with remaining jobs expected to finish by February 14, 2027; plan to complete these analyses before then.
