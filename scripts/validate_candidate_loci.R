# ============================================================
# Validate 25 candidate SleepDuration factor loci
# against the three contributing GWAS:
#
#   1. Dashti sleep duration
#   2. Austin-Zimmerman short sleep (reversed)
#   3. Portas sleep duration
#
# For each candidate factor locus, this script extracts:
#
#   A. Exact factor lead-SNP association in all four GWAS
#   B. Strongest SNP anywhere inside the FUMA locus
#      in all four GWAS
#
# This helps distinguish:
#
#   - factor loci with strong subthreshold input-GWAS evidence
#   - factor loci driven primarily by one input GWAS
#   - loci with little obvious input-GWAS regional evidence
#
# IMPORTANT:
# "regional_pattern" is descriptive triage only.
# It is NOT a formal novelty classification.
# ============================================================


# ------------------------------------------------------------
# 1. LOAD PACKAGE
# ------------------------------------------------------------

suppressPackageStartupMessages(
  library(data.table)
)


# ------------------------------------------------------------
# 2. FILE PATHS
# ------------------------------------------------------------

genomicsem_root <- "/Users/rakshyasharma/genomicsem-workflow"

analysis_root <- "/Users/rakshyasharma/YueSleep/sleep-duration-analysis"


# FUMA genomic-risk-locus table from the updated
# unit-loading / Dashti-anchored SleepFactor FUMA run

fuma_file <- file.path(
  analysis_root,
  "input/fuma/SleepFactor_unitloading_Dashti_FUMA_job782486/GenomicRiskLoci.txt"
)


# Final unit-loading SleepFactor GWAS

factor_file <- file.path(
  genomicsem_root,
  "results/2026-10-28/sleep_duration_factor_gwas.tsv.gz"
)


# Full contributing GWAS files used for GenomicSEM

austin_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Austin_short_reversed.tsv.gz"
)

dashti_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Dashti_sleep_duration.tsv.gz"
)

portas_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Portas_sleep_duration.tsv.gz"
)


# Output directory

output_dir <- file.path(
  analysis_root,
  "output"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Full detailed output

output_file <- file.path(
  output_dir,
  "candidate_locus_input_GWAS_validation.tsv"
)


# Smaller table for review / presentation

summary_file <- file.path(
  output_dir,
  "candidate_locus_validation_summary.tsv"
)


# ------------------------------------------------------------
# 3. CHECK ALL INPUT FILES
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("CHECKING INPUT FILES\n")
cat("============================================================\n\n")


input_files <- c(
  FUMA = fuma_file,
  Factor = factor_file,
  Austin = austin_file,
  Dashti = dashti_file,
  Portas = portas_file
)


for (nm in names(input_files)) {

  cat(
    sprintf(
      "%-8s : %s\n",
      nm,
      input_files[[nm]]
    )
  )
}


missing_files <- input_files[
  !file.exists(input_files)
]


if (length(missing_files) > 0) {

  cat("\nERROR: Missing input file(s):\n\n")

  for (f in missing_files) {
    cat("  ", f, "\n")
  }

  stop(
    "\nCannot continue until all input files exist."
  )
}


cat("\nAll required files found.\n")


# ------------------------------------------------------------
# 4. DEFINE THE 25 CANDIDATE FACTOR LOCI
#
# These are the FUMA GenomicLocus IDs classified as
# candidate novel in the current locus-comparison analysis.
# ------------------------------------------------------------

candidate_loci <- c(
  1, 5, 7, 8, 9,
  11, 15, 21, 22, 26,
  32, 34, 50, 52, 56,
  57, 58, 68, 71, 72,
  73, 76, 80, 86, 93
)


cat("\n")
cat("Candidate loci requested:", length(candidate_loci), "\n")

cat(
  "Locus IDs:",
  paste(candidate_loci, collapse = ", "),
  "\n"
)


# ------------------------------------------------------------
# 5. READ FUMA GENOMIC RISK LOCI
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("READING FUMA GENOMIC RISK LOCI\n")
cat("============================================================\n\n")


fuma <- fread(
  fuma_file
)


cat(
  "FUMA loci loaded:",
  nrow(fuma),
  "\n"
)


required_fuma_columns <- c(
  "GenomicLocus",
  "rsID",
  "chr",
  "pos",
  "p",
  "start",
  "end"
)


missing_fuma_columns <- setdiff(
  required_fuma_columns,
  names(fuma)
)


if (length(missing_fuma_columns) > 0) {

  stop(
    "FUMA file is missing required column(s): ",
    paste(
      missing_fuma_columns,
      collapse = ", "
    )
  )
}


candidate <- fuma[
  GenomicLocus %in% candidate_loci
]


setorder(
  candidate,
  GenomicLocus
)


cat(
  "Candidate loci found in FUMA:",
  nrow(candidate),
  "\n"
)


if (nrow(candidate) != length(candidate_loci)) {

  missing_loci <- setdiff(
    candidate_loci,
    candidate$GenomicLocus
  )

  stop(
    "Expected 25 candidate loci but did not find: ",
    paste(
      missing_loci,
      collapse = ", "
    )
  )
}


cat("\nCandidate FUMA loci:\n")

print(
  candidate[
    ,
    .(
      GenomicLocus,
      rsID,
      chr,
      pos,
      p,
      start,
      end
    )
  ]
)


# ------------------------------------------------------------
# 6. READ FACTOR GWAS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("READING SLEEPFACTOR GWAS\n")
cat("============================================================\n\n")


factor <- fread(
  factor_file,
  select = c(
    "SNP",
    "CHR",
    "BP",
    "A1",
    "A2",
    "MAF",
    "beta_SleepDuration",
    "SE_SleepDuration",
    "p_val_SleepDuration"
  )
)


setnames(
  factor,
  old = c(
    "beta_SleepDuration",
    "SE_SleepDuration",
    "p_val_SleepDuration"
  ),
  new = c(
    "BETA",
    "SE",
    "P"
  )
)


cat(
  "SleepFactor SNPs loaded:",
  format(
    nrow(factor),
    big.mark = ","
  ),
  "\n"
)


# ------------------------------------------------------------
# 7. FUNCTION TO READ INPUT GWAS
#
# Prepared full GWAS files contain:
#
# SNP CHR BP A1 A2 MAF BETA SE P N
# ------------------------------------------------------------

read_input_gwas <- function(
  file,
  label
) {

  cat(
    "\nReading ",
    label,
    "...\n",
    sep = ""
  )


  x <- fread(
    file,
    select = c(
      "SNP",
      "CHR",
      "BP",
      "A1",
      "A2",
      "MAF",
      "BETA",
      "SE",
      "P"
    )
  )


  cat(
    label,
    " SNPs loaded: ",
    format(
      nrow(x),
      big.mark = ","
    ),
    "\n",
    sep = ""
  )


  return(x)
}


# ------------------------------------------------------------
# 8. READ THREE CONTRIBUTING GWAS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("READING CONTRIBUTING GWAS\n")
cat("============================================================\n")


austin <- read_input_gwas(
  austin_file,
  "Austin"
)


dashti <- read_input_gwas(
  dashti_file,
  "Dashti"
)


portas <- read_input_gwas(
  portas_file,
  "Portas"
)


# ------------------------------------------------------------
# 9. BASIC QC
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("BASIC GWAS QC\n")
cat("============================================================\n\n")


gwas_list <- list(
  Factor = factor,
  Austin = austin,
  Dashti = dashti,
  Portas = portas
)


for (nm in names(gwas_list)) {

  x <- gwas_list[[nm]]

  cat(
    nm,
    ": ",
    format(
      nrow(x),
      big.mark = ","
    ),
    " rows; ",
    format(
      uniqueN(x$SNP),
      big.mark = ","
    ),
    " unique SNPs\n",
    sep = ""
  )
}


# ------------------------------------------------------------
# 10. CREATE SNP KEYS
#
# This makes exact lead-SNP lookup fast.
# ------------------------------------------------------------

setkey(
  factor,
  SNP
)

setkey(
  austin,
  SNP
)

setkey(
  dashti,
  SNP
)

setkey(
  portas,
  SNP
)


# ------------------------------------------------------------
# 11. FUNCTION:
# GET EXACT FACTOR LEAD SNP FROM A GWAS
# ------------------------------------------------------------

get_lead_snp <- function(
  gwas,
  snp
) {

  x <- gwas[
    .(snp)
  ]


  if (nrow(x) == 0) {

    return(
      list(
        present = FALSE,
        p = NA_real_,
        beta = NA_real_,
        se = NA_real_,
        maf = NA_real_,
        a1 = NA_character_,
        a2 = NA_character_,
        chr = NA_integer_,
        bp = NA_integer_
      )
    )
  }


  # In case duplicate IDs somehow exist,
  # retain the first occurrence.

  x <- x[1]


  return(
    list(
      present = TRUE,
      p = x$P,
      beta = x$BETA,
      se = x$SE,
      maf = x$MAF,
      a1 = x$A1,
      a2 = x$A2,
      chr = x$CHR,
      bp = x$BP
    )
  )
}


# ------------------------------------------------------------
# 12. FUNCTION:
# FIND STRONGEST SNP WITHIN A FUMA REGION
#
# IMPORTANT:
# This uses the exact FUMA start/end boundaries.
#
# Regional minimum P is descriptive.
# It is NOT by itself evidence that a locus is the same signal.
# ------------------------------------------------------------

get_region_min <- function(
  gwas,
  chromosome,
  region_start,
  region_end
) {

  x <- gwas[
    CHR == chromosome &
    BP >= region_start &
    BP <= region_end &
    is.finite(P) &
    P > 0 &
    P <= 1
  ]


  if (nrow(x) == 0) {

    return(
      list(
        n = 0L,
        snp = NA_character_,
        p = NA_real_,
        beta = NA_real_,
        se = NA_real_,
        maf = NA_real_,
        a1 = NA_character_,
        a2 = NA_character_,
        bp = NA_integer_
      )
    )
  }


  i <- which.min(
    x$P
  )


  best <- x[i]


  return(
    list(
      n = nrow(x),
      snp = best$SNP,
      p = best$P,
      beta = best$BETA,
      se = best$SE,
      maf = best$MAF,
      a1 = best$A1,
      a2 = best$A2,
      bp = best$BP
    )
  )
}


# ------------------------------------------------------------
# 13. FUNCTION:
# CHECK WHETHER EXACT LEAD-SNP ALLELES MATCH FACTOR
#
# "same"    = A1/A2 identical
# "swapped" = A1/A2 reversed
# "other"   = allele mismatch
# "missing" = SNP absent
# ------------------------------------------------------------

allele_relationship <- function(
  factor_a1,
  factor_a2,
  other_a1,
  other_a2
) {

  if (
    is.na(other_a1) ||
    is.na(other_a2)
  ) {
    return("missing")
  }


  if (
    factor_a1 == other_a1 &&
    factor_a2 == other_a2
  ) {
    return("same")
  }


  if (
    factor_a1 == other_a2 &&
    factor_a2 == other_a1
  ) {
    return("swapped")
  }


  return("other")
}


# ------------------------------------------------------------
# 14. PREPARE RESULT CONTAINER
# ------------------------------------------------------------

results <- vector(
  mode = "list",
  length = nrow(candidate)
)


# ------------------------------------------------------------
# 15. LOOP THROUGH ALL 25 CANDIDATE LOCI
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("VALIDATING 25 CANDIDATE LOCI\n")
cat("============================================================\n")


for (i in seq_len(nrow(candidate))) {

  locus <- candidate[i]


  locus_number <- locus$GenomicLocus

  lead_snp <- locus$rsID

  chromosome <- as.integer(
    locus$chr
  )

  region_start <- as.integer(
    locus$start
  )

  region_end <- as.integer(
    locus$end
  )


  cat(
    "\n[",
    i,
    "/",
    nrow(candidate),
    "] Locus ",
    locus_number,
    " | ",
    lead_snp,
    " | chr",
    chromosome,
    ":",
    format(
      region_start,
      scientific = FALSE
    ),
    "-",
    format(
      region_end,
      scientific = FALSE
    ),
    "\n",
    sep = ""
  )


  # ----------------------------------------------------------
  # Exact factor lead SNP in each GWAS
  # ----------------------------------------------------------

  factor_lead <- get_lead_snp(
    factor,
    lead_snp
  )


  dashti_lead <- get_lead_snp(
    dashti,
    lead_snp
  )


  austin_lead <- get_lead_snp(
    austin,
    lead_snp
  )


  portas_lead <- get_lead_snp(
    portas,
    lead_snp
  )


  # ----------------------------------------------------------
  # Strongest SNP within same FUMA locus
  # ----------------------------------------------------------

  factor_region <- get_region_min(
    factor,
    chromosome,
    region_start,
    region_end
  )


  dashti_region <- get_region_min(
    dashti,
    chromosome,
    region_start,
    region_end
  )


  austin_region <- get_region_min(
    austin,
    chromosome,
    region_start,
    region_end
  )


  portas_region <- get_region_min(
    portas,
    chromosome,
    region_start,
    region_end
  )


  # ----------------------------------------------------------
  # Allele orientation at exact Factor lead SNP
  # ----------------------------------------------------------

  dashti_alleles <- allele_relationship(
    factor_lead$a1,
    factor_lead$a2,
    dashti_lead$a1,
    dashti_lead$a2
  )


  austin_alleles <- allele_relationship(
    factor_lead$a1,
    factor_lead$a2,
    austin_lead$a1,
    austin_lead$a2
  )


  portas_alleles <- allele_relationship(
    factor_lead$a1,
    factor_lead$a2,
    portas_lead$a1,
    portas_lead$a2
  )


  # ----------------------------------------------------------
  # BUILD RESULT ROW
  # ----------------------------------------------------------

  results[[i]] <- data.table(

    # ----------------------------------------
    # FUMA locus definition
    # ----------------------------------------

    factor_locus =
      locus_number,

    chr =
      chromosome,

    fuma_start =
      region_start,

    fuma_end =
      region_end,

    factor_lead_snp =
      lead_snp,

    factor_lead_position =
      as.integer(locus$pos),

    fuma_factor_p =
      as.numeric(locus$p),


    # ----------------------------------------
    # Factor exact lead SNP
    # ----------------------------------------

    factor_lead_present =
      factor_lead$present,

    factor_lead_p =
      factor_lead$p,

    factor_lead_beta =
      factor_lead$beta,

    factor_lead_se =
      factor_lead$se,

    factor_lead_maf =
      factor_lead$maf,

    factor_lead_A1 =
      factor_lead$a1,

    factor_lead_A2 =
      factor_lead$a2,


    # ----------------------------------------
    # Dashti exact factor lead SNP
    # ----------------------------------------

    dashti_lead_present =
      dashti_lead$present,

    dashti_lead_p =
      dashti_lead$p,

    dashti_lead_beta =
      dashti_lead$beta,

    dashti_lead_se =
      dashti_lead$se,

    dashti_lead_A1 =
      dashti_lead$a1,

    dashti_lead_A2 =
      dashti_lead$a2,

    dashti_allele_relationship =
      dashti_alleles,


    # ----------------------------------------
    # Austin exact factor lead SNP
    # ----------------------------------------

    austin_lead_present =
      austin_lead$present,

    austin_lead_p =
      austin_lead$p,

    austin_lead_beta =
      austin_lead$beta,

    austin_lead_se =
      austin_lead$se,

    austin_lead_A1 =
      austin_lead$a1,

    austin_lead_A2 =
      austin_lead$a2,

    austin_allele_relationship =
      austin_alleles,


    # ----------------------------------------
    # Portas exact factor lead SNP
    # ----------------------------------------

    portas_lead_present =
      portas_lead$present,

    portas_lead_p =
      portas_lead$p,

    portas_lead_beta =
      portas_lead$beta,

    portas_lead_se =
      portas_lead$se,

    portas_lead_A1 =
      portas_lead$a1,

    portas_lead_A2 =
      portas_lead$a2,

    portas_allele_relationship =
      portas_alleles,


    # ----------------------------------------
    # Factor regional minimum
    # ----------------------------------------

    factor_region_nSNP =
      factor_region$n,

    factor_region_min_snp =
      factor_region$snp,

    factor_region_min_position =
      factor_region$bp,

    factor_region_min_p =
      factor_region$p,

    factor_region_min_beta =
      factor_region$beta,


    # ----------------------------------------
    # Dashti regional minimum
    # ----------------------------------------

    dashti_region_nSNP =
      dashti_region$n,

    dashti_region_min_snp =
      dashti_region$snp,

    dashti_region_min_position =
      dashti_region$bp,

    dashti_region_min_p =
      dashti_region$p,

    dashti_region_min_beta =
      dashti_region$beta,


    # ----------------------------------------
    # Austin regional minimum
    # ----------------------------------------

    austin_region_nSNP =
      austin_region$n,

    austin_region_min_snp =
      austin_region$snp,

    austin_region_min_position =
      austin_region$bp,

    austin_region_min_p =
      austin_region$p,

    austin_region_min_beta =
      austin_region$beta,


    # ----------------------------------------
    # Portas regional minimum
    # ----------------------------------------

    portas_region_nSNP =
      portas_region$n,

    portas_region_min_snp =
      portas_region$snp,

    portas_region_min_position =
      portas_region$bp,

    portas_region_min_p =
      portas_region$p,

    portas_region_min_beta =
      portas_region$beta
  )
}


# ------------------------------------------------------------
# 16. COMBINE RESULTS
# ------------------------------------------------------------

results <- rbindlist(
  results,
  fill = TRUE
)


setorder(
  results,
  factor_locus
)


# ------------------------------------------------------------
# 17. ADD -log10(P) COLUMNS
# ------------------------------------------------------------

p_columns <- c(
  "factor_lead_p",
  "dashti_lead_p",
  "austin_lead_p",
  "portas_lead_p",
  "factor_region_min_p",
  "dashti_region_min_p",
  "austin_region_min_p",
  "portas_region_min_p"
)


for (col in p_columns) {

  new_col <- paste0(
    col,
    "_mlog10"
  )


  results[
    ,
    (new_col) :=
      fifelse(
        is.finite(get(col)) &
        get(col) > 0,
        -log10(get(col)),
        NA_real_
      )
  ]
}


# ------------------------------------------------------------
# 18. ADD DESCRIPTIVE REGIONAL PATTERN
#
# IMPORTANT:
# These labels are for prioritization only.
# They are NOT formal novelty conclusions.
# ------------------------------------------------------------

results[
  ,
  regional_pattern := fcase(

    (
      is.finite(dashti_region_min_p) &
      dashti_region_min_p < 5e-8
    ) |
    (
      is.finite(austin_region_min_p) &
      austin_region_min_p < 5e-8
    ) |
    (
      is.finite(portas_region_min_p) &
      portas_region_min_p < 5e-8
    ),

    "GWS in >=1 input GWAS",


    (
      is.finite(dashti_region_min_p) &
      dashti_region_min_p < 1e-5
    ) |
    (
      is.finite(austin_region_min_p) &
      austin_region_min_p < 1e-5
    ) |
    (
      is.finite(portas_region_min_p) &
      portas_region_min_p < 1e-5
    ),

    "Strong subthreshold regional signal",


    (
      is.finite(dashti_region_min_p) &
      dashti_region_min_p < 0.05
    ) |
    (
      is.finite(austin_region_min_p) &
      austin_region_min_p < 0.05
    ) |
    (
      is.finite(portas_region_min_p) &
      portas_region_min_p < 0.05
    ),

    "Nominal regional evidence",


    default =
      "Little regional evidence"
  )
]


# ------------------------------------------------------------
# 19. CHECK FUMA P VS FACTOR GWAS P
#
# These should agree closely for the Factor lead SNP.
# ------------------------------------------------------------

results[
  ,
  factor_p_difference :=
    abs(
      fuma_factor_p -
      factor_lead_p
    )
]


cat("\n")
cat("============================================================\n")
cat("FUMA vs FACTOR GWAS P-VALUE CHECK\n")
cat("============================================================\n\n")


cat(
  "Maximum absolute difference:",
  format(
    max(
      results$factor_p_difference,
      na.rm = TRUE
    ),
    scientific = TRUE
  ),
  "\n"
)


# ------------------------------------------------------------
# 20. SAVE FULL DETAILED TABLE
# ------------------------------------------------------------

fwrite(
  results,
  output_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ------------------------------------------------------------
# 21. CREATE SMALL REVIEW TABLE
# ------------------------------------------------------------

summary_table <- results[
  ,
  .(
    factor_locus,

    chr,

    fuma_start,

    fuma_end,

    factor_lead_snp,

    factor_lead_p,

    dashti_lead_p,

    austin_lead_p,

    portas_lead_p,

    factor_region_min_snp,

    factor_region_min_p,

    dashti_region_min_snp,

    dashti_region_min_p,

    austin_region_min_snp,

    austin_region_min_p,

    portas_region_min_snp,

    portas_region_min_p,

    regional_pattern
  )
]


# ------------------------------------------------------------
# 22. SAVE REVIEW TABLE
# ------------------------------------------------------------

fwrite(
  summary_table,
  summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ------------------------------------------------------------
# 23. PRINT RESULTS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("CANDIDATE LOCUS VALIDATION COMPLETE\n")
cat("============================================================\n\n")


cat(
  "Candidate loci analyzed:",
  nrow(summary_table),
  "\n\n"
)


print(
  summary_table
)


# ------------------------------------------------------------
# 24. PATTERN COUNTS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("REGIONAL PATTERN COUNTS\n")
cat("============================================================\n\n")


print(
  summary_table[
    ,
    .N,
    by = regional_pattern
  ][
    order(-N)
  ]
)


# ------------------------------------------------------------
# 25. EXACT LEAD SNP AVAILABILITY
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("FACTOR LEAD SNP AVAILABILITY IN INPUT GWAS\n")
cat("============================================================\n\n")


cat(
  "Dashti:",
  sum(
    results$dashti_lead_present,
    na.rm = TRUE
  ),
  "/",
  nrow(results),
  "\n"
)


cat(
  "Austin:",
  sum(
    results$austin_lead_present,
    na.rm = TRUE
  ),
  "/",
  nrow(results),
  "\n"
)


cat(
  "Portas:",
  sum(
    results$portas_lead_present,
    na.rm = TRUE
  ),
  "/",
  nrow(results),
  "\n"
)


# ------------------------------------------------------------
# 26. OUTPUT PATHS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("OUTPUT FILES\n")
cat("============================================================\n\n")


cat(
  "Detailed table:\n",
  output_file,
  "\n\n"
)


cat(
  "Review table:\n",
  summary_file,
  "\n\n"
)


cat("Done.\n")