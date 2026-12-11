# ============================================================
# Rank 25 candidate SleepDuration factor loci
#
# Input:
#   candidate_locus_input_GWAS_validation.tsv
#
# Produces:
#   1. Detailed ranked locus table
#   2. Compact meeting-ready table
#   3. Top LocusZoom candidates
#
# For each candidate locus:
#   - Factor P
#   - exact factor-lead SNP P in Dashti/Austin/Portas
#   - regional minimum P in Dashti/Austin/Portas
#   - strongest input GWAS
#   - strongest input P
#   - strongest input SNP
#   - distance from Factor lead SNP
#   - aligned beta direction at exact Factor lead SNP
#   - evidence category
#
# IMPORTANT:
# Evidence categories are descriptive prioritization labels,
# not formal novelty classifications.
# ============================================================


suppressPackageStartupMessages(
  library(data.table)
)


# ------------------------------------------------------------
# 1. PATHS
# ------------------------------------------------------------

analysis_root <- "/Users/rakshyasharma/YueSleep/sleep-duration-analysis"

input_file <- file.path(
  analysis_root,
  "output",
  "candidate_locus_input_GWAS_validation.tsv"
)

ranked_file <- file.path(
  analysis_root,
  "output",
  "candidate_locus_ranked_validation.tsv"
)

meeting_file <- file.path(
  analysis_root,
  "output",
  "candidate_locus_meeting_summary.tsv"
)

locuszoom_file <- file.path(
  analysis_root,
  "output",
  "candidate_locus_locuszoom_priority.tsv"
)


# ------------------------------------------------------------
# 2. CHECK INPUT
# ------------------------------------------------------------

if (!file.exists(input_file)) {

  stop(
    "Input file does not exist:\n",
    input_file
  )
}


cat("\n")
cat("============================================================\n")
cat("READING CANDIDATE LOCUS VALIDATION\n")
cat("============================================================\n\n")


x <- fread(
  input_file
)


cat(
  "Candidate loci loaded:",
  nrow(x),
  "\n"
)


if (nrow(x) != 25) {

  warning(
    "Expected 25 candidate loci but found ",
    nrow(x)
  )
}


# ------------------------------------------------------------
# 3. REQUIRED COLUMNS
# ------------------------------------------------------------

required <- c(

  "factor_locus",
  "chr",
  "fuma_start",
  "fuma_end",
  "factor_lead_snp",
  "factor_lead_position",
  "factor_lead_p",
  "factor_lead_beta",
  "factor_lead_A1",
  "factor_lead_A2",

  "dashti_lead_p",
  "dashti_lead_beta",
  "dashti_lead_A1",
  "dashti_lead_A2",
  "dashti_allele_relationship",

  "austin_lead_p",
  "austin_lead_beta",
  "austin_lead_A1",
  "austin_lead_A2",
  "austin_allele_relationship",

  "portas_lead_p",
  "portas_lead_beta",
  "portas_lead_A1",
  "portas_lead_A2",
  "portas_allele_relationship",

  "dashti_region_min_snp",
  "dashti_region_min_position",
  "dashti_region_min_p",

  "austin_region_min_snp",
  "austin_region_min_position",
  "austin_region_min_p",

  "portas_region_min_snp",
  "portas_region_min_position",
  "portas_region_min_p"
)


missing <- setdiff(
  required,
  names(x)
)


if (length(missing) > 0) {

  stop(
    "Missing required column(s):\n",
    paste(
      missing,
      collapse = "\n"
    )
  )
}


# ------------------------------------------------------------
# 4. ALIGN INPUT BETAS TO FACTOR A1
#
# If input A1/A2 = Factor A1/A2:
#     keep beta
#
# If input A1/A2 = Factor A2/A1:
#     multiply beta by -1
#
# Otherwise:
#     NA
# ------------------------------------------------------------

align_beta <- function(
  beta,
  relationship
) {

  out <- rep(
    NA_real_,
    length(beta)
  )


  same <- (
    relationship == "same" &
    is.finite(beta)
  )


  swapped <- (
    relationship == "swapped" &
    is.finite(beta)
  )


  out[same] <- beta[same]

  out[swapped] <- -beta[swapped]


  return(out)
}


x[
  ,
  dashti_beta_aligned :=
    align_beta(
      dashti_lead_beta,
      dashti_allele_relationship
    )
]


x[
  ,
  austin_beta_aligned :=
    align_beta(
      austin_lead_beta,
      austin_allele_relationship
    )
]


x[
  ,
  portas_beta_aligned :=
    align_beta(
      portas_lead_beta,
      portas_allele_relationship
    )
]


# ------------------------------------------------------------
# 5. DIRECTION RELATIVE TO FACTOR
# ------------------------------------------------------------

direction_vs_factor <- function(
  factor_beta,
  input_beta
) {

  out <- rep(
    NA_character_,
    length(factor_beta)
  )


  valid <- (
    is.finite(factor_beta) &
    is.finite(input_beta) &
    factor_beta != 0 &
    input_beta != 0
  )


  out[
    valid &
    sign(factor_beta) == sign(input_beta)
  ] <- "concordant"


  out[
    valid &
    sign(factor_beta) != sign(input_beta)
  ] <- "discordant"


  return(out)
}


x[
  ,
  dashti_direction :=
    direction_vs_factor(
      factor_lead_beta,
      dashti_beta_aligned
    )
]


x[
  ,
  austin_direction :=
    direction_vs_factor(
      factor_lead_beta,
      austin_beta_aligned
    )
]


x[
  ,
  portas_direction :=
    direction_vs_factor(
      factor_lead_beta,
      portas_beta_aligned
    )
]


# ------------------------------------------------------------
# 6. COUNT DIRECTION CONCORDANCE
# ------------------------------------------------------------

x[
  ,
  n_concordant_inputs :=
    rowSums(
      cbind(
        dashti_direction == "concordant",
        austin_direction == "concordant",
        portas_direction == "concordant"
      ),
      na.rm = TRUE
    )
]


x[
  ,
  n_discordant_inputs :=
    rowSums(
      cbind(
        dashti_direction == "discordant",
        austin_direction == "discordant",
        portas_direction == "discordant"
      ),
      na.rm = TRUE
    )
]


# ------------------------------------------------------------
# 7. STRONGEST REGIONAL INPUT GWAS
#
# Compare regional minimum P across:
#   Dashti
#   Austin
#   Portas
# ------------------------------------------------------------

get_best_input <- function(
  dashti_p,
  austin_p,
  portas_p
) {

  values <- c(
    Dashti = dashti_p,
    Austin = austin_p,
    Portas = portas_p
  )


  valid <- (
    is.finite(values) &
    values > 0
  )


  if (!any(valid)) {

    return(
      list(
        study = NA_character_,
        p = NA_real_
      )
    )
  }


  values <- values[valid]

  best <- which.min(
    values
  )


  return(
    list(
      study = names(values)[best],
      p = values[best]
    )
  )
}


best_results <- lapply(
  seq_len(nrow(x)),
  function(i) {

    get_best_input(
      x$dashti_region_min_p[i],
      x$austin_region_min_p[i],
      x$portas_region_min_p[i]
    )
  }
)


x[
  ,
  best_input_gwas :=
    vapply(
      best_results,
      function(z) z$study,
      character(1)
    )
]


x[
  ,
  best_input_region_p :=
    vapply(
      best_results,
      function(z) z$p,
      numeric(1)
    )
]


# ------------------------------------------------------------
# 8. IDENTIFY STRONGEST INPUT SNP AND POSITION
# ------------------------------------------------------------

x[
  ,
  best_input_snp := fcase(

    best_input_gwas == "Dashti",
    dashti_region_min_snp,

    best_input_gwas == "Austin",
    austin_region_min_snp,

    best_input_gwas == "Portas",
    portas_region_min_snp,

    default = NA_character_
  )
]


x[
  ,
  best_input_position := fcase(

    best_input_gwas == "Dashti",
    as.numeric(dashti_region_min_position),

    best_input_gwas == "Austin",
    as.numeric(austin_region_min_position),

    best_input_gwas == "Portas",
    as.numeric(portas_region_min_position),

    default = NA_real_
  )
]


# ------------------------------------------------------------
# 9. DISTANCE FROM FACTOR LEAD SNP
# ------------------------------------------------------------

x[
  ,
  distance_factor_to_best_input_bp :=
    abs(
      as.numeric(factor_lead_position) -
      best_input_position
    )
]


x[
  ,
  distance_factor_to_best_input_kb :=
    distance_factor_to_best_input_bp / 1000
]


# ------------------------------------------------------------
# 10. BEST EXACT LEAD-SNP INPUT P
#
# This asks:
# At the exact Factor lead SNP, which contributing GWAS
# has the strongest evidence?
# ------------------------------------------------------------

get_best_exact <- function(
  dashti_p,
  austin_p,
  portas_p
) {

  values <- c(
    Dashti = dashti_p,
    Austin = austin_p,
    Portas = portas_p
  )


  valid <- (
    is.finite(values) &
    values > 0
  )


  if (!any(valid)) {

    return(
      list(
        study = NA_character_,
        p = NA_real_
      )
    )
  }


  values <- values[valid]

  best <- which.min(
    values
  )


  list(
    study = names(values)[best],
    p = values[best]
  )
}


best_exact <- lapply(
  seq_len(nrow(x)),
  function(i) {

    get_best_exact(
      x$dashti_lead_p[i],
      x$austin_lead_p[i],
      x$portas_lead_p[i]
    )
  }
)


x[
  ,
  best_exact_input_gwas :=
    vapply(
      best_exact,
      function(z) z$study,
      character(1)
    )
]


x[
  ,
  best_exact_input_p :=
    vapply(
      best_exact,
      function(z) z$p,
      numeric(1)
    )
]


# ------------------------------------------------------------
# 11. EVIDENCE CATEGORY
#
# Categories are deliberately descriptive.
#
# GWS:
#     P < 5e-8
#
# Near-GWS:
#     5e-8 <= P < 1e-6
#
# Strong subthreshold:
#     1e-6 <= P < 1e-5
#
# Moderate:
#     1e-5 <= P < 1e-3
#
# Weak:
#     P >= 1e-3
# ------------------------------------------------------------

x[
  ,
  evidence_category := fcase(

    best_input_region_p < 5e-8,

    "Genome-wide significant in input GWAS",


    best_input_region_p < 1e-6,

    "Near-GWS input evidence",


    best_input_region_p < 1e-5,

    "Strong subthreshold input evidence",


    best_input_region_p < 1e-3,

    "Moderate subthreshold input evidence",


    default =

    "Weak input evidence"
  )
]


# ------------------------------------------------------------
# 12. SAME SNP VS DIFFERENT REGIONAL SNP
# ------------------------------------------------------------

x[
  ,
  regional_lead_relationship := fifelse(

    factor_lead_snp == best_input_snp,

    "same SNP",

    "different regional SNP"
  )
]


# ------------------------------------------------------------
# 13. FACTOR STRENGTHENING RATIO
#
# This is NOT an effect-size ratio.
#
# It describes how much smaller the Factor P is relative
# to the strongest regional input P.
#
# Use -log10 scale for interpretability.
# ------------------------------------------------------------

x[
  ,
  factor_mlog10p :=
    -log10(
      factor_lead_p
    )
]


x[
  ,
  best_input_mlog10p :=
    -log10(
      best_input_region_p
    )
]


x[
  ,
  mlog10p_gain :=
    factor_mlog10p -
    best_input_mlog10p
]


# ------------------------------------------------------------
# 14. PRIORITY SCORE FOR LOCUSZOOM
#
# We want plots that illustrate different scientific stories.
#
# This score prioritizes:
#   - weaker input evidence
#   - larger Factor-vs-input gain
#   - regional lead differing from Factor lead
#
# It is ONLY for visualization prioritization.
# ------------------------------------------------------------

x[
  ,
  locuszoom_priority_score :=

    mlog10p_gain +

    fifelse(
      regional_lead_relationship ==
        "different regional SNP",
      0.5,
      0
    )
]


# ------------------------------------------------------------
# 15. SORT FROM STRONGEST INPUT EVIDENCE TO WEAKEST
# ------------------------------------------------------------

setorder(
  x,
  best_input_region_p,
  factor_locus
)


x[
  ,
  input_evidence_rank :=
    seq_len(.N)
]


# ------------------------------------------------------------
# 16. DIRECTION SUMMARY
# ------------------------------------------------------------

x[
  ,
  direction_summary :=
    paste0(
      "D:",
      dashti_direction,
      "; A:",
      austin_direction,
      "; P:",
      portas_direction
    )
]


# ------------------------------------------------------------
# 17. SAVE DETAILED RANKED TABLE
# ------------------------------------------------------------

fwrite(
  x,
  ranked_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ------------------------------------------------------------
# 18. CREATE MEETING-READY TABLE
# ------------------------------------------------------------

meeting <- x[
  ,
  .(

    input_evidence_rank,

    factor_locus,

    chr,

    factor_lead_snp,

    factor_lead_position,

    factor_lead_p,

    dashti_lead_p,

    austin_lead_p,

    portas_lead_p,

    best_exact_input_gwas,

    best_exact_input_p,

    best_input_gwas,

    best_input_snp,

    best_input_region_p,

    distance_factor_to_best_input_kb,

    regional_lead_relationship,

    dashti_direction,

    austin_direction,

    portas_direction,

    n_concordant_inputs,

    n_discordant_inputs,

    evidence_category,

    mlog10p_gain
  )
]


fwrite(
  meeting,
  meeting_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ------------------------------------------------------------
# 19. SELECT LOCUSZOOM PRIORITY LOCI
#
# Select representative loci from different evidence
# categories rather than simply choosing the five highest.
# ------------------------------------------------------------

priority_list <- list()


# Near-GWS example
near <- x[
  evidence_category == "Near-GWS input evidence"
][
  order(-mlog10p_gain)
]

if (nrow(near) > 0) {
  priority_list[["near_GWS"]] <- near[1]
}


# Strong subthreshold example
strong <- x[
  evidence_category == "Strong subthreshold input evidence"
][
  order(-mlog10p_gain)
]

if (nrow(strong) > 0) {
  priority_list[["strong_subthreshold"]] <- strong[1]
}


# Moderate subthreshold example
moderate <- x[
  evidence_category == "Moderate subthreshold input evidence"
][
  order(-mlog10p_gain)
]

if (nrow(moderate) > 0) {
  priority_list[["moderate_subthreshold"]] <- moderate[1]
}


# Weak-input-evidence example
weak <- x[
  evidence_category == "Weak input evidence"
][
  order(-mlog10p_gain)
]

if (nrow(weak) > 0) {
  priority_list[["weak"]] <- weak[1]
}


# Largest Factor-vs-input gain overall
largest_gain <- x[
  order(-mlog10p_gain)
][1]

priority_list[["largest_factor_gain"]] <- largest_gain


# ------------------------------------------------------------
# 20. COMBINE PRIORITY LOCI
# ------------------------------------------------------------

priority <- rbindlist(
  priority_list,
  idcol = "selection_reason",
  fill = TRUE
)


# A locus may qualify for more than one category.
# Keep it only once.

priority <- priority[
  !duplicated(factor_locus)
]


priority <- priority[
  ,
  .(
    selection_reason,
    factor_locus,
    chr,
    factor_lead_snp,
    factor_lead_position,
    factor_lead_p,
    best_input_gwas,
    best_input_snp,
    best_input_region_p,
    distance_factor_to_best_input_kb,
    regional_lead_relationship,
    evidence_category,
    mlog10p_gain
  )
]


fwrite(
  priority,
  locuszoom_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ------------------------------------------------------------
# 21. PRINT SUMMARY
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("RANKED CANDIDATE LOCUS VALIDATION\n")
cat("============================================================\n\n")


cat(
  "Loci analyzed:",
  nrow(x),
  "\n\n"
)


cat("Evidence-category counts:\n\n")


evidence_order <- c(
  "Genome-wide significant in input GWAS",
  "Near-GWS input evidence",
  "Strong subthreshold input evidence",
  "Moderate subthreshold input evidence",
  "Weak input evidence"
)

evidence_counts <- x[
  ,
  .N,
  by = evidence_category
]

evidence_counts[
  ,
  order_id := match(
    evidence_category,
    evidence_order
  )
]

setorder(
  evidence_counts,
  order_id
)

evidence_counts[
  ,
  order_id := NULL
]

print(evidence_counts)

# ------------------------------------------------------------
# 22. PRINT RANKED TABLE
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("STRONGEST INPUT EVIDENCE -> WEAKEST\n")
cat("============================================================\n\n")


print(
  meeting[
    ,
    .(
      input_evidence_rank,
      factor_locus,
      factor_lead_snp,
      factor_lead_p,
      best_input_gwas,
      best_input_snp,
      best_input_region_p,
      distance_factor_to_best_input_kb,
      evidence_category,
      mlog10p_gain
    )
  ]
)


# ------------------------------------------------------------
# 23. PRINT LOCUSZOOM PRIORITIES
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("SUGGESTED LOCUSZOOM EXAMPLES\n")
cat("============================================================\n\n")


print(
  priority
)


# ------------------------------------------------------------
# 24. OUTPUT PATHS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("OUTPUT FILES\n")
cat("============================================================\n\n")


cat(
  "Detailed ranked table:\n",
  ranked_file,
  "\n\n"
)


cat(
  "Meeting summary:\n",
  meeting_file,
  "\n\n"
)


cat(
  "LocusZoom priorities:\n",
  locuszoom_file,
  "\n\n"
)


cat("Done.\n")