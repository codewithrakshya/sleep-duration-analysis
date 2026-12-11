# ============================================================
# EXACT LEAD-SNP CROSS-GWAS COMPARISON
#
# Creates four reciprocal exact-SNP analyses:
#
#   1. 93 SleepFactor FUMA lead SNPs
#   2. 78 Dashti FUMA lead SNPs
#   3. 25 Austin-Zimmerman FUMA lead SNPs
#   4.  4 Portas FUMA lead SNPs
#
# For every reference lead SNP, the EXACT SAME rsID is looked
# up in:
#
#   SleepFactor
#   Dashti
#   Austin-Zimmerman
#   Portas
#
# PLOT:
#   X = exact lead rsID
#   Y = -log10(P)
#
# Reference lines:
#   dotted = P = 1e-5       (-log10 P = 5)
#   dashed = P = 5e-8       (-log10 P = 7.301)
#
# IMPORTANT:
# Every point within one SNP column represents the EXACT SAME
# rsID across the four GWAS.
# ============================================================


suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})


# ============================================================
# 1. PATHS
# ============================================================

analysis_root <-
  "/Users/rakshyasharma/YueSleep/sleep-duration-analysis"

genomicsem_root <-
  "/Users/rakshyasharma/genomicsem-workflow"

fuma_root <- file.path(
  analysis_root,
  "input",
  "fuma"
)


# ------------------------------------------------------------
# FUMA files
# ------------------------------------------------------------

factor_fuma_file <- file.path(
  fuma_root,
  "SleepFactor_unitloading_Dashti_FUMA_job782486",
  "GenomicRiskLoci.txt"
)


dashti_fuma_file <- file.path(
  fuma_root,
  "Dashti_SleepDuration_FUMA_job781259",
  "GenomicRiskLoci.txt"
)


austin_fuma_file <- file.path(
  fuma_root,
  "AustinZimmerman_ShortSleep_FUMA_job781256",
  "GenomicRiskLoci.txt"
)


portas_fuma_file <- file.path(
  fuma_root,
  "PortasL_SleepDuration_FUMA_job781258",
  "GenomicRiskLoci.txt"
)


# ------------------------------------------------------------
# Full GWAS summary statistics
# ------------------------------------------------------------

factor_gwas_file <- file.path(
  genomicsem_root,
  "results/2026-10-28/sleep_duration_factor_gwas.tsv.gz"
)


dashti_gwas_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Dashti_sleep_duration.tsv.gz"
)


austin_gwas_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Austin_short_reversed.tsv.gz"
)


portas_gwas_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Portas_sleep_duration.tsv.gz"
)


# ------------------------------------------------------------
# Output directory
# ------------------------------------------------------------

output_dir <- file.path(
  analysis_root,
  "output"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. OUTPUT FILES
# ============================================================

factor_table_file <- file.path(
  output_dir,
  "factor_93_leadSNP_exact_comparison.tsv"
)


dashti_table_file <- file.path(
  output_dir,
  "dashti_78_leadSNP_exact_comparison.tsv"
)


austin_table_file <- file.path(
  output_dir,
  "austin_25_leadSNP_exact_comparison.tsv"
)


portas_table_file <- file.path(
  output_dir,
  "portas_4_leadSNP_exact_comparison.tsv"
)


factor_png <- file.path(
  output_dir,
  "factor_93_leadSNP_exact_comparison_XrsID.png"
)


factor_pdf <- file.path(
  output_dir,
  "factor_93_leadSNP_exact_comparison_XrsID.pdf"
)


dashti_png <- file.path(
  output_dir,
  "dashti_78_leadSNP_exact_comparison_XrsID.png"
)


dashti_pdf <- file.path(
  output_dir,
  "dashti_78_leadSNP_exact_comparison_XrsID.pdf"
)


austin_png <- file.path(
  output_dir,
  "austin_25_leadSNP_exact_comparison_XrsID.png"
)


austin_pdf <- file.path(
  output_dir,
  "austin_25_leadSNP_exact_comparison_XrsID.pdf"
)


portas_png <- file.path(
  output_dir,
  "portas_4_leadSNP_exact_comparison_XrsID.png"
)


portas_pdf <- file.path(
  output_dir,
  "portas_4_leadSNP_exact_comparison_XrsID.pdf"
)


# ============================================================
# 3. CHECK INPUT FILES
# ============================================================

files <- c(
  Factor_FUMA = factor_fuma_file,
  Dashti_FUMA = dashti_fuma_file,
  Austin_FUMA = austin_fuma_file,
  Portas_FUMA = portas_fuma_file,
  Factor_GWAS = factor_gwas_file,
  Dashti_GWAS = dashti_gwas_file,
  Austin_GWAS = austin_gwas_file,
  Portas_GWAS = portas_gwas_file
)


cat("\n")
cat("============================================================\n")
cat("CHECKING INPUT FILES\n")
cat("============================================================\n\n")


for (nm in names(files)) {

  cat(
    sprintf(
      "%-12s : %s\n",
      nm,
      files[[nm]]
    )
  )
}


missing <- files[
  !file.exists(files)
]


if (length(missing) > 0) {

  stop(
    "\nMissing required file(s):\n",
    paste(
      missing,
      collapse = "\n"
    )
  )
}


cat("\nAll required files found.\n")


# ============================================================
# 4. READ FUMA LEAD SNPs
# ============================================================

cat("\n")
cat("============================================================\n")
cat("READING FUMA LEAD SNPs\n")
cat("============================================================\n\n")


factor_fuma <- fread(
  factor_fuma_file
)


dashti_fuma <- fread(
  dashti_fuma_file
)


austin_fuma <- fread(
  austin_fuma_file
)


portas_fuma <- fread(
  portas_fuma_file
)


# ------------------------------------------------------------
# Helper function
# ------------------------------------------------------------

make_lead_table <- function(x) {

  x[
    ,
    .(
      source_locus = as.integer(GenomicLocus),
      SNP = as.character(rsID),
      CHR = as.integer(chr),
      BP = as.integer(pos),
      FUMA_P = as.numeric(p)
    )
  ]
}


factor_leads <- make_lead_table(
  factor_fuma
)


dashti_leads <- make_lead_table(
  dashti_fuma
)


austin_leads <- make_lead_table(
  austin_fuma
)


portas_leads <- make_lead_table(
  portas_fuma
)


cat(
  "SleepFactor FUMA lead SNPs: ",
  nrow(factor_leads),
  "\n",
  sep = ""
)


cat(
  "Dashti FUMA lead SNPs: ",
  nrow(dashti_leads),
  "\n",
  sep = ""
)


cat(
  "Austin-Zimmerman FUMA lead SNPs: ",
  nrow(austin_leads),
  "\n",
  sep = ""
)


cat(
  "Portas FUMA lead SNPs: ",
  nrow(portas_leads),
  "\n",
  sep = ""
)


# ------------------------------------------------------------
# Sanity checks
# ------------------------------------------------------------

if (nrow(factor_leads) != 93) {

  warning(
    "Expected 93 SleepFactor loci but found ",
    nrow(factor_leads)
  )
}


if (nrow(dashti_leads) != 78) {

  warning(
    "Expected 78 Dashti loci but found ",
    nrow(dashti_leads)
  )
}


if (nrow(austin_leads) != 25) {

  warning(
    "Expected 25 Austin-Zimmerman loci but found ",
    nrow(austin_leads)
  )
}


if (nrow(portas_leads) != 4) {

  warning(
    "Expected 4 Portas loci but found ",
    nrow(portas_leads)
  )
}


# ============================================================
# 5. READ FULL GWAS SUMMARY STATISTICS
# ============================================================

cat("\n")
cat("============================================================\n")
cat("READING FULL GWAS SUMMARY STATISTICS\n")
cat("============================================================\n")


# ------------------------------------------------------------
# SleepFactor
# ------------------------------------------------------------

cat("\nReading SleepFactor...\n")


factor <- fread(
  factor_gwas_file,
  select = c(
    "SNP",
    "CHR",
    "BP",
    "p_val_SleepDuration"
  )
)


setnames(
  factor,
  "p_val_SleepDuration",
  "P"
)


cat(
  "SleepFactor SNPs: ",
  format(
    nrow(factor),
    big.mark = ","
  ),
  "\n",
  sep = ""
)


# ------------------------------------------------------------
# Input GWAS reader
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
      "P"
    )
  )


  cat(
    label,
    " SNPs: ",
    format(
      nrow(x),
      big.mark = ","
    ),
    "\n",
    sep = ""
  )


  return(x)
}


dashti <- read_input_gwas(
  dashti_gwas_file,
  "Dashti"
)


austin <- read_input_gwas(
  austin_gwas_file,
  "Austin-Zimmerman"
)


portas <- read_input_gwas(
  portas_gwas_file,
  "Portas"
)


# ============================================================
# 6. INDEX GWAS BY SNP
# ============================================================

setkey(
  factor,
  SNP
)


setkey(
  dashti,
  SNP
)


setkey(
  austin,
  SNP
)


setkey(
  portas,
  SNP
)


# ============================================================
# 7. LOOK UP EXACT SAME SNP
# ============================================================

lookup_snp <- function(
  gwas,
  snps
) {

  out <- gwas[
    .(snps),
    on = "SNP"
  ]


  return(
    out[
      ,
      .(
        SNP,
        CHR,
        BP,
        P
      )
    ]
  )
}


# ============================================================
# 8. BUILD EXACT-SNP COMPARISON TABLE
# ============================================================

build_exact_table <- function(
  lead_table,
  source_name
) {

  cat("\n")
  cat("============================================================\n")

  cat(
    "BUILDING ",
    toupper(source_name),
    " EXACT-SNP TABLE\n",
    sep = ""
  )

  cat("============================================================\n\n")


  snps <- lead_table$SNP


  # ----------------------------------------------------------
  # Exact same rsID in all four GWAS
  # ----------------------------------------------------------

  f <- lookup_snp(
    factor,
    snps
  )


  d <- lookup_snp(
    dashti,
    snps
  )


  a <- lookup_snp(
    austin,
    snps
  )


  p <- lookup_snp(
    portas,
    snps
  )


  out <- copy(
    lead_table
  )


  # ----------------------------------------------------------
  # P-values
  # ----------------------------------------------------------

  out[
    ,
    factor_p :=
      f$P
  ]


  out[
    ,
    dashti_p :=
      d$P
  ]


  out[
    ,
    austin_p :=
      a$P
  ]


  out[
    ,
    portas_p :=
      p$P
  ]


  # ----------------------------------------------------------
  # Presence
  # ----------------------------------------------------------

  out[
    ,
    factor_present :=
      is.finite(factor_p)
  ]


  out[
    ,
    dashti_present :=
      is.finite(dashti_p)
  ]


  out[
    ,
    austin_present :=
      is.finite(austin_p)
  ]


  out[
    ,
    portas_present :=
      is.finite(portas_p)
  ]


  # ----------------------------------------------------------
  # Safe -log10(P)
  # ----------------------------------------------------------

  safe_mlog10 <- function(z) {

    fifelse(
      is.finite(z) &
      z > 0,
      -log10(z),
      NA_real_
    )
  }


  out[
    ,
    factor_mlog10p :=
      safe_mlog10(
        factor_p
      )
  ]


  out[
    ,
    dashti_mlog10p :=
      safe_mlog10(
        dashti_p
      )
  ]


  out[
    ,
    austin_mlog10p :=
      safe_mlog10(
        austin_p
      )
  ]


  out[
    ,
    portas_mlog10p :=
      safe_mlog10(
        portas_p
      )
  ]


  # ----------------------------------------------------------
  # Significance categories
  # ----------------------------------------------------------

  GWS <- 5e-8

  STRONG_SUB <- 1e-5


  out[
    ,
    factor_gws :=
      is.finite(factor_p) &
      factor_p < GWS
  ]


  out[
    ,
    dashti_gws :=
      is.finite(dashti_p) &
      dashti_p < GWS
  ]


  out[
    ,
    austin_gws :=
      is.finite(austin_p) &
      austin_p < GWS
  ]


  out[
    ,
    portas_gws :=
      is.finite(portas_p) &
      portas_p < GWS
  ]


  # ----------------------------------------------------------
  # Strong subthreshold:
  # 5e-8 <= P < 1e-5
  # ----------------------------------------------------------

  out[
    ,
    factor_strong_sub :=
      is.finite(factor_p) &
      factor_p >= GWS &
      factor_p < STRONG_SUB
  ]


  out[
    ,
    dashti_strong_sub :=
      is.finite(dashti_p) &
      dashti_p >= GWS &
      dashti_p < STRONG_SUB
  ]


  out[
    ,
    austin_strong_sub :=
      is.finite(austin_p) &
      austin_p >= GWS &
      austin_p < STRONG_SUB
  ]


  out[
    ,
    portas_strong_sub :=
      is.finite(portas_p) &
      portas_p >= GWS &
      portas_p < STRONG_SUB
  ]


  return(out)
}


# ============================================================
# 9. BUILD ALL FOUR TABLES
# ============================================================

factor_table <- build_exact_table(
  factor_leads,
  "SleepFactor"
)


dashti_table <- build_exact_table(
  dashti_leads,
  "Dashti"
)


austin_table <- build_exact_table(
  austin_leads,
  "Austin-Zimmerman"
)


portas_table <- build_exact_table(
  portas_leads,
  "Portas"
)


# ============================================================
# 10. SAVE ALL FOUR TABLES
# ============================================================

fwrite(
  factor_table,
  factor_table_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


fwrite(
  dashti_table,
  dashti_table_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


fwrite(
  austin_table,
  austin_table_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


fwrite(
  portas_table,
  portas_table_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ============================================================
# 11. THRESHOLDS
# ============================================================

# Strong subthreshold reference:
# P = 1e-5

subthreshold_line <- 5


# Genome-wide significance:
# P = 5e-8

gws_line <- -log10(
  5e-8
)


# ============================================================
# 12. COLORS / SHAPES
# ============================================================

study_colors <- c(
  "SleepFactor" = "#B2182B",
  "Dashti" = "#2166AC",
  "Austin-Zimmerman" = "#4D9221",
  "Portas" = "#762A83"
)


study_shapes <- c(
  "SleepFactor" = 16,
  "Dashti" = 17,
  "Austin-Zimmerman" = 15,
  "Portas" = 18
)


# ============================================================
# 13. PLOT FUNCTION
#
# X = exact rsID
# Y = -log10(P)
# ============================================================

make_exact_plot <- function(
  x,
  reference_study,
  title_text,
  subtitle_text,
  point_size = 2.4,
  label_size = 6
) {

  x <- copy(
    x
  )


  # ----------------------------------------------------------
  # Order SNPs by significance in reference GWAS
  # ----------------------------------------------------------

  if (
    reference_study == "SleepFactor"
  ) {

    setorder(
      x,
      -factor_mlog10p
    )

  } else if (
    reference_study == "Dashti"
  ) {

    setorder(
      x,
      -dashti_mlog10p
    )

  } else if (
    reference_study == "Austin-Zimmerman"
  ) {

    setorder(
      x,
      -austin_mlog10p
    )

  } else if (
    reference_study == "Portas"
  ) {

    setorder(
      x,
      -portas_mlog10p
    )

  } else {

    stop(
      "Unknown reference_study: ",
      reference_study
    )
  }


  # ----------------------------------------------------------
  # Preserve SNP order
  # ----------------------------------------------------------

  snp_levels <- x$SNP


  x[
    ,
    SNP_plot := factor(
      SNP,
      levels = snp_levels
    )
  ]


  # ----------------------------------------------------------
  # Long format
  # ----------------------------------------------------------

  long <- melt(

    x,

    id.vars = c(
      "SNP",
      "SNP_plot"
    ),

    measure.vars = c(
      "factor_mlog10p",
      "dashti_mlog10p",
      "austin_mlog10p",
      "portas_mlog10p"
    ),

    variable.name =
      "study",

    value.name =
      "mlog10p"
  )


  long[
    ,
    study := factor(

      study,

      levels = c(
        "factor_mlog10p",
        "dashti_mlog10p",
        "austin_mlog10p",
        "portas_mlog10p"
      ),

      labels = c(
        "SleepFactor",
        "Dashti",
        "Austin-Zimmerman",
        "Portas"
      )
    )
  ]


  # ----------------------------------------------------------
  # Vertical range for each exact SNP
  # ----------------------------------------------------------

  ranges <- long[
    is.finite(mlog10p),

    .(
      ymin = min(
        mlog10p,
        na.rm = TRUE
      ),

      ymax = max(
        mlog10p,
        na.rm = TRUE
      )
    ),

    by = .(
      SNP,
      SNP_plot
    )
  ]


  # ----------------------------------------------------------
  # Plot
  # ----------------------------------------------------------

  ggplot() +

    geom_segment(
      data = ranges,

      aes(
        x = SNP_plot,
        xend = SNP_plot,
        y = ymin,
        yend = ymax
      ),

      linewidth = 0.35,
      color = "grey80"
    ) +

    geom_point(
      data = long,

      aes(
        x = SNP_plot,
        y = mlog10p,
        color = study,
        shape = study
      ),

      size = point_size,
      alpha = 0.95
    ) +

    # P = 1e-5
    geom_hline(
      yintercept = subthreshold_line,
      linetype = "dotted",
      linewidth = 0.7,
      color = "grey50"
    ) +

    # P = 5e-8
    geom_hline(
      yintercept = gws_line,
      linetype = "dashed",
      linewidth = 0.75,
      color = "grey25"
    ) +

    scale_color_manual(
      values = study_colors
    ) +

    scale_shape_manual(
      values = study_shapes
    ) +

    labs(

      title =
        title_text,

      subtitle =
        subtitle_text,

      x =
        "Lead SNP (exact rsID)",

      y =
        expression(
          -log[10](italic(P))
        ),

      color = NULL,

      shape = NULL,

      caption =
        paste0(
          "Each column is one exact lead rsID compared across all four GWAS. ",
          "Dotted line: P = 1e-5 (-log10(P) = 5); ",
          "dashed line: genome-wide significance, P = 5e-8 (-log10(P) = 7.30)."
        )
    ) +

    theme_minimal(
      base_size = 10
    ) +

    theme(

      axis.text.x =
        element_text(
          angle = 90,
          vjust = 0.5,
          hjust = 1,
          size = label_size
        ),

      axis.text.y =
        element_text(
          size = 9
        ),

      axis.title.x =
        element_text(
          size = 11,
          margin = margin(
            t = 10
          )
        ),

      axis.title.y =
        element_text(
          size = 11,
          margin = margin(
            r = 10
          )
        ),

      panel.grid.major.x =
        element_line(
          color = "grey94",
          linewidth = 0.2
        ),

      panel.grid.major.y =
        element_line(
          color = "grey92",
          linewidth = 0.3
        ),

      panel.grid.minor =
        element_blank(),

      legend.position =
        "top",

      legend.justification =
        "left",

      plot.title =
        element_text(
          face = "bold",
          size = 14
        ),

      plot.subtitle =
        element_text(
          size = 10,
          color = "grey30"
        ),

      plot.caption =
        element_text(
          size = 8,
          hjust = 0
        ),

      plot.margin =
        margin(
          15,
          20,
          15,
          15
        )
    )
}


# ============================================================
# 14. SLEEPFACTOR — 93 LEAD SNPs
# ============================================================

cat("\n")
cat("============================================================\n")
cat("CREATING 93 SLEEPFACTOR LEAD-SNP FIGURE\n")
cat("============================================================\n\n")


p_factor <- make_exact_plot(

  factor_table,

  reference_study =
    "SleepFactor",

  title_text =
    "Association strength across all 93 SleepFactor lead SNPs",

  subtitle_text =
    "Each SleepFactor lead rsID is compared at the exact same variant in SleepFactor, Dashti, Austin-Zimmerman, and Portas",

  point_size = 2.4,

  label_size = 6
)


ggsave(
  factor_png,
  p_factor,
  width = 20,
  height = 8,
  dpi = 300,
  bg = "white"
)


ggsave(
  factor_pdf,
  p_factor,
  width = 20,
  height = 8,
  bg = "white"
)


# ============================================================
# 15. DASHTI — 78 LEAD SNPs
# ============================================================

cat("\n")
cat("============================================================\n")
cat("CREATING 78 DASHTI LEAD-SNP FIGURE\n")
cat("============================================================\n\n")


p_dashti <- make_exact_plot(

  dashti_table,

  reference_study =
    "Dashti",

  title_text =
    "Association strength across all 78 Dashti lead SNPs",

  subtitle_text =
    "Each Dashti lead rsID is compared at the exact same variant in Dashti, SleepFactor, Austin-Zimmerman, and Portas",

  point_size = 2.4,

  label_size = 6
)


ggsave(
  dashti_png,
  p_dashti,
  width = 18,
  height = 8,
  dpi = 300,
  bg = "white"
)


ggsave(
  dashti_pdf,
  p_dashti,
  width = 18,
  height = 8,
  bg = "white"
)


# ============================================================
# 16. AUSTIN-ZIMMERMAN — 25 LEAD SNPs
# ============================================================

cat("\n")
cat("============================================================\n")
cat("CREATING 25 AUSTIN-ZIMMERMAN LEAD-SNP FIGURE\n")
cat("============================================================\n\n")


p_austin <- make_exact_plot(

  austin_table,

  reference_study =
    "Austin-Zimmerman",

  title_text =
    "Association strength across all 25 Austin-Zimmerman lead SNPs",

  subtitle_text =
    "Each Austin-Zimmerman lead rsID is compared at the exact same variant in Austin-Zimmerman, SleepFactor, Dashti, and Portas",

  point_size = 3,

  label_size = 7
)


ggsave(
  austin_png,
  p_austin,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)


ggsave(
  austin_pdf,
  p_austin,
  width = 12,
  height = 8,
  bg = "white"
)


# ============================================================
# 17. PORTAS — 4 LEAD SNPs
# ============================================================

cat("\n")
cat("============================================================\n")
cat("CREATING 4 PORTAS LEAD-SNP FIGURE\n")
cat("============================================================\n\n")


p_portas <- make_exact_plot(

  portas_table,

  reference_study =
    "Portas",

  title_text =
    "Association strength across all 4 Portas lead SNPs",

  subtitle_text =
    "Each Portas lead rsID is compared at the exact same variant in Portas, SleepFactor, Dashti, and Austin-Zimmerman",

  point_size = 4,

  label_size = 9
)


ggsave(
  portas_png,
  p_portas,
  width = 8,
  height = 7,
  dpi = 300,
  bg = "white"
)


ggsave(
  portas_pdf,
  p_portas,
  width = 8,
  height = 7,
  bg = "white"
)


# ============================================================
# 18. SUMMARY FUNCTION
# ============================================================

print_summary <- function(
  x,
  reference_study
) {

  cat("\n")
  cat("============================================================\n")

  cat(
    toupper(reference_study),
    " LEAD-SNP SUMMARY\n",
    sep = ""
  )

  cat("============================================================\n\n")


  cat(
    "Total lead SNPs: ",
    nrow(x),
    "\n",
    sep = ""
  )


  cat(
    "Present in SleepFactor: ",
    sum(
      x$factor_present,
      na.rm = TRUE
    ),
    " / ",
    nrow(x),
    "\n",
    sep = ""
  )


  cat(
    "Present in Dashti: ",
    sum(
      x$dashti_present,
      na.rm = TRUE
    ),
    " / ",
    nrow(x),
    "\n",
    sep = ""
  )


  cat(
    "Present in Austin-Zimmerman: ",
    sum(
      x$austin_present,
      na.rm = TRUE
    ),
    " / ",
    nrow(x),
    "\n",
    sep = ""
  )


  cat(
    "Present in Portas: ",
    sum(
      x$portas_present,
      na.rm = TRUE
    ),
    " / ",
    nrow(x),
    "\n",
    sep = ""
  )


  cat("\nExact SNP GWS counts:\n")


  cat(
    "  SleepFactor: ",
    sum(
      x$factor_gws,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )


  cat(
    "  Dashti: ",
    sum(
      x$dashti_gws,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )


  cat(
    "  Austin-Zimmerman: ",
    sum(
      x$austin_gws,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )


  cat(
    "  Portas: ",
    sum(
      x$portas_gws,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )


  cat("\nExact SNP strong-subthreshold counts (5e-8 <= P < 1e-5):\n")


  cat(
    "  SleepFactor: ",
    sum(
      x$factor_strong_sub,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )


  cat(
    "  Dashti: ",
    sum(
      x$dashti_strong_sub,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )


  cat(
    "  Austin-Zimmerman: ",
    sum(
      x$austin_strong_sub,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )


  cat(
    "  Portas: ",
    sum(
      x$portas_strong_sub,
      na.rm = TRUE
    ),
    "\n",
    sep = ""
  )
}


# ============================================================
# 19. PRINT ALL SUMMARIES
# ============================================================

print_summary(
  factor_table,
  "SleepFactor"
)


print_summary(
  dashti_table,
  "Dashti"
)


print_summary(
  austin_table,
  "Austin-Zimmerman"
)


print_summary(
  portas_table,
  "Portas"
)


# ============================================================
# 20. OUTPUT FILES
# ============================================================

cat("\n")
cat("============================================================\n")
cat("OUTPUT FILES\n")
cat("============================================================\n\n")


cat(
  "SleepFactor:\n",
  "  Table:  ",
  factor_table_file,
  "\n",
  "  PNG:    ",
  factor_png,
  "\n",
  "  PDF:    ",
  factor_pdf,
  "\n\n",
  sep = ""
)


cat(
  "Dashti:\n",
  "  Table:  ",
  dashti_table_file,
  "\n",
  "  PNG:    ",
  dashti_png,
  "\n",
  "  PDF:    ",
  dashti_pdf,
  "\n\n",
  sep = ""
)


cat(
  "Austin-Zimmerman:\n",
  "  Table:  ",
  austin_table_file,
  "\n",
  "  PNG:    ",
  austin_png,
  "\n",
  "  PDF:    ",
  austin_pdf,
  "\n\n",
  sep = ""
)


cat(
  "Portas:\n",
  "  Table:  ",
  portas_table_file,
  "\n",
  "  PNG:    ",
  portas_png,
  "\n",
  "  PDF:    ",
  portas_pdf,
  "\n\n",
  sep = ""
)


cat("Done.\n")