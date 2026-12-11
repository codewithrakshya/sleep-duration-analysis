# ============================================================
# ALL-LOCUS SLEEP GWAS COMPARISON
#
# Studies:
#   SleepFactor
#   Dashti sleep duration
#   Austin-Zimmerman short sleep
#   Portas sleep duration
#
# Uses strict-overlap master genomic regions previously
# created in:
#
#   output/master_loci.tsv
#
# For every master region, extracts the minimum regional
# P-value from all four GWAS.
#
# OUTPUTS:
#
#   1. all_master_loci_association.tsv
#
#   2. all_master_loci_significance.png/pdf
#      All 122 master regions
#
#   3. factor_gws_inputs_subthreshold.png/pdf
#      Regions where SleepFactor is GWS but all input GWAS
#      remain subthreshold
#
#   4. input_gws_factor_subthreshold.png/pdf
#      Regions where >=1 input GWAS is GWS but SleepFactor
#      remains subthreshold
#
# IMPORTANT:
# These are REGIONAL minimum P-values.
# The strongest SNP can differ between studies.
#
# Therefore this is a regional association comparison,
# NOT proof that the strongest SNPs represent the same
# LD signal.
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


master_file <- file.path(
  analysis_root,
  "output",
  "master_loci.tsv"
)


factor_file <- file.path(
  genomicsem_root,
  "results/2026-10-28/sleep_duration_factor_gwas.tsv.gz"
)


dashti_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Dashti_sleep_duration.tsv.gz"
)


austin_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Austin_short_reversed.tsv.gz"
)


portas_file <- file.path(
  genomicsem_root,
  ".work/factor_gwas/full/Portas_sleep_duration.tsv.gz"
)


output_dir <- file.path(
  analysis_root,
  "output"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# Output table
# ------------------------------------------------------------

table_file <- file.path(
  output_dir,
  "all_master_loci_association.tsv"
)


# ------------------------------------------------------------
# Full figure
# ------------------------------------------------------------

full_png <- file.path(
  output_dir,
  "all_master_loci_significance.png"
)

full_pdf <- file.path(
  output_dir,
  "all_master_loci_significance.pdf"
)


# ------------------------------------------------------------
# Factor-gain figure
# ------------------------------------------------------------

factor_gain_png <- file.path(
  output_dir,
  "factor_gws_inputs_subthreshold.png"
)

factor_gain_pdf <- file.path(
  output_dir,
  "factor_gws_inputs_subthreshold.pdf"
)


# ------------------------------------------------------------
# Input-gain figure
# ------------------------------------------------------------

input_gain_png <- file.path(
  output_dir,
  "input_gws_factor_subthreshold.png"
)

input_gain_pdf <- file.path(
  output_dir,
  "input_gws_factor_subthreshold.pdf"
)


# ============================================================
# 2. CHECK INPUT FILES
# ============================================================

files <- c(
  Master = master_file,
  Factor = factor_file,
  Dashti = dashti_file,
  Austin = austin_file,
  Portas = portas_file
)


cat("\n")
cat("============================================================\n")
cat("CHECKING INPUT FILES\n")
cat("============================================================\n\n")


for (nm in names(files)) {

  cat(
    sprintf(
      "%-8s : %s\n",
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
# 3. READ MASTER LOCI
# ============================================================

cat("\n")
cat("============================================================\n")
cat("READING MASTER LOCI\n")
cat("============================================================\n\n")


master <- fread(
  master_file
)


cat(
  "Master regions:",
  nrow(master),
  "\n"
)


required_master <- c(
  "master_locus",
  "chr",
  "master_start",
  "master_end",
  "SleepFactor",
  "Dashti",
  "Austin",
  "Portas",
  "membership_label"
)


missing_master <- setdiff(
  required_master,
  names(master)
)


if (length(missing_master) > 0) {

  stop(
    "master_loci.tsv is missing required column(s): ",
    paste(
      missing_master,
      collapse = ", "
    )
  )
}


# ============================================================
# 4. READ SLEEPFACTOR GWAS
# ============================================================

cat("\nReading SleepFactor GWAS...\n")


factor <- fread(
  factor_file,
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


# ============================================================
# 5. FUNCTION TO READ INPUT GWAS
# ============================================================

read_gwas <- function(
  file,
  label
) {

  cat(
    "\nReading ",
    label,
    "...\n",
    sep = ""
  )


  z <- fread(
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
      nrow(z),
      big.mark = ","
    ),
    "\n",
    sep = ""
  )


  return(z)
}


# ============================================================
# 6. READ CONTRIBUTING GWAS
# ============================================================

dashti <- read_gwas(
  dashti_file,
  "Dashti"
)


austin <- read_gwas(
  austin_file,
  "Austin"
)


portas <- read_gwas(
  portas_file,
  "Portas"
)


# ============================================================
# 7. FUNCTION:
#    GET STRONGEST SNP INSIDE A MASTER REGION
# ============================================================

get_region_min <- function(
  gwas,
  chromosome,
  region_start,
  region_end
) {

  z <- gwas[
    CHR == chromosome &
    BP >= region_start &
    BP <= region_end &
    is.finite(P) &
    P > 0 &
    P <= 1
  ]


  if (nrow(z) == 0) {

    return(
      list(
        n = 0L,
        snp = NA_character_,
        bp = NA_integer_,
        p = NA_real_
      )
    )
  }


  i <- which.min(
    z$P
  )


  return(
    list(
      n = nrow(z),
      snp = z$SNP[i],
      bp = z$BP[i],
      p = z$P[i]
    )
  )
}


# ============================================================
# 8. EXTRACT ASSOCIATIONS FOR ALL MASTER REGIONS
# ============================================================

cat("\n")
cat("============================================================\n")
cat("EXTRACTING REGIONAL ASSOCIATIONS\n")
cat("============================================================\n\n")


results <- vector(
  "list",
  nrow(master)
)


for (i in seq_len(nrow(master))) {

  m <- master[i]


  if (
    i == 1 ||
    i %% 10 == 0 ||
    i == nrow(master)
  ) {

    cat(
      "Region ",
      i,
      "/",
      nrow(master),
      " : ",
      m$master_locus,
      " chr",
      m$chr,
      ":",
      m$master_start,
      "-",
      m$master_end,
      "\n",
      sep = ""
    )
  }


  # ----------------------------------------------------------
  # SleepFactor
  # ----------------------------------------------------------

  f <- get_region_min(
    factor,
    m$chr,
    m$master_start,
    m$master_end
  )


  # ----------------------------------------------------------
  # Dashti
  # ----------------------------------------------------------

  d <- get_region_min(
    dashti,
    m$chr,
    m$master_start,
    m$master_end
  )


  # ----------------------------------------------------------
  # Austin
  # ----------------------------------------------------------

  a <- get_region_min(
    austin,
    m$chr,
    m$master_start,
    m$master_end
  )


  # ----------------------------------------------------------
  # Portas
  # ----------------------------------------------------------

  p <- get_region_min(
    portas,
    m$chr,
    m$master_start,
    m$master_end
  )


  # ----------------------------------------------------------
  # Result row
  # ----------------------------------------------------------

  results[[i]] <- data.table(

    master_locus =
      m$master_locus,

    chr =
      m$chr,

    master_start =
      m$master_start,

    master_end =
      m$master_end,

    membership_label =
      m$membership_label,


    # Original FUMA membership

    fuma_factor =
      m$SleepFactor,

    fuma_dashti =
      m$Dashti,

    fuma_austin =
      m$Austin,

    fuma_portas =
      m$Portas,


    # Factor regional association

    factor_region_snp =
      f$snp,

    factor_region_bp =
      f$bp,

    factor_region_p =
      f$p,

    factor_region_n =
      f$n,


    # Dashti regional association

    dashti_region_snp =
      d$snp,

    dashti_region_bp =
      d$bp,

    dashti_region_p =
      d$p,

    dashti_region_n =
      d$n,


    # Austin regional association

    austin_region_snp =
      a$snp,

    austin_region_bp =
      a$bp,

    austin_region_p =
      a$p,

    austin_region_n =
      a$n,


    # Portas regional association

    portas_region_snp =
      p$snp,

    portas_region_bp =
      p$bp,

    portas_region_p =
      p$p,

    portas_region_n =
      p$n
  )
}


results <- rbindlist(
  results
)


# ============================================================
# 9. DEFINE GENOME-WIDE SIGNIFICANCE
# ============================================================

SUBTHRESHOLD <- 1e-5
GWS <- 5e-8

subthreshold_mlog10 <- -log10(
  SUBTHRESHOLD
)

gws_mlog10 <- -log10(
  GWS
)


results[
  ,
  factor_gws :=
    is.finite(factor_region_p) &
    factor_region_p < GWS
]


results[
  ,
  dashti_gws :=
    is.finite(dashti_region_p) &
    dashti_region_p < GWS
]


results[
  ,
  austin_gws :=
    is.finite(austin_region_p) &
    austin_region_p < GWS
]


results[
  ,
  portas_gws :=
    is.finite(portas_region_p) &
    portas_region_p < GWS
]


# ============================================================
# 10. NUMBER OF INPUT GWAS THAT ARE GWS
# ============================================================

results[
  ,
  n_input_gws :=
    as.integer(dashti_gws) +
    as.integer(austin_gws) +
    as.integer(portas_gws)
]


results[
  ,
  any_input_gws :=
    n_input_gws > 0
]


# ============================================================
# 11. CLASSIFY EACH MASTER REGION
# ============================================================

results[
  ,
  comparison_class := fcase(

    factor_gws &
    any_input_gws,

    "GWS in Factor + input",


    factor_gws &
    !any_input_gws,

    "Factor GWS / inputs subthreshold",


    !factor_gws &
    any_input_gws,

    "Input GWS / Factor subthreshold",


    default =

    "No regional GWS"
  )
]


# ============================================================
# 12. SAFE -log10(P)
# ============================================================

safe_mlog10 <- function(p) {

  fifelse(
    is.finite(p) &
    p > 0,
    -log10(p),
    NA_real_
  )
}


results[
  ,
  factor_mlog10p :=
    safe_mlog10(
      factor_region_p
    )
]


results[
  ,
  dashti_mlog10p :=
    safe_mlog10(
      dashti_region_p
    )
]


results[
  ,
  austin_mlog10p :=
    safe_mlog10(
      austin_region_p
    )
]


results[
  ,
  portas_mlog10p :=
    safe_mlog10(
      portas_region_p
    )
]


# ============================================================
# 13. BEST INPUT REGIONAL ASSOCIATION
# ============================================================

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


  values <- values[
    valid
  ]


  j <- which.min(
    values
  )


  return(
    list(
      study = names(values)[j],
      p = values[j]
    )
  )
}


best <- lapply(
  seq_len(nrow(results)),
  function(i) {

    get_best_input(
      results$dashti_region_p[i],
      results$austin_region_p[i],
      results$portas_region_p[i]
    )
  }
)


results[
  ,
  best_input_gwas :=
    vapply(
      best,
      function(z) z$study,
      character(1)
    )
]


results[
  ,
  best_input_p :=
    vapply(
      best,
      function(z) z$p,
      numeric(1)
    )
]


results[
  ,
  best_input_mlog10p :=
    safe_mlog10(
      best_input_p
    )
]


# ============================================================
# 14. FACTOR VS BEST INPUT DIFFERENCE
# ============================================================

results[
  ,
  factor_vs_input_gain :=
    factor_mlog10p -
    best_input_mlog10p
]


# ============================================================
# 15. REGION LABEL
# ============================================================

results[
  ,
  region_label :=
    paste0(
      master_locus,
      " | chr",
      chr,
      ":",
      sprintf(
        "%.2f",
        master_start / 1e6
      ),
      " Mb"
    )
]


# ============================================================
# 16. SAVE MASTER ASSOCIATION TABLE
# ============================================================

fwrite(
  results,
  table_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ============================================================
# 17. PRINT SUMMARY
# ============================================================

cat("\n")
cat("============================================================\n")
cat("ALL-REGION SUMMARY\n")
cat("============================================================\n\n")


summary_counts <- results[
  ,
  .N,
  by = comparison_class
][
  order(-N)
]


print(
  summary_counts
)


cat("\n")

cat(
  "Factor GWS regions: ",
  sum(results$factor_gws),
  "\n",
  sep = ""
)


cat(
  "Dashti GWS regions: ",
  sum(results$dashti_gws),
  "\n",
  sep = ""
)


cat(
  "Austin GWS regions: ",
  sum(results$austin_gws),
  "\n",
  sep = ""
)


cat(
  "Portas GWS regions: ",
  sum(results$portas_gws),
  "\n",
  sep = ""
)


# ============================================================
# 18. STUDY COLORS / SHAPES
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
# 19. FUNCTION:
#     CONVERT RESULTS TO LONG FORMAT
# ============================================================

make_long <- function(x) {

  z <- melt(

    x,

    id.vars = c(
      "master_locus",
      "region_label",
      "comparison_class",
      "factor_vs_input_gain"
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


  z[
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


  return(z)
}


# ============================================================
# 20. FULL 122-REGION FIGURE
# ============================================================

cat("\n")
cat("============================================================\n")
cat("CREATING FULL 122-REGION FIGURE\n")
cat("============================================================\n\n")


# ------------------------------------------------------------
# Order regions
# ------------------------------------------------------------

class_order <- c(
  "Factor GWS / inputs subthreshold",
  "GWS in Factor + input",
  "Input GWS / Factor subthreshold",
  "No regional GWS"
)


full_data <- copy(
  results
)


full_data[
  ,
  class_rank :=
    match(
      comparison_class,
      class_order
    )
]


setorder(
  full_data,
  class_rank,
  -factor_vs_input_gain
)


# IMPORTANT:
# keep labels as characters until final plotting step

full_data[
  ,
  region_label :=
    as.character(region_label)
]


full_levels <- rev(
  unique(
    full_data$region_label
  )
)


full_long <- make_long(
  full_data
)


full_long[
  ,
  region_label := factor(
    region_label,
    levels = full_levels
  )
]


# ------------------------------------------------------------
# Range lines
# ------------------------------------------------------------

full_ranges <- full_long[
  is.finite(mlog10p),

  .(
    xmin = min(
      mlog10p,
      na.rm = TRUE
    ),

    xmax = max(
      mlog10p,
      na.rm = TRUE
    )
  ),

  by = .(
    master_locus,
    region_label
  )
]


# ------------------------------------------------------------
# Full plot
# ------------------------------------------------------------

p_full <- ggplot() +

  geom_segment(
    data = full_ranges,

    aes(
      x = xmin,
      xend = xmax,
      y = region_label,
      yend = region_label
    ),

    linewidth = 0.25,
    color = "grey80"
  ) +

  geom_point(
    data = full_long,

    aes(
      x = mlog10p,
      y = region_label,
      color = study,
      shape = study
    ),

    size = 1.6,
    alpha = 0.90
  ) +

  geom_vline(
    xintercept = subthreshold_mlog10,
    linetype = "dotted",
    linewidth = 0.7,
    color = "grey55"
  ) +

  geom_vline(
    xintercept = gws_mlog10,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey30"
  ) +

  scale_color_manual(
    values = study_colors
  ) +

  scale_shape_manual(
    values = study_shapes
  ) +

  labs(

    title =
      "Association strength across all sleep-GWAS genomic regions",

    subtitle =
      "Regional minimum P-values across the union of SleepFactor, Dashti, Austin-Zimmerman, and Portas FUMA loci",

    x =
      expression(
        -log[10](italic(P))
      ),

    y = NULL,

    color = NULL,

    shape = NULL,

    caption =
      paste0(
        "Each row is a strict-overlap master genomic region. ",
        "Points show the strongest association within that region for each GWAS. ",
        "Dotted line: P = 1e-5; dashed line: genome-wide significance, P = 5e-8."
      )
  ) +

  theme_minimal(
    base_size = 10
  ) +

  theme(

    axis.text.y =
      element_text(
        size = 4.8
      ),

    panel.grid.major.y =
      element_line(
        linewidth = 0.15,
        color = "grey93"
      ),

    panel.grid.minor =
      element_blank(),

    legend.position =
      "top",

    plot.title =
      element_text(
        face = "bold",
        size = 14
      ),

    plot.subtitle =
      element_text(
        size = 10
      ),

    plot.caption =
      element_text(
        size = 7.5,
        hjust = 0
      )
  )


ggsave(
  full_png,
  p_full,
  width = 11,
  height = 20,
  dpi = 300,
  bg = "white"
)


ggsave(
  full_pdf,
  p_full,
  width = 11,
  height = 20,
  bg = "white"
)


# ============================================================
# 21. FUNCTION:
#     CREATE A CLEAN DISCORDANT PANEL
#
# Uses NUMERIC y positions.
#
# This completely avoids the old factor-level / empty-middle
# problem.
# ============================================================

make_discordant_plot <- function(
  panel_data,
  panel_title,
  subtitle_text
) {

  panel_data <- copy(
    panel_data
  )


  # ----------------------------------------------------------
  # Sort by magnitude of Factor/input difference
  # ----------------------------------------------------------

  panel_data[
    ,
    abs_gain :=
      abs(
        factor_vs_input_gain
      )
  ]


  setorder(
    panel_data,
    -abs_gain
  )


  # ----------------------------------------------------------
  # Numeric Y position
  #
  # Highest-priority region appears at top.
  # ----------------------------------------------------------

  panel_data[
    ,
    y_position :=
      rev(
        seq_len(.N)
      )
  ]


  # ----------------------------------------------------------
  # Long format
  # ----------------------------------------------------------

  panel_long <- melt(

    panel_data,

    id.vars = c(
      "master_locus",
      "region_label",
      "comparison_class",
      "factor_vs_input_gain",
      "y_position"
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


  panel_long[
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
  # Range lines
  # ----------------------------------------------------------

  panel_ranges <- panel_long[
    is.finite(mlog10p),

    .(
      xmin = min(
        mlog10p,
        na.rm = TRUE
      ),

      xmax = max(
        mlog10p,
        na.rm = TRUE
      )
    ),

    by = .(
      master_locus,
      region_label,
      y_position
    )
  ]


  # ----------------------------------------------------------
  # Y-axis labels
  # ----------------------------------------------------------

  y_labels <- unique(
    panel_data[
      ,
      .(
        y_position,
        region_label
      )
    ]
  )


  setorder(
    y_labels,
    y_position
  )


  # ----------------------------------------------------------
  # Plot
  # ----------------------------------------------------------

  p <- ggplot() +

    geom_segment(
      data = panel_ranges,

      aes(
        x = xmin,
        xend = xmax,
        y = y_position,
        yend = y_position
      ),

      linewidth = 0.45,
      color = "grey75"
    ) +

    geom_point(
      data = panel_long,

      aes(
        x = mlog10p,
        y = y_position,
        color = study,
        shape = study
      ),

      size = 2.8,
      alpha = 0.95
    ) +

    geom_vline(
      xintercept = subthreshold_mlog10,
      linetype = "dotted",
      linewidth = 0.7,
      color = "grey55"
    ) +

    geom_vline(
      xintercept = gws_mlog10,
      linetype = "dashed",
      linewidth = 0.75,
      color = "grey25"
    ) +

    scale_y_continuous(

      breaks =
        y_labels$y_position,

      labels =
        y_labels$region_label,

      expand =
        expansion(
          mult = c(
            0.02,
            0.02
          )
        )
    ) +

    scale_color_manual(
      values = study_colors
    ) +

    scale_shape_manual(
      values = study_shapes
    ) +

    labs(

      title =
        panel_title,

      subtitle =
        subtitle_text,

      x =
        expression(
          -log[10](italic(P))
        ),

      y = NULL,

      color = NULL,

      shape = NULL,

      caption =
        paste0(
          "Regional minimum P-values are shown. ",
          "The strongest SNP can differ between studies. ",
          "Dotted line: P = 1e-5; dashed line: genome-wide significance, P = 5e-8."
        )
    ) +

    theme_minimal(
      base_size = 11
    ) +

    theme(

      axis.text.y =
        element_text(
          size = 7.5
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


  return(p)
}


# ============================================================
# 22. FACTOR GWS / INPUTS SUBTHRESHOLD
# ============================================================

cat("\n")
cat("============================================================\n")
cat("FACTOR GWS / INPUTS SUBTHRESHOLD\n")
cat("============================================================\n\n")


factor_gain <- results[
  comparison_class ==
    "Factor GWS / inputs subthreshold"
]


cat(
  "Regions:",
  nrow(factor_gain),
  "\n"
)


p_factor_gain <- make_discordant_plot(

  panel_data =
    factor_gain,

  panel_title =
    "Regions reaching genome-wide significance in the SleepFactor",

  subtitle_text =
    "SleepFactor is genome-wide significant while Dashti, Austin-Zimmerman, and Portas remain subthreshold"
)


factor_gain_height <- max(
  8,
  0.28 * nrow(factor_gain) + 3
)


ggsave(
  factor_gain_png,
  p_factor_gain,
  width = 11,
  height = factor_gain_height,
  dpi = 300,
  bg = "white"
)


ggsave(
  factor_gain_pdf,
  p_factor_gain,
  width = 11,
  height = factor_gain_height,
  bg = "white"
)


# ============================================================
# 23. INPUT GWS / FACTOR SUBTHRESHOLD
# ============================================================

cat("\n")
cat("============================================================\n")
cat("INPUT GWS / FACTOR SUBTHRESHOLD\n")
cat("============================================================\n\n")


input_gain <- results[
  comparison_class ==
    "Input GWS / Factor subthreshold"
]


cat(
  "Regions:",
  nrow(input_gain),
  "\n"
)


p_input_gain <- make_discordant_plot(

  panel_data =
    input_gain,

  panel_title =
    "Input-GWAS regions not genome-wide significant in the SleepFactor",

  subtitle_text =
    "At least one contributing GWAS is genome-wide significant while the common SleepFactor remains subthreshold"
)


input_gain_height <- max(
  8,
  0.28 * nrow(input_gain) + 3
)


ggsave(
  input_gain_png,
  p_input_gain,
  width = 11,
  height = input_gain_height,
  dpi = 300,
  bg = "white"
)


ggsave(
  input_gain_pdf,
  p_input_gain,
  width = 11,
  height = input_gain_height,
  bg = "white"
)


# ============================================================
# 24. PRINT DISCORDANT REGION TABLES
# ============================================================

cat("\n")
cat("============================================================\n")
cat("FACTOR-GAIN REGIONS\n")
cat("============================================================\n\n")


print(
  factor_gain[
    ,
    .(
      master_locus,
      chr,
      master_start,
      master_end,
      factor_region_p,
      dashti_region_p,
      austin_region_p,
      portas_region_p,
      best_input_gwas,
      best_input_p
    )
  ]
)


cat("\n")
cat("============================================================\n")
cat("INPUT-GAIN REGIONS\n")
cat("============================================================\n\n")


print(
  input_gain[
    ,
    .(
      master_locus,
      chr,
      master_start,
      master_end,
      factor_region_p,
      dashti_region_p,
      austin_region_p,
      portas_region_p,
      best_input_gwas,
      best_input_p
    )
  ]
)


# ============================================================
# 25. FINAL SUMMARY
# ============================================================

cat("\n")
cat("============================================================\n")
cat("FINAL SUMMARY\n")
cat("============================================================\n\n")


cat(
  "Total master regions: ",
  nrow(results),
  "\n",
  sep = ""
)


cat(
  "GWS in Factor + >=1 input: ",
  sum(
    results$comparison_class ==
      "GWS in Factor + input"
  ),
  "\n",
  sep = ""
)


cat(
  "Factor GWS / all inputs subthreshold: ",
  nrow(factor_gain),
  "\n",
  sep = ""
)


cat(
  "Input GWS / Factor subthreshold: ",
  nrow(input_gain),
  "\n",
  sep = ""
)


cat(
  "No regional GWS: ",
  sum(
    results$comparison_class ==
      "No regional GWS"
  ),
  "\n",
  sep = ""
)


# ============================================================
# 26. OUTPUT FILES
# ============================================================

cat("\n")
cat("============================================================\n")
cat("OUTPUT FILES\n")
cat("============================================================\n\n")


cat(
  "Master association table:\n",
  table_file,
  "\n\n"
)


cat(
  "All master regions:\n",
  full_png,
  "\n",
  full_pdf,
  "\n\n"
)


cat(
  "Factor GWS / inputs subthreshold:\n",
  factor_gain_png,
  "\n",
  factor_gain_pdf,
  "\n\n"
)


cat(
  "Input GWS / Factor subthreshold:\n",
  input_gain_png,
  "\n",
  input_gain_pdf,
  "\n\n"
)


cat("Done.\n")