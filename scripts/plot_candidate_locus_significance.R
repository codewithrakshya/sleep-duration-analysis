# ============================================================
# Plot association strength across 25 candidate factor loci
#
# Main figure:
#   X = -log10(P)
#   Y = candidate factor locus
#
# Points:
#   SleepFactor
#   Dashti
#   Austin
#   Portas
#
# The SAME Factor lead SNP is compared across all four GWAS.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})


# ------------------------------------------------------------
# PATHS
# ------------------------------------------------------------

root <- "/Users/rakshyasharma/YueSleep/sleep-duration-analysis"

input_file <- file.path(
  root,
  "output",
  "candidate_locus_meeting_summary.tsv"
)

output_png <- file.path(
  root,
  "output",
  "candidate_loci_exact_leadSNP_significance.png"
)

output_pdf <- file.path(
  root,
  "output",
  "candidate_loci_exact_leadSNP_significance.pdf"
)


# ------------------------------------------------------------
# READ DATA
# ------------------------------------------------------------

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

x <- fread(input_file)

cat("Loci loaded:", nrow(x), "\n")


# ------------------------------------------------------------
# CHECK COLUMNS
# ------------------------------------------------------------

required <- c(
  "factor_locus",
  "factor_lead_snp",
  "factor_lead_p",
  "dashti_lead_p",
  "austin_lead_p",
  "portas_lead_p",
  "mlog10p_gain"
)

missing <- setdiff(required, names(x))

if (length(missing) > 0) {
  stop(
    "Missing columns: ",
    paste(missing, collapse = ", ")
  )
}


# ------------------------------------------------------------
# CREATE DISPLAY LABEL
# ------------------------------------------------------------

x[
  ,
  locus_label := paste0(
    "Locus ",
    factor_locus,
    "  |  ",
    factor_lead_snp
  )
]


# ------------------------------------------------------------
# ORDER LOCI
#
# Largest Factor-vs-input significance gain at TOP.
# ------------------------------------------------------------

setorder(
  x,
  -mlog10p_gain
)

x[
  ,
  locus_label := factor(
    locus_label,
    levels = rev(locus_label)
  )
]


# ------------------------------------------------------------
# LONG FORMAT
# ------------------------------------------------------------

plot_data <- melt(
  x,
  id.vars = c(
    "factor_locus",
    "factor_lead_snp",
    "locus_label"
  ),
  measure.vars = c(
    "factor_lead_p",
    "dashti_lead_p",
    "austin_lead_p",
    "portas_lead_p"
  ),
  variable.name = "study",
  value.name = "P"
)


# ------------------------------------------------------------
# CLEAN STUDY LABELS
# ------------------------------------------------------------

plot_data[
  ,
  study := factor(
    study,
    levels = c(
      "factor_lead_p",
      "dashti_lead_p",
      "austin_lead_p",
      "portas_lead_p"
    ),
    labels = c(
      "SleepFactor",
      "Dashti",
      "Austin-Zimmerman",
      "Portas"
    )
  )
]


# ------------------------------------------------------------
# -log10(P)
# ------------------------------------------------------------

plot_data[
  ,
  mlog10P := -log10(P)
]


# ------------------------------------------------------------
# GWS THRESHOLD
# ------------------------------------------------------------

gws <- -log10(5e-8)

cat(
  "Genome-wide significance line:",
  round(gws, 3),
  "\n"
)


# ------------------------------------------------------------
# RANGE PER LOCUS
#
# Draw a thin horizontal line connecting the weakest and
# strongest association for each locus.
# ------------------------------------------------------------

ranges <- plot_data[
  ,
  .(
    xmin = min(mlog10P, na.rm = TRUE),
    xmax = max(mlog10P, na.rm = TRUE)
  ),
  by = .(
    factor_locus,
    locus_label
  )
]


# ------------------------------------------------------------
# PLOT
# ------------------------------------------------------------

p <- ggplot() +

  # Connection/range line
  geom_segment(
    data = ranges,
    aes(
      x = xmin,
      xend = xmax,
      y = locus_label,
      yend = locus_label
    ),
    linewidth = 0.45,
    color = "grey75"
  ) +

  # Genome-wide significance threshold
  geom_vline(
    xintercept = gws,
    linetype = "dashed",
    linewidth = 0.7,
    color = "grey35"
  ) +

  # Four GWAS points
  geom_point(
    data = plot_data,
    aes(
      x = mlog10P,
      y = locus_label,
      color = study,
      shape = study
    ),
    size = 3.0,
    alpha = 0.95
  ) +

  # Threshold annotation
  annotate(
    "text",
    x = gws + 0.12,
    y = Inf,
    label = "Genome-wide significance\nP = 5 × 10⁻⁸",
    hjust = 0,
    vjust = 1.25,
    size = 3.2,
    color = "grey25"
  ) +

  scale_color_manual(
    values = c(
      "SleepFactor" = "#B2182B",
      "Dashti" = "#2166AC",
      "Austin-Zimmerman" = "#4D9221",
      "Portas" = "#762A83"
    )
  ) +

  scale_shape_manual(
    values = c(
      "SleepFactor" = 16,
      "Dashti" = 17,
      "Austin-Zimmerman" = 15,
      "Portas" = 18
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0.02, 0.08)
    )
  ) +

  labs(
    title =
      "GenomicSEM elevates subthreshold sleep-GWAS signals to genome-wide significance",

    subtitle =
      "Association strength at the same Factor lead SNP across 25 candidate factor-specific loci",

    x = expression(-log[10](italic(P))),

    y = NULL,

    color = NULL,

    shape = NULL,

    caption =
      "Each row compares the identical SleepFactor lead SNP across the Factor, Dashti, Austin-Zimmerman, and Portas GWAS.\nDashed line indicates the conventional genome-wide significance threshold (P = 5 × 10⁻⁸)."
  ) +

  theme_minimal(
    base_size = 12
  ) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 15,
      margin = margin(
        b = 5
      )
    ),

    plot.subtitle = element_text(
      size = 11,
      color = "grey30",
      margin = margin(
        b = 12
      )
    ),

    axis.text.y = element_text(
      size = 9,
      color = "grey15"
    ),

    axis.text.x = element_text(
      size = 10
    ),

    axis.title.x = element_text(
      size = 12,
      margin = margin(
        t = 8
      )
    ),

    panel.grid.major.y = element_line(
      color = "grey92",
      linewidth = 0.35
    ),

    panel.grid.minor = element_blank(),

    panel.grid.major.x = element_line(
      color = "grey92",
      linewidth = 0.35
    ),

    legend.position = "top",

    legend.justification = "left",

    plot.caption = element_text(
      size = 8.5,
      color = "grey40",
      hjust = 0,
      margin = margin(
        t = 12
      )
    ),

    plot.margin = margin(
      15,
      20,
      15,
      15
    )
  )


# ------------------------------------------------------------
# SAVE
# ------------------------------------------------------------

ggsave(
  output_png,
  p,
  width = 11,
  height = 10,
  dpi = 300,
  bg = "white"
)

ggsave(
  output_pdf,
  p,
  width = 11,
  height = 10,
  bg = "white"
)


# ------------------------------------------------------------
# PRINT
# ------------------------------------------------------------

print(p)

cat("\n")
cat("============================================================\n")
cat("PLOT COMPLETE\n")
cat("============================================================\n\n")

cat("PNG:\n", output_png, "\n\n")
cat("PDF:\n", output_pdf, "\n\n")

cat("Done.\n")