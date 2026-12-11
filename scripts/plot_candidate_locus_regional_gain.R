# ============================================================
# Candidate factor loci:
# SleepFactor vs strongest regional input-GWAS evidence
#
# X = -log10(P)
# Y = candidate factor-specific locus
#
# For each locus:
#   LEFT point  = strongest regional association found in
#                 Dashti, Austin-Zimmerman, or Portas
#
#   RIGHT point = SleepFactor lead-SNP association
#
# IMPORTANT:
# The two points may represent different SNPs.
# This plot therefore shows regional evidence, not an
# exact-SNP comparison and not proof that the signals are
# the same LD association.
# ============================================================


suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})


# ------------------------------------------------------------
# 1. PATHS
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
  "candidate_loci_factor_vs_best_regional_input.png"
)

output_pdf <- file.path(
  root,
  "output",
  "candidate_loci_factor_vs_best_regional_input.pdf"
)


# ------------------------------------------------------------
# 2. READ DATA
# ------------------------------------------------------------

if (!file.exists(input_file)) {
  stop(
    "Input file not found:\n",
    input_file
  )
}

x <- fread(input_file)

cat("\nLoci loaded:", nrow(x), "\n")


# ------------------------------------------------------------
# 3. REQUIRED COLUMNS
# ------------------------------------------------------------

required <- c(
  "factor_locus",
  "factor_lead_snp",
  "factor_lead_p",
  "best_input_gwas",
  "best_input_snp",
  "best_input_region_p",
  "distance_factor_to_best_input_kb",
  "regional_lead_relationship",
  "evidence_category",
  "mlog10p_gain"
)

missing <- setdiff(
  required,
  names(x)
)

if (length(missing) > 0) {
  stop(
    "Missing required columns:\n",
    paste(
      missing,
      collapse = "\n"
    )
  )
}


# ------------------------------------------------------------
# 4. VALID P VALUES
# ------------------------------------------------------------

x <- x[
  is.finite(factor_lead_p) &
  factor_lead_p > 0 &
  is.finite(best_input_region_p) &
  best_input_region_p > 0
]


# ------------------------------------------------------------
# 5. CALCULATE -log10(P)
# ------------------------------------------------------------

x[
  ,
  factor_mlog10p :=
    -log10(factor_lead_p)
]

x[
  ,
  input_mlog10p :=
    -log10(best_input_region_p)
]


# ------------------------------------------------------------
# 6. LABEL LOCI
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
# 7. ORDER BY FACTOR-vs-INPUT GAIN
#
# Largest gain at top.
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
# 8. GWS THRESHOLD
# ------------------------------------------------------------

gws <- -log10(5e-8)

cat(
  "GWS threshold (-log10 P):",
  round(gws, 3),
  "\n"
)


# ------------------------------------------------------------
# 9. INPUT STUDY LABEL
#
# Label the strongest regional input point by which GWAS
# supplied it.
# ------------------------------------------------------------

x[
  ,
  input_label := factor(
    best_input_gwas,
    levels = c(
      "Dashti",
      "Austin",
      "Portas"
    ),
    labels = c(
      "Dashti",
      "Austin-Zimmerman",
      "Portas"
    )
  )
]


# ------------------------------------------------------------
# 10. DUMBBELL PLOT
# ------------------------------------------------------------

p <- ggplot(
  x,
  aes(
    y = locus_label
  )
) +

  # ----------------------------------------------------------
  # Connecting line:
  # best input regional evidence -> Factor
  # ----------------------------------------------------------

  geom_segment(
    aes(
      x = input_mlog10p,
      xend = factor_mlog10p,
      yend = locus_label
    ),
    linewidth = 0.7,
    color = "grey70"
  ) +

  # ----------------------------------------------------------
  # Best input-regional association
  # ----------------------------------------------------------

  geom_point(
    aes(
      x = input_mlog10p,
      color = input_label
    ),
    size = 3.2,
    shape = 17
  ) +

  # ----------------------------------------------------------
  # SleepFactor
  #
  # Use a different shape so Factor is visually obvious.
  # ----------------------------------------------------------

  geom_point(
    aes(
      x = factor_mlog10p
    ),
    size = 3.6,
    shape = 16,
    color = "#B2182B"
  ) +

  # ----------------------------------------------------------
  # Genome-wide significance threshold
  # ----------------------------------------------------------

  geom_vline(
    xintercept = gws,
    linetype = "dashed",
    linewidth = 0.75,
    color = "grey30"
  ) +

  # ----------------------------------------------------------
  # GWS annotation
  # ----------------------------------------------------------

  annotate(
    "text",
    x = gws + 0.12,
    y = Inf,
    label = "Genome-wide significance\nP = 5 × 10⁻⁸",
    hjust = 0,
    vjust = 1.25,
    size = 3.1,
    color = "grey25"
  ) +

  # ----------------------------------------------------------
  # COLORS
  # ----------------------------------------------------------

  scale_color_manual(
    values = c(
      "Dashti" = "#2166AC",
      "Austin-Zimmerman" = "#4D9221",
      "Portas" = "#762A83"
    ),
    drop = FALSE
  ) +

  # ----------------------------------------------------------
  # X SCALE
  # ----------------------------------------------------------

  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.02,
        0.08
      )
    )
  ) +

  # ----------------------------------------------------------
  # LABELS
  # ----------------------------------------------------------

  labs(

    title =
      "Candidate factor loci strengthen subthreshold regional sleep-GWAS signals",

    subtitle =
      "SleepFactor association versus the strongest regional association in Dashti, Austin-Zimmerman, or Portas",

    x = expression(-log[10](italic(P))),

    y = NULL,

    color =
      "Strongest input GWAS",

    caption = paste0(
      "Red circles: SleepFactor lead-SNP association. ",
      "Triangles: smallest P-value anywhere within the same FUMA-defined locus ",
      "across the three contributing GWAS.\n",
      "Connected points may represent different SNPs; regional proximity does not by itself establish ",
      "that they are the same LD signal."
    )
  ) +

  # ----------------------------------------------------------
  # THEME
  # ----------------------------------------------------------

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

    panel.grid.major.x = element_line(
      color = "grey92",
      linewidth = 0.35
    ),

    panel.grid.minor = element_blank(),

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
# 11. SAVE FIGURE
# ------------------------------------------------------------

ggsave(
  filename = output_png,
  plot = p,
  width = 11,
  height = 10,
  dpi = 300,
  bg = "white"
)


ggsave(
  filename = output_pdf,
  plot = p,
  width = 11,
  height = 10,
  bg = "white"
)


# ------------------------------------------------------------
# 12. PRINT FIGURE
# ------------------------------------------------------------

print(p)


# ------------------------------------------------------------
# 13. PRINT DATA BEHIND THE FIGURE
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("FACTOR VS BEST REGIONAL INPUT\n")
cat("============================================================\n\n")


print(
  x[
    ,
    .(
      factor_locus,
      factor_lead_snp,
      factor_lead_p,
      best_input_gwas,
      best_input_snp,
      best_input_region_p,
      distance_factor_to_best_input_kb,
      regional_lead_relationship,
      mlog10p_gain
    )
  ]
)


# ------------------------------------------------------------
# 14. SUMMARY
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("SUMMARY\n")
cat("============================================================\n\n")


cat(
  "Number of loci:",
  nrow(x),
  "\n"
)


cat(
  "Factor GWS:",
  sum(
    x$factor_lead_p < 5e-8
  ),
  "/",
  nrow(x),
  "\n"
)


cat(
  "Best input region GWS:",
  sum(
    x$best_input_region_p < 5e-8
  ),
  "/",
  nrow(x),
  "\n"
)


cat(
  "Best input region P < 1e-6:",
  sum(
    x$best_input_region_p < 1e-6
  ),
  "/",
  nrow(x),
  "\n"
)


cat(
  "Same Factor/input regional lead SNP:",
  sum(
    x$regional_lead_relationship == "same SNP"
  ),
  "/",
  nrow(x),
  "\n"
)


# ------------------------------------------------------------
# 15. OUTPUT
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("PLOT COMPLETE\n")
cat("============================================================\n\n")


cat(
  "PNG:\n",
  output_png,
  "\n\n"
)


cat(
  "PDF:\n",
  output_pdf,
  "\n\n"
)


cat("Done.\n")