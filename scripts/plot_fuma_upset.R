# ============================================================
# FUMA GENOMIC RISK LOCUS OVERLAP — UPSET PLOT
#
# Each row = one nonredundant genomic overlap component
#
# Sets:
#   SleepFactor
#   Dashti
#   Austin
#   Portas
#
# Input:
#   output/master_loci.tsv
#
# Output:
#   output/fuma_locus_upset.png
#   output/fuma_locus_upset.pdf
# ============================================================


suppressPackageStartupMessages({
  library(data.table)
})


# ============================================================
# 1. INSTALL / LOAD UPSETR
# ============================================================

if (!requireNamespace("UpSetR", quietly = TRUE)) {

  install.packages(
    "UpSetR",
    repos = "https://cloud.r-project.org"
  )
}


suppressPackageStartupMessages({
  library(UpSetR)
})


# ============================================================
# 2. PATHS
# ============================================================

root <-
  "/Users/rakshyasharma/YueSleep/sleep-duration-analysis"


input_file <- file.path(
  root,
  "output",
  "master_loci.tsv"
)


output_png <- file.path(
  root,
  "output",
  "fuma_locus_upset.png"
)


output_pdf <- file.path(
  root,
  "output",
  "fuma_locus_upset.pdf"
)


# ============================================================
# 3. CHECK INPUT
# ============================================================

if (!file.exists(input_file)) {

  stop(
    "Could not find:\n",
    input_file
  )
}


# ============================================================
# 4. READ MASTER LOCUS TABLE
# ============================================================

x <- fread(
  input_file
)


cat("\n")
cat("============================================================\n")
cat("INPUT\n")
cat("============================================================\n\n")


cat(
  "Rows: ",
  nrow(x),
  "\n",
  sep = ""
)


cat("\nColumns:\n")

print(
  names(x)
)


# ============================================================
# 5. CHECK MEMBERSHIP COLUMNS
# ============================================================

sets <- c(
  "SleepFactor",
  "Dashti",
  "Austin",
  "Portas"
)


missing_columns <- setdiff(
  sets,
  names(x)
)


if (length(missing_columns) > 0) {

  stop(
    "\nMissing membership columns:\n",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}


# ============================================================
# 6. CONVERT MEMBERSHIP TO 0/1 INTEGER
# ============================================================

for (nm in sets) {

  x[
    ,
    (nm) :=
      as.integer(
        get(nm)
      )
  ]
}


# ============================================================
# 7. CHECK SET COUNTS
# ============================================================

cat("\n")
cat("============================================================\n")
cat("SET COUNTS\n")
cat("============================================================\n\n")


for (nm in sets) {

  cat(
    sprintf(
      "%-12s : %d\n",
      nm,
      sum(
        x[[nm]],
        na.rm = TRUE
      )
    )
  )
}


# ============================================================
# 8. CHECK EXCLUSIVE INTERSECTION COUNTS
# ============================================================

intersection_check <- x[
  ,
  .N,
  by = .(
    SleepFactor,
    Dashti,
    Austin,
    Portas
  )
][
  order(-N)
]


cat("\n")
cat("============================================================\n")
cat("EXCLUSIVE INTERSECTION COUNTS\n")
cat("============================================================\n\n")


print(
  intersection_check
)


# ============================================================
# 9. DATA FOR UPSETR
# ============================================================

plot_data <- as.data.frame(
  x[
    ,
    ..sets
  ]
)


# ============================================================
# 10. PLOT FUNCTION
# ============================================================

make_upset <- function() {

  upset(

    plot_data,

    sets = c(
      "SleepFactor",
      "Dashti",
      "Austin",
      "Portas"
    ),

    # Sort sets by total number of components
    keep.order = TRUE,

    # Show all observed intersections
    nintersects = NA,

    # Largest intersections first
    order.by = "freq",

    decreasing = TRUE,

    # Relative plot sizes
    mb.ratio = c(
      0.65,
      0.35
    ),

    # Number labels above intersection bars
    show.numbers = "yes",

    number.angles = 0,

    # Text sizes
    text.scale = c(
      1.6,   # intersection size title
      1.3,   # intersection size ticks
      1.3,   # set size title
      1.2,   # set size ticks
      1.3,   # set names
      1.1    # intersection numbers
    ),

    # Matrix dots / connecting lines
    point.size = 3.5,

    line.size = 1,

    # Set size bars
    set_size.show = TRUE
  )
}


# ============================================================
# 11. SAVE PNG
# ============================================================

png(
  filename = output_png,
  width = 3000,
  height = 1900,
  res = 300
)


make_upset()


grid::grid.text(
  "Overlap of FUMA genomic risk loci across sleep GWAS",

  x = 0.5,
  y = 0.985,

  gp = grid::gpar(
    fontsize = 18,
    fontface = "bold"
  )
)


dev.off()


# ============================================================
# 12. SAVE PDF
# ============================================================

pdf(
  file = output_pdf,
  width = 11,
  height = 7
)


make_upset()


grid::grid.text(
  "Overlap of FUMA genomic risk loci across sleep GWAS",

  x = 0.5,
  y = 0.985,

  gp = grid::gpar(
    fontsize = 16,
    fontface = "bold"
  )
)


dev.off()


# ============================================================
# 13. OUTPUT
# ============================================================

cat("\n")
cat("============================================================\n")
cat("OUTPUTS\n")
cat("============================================================\n\n")


cat(
  "PNG:\n",
  output_png,
  "\n\n",
  sep = ""
)


cat(
  "PDF:\n",
  output_pdf,
  "\n\n",
  sep = ""
)


cat("Done.\n")