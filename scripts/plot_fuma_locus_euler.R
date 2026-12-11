# ============================================================
# FUMA LOCUS OVERLAP + EULER DIAGRAM + EXCEL WORKBOOK
#
# Studies:
#   SleepFactor
#   Dashti
#   Austin-Zimmerman
#   Portas
#
# Overlap definition:
#   Original FUMA genomic-risk loci overlap when:
#
#     same chromosome
#     AND
#     start1 <= end2
#     AND
#     end1 >= start2
#
# Connected overlapping intervals are collapsed into
# nonredundant overlap components.
#
# OUTPUTS:
#
#   output/FUMA_locus_overlap_workbook.xlsx
#   output/fuma_locus_euler.png
#   output/fuma_locus_euler.pdf
#
# Workbook:
#   README
#   Summary
#   All_components
#   All_source_loci
#   one sheet for every OBSERVED exclusive overlap combination
#
# IMPORTANT:
#   Each row in combination sheets is an ORIGINAL FUMA locus.
#   Therefore the original study-specific lead rsID is retained.
# ============================================================


suppressPackageStartupMessages({
  library(data.table)
})


# ============================================================
# 1. REQUIRED PACKAGES
# ============================================================

required_packages <- c(
  "eulerr",
  "polyclip",
  "polylabelr",
  "openxlsx"
)


for (pkg in required_packages) {

  if (!requireNamespace(pkg, quietly = TRUE)) {

    cat(
      "Installing missing package: ",
      pkg,
      "\n",
      sep = ""
    )

    install.packages(
      pkg,
      repos = "https://cloud.r-project.org"
    )
  }
}


suppressPackageStartupMessages({
  library(eulerr)
  library(openxlsx)
})


# ============================================================
# 2. PATHS
# ============================================================

root <-
  "/Users/rakshyasharma/YueSleep/sleep-duration-analysis"


fuma_root <- file.path(
  root,
  "input",
  "fuma"
)


factor_file <- file.path(
  fuma_root,
  "SleepFactor_unitloading_Dashti_FUMA_job782486",
  "GenomicRiskLoci.txt"
)


dashti_file <- file.path(
  fuma_root,
  "Dashti_SleepDuration_FUMA_job781259",
  "GenomicRiskLoci.txt"
)


austin_file <- file.path(
  fuma_root,
  "AustinZimmerman_ShortSleep_FUMA_job781256",
  "GenomicRiskLoci.txt"
)


portas_file <- file.path(
  fuma_root,
  "PortasL_SleepDuration_FUMA_job781258",
  "GenomicRiskLoci.txt"
)


output_dir <- file.path(
  root,
  "output"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


workbook_file <- file.path(
  output_dir,
  "FUMA_locus_overlap_workbook.xlsx"
)


euler_png <- file.path(
  output_dir,
  "fuma_locus_euler.png"
)


euler_pdf <- file.path(
  output_dir,
  "fuma_locus_euler.pdf"
)


# ============================================================
# 3. CHECK INPUT FILES
# ============================================================

input_files <- c(
  SleepFactor = factor_file,
  Dashti = dashti_file,
  Austin = austin_file,
  Portas = portas_file
)


cat("\n")
cat("============================================================\n")
cat("CHECKING INPUT FILES\n")
cat("============================================================\n\n")


for (nm in names(input_files)) {

  cat(
    sprintf(
      "%-12s : %s\n",
      nm,
      input_files[[nm]]
    )
  )
}


missing_files <- input_files[
  !file.exists(input_files)
]


if (length(missing_files) > 0) {

  stop(
    "\nMissing required file(s):\n",
    paste(
      missing_files,
      collapse = "\n"
    )
  )
}


cat("\nAll required files found.\n")


# ============================================================
# 4. READ FUMA LOCI
# ============================================================

read_fuma <- function(
  file,
  study_name
) {

  x <- fread(file)


  required_columns <- c(
    "GenomicLocus",
    "rsID",
    "chr",
    "pos",
    "p",
    "start",
    "end"
  )


  missing_columns <- setdiff(
    required_columns,
    names(x)
  )


  if (length(missing_columns) > 0) {

    stop(
      study_name,
      " is missing required column(s): ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }


  out <- x[
    ,
    .(
      study =
        study_name,

      study_locus =
        as.integer(GenomicLocus),

      lead_snp =
        as.character(rsID),

      chr =
        as.integer(chr),

      lead_position =
        as.integer(pos),

      lead_p =
        as.numeric(p),

      locus_start =
        as.integer(start),

      locus_end =
        as.integer(end)
    )
  ]


  return(out)
}


factor <- read_fuma(
  factor_file,
  "SleepFactor"
)


dashti <- read_fuma(
  dashti_file,
  "Dashti"
)


austin <- read_fuma(
  austin_file,
  "Austin"
)


portas <- read_fuma(
  portas_file,
  "Portas"
)


# ============================================================
# 5. ORIGINAL FUMA COUNTS
# ============================================================

original_counts <- data.table(

  study = c(
    "SleepFactor",
    "Dashti",
    "Austin",
    "Portas"
  ),

  original_FUMA_loci = c(
    nrow(factor),
    nrow(dashti),
    nrow(austin),
    nrow(portas)
  )
)


cat("\n")
cat("============================================================\n")
cat("ORIGINAL FUMA LOCUS COUNTS\n")
cat("============================================================\n\n")


print(original_counts)


# ============================================================
# 6. COMBINE ALL ORIGINAL FUMA LOCI
# ============================================================

all_loci <- rbindlist(
  list(
    factor,
    dashti,
    austin,
    portas
  )
)


all_loci[
  ,
  source_id :=
    paste0(
      study,
      "_L",
      study_locus
    )
]


setorder(
  all_loci,
  chr,
  locus_start,
  locus_end
)


cat(
  "\nTotal original FUMA locus records: ",
  nrow(all_loci),
  "\n",
  sep = ""
)


# ============================================================
# 7. CREATE CONNECTED OVERLAP COMPONENTS
#
# If A overlaps B and B overlaps C, then A/B/C belong to
# the same connected component.
# ============================================================

all_loci[
  ,
  component_numeric :=
    NA_integer_
]


component_counter <- 0L


for (
  chromosome in sort(
    unique(all_loci$chr)
  )
) {

  idx <- which(
    all_loci$chr == chromosome
  )


  chr_data <- copy(
    all_loci[idx]
  )


  setorder(
    chr_data,
    locus_start,
    locus_end
  )


  current_component <- NA_integer_

  current_end <- NA_integer_


  for (
    j in seq_len(
      nrow(chr_data)
    )
  ) {

    this_start <-
      chr_data$locus_start[j]


    this_end <-
      chr_data$locus_end[j]


    if (
      is.na(current_end) ||
      this_start > current_end
    ) {

      component_counter <-
        component_counter + 1L


      current_component <-
        component_counter


      current_end <-
        this_end

    } else {

      current_end <- max(
        current_end,
        this_end
      )
    }


    chr_data$component_numeric[j] <-
      current_component
  }


  all_loci[
    idx,
    component_numeric :=
      chr_data$component_numeric
  ]
}


all_loci[
  ,
  component :=
    sprintf(
      "R%03d",
      component_numeric
    )
]


cat(
  "Connected overlap components: ",
  uniqueN(all_loci$component),
  "\n",
  sep = ""
)


# ============================================================
# 8. COMPONENT MEMBERSHIP
# ============================================================

membership_long <- unique(
  all_loci[
    ,
    .(
      component,
      study,
      present = 1L
    )
  ]
)


membership_wide <- dcast(
  membership_long,
  component ~ study,
  value.var = "present",
  fill = 0L
)


# Ensure all study columns exist

for (
  nm in c(
    "SleepFactor",
    "Dashti",
    "Austin",
    "Portas"
  )
) {

  if (!nm %in% names(membership_wide)) {

    membership_wide[
      ,
      (nm) := 0L
    ]
  }
}


# ============================================================
# 9. COMPONENT INFORMATION
# ============================================================

component_info <- all_loci[
  ,
  .(
    chr =
      unique(chr),

    component_start =
      min(locus_start),

    component_end =
      max(locus_end),

    n_source_loci =
      .N,

    source_loci =
      paste(
        source_id,
        collapse = "; "
      ),

    lead_snps =
      paste(
        lead_snp,
        collapse = "; "
      )
  ),
  by = component
]


components <- merge(
  component_info,
  membership_wide,
  by = "component",
  all.x = TRUE
)


# ============================================================
# 10. MEMBERSHIP LABEL
# ============================================================

components[
  ,
  membership_label :=
    apply(
      .SD,
      1,
      function(z) {

        present_studies <- names(z)[
          as.integer(z) == 1L
        ]


        paste(
          present_studies,
          collapse = "&"
        )
      }
    ),

  .SDcols = c(
    "SleepFactor",
    "Dashti",
    "Austin",
    "Portas"
  )
]


setorder(
  components,
  chr,
  component_start
)


# ============================================================
# 11. ATTACH COMPONENT INFORMATION BACK TO ORIGINAL LOCI
# ============================================================

source_loci <- merge(

  all_loci,

  components[
    ,
    .(
      component,

      component_start,
      component_end,

      SleepFactor,
      Dashti,
      Austin,
      Portas,

      membership_label
    )
  ],

  by = "component",

  all.x = TRUE
)


setorder(
  source_loci,
  chr,
  locus_start,
  locus_end,
  study,
  study_locus
)


# ============================================================
# 12. INTERSECTION SUMMARY
# ============================================================

intersections <- components[
  ,
  .(
    component_count = .N
  ),
  by = membership_label
]


source_counts <- source_loci[
  ,
  .(
    original_FUMA_locus_records =
      .N,

    unique_lead_rsIDs =
      uniqueN(lead_snp)
  ),
  by = membership_label
]


intersections <- merge(
  intersections,
  source_counts,
  by = "membership_label",
  all.x = TRUE
)


setorder(
  intersections,
  -component_count
)


cat("\n")
cat("============================================================\n")
cat("EXCLUSIVE INTERSECTION COUNTS\n")
cat("============================================================\n\n")


print(intersections)


# ============================================================
# 13. STUDY SUMMARY
# ============================================================

component_counts <- data.table(

  study = c(
    "SleepFactor",
    "Dashti",
    "Austin",
    "Portas"
  ),

  overlap_components = c(
    sum(components$SleepFactor),
    sum(components$Dashti),
    sum(components$Austin),
    sum(components$Portas)
  )
)


study_summary <- merge(
  original_counts,
  component_counts,
  by = "study",
  all = TRUE
)


study_summary[
  ,
  difference :=
    original_FUMA_loci -
    overlap_components
]


# ============================================================
# 14. CREATE EULER INPUT
# ============================================================

euler_counts <-
  intersections$component_count


names(euler_counts) <-
  intersections$membership_label


cat("\nEuler input:\n\n")

print(euler_counts)


# ============================================================
# 15. FIT EULER DIAGRAM
# ============================================================

fit <- euler(
  euler_counts,
  shape = "circle"
)


cat("\n")
cat("============================================================\n")
cat("EULER FIT\n")
cat("============================================================\n\n")


print(fit)


# ============================================================
# 16. SAVE EULER FIGURES
# ============================================================

set_colors <- c(
  "#B2182B",
  "#2166AC",
  "#4D9221",
  "#762A83"
)


png(
  filename = euler_png,
  width = 3000,
  height = 2400,
  res = 300
)


plot(
  fit,

  fills = list(
    fill = set_colors,
    alpha = 0.45
  ),

  edges = list(
    col = set_colors,
    lwd = 2
  ),

  labels = list(
    font = 2,
    cex = 1.15
  ),

  quantities = list(
    type = "counts",
    cex = 1.10
  ),

  main =
    "Overlap of FUMA genomic risk loci across sleep GWAS"
)


dev.off()


pdf(
  file = euler_pdf,
  width = 10,
  height = 8
)


plot(
  fit,

  fills = list(
    fill = set_colors,
    alpha = 0.45
  ),

  edges = list(
    col = set_colors,
    lwd = 2
  ),

  labels = list(
    font = 2,
    cex = 1.15
  ),

  quantities = list(
    type = "counts",
    cex = 1.10
  ),

  main =
    "Overlap of FUMA genomic risk loci across sleep GWAS"
)


dev.off()


# ============================================================
# 17. WORKBOOK SHEET-NAME FUNCTION
# ============================================================

membership_to_sheet <- function(x) {

  mapping <- c(

    "SleepFactor" =
      "SleepFactor_only",

    "Dashti" =
      "Dashti_only",

    "Austin" =
      "Austin_only",

    "Portas" =
      "Portas_only",


    "SleepFactor&Dashti" =
      "Factor_Dashti",

    "SleepFactor&Austin" =
      "Factor_Austin",

    "SleepFactor&Portas" =
      "Factor_Portas",

    "Dashti&Austin" =
      "Dashti_Austin",

    "Dashti&Portas" =
      "Dashti_Portas",

    "Austin&Portas" =
      "Austin_Portas",


    "SleepFactor&Dashti&Austin" =
      "Factor_Dashti_Austin",

    "SleepFactor&Dashti&Portas" =
      "Factor_Dashti_Portas",

    "SleepFactor&Austin&Portas" =
      "Factor_Austin_Portas",

    "Dashti&Austin&Portas" =
      "Dashti_Austin_Portas",


    "SleepFactor&Dashti&Austin&Portas" =
      "All_four"
  )


  if (x %in% names(mapping)) {

    return(
      unname(
        mapping[x]
      )
    )
  }


  # Fallback for any unexpected observed combination

  out <- gsub(
    "SleepFactor",
    "Factor",
    x,
    fixed = TRUE
  )


  out <- gsub(
    "&",
    "_",
    out,
    fixed = TRUE
  )


  substr(
    out,
    1,
    31
  )
}


# ============================================================
# 18. DISPLAY LABEL FUNCTION
# ============================================================

membership_to_display <- function(x) {

  gsub(
    "&",
    " + ",
    x,
    fixed = TRUE
  )
}


# ============================================================
# 19. CREATE WORKBOOK
# ============================================================

cat("\n")
cat("============================================================\n")
cat("CREATING EXCEL WORKBOOK\n")
cat("============================================================\n\n")


wb <- createWorkbook(
  creator = "Sleep duration analysis"
)


# ============================================================
# 20. SIMPLE STYLES
#
# User requested:
#   - no fancy headers
#   - no fills
#   - no colored data
#   - headers simply bold
# ============================================================

bold_style <- createStyle(
  textDecoration = "bold"
)


italic_style <- createStyle(
  textDecoration = "italic"
)


pvalue_style <- createStyle(
  numFmt = "0.00E+00"
)


# ============================================================
# 21. README SHEET
# ============================================================

addWorksheet(
  wb,
  "README"
)


readme <- data.frame(

  Item = c(
    "Purpose",
    "Input",
    "Overlap definition",
    "Component",
    "Combination sheets",
    "study",
    "study_locus",
    "lead_snp",
    "lead_p",
    "Important interpretation"
  ),

  Description = c(

    paste0(
      "Overlap of FUMA genomic risk loci across ",
      "SleepFactor, Dashti, Austin-Zimmerman, and Portas."
    ),

    "Original FUMA GenomicRiskLoci.txt files.",

    paste0(
      "Loci overlap when they are on the same chromosome ",
      "and their FUMA genomic intervals intersect."
    ),

    paste0(
      "R001, R002, etc. are internal IDs for connected ",
      "nonredundant genomic overlap components."
    ),

    paste0(
      "Each sheet is an EXCLUSIVE Euler intersection. ",
      "For example, Factor_Dashti means the component ",
      "contains SleepFactor and Dashti FUMA loci but does ",
      "not contain Austin or Portas FUMA loci."
    ),

    paste0(
      "The GWAS/FUMA analysis from which that particular ",
      "row originated."
    ),

    paste0(
      "The original GenomicLocus number in that study's ",
      "FUMA output."
    ),

    paste0(
      "The original FUMA lead rsID for that study-specific ",
      "genomic risk locus."
    ),

    paste0(
      "The P-value of that lead SNP in the study shown in ",
      "the study column."
    ),

    paste0(
      "A study appearing in a combination means it has a ",
      "FUMA genomic risk locus in that region. Absence from ",
      "the combination does NOT mean zero association; the ",
      "other GWAS may still show subthreshold evidence."
    )
  ),

  stringsAsFactors = FALSE
)


writeData(
  wb,
  "README",
  readme,
  withFilter = FALSE
)


addStyle(
  wb,
  "README",
  bold_style,
  rows = 1,
  cols = 1:ncol(readme),
  gridExpand = TRUE
)


setColWidths(
  wb,
  "README",
  cols = 1,
  widths = 28
)


setColWidths(
  wb,
  "README",
  cols = 2,
  widths = 90
)


wrap_style <- createStyle(
  wrapText = TRUE,
  valign = "top"
)


addStyle(
  wb,
  "README",
  wrap_style,
  rows = 1:(nrow(readme) + 1),
  cols = 1:2,
  gridExpand = TRUE,
  stack = TRUE
)


freezePane(
  wb,
  "README",
  firstActiveRow = 2
)


# ============================================================
# 22. SUMMARY SHEET
# ============================================================

addWorksheet(
  wb,
  "Summary"
)


writeData(
  wb,
  "Summary",
  "Study-level counts",
  startRow = 1
)


addStyle(
  wb,
  "Summary",
  bold_style,
  rows = 1,
  cols = 1
)


writeData(
  wb,
  "Summary",
  study_summary,
  startRow = 2,
  withFilter = FALSE
)


addStyle(
  wb,
  "Summary",
  bold_style,
  rows = 2,
  cols = 1:ncol(study_summary),
  gridExpand = TRUE
)


intersection_display <- copy(
  intersections
)


intersection_display[
  ,
  combination :=
    vapply(
      membership_label,
      membership_to_display,
      character(1)
    )
]


setcolorder(
  intersection_display,
  c(
    "combination",
    "membership_label",
    "component_count",
    "original_FUMA_locus_records",
    "unique_lead_rsIDs"
  )
)


summary_row <-
  nrow(study_summary) + 5


writeData(
  wb,
  "Summary",
  "Exclusive overlap combinations",
  startRow = summary_row
)


addStyle(
  wb,
  "Summary",
  bold_style,
  rows = summary_row,
  cols = 1
)


writeData(
  wb,
  "Summary",
  intersection_display,
  startRow = summary_row + 1,
  withFilter = FALSE
)


addStyle(
  wb,
  "Summary",
  bold_style,
  rows = summary_row + 1,
  cols = 1:ncol(intersection_display),
  gridExpand = TRUE
)


setColWidths(
  wb,
  "Summary",
  cols = 1:ncol(intersection_display),
  widths = "auto"
)


# ============================================================
# 23. ALL COMPONENTS SHEET
# ============================================================

addWorksheet(
  wb,
  "All_components"
)


component_export <- components[
  ,
  .(
    component,
    chr,
    component_start,
    component_end,
    n_source_loci,
    source_loci,
    lead_snps,
    SleepFactor,
    Dashti,
    Austin,
    Portas,
    membership_label
  )
]


writeData(
  wb,
  "All_components",
  component_export,
  withFilter = TRUE
)


addStyle(
  wb,
  "All_components",
  bold_style,
  rows = 1,
  cols = 1:ncol(component_export),
  gridExpand = TRUE
)


freezePane(
  wb,
  "All_components",
  firstActiveRow = 2
)


setColWidths(
  wb,
  "All_components",
  cols = 1:ncol(component_export),
  widths = "auto"
)


setColWidths(
  wb,
  "All_components",
  cols = which(
    names(component_export) %in%
      c(
        "source_loci",
        "lead_snps",
        "membership_label"
      )
  ),
  widths = 35
)


# ============================================================
# 24. ALL SOURCE LOCI SHEET
# ============================================================

addWorksheet(
  wb,
  "All_source_loci"
)


source_export <- source_loci[
  ,
  .(
    component,
    membership_label,

    study,
    study_locus,

    lead_snp,
    chr,
    lead_position,
    lead_p,

    locus_start,
    locus_end,

    component_start,
    component_end,

    SleepFactor,
    Dashti,
    Austin,
    Portas
  )
]


writeData(
  wb,
  "All_source_loci",
  source_export,
  withFilter = TRUE
)


addStyle(
  wb,
  "All_source_loci",
  bold_style,
  rows = 1,
  cols = 1:ncol(source_export),
  gridExpand = TRUE
)


freezePane(
  wb,
  "All_source_loci",
  firstActiveRow = 2
)


setColWidths(
  wb,
  "All_source_loci",
  cols = 1:ncol(source_export),
  widths = "auto"
)


p_col <- which(
  names(source_export) == "lead_p"
)


if (
  length(p_col) == 1 &&
  nrow(source_export) > 0
) {

  addStyle(
    wb,
    "All_source_loci",
    pvalue_style,
    rows = 2:(nrow(source_export) + 1),
    cols = p_col,
    gridExpand = TRUE
  )
}


# ============================================================
# 25. CREATE ONE SHEET PER OBSERVED COMBINATION
# ============================================================

observed_labels <-
  intersections$membership_label


for (
  this_label in observed_labels
) {

  sheet_name <-
    membership_to_sheet(
      this_label
    )


  combo <- source_loci[
    membership_label ==
      this_label
  ]


  setorder(
    combo,
    component,
    study,
    study_locus
  )


  combo_export <- combo[
    ,
    .(
      component,

      study,
      study_locus,

      lead_snp,
      chr,
      lead_position,
      lead_p,

      locus_start,
      locus_end,

      component_start,
      component_end
    )
  ]


  addWorksheet(
    wb,
    sheet_name
  )


  # ----------------------------------------------------------
  # Simple description
  # ----------------------------------------------------------

  display_label <-
    membership_to_display(
      this_label
    )


  component_n <-
    uniqueN(
      combo$component
    )


  locus_n <-
    nrow(combo)


  writeData(
    wb,
    sheet_name,
    paste0(
      display_label,
      " — ",
      component_n,
      " overlap component(s); ",
      locus_n,
      " original FUMA locus record(s)"
    ),
    startRow = 1,
    startCol = 1
  )


  addStyle(
    wb,
    sheet_name,
    bold_style,
    rows = 1,
    cols = 1
  )


  # ----------------------------------------------------------
  # Table
  # ----------------------------------------------------------

  writeData(
    wb,
    sheet_name,
    combo_export,
    startRow = 3,
    withFilter = TRUE
  )


  # Bold column headers only
  addStyle(
    wb,
    sheet_name,
    bold_style,
    rows = 3,
    cols = 1:ncol(combo_export),
    gridExpand = TRUE
  )


  # Scientific notation for P
  p_col <- which(
    names(combo_export) ==
      "lead_p"
  )


  if (
    length(p_col) == 1 &&
    nrow(combo_export) > 0
  ) {

    addStyle(
      wb,
      sheet_name,
      pvalue_style,
      rows = 4:(nrow(combo_export) + 3),
      cols = p_col,
      gridExpand = TRUE
    )
  }


  freezePane(
    wb,
    sheet_name,
    firstActiveRow = 4
  )


  setColWidths(
    wb,
    sheet_name,
    cols = 1:ncol(combo_export),
    widths = "auto"
  )
}


# ============================================================
# 26. SAVE WORKBOOK
# ============================================================

cat("\nSaving workbook...\n")


saveWorkbook(
  wb,
  workbook_file,
  overwrite = TRUE
)


# ============================================================
# 27. VERIFY WORKBOOK EXISTS
# ============================================================

if (!file.exists(workbook_file)) {

  stop(
    "Workbook was not created."
  )
}


# ============================================================
# 28. VERIFY WORKBOOK CAN BE OPENED
# ============================================================

test_wb <- loadWorkbook(
  workbook_file
)


sheet_names <- names(
  test_wb
)


cat("\n")
cat("============================================================\n")
cat("WORKBOOK CREATED SUCCESSFULLY\n")
cat("============================================================\n\n")


cat(
  "Workbook:\n",
  workbook_file,
  "\n\n",
  sep = ""
)


cat("Sheets:\n")


for (sheet in sheet_names) {

  cat(
    "  ",
    sheet,
    "\n",
    sep = ""
  )
}


# ============================================================
# 29. PRINT COMBINATION COUNTS
# ============================================================

cat("\n")
cat("============================================================\n")
cat("OBSERVED OVERLAP COMBINATIONS\n")
cat("============================================================\n\n")


print(
  intersection_display[
    ,
    .(
      combination,
      component_count,
      original_FUMA_locus_records,
      unique_lead_rsIDs
    )
  ]
)


# ============================================================
# 30. FINAL OUTPUT
# ============================================================

cat("\n")
cat("============================================================\n")
cat("OUTPUTS\n")
cat("============================================================\n\n")


cat(
  "Excel workbook:\n",
  workbook_file,
  "\n\n",
  sep = ""
)


cat(
  "Euler PNG:\n",
  euler_png,
  "\n\n",
  sep = ""
)


cat(
  "Euler PDF:\n",
  euler_pdf,
  "\n\n",
  sep = ""
)


cat(
  "No overlap TSV files are generated by this script.\n",
  "All overlap tables are contained in the Excel workbook.\n\n"
)


cat("Done.\n")