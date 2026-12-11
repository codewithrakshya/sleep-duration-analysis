# ============================================================
# Build master genomic-locus table across:
#
#   SleepFactor
#   Dashti sleep duration
#   Austin-Zimmerman short sleep
#   Portas sleep duration
#
# STEP 1:
# Combine FUMA genomic risk loci using STRICT genomic interval
# overlap on the same chromosome.
#
# This script does NOT assume that nearby non-overlapping loci
# are the same signal.
#
# Outputs:
#   master_loci.tsv
#   master_locus_membership.tsv
#   master_locus_overlap_summary.tsv
# ============================================================


suppressPackageStartupMessages({
  library(data.table)
})


# ------------------------------------------------------------
# 1. PATHS
# ------------------------------------------------------------

root <- "/Users/rakshyasharma/YueSleep/sleep-duration-analysis"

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


master_file <- file.path(
  output_dir,
  "master_loci.tsv"
)

membership_file <- file.path(
  output_dir,
  "master_locus_membership.tsv"
)

summary_file <- file.path(
  output_dir,
  "master_locus_overlap_summary.tsv"
)


# ------------------------------------------------------------
# 2. CHECK FILES
# ------------------------------------------------------------

files <- c(
  SleepFactor = factor_file,
  Dashti = dashti_file,
  Austin = austin_file,
  Portas = portas_file
)


cat("\n")
cat("============================================================\n")
cat("CHECKING FUMA LOCUS FILES\n")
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
    "\nMissing FUMA file(s):\n",
    paste(
      missing,
      collapse = "\n"
    )
  )
}


cat("\nAll four FUMA files found.\n")


# ------------------------------------------------------------
# 3. READ ONE FUMA FILE
# ------------------------------------------------------------

read_fuma <- function(
  file,
  study
) {

  x <- fread(file)


  required <- c(
    "GenomicLocus",
    "rsID",
    "chr",
    "pos",
    "p",
    "start",
    "end"
  )


  missing_cols <- setdiff(
    required,
    names(x)
  )


  if (length(missing_cols) > 0) {

    stop(
      study,
      " FUMA file is missing: ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }


  x <- x[
    ,
    .(
      study = study,

      study_locus =
        as.integer(GenomicLocus),

      lead_snp =
        rsID,

      chr =
        as.integer(chr),

      lead_position =
        as.integer(pos),

      lead_p =
        as.numeric(p),

      start =
        as.integer(start),

      end =
        as.integer(end)
    )
  ]


  # Basic coordinate QC

  x <- x[
    !is.na(chr) &
    !is.na(start) &
    !is.na(end) &
    start <= end
  ]


  return(x)
}


# ------------------------------------------------------------
# 4. READ ALL FOUR STUDIES
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("READING FUMA LOCI\n")
cat("============================================================\n\n")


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


cat("SleepFactor loci:", nrow(factor), "\n")
cat("Dashti loci:     ", nrow(dashti), "\n")
cat("Austin loci:     ", nrow(austin), "\n")
cat("Portas loci:     ", nrow(portas), "\n")


# ------------------------------------------------------------
# 5. COMBINE RAW LOCI
# ------------------------------------------------------------

all_loci <- rbindlist(
  list(
    factor,
    dashti,
    austin,
    portas
  ),
  use.names = TRUE
)


cat(
  "\nRaw locus records:",
  nrow(all_loci),
  "\n"
)


# Unique ID for each original study locus

all_loci[
  ,
  source_locus_id :=
    paste0(
      study,
      "_L",
      study_locus
    )
]


# ------------------------------------------------------------
# 6. SORT BY CHROMOSOME / START
# ------------------------------------------------------------

setorder(
  all_loci,
  chr,
  start,
  end
)


# ------------------------------------------------------------
# 7. COLLAPSE STRICTLY OVERLAPPING INTERVALS
#
# IMPORTANT:
#
# These are connected components of interval overlap.
#
# Example:
#
# A overlaps B
# B overlaps C
#
# Then A/B/C belong to the same master region even if
# A and C do not directly overlap.
#
# Nearby but non-overlapping intervals remain separate.
# ------------------------------------------------------------

all_loci[
  ,
  master_numeric := NA_integer_
]


master_counter <- 0L


for (chromosome in sort(unique(all_loci$chr))) {

  idx <- which(
    all_loci$chr == chromosome
  )


  chr_data <- all_loci[idx]


  setorder(
    chr_data,
    start,
    end
  )


  current_master <- NA_integer_

  current_end <- NA_integer_


  for (j in seq_len(nrow(chr_data))) {

    this_start <- chr_data$start[j]

    this_end <- chr_data$end[j]


    # Start a new master locus if:
    #   first locus on chromosome
    #   OR this interval does not overlap current component

    if (
      is.na(current_end) ||
      this_start > current_end
    ) {

      master_counter <- master_counter + 1L

      current_master <- master_counter

      current_end <- this_end

    } else {

      # Overlapping component:
      # extend its right boundary if necessary

      current_end <- max(
        current_end,
        this_end
      )
    }


    chr_data$master_numeric[j] <-
      current_master
  }


  all_loci[
    idx,
    master_numeric :=
      chr_data$master_numeric
  ]
}


# ------------------------------------------------------------
# 8. MASTER LOCUS IDS
# ------------------------------------------------------------

all_loci[
  ,
  master_locus :=
    sprintf(
      "M%03d",
      master_numeric
    )
]


# ------------------------------------------------------------
# 9. CREATE MASTER REGION TABLE
# ------------------------------------------------------------

master <- all_loci[
  ,
  .(

    chr =
      unique(chr),

    master_start =
      min(start),

    master_end =
      max(end),

    n_source_loci =
      .N,

    n_studies =
      uniqueN(study),

    studies =
      paste(
        sort(
          unique(study)
        ),
        collapse = ";"
      ),

    source_loci =
      paste(
        source_locus_id,
        collapse = ";"
      )
  ),

  by = .(
    master_numeric,
    master_locus
  )
]


setorder(
  master,
  chr,
  master_start
)


# ------------------------------------------------------------
# 10. STUDY MEMBERSHIP FLAGS
# ------------------------------------------------------------

membership <- dcast(
  unique(
    all_loci[
      ,
      .(
        master_locus,
        study,
        present = 1L
      )
    ]
  ),

  master_locus ~ study,

  value.var = "present",

  fill = 0L
)


# Ensure all expected columns exist

for (
  nm in c(
    "SleepFactor",
    "Dashti",
    "Austin",
    "Portas"
  )
) {

  if (!nm %in% names(membership)) {

    membership[
      ,
      (nm) := 0L
    ]
  }
}


# ------------------------------------------------------------
# 11. MERGE MEMBERSHIP INTO MASTER TABLE
# ------------------------------------------------------------

master <- merge(
  master,
  membership,
  by = "master_locus",
  all.x = TRUE
)


setorder(
  master,
  chr,
  master_start
)


# ------------------------------------------------------------
# 12. MEMBERSHIP PATTERN
# ------------------------------------------------------------

master[
  ,
  membership_pattern :=
    paste0(
      "F", SleepFactor,
      "_D", Dashti,
      "_A", Austin,
      "_P", Portas
    )
]


master[
  ,
  membership_label :=
    apply(
      .SD,
      1,
      function(z) {

        studies <- names(z)[
          as.integer(z) == 1L
        ]

        paste(
          studies,
          collapse = " + "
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


# ------------------------------------------------------------
# 13. BIDIRECTIONAL RECOVERY FLAGS
# ------------------------------------------------------------

master[
  ,
  factor_only :=
    SleepFactor == 1 &
    Dashti == 0 &
    Austin == 0 &
    Portas == 0
]


master[
  ,
  dashti_recovered_by_factor :=
    Dashti == 1 &
    SleepFactor == 1
]


master[
  ,
  dashti_not_recovered :=
    Dashti == 1 &
    SleepFactor == 0
]


master[
  ,
  austin_recovered_by_factor :=
    Austin == 1 &
    SleepFactor == 1
]


master[
  ,
  portas_recovered_by_factor :=
    Portas == 1 &
    SleepFactor == 1
]


# ------------------------------------------------------------
# 14. OVERLAP SUMMARY
# ------------------------------------------------------------

overlap_summary <- master[
  ,
  .N,
  by = .(
    SleepFactor,
    Dashti,
    Austin,
    Portas,
    membership_label
  )
]


setorder(
  overlap_summary,
  -N
)


# ------------------------------------------------------------
# 15. RECOVERY COUNTS
# ------------------------------------------------------------

factor_total <- nrow(
  master[
    SleepFactor == 1
  ]
)


dashti_total <- nrow(
  master[
    Dashti == 1
  ]
)


austin_total <- nrow(
  master[
    Austin == 1
  ]
)


portas_total <- nrow(
  master[
    Portas == 1
  ]
)


dashti_recovered <- nrow(
  master[
    Dashti == 1 &
    SleepFactor == 1
  ]
)


dashti_unrecovered <- nrow(
  master[
    Dashti == 1 &
    SleepFactor == 0
  ]
)


austin_recovered <- nrow(
  master[
    Austin == 1 &
    SleepFactor == 1
  ]
)


portas_recovered <- nrow(
  master[
    Portas == 1 &
    SleepFactor == 1
  ]
)


factor_strict_only <- nrow(
  master[
    SleepFactor == 1 &
    Dashti == 0 &
    Austin == 0 &
    Portas == 0
  ]
)


# ------------------------------------------------------------
# 16. SAVE SOURCE-LOCUS MEMBERSHIP TABLE
# ------------------------------------------------------------

membership_detail <- all_loci[
  ,
  .(
    master_locus,
    study,
    study_locus,
    source_locus_id,
    lead_snp,
    chr,
    lead_position,
    lead_p,
    start,
    end
  )
]


setorder(
  membership_detail,
  chr,
  start,
  study
)


# ------------------------------------------------------------
# 17. WRITE OUTPUTS
# ------------------------------------------------------------

fwrite(
  master,
  master_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


fwrite(
  membership_detail,
  membership_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


fwrite(
  overlap_summary,
  summary_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# ------------------------------------------------------------
# 18. PRINT RESULTS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("MASTER LOCUS TABLE COMPLETE\n")
cat("============================================================\n\n")


cat(
  "Raw FUMA locus records: ",
  nrow(all_loci),
  "\n",
  sep = ""
)


cat(
  "Distinct strict-overlap master regions: ",
  nrow(master),
  "\n\n",
  sep = ""
)


cat("Study totals in master table:\n\n")

cat(
  "SleepFactor : ",
  factor_total,
  "\n",
  sep = ""
)

cat(
  "Dashti      : ",
  dashti_total,
  "\n",
  sep = ""
)

cat(
  "Austin      : ",
  austin_total,
  "\n",
  sep = ""
)

cat(
  "Portas      : ",
  portas_total,
  "\n",
  sep = ""
)


# ------------------------------------------------------------
# 19. DASHTI RECOVERY
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("DASHTI -> SLEEPFACTOR RECOVERY\n")
cat("============================================================\n\n")


cat(
  "Dashti loci represented: ",
  dashti_total,
  "\n",
  sep = ""
)


cat(
  "Recovered by SleepFactor: ",
  dashti_recovered,
  "\n",
  sep = ""
)


cat(
  "Not recovered by SleepFactor: ",
  dashti_unrecovered,
  "\n",
  sep = ""
)


if (dashti_total > 0) {

  cat(
    "Recovery rate: ",
    round(
      100 *
      dashti_recovered /
      dashti_total,
      1
    ),
    "%\n",
    sep = ""
  )
}


# ------------------------------------------------------------
# 20. OTHER RECOVERY
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("OTHER INPUT-GWAS RECOVERY\n")
cat("============================================================\n\n")


cat(
  "Austin loci recovered by Factor: ",
  austin_recovered,
  " / ",
  austin_total,
  "\n",
  sep = ""
)


cat(
  "Portas loci recovered by Factor: ",
  portas_recovered,
  " / ",
  portas_total,
  "\n",
  sep = ""
)


cat(
  "Strict Factor-only master regions: ",
  factor_strict_only,
  "\n",
  sep = ""
)


# ------------------------------------------------------------
# 21. INTERSECTION TABLE
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("STRICT FUMA INTERSECTION COUNTS\n")
cat("============================================================\n\n")


print(
  overlap_summary
)


# ------------------------------------------------------------
# 22. OUTPUT PATHS
# ------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("OUTPUT FILES\n")
cat("============================================================\n\n")


cat(
  "Master loci:\n",
  master_file,
  "\n\n"
)


cat(
  "Source-locus membership:\n",
  membership_file,
  "\n\n"
)


cat(
  "Overlap summary:\n",
  summary_file,
  "\n\n"
)


cat(
  "IMPORTANT:\n",
  "These are STRICT FUMA interval-overlap results.\n",
  "Nearby non-overlapping loci have NOT been merged based on distance or LD.\n",
  sep = ""
)


cat("\nDone.\n")