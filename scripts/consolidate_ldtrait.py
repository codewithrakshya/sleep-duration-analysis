#!/usr/bin/env python3

import argparse
import csv
import re
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter


# ------------------------------------------------------------
# SETTINGS
# ------------------------------------------------------------

R2_THRESHOLD = Decimal("0.8")
P_THRESHOLD = Decimal("5e-8")

REQUIRED_COLUMNS = [
    "Query",
    "GWAS Trait",
    "PMID",
    "RS Number",
    "R2",
    "P-value",
]


def parse_decimal(value):
    """Preserve very small P-values without floating-point underflow."""
    text = str(value).strip().replace("−", "-")

    if text.lower() in {"", "na", "nan", "nr", "-", "none"}:
        return None

    try:
        result = Decimal(text)
        return result if result.is_finite() else None
    except InvalidOperation:
        return None


def classify_trait(trait):
    """
    Conservative keyword classification.
    These labels require manual review before publication.
    """
    text = str(trait).lower()

    sleep_terms = (
        "sleep", "insomnia", "chronotype", "morningness",
        "morning person", "daytime nap", "napping",
        "snoring", "restless legs", "somnolence",
    )

    is_sleep = any(term in text for term in sleep_terms)

    mixed = any(
        term in text
        for term in ("pleiotrop", "mtag", "multi-trait", "multitrait")
    )

    # For example, "chronotype and breast cancer" is not a simple
    # single-phenotype sleep association.
    if is_sleep and (
        mixed
        or " and " in text
        or " or " in text
    ):
        return "Mixed / multi-trait sleep-related"

    if (
        "sleep duration" in text
        or "short sleep" in text
        or "long sleep" in text
    ):
        return "Sleep duration / short / long sleep"

    if is_sleep:
        return "Other sleep phenotype"

    return "Other trait"


def join_unique(values):
    return "; ".join(sorted({
        str(value).strip()
        for value in values
        if str(value).strip()
    }))


def add_sheet(wb, name, rows, columns):
    ws = wb.create_sheet(name)
    ws.append(columns)

    for row in rows:
        # Keep source values as text, including P-values and PMIDs.
        ws.append([row.get(column, "") for column in columns])

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions

    for cell in ws[1]:
        cell.font = Font(bold=True)

    for column_index, column_name in enumerate(columns, start=1):
        width = min(
            55,
            max(
                12,
                len(column_name) + 2,
                max(
                    (
                        len(str(row.get(column_name, ""))) + 2
                        for row in rows[:200]
                    ),
                    default=0,
                ),
            ),
        )
        ws.column_dimensions[
            get_column_letter(column_index)
        ].width = width

    # Avoid accidental Excel formula interpretation in source text.
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            if isinstance(cell.value, str):
                cell.data_type = "s"

    return ws


def main():
    parser = argparse.ArgumentParser(
        description="Consolidate ten LDtrait batch exports."
    )

    parser.add_argument(
        "--input-dir",
        default=".",
        help="Directory containing the ten batch export TXT files.",
    )

    parser.add_argument(
        "--query-list",
        default="SleepFactor_93_LDtrait.txt",
        help="Original headerless list of 93 submitted rsIDs.",
    )

    parser.add_argument(
        "--output",
        default="SleepFactor_LDtrait_Consolidated.xlsx",
    )

    args = parser.parse_args()

    input_dir = Path(args.input_dir).expanduser().resolve()
    query_file = Path(args.query_list).expanduser().resolve()
    output_file = Path(args.output).expanduser().resolve()

    if not query_file.is_file():
        raise SystemExit(
            f"Original query list not found:\n{query_file}"
        )

    queries = [
        line.strip()
        for line in query_file.read_text().splitlines()
        if line.strip()
    ]

    if len(queries) != 93:
        raise SystemExit(
            f"Expected 93 query SNPs; found {len(queries)}."
        )

    if len(set(queries)) != len(queries):
        raise SystemExit("The original query list contains duplicates.")

    if any(not re.fullmatch(r"rs\d+", snp) for snp in queries):
        raise SystemExit(
            "The query list must contain one rsID per line, without a header."
        )

    # Match the uploaded export naming convention.
    files = sorted(
        input_dir.glob("batch_*trait_variants_annotated*.txt")
    )

    if not files:
        raise SystemExit(
            "No batch exports found. Expected filenames such as:\n"
            "batch_01_trait_variants_annotated....txt"
        )

    batch_files = {}

    for path in files:
        match = re.match(r"batch_(\d+)", path.name, flags=re.I)

        if not match:
            continue

        batch_number = int(match.group(1))

        if batch_number in batch_files:
            raise SystemExit(
                f"More than one export found for batch {batch_number}.\n"
                "Move older duplicate exports out of the input folder."
            )

        batch_files[batch_number] = path

    if set(batch_files) != set(range(1, 11)):
        raise SystemExit(
            "Expected batches 01–10 exactly once.\n"
            f"Found: {sorted(batch_files)}"
        )

    raw_rows = []
    source_columns = None
    batch_qc = []

    for batch_number, path in sorted(batch_files.items()):
        with path.open(
            "r", encoding="utf-8-sig", newline=""
        ) as handle:

            reader = csv.DictReader(handle, delimiter="\t")

            if not reader.fieldnames:
                raise SystemExit(f"No header found in {path.name}")

            reader.fieldnames = [
                column.strip() for column in reader.fieldnames
            ]

            missing = set(REQUIRED_COLUMNS) - set(reader.fieldnames)

            if missing:
                raise SystemExit(
                    f"{path.name} is missing columns: {sorted(missing)}"
                )

            if source_columns is None:
                source_columns = list(reader.fieldnames)
            elif set(reader.fieldnames) != set(source_columns):
                raise SystemExit(
                    f"Inconsistent source columns in {path.name}"
                )

            rows = []

            for line_number, row in enumerate(reader, start=2):
                if None in row:
                    raise SystemExit(
                        f"Malformed row in {path.name}, line {line_number}"
                    )

                cleaned = {
                    column: (row.get(column) or "").strip()
                    for column in source_columns
                }

                if not any(cleaned.values()):
                    continue

                cleaned["Source batch"] = batch_number
                cleaned["Source file"] = path.name
                rows.append(cleaned)

        raw_rows.extend(rows)

        batch_qc.append({
            "Batch": batch_number,
            "File": path.name,
            "Returned rows": len(rows),
            "Queries with returned rows": len({
                row["Query"] for row in rows
            }),
            "Coverage note": (
                "Returned rows do not verify completion for queries "
                "with no exported association."
            ),
        })

    unexpected = sorted(
        {row["Query"] for row in raw_rows} - set(queries)
    )

    if unexpected:
        raise SystemExit(
            "Exports contain queries absent from the original list:\n"
            + "\n".join(unexpected)
        )

    # --------------------------------------------------------
    # REMOVE ONLY EXACT DUPLICATE SOURCE RECORDS
    # Keep all contributing batch/file provenance.
    # --------------------------------------------------------

    grouped = {}

    for row in raw_rows:
        key = tuple(row[column] for column in source_columns)

        if key not in grouped:
            grouped[key] = {
                "record": {
                    column: row[column]
                    for column in source_columns
                },
                "batches": set(),
                "files": set(),
                "copies": 0,
            }

        entry = grouped[key]
        entry["batches"].add(row["Source batch"])
        entry["files"].add(row["Source file"])
        entry["copies"] += 1

    unique_rows = []
    primary_rows = []
    invalid_rows = []

    for entry in grouped.values():
        row = entry["record"].copy()

        row["Source batches"] = "; ".join(
            str(batch) for batch in sorted(entry["batches"])
        )
        row["Source files"] = join_unique(entry["files"])
        row["Source record copies"] = entry["copies"]

        row["Match type"] = (
            "Exact query SNP"
            if row["Query"] == row["RS Number"]
            else "LD proxy"
        )

        row["Trait category"] = classify_trait(row["GWAS Trait"])

        r2 = parse_decimal(row["R2"])
        p_value = parse_decimal(row["P-value"])

        valid_r2 = r2 is not None and Decimal("0") <= r2 <= Decimal("1")
        valid_p = (
            p_value is not None
            and Decimal("0") < p_value <= Decimal("1")
        )

        row["Primary filter passed"] = bool(
            valid_r2
            and valid_p
            and r2 >= R2_THRESHOLD
            and p_value < P_THRESHOLD
        )

        issues = []

        if not valid_r2:
            issues.append("Missing or invalid R2")

        if not valid_p:
            issues.append(
                "Missing, non-positive, or invalid P; review source"
            )

        row["QC issue"] = "; ".join(issues)

        unique_rows.append(row)

        if row["Primary filter passed"]:
            primary_rows.append(row)

        if issues:
            invalid_rows.append(row)

    sleep_rows = [
        row for row in primary_rows
        if row["Trait category"] != "Other trait"
    ]

    # --------------------------------------------------------
    # ONE SUMMARY ROW FOR EVERY SUBMITTED QUERY
    # --------------------------------------------------------

    all_by_query = defaultdict(list)
    primary_by_query = defaultdict(list)

    for row in unique_rows:
        all_by_query[row["Query"]].append(row)

    for row in primary_rows:
        primary_by_query[row["Query"]].append(row)

    summary_rows = []

    for snp in queries:
        returned = all_by_query[snp]
        hits = primary_by_query[snp]

        duration = [
            row for row in hits
            if row["Trait category"]
            == "Sleep duration / short / long sleep"
        ]

        other_sleep = [
            row for row in hits
            if row["Trait category"] == "Other sleep phenotype"
        ]

        mixed_sleep = [
            row for row in hits
            if row["Trait category"]
            == "Mixed / multi-trait sleep-related"
        ]

        if not returned:
            status = "No returned record; query status to verify"
        elif not hits:
            status = "Returned records; none pass primary filters"
        else:
            status = "Primary-filter associations returned"

        summary_rows.append({
            "Query SNP": snp,
            "Status": status,
            "Unique returned records": len(returned),
            "Primary-filter records": len(hits),
            "Distinct primary traits": len({
                row["GWAS Trait"] for row in hits
            }),
            "Distinct primary PMIDs": len({
                row["PMID"] for row in hits
                if row["PMID"] not in {"", "NA", "NR"}
            }),
            "Exact-SNP primary records": sum(
                row["Match type"] == "Exact query SNP"
                for row in hits
            ),
            "Proxy primary records": sum(
                row["Match type"] == "LD proxy"
                for row in hits
            ),
            "Prior duration-related hit": bool(duration),
            "Other sleep phenotype hit": bool(other_sleep),
            "Mixed sleep-related hit": bool(mixed_sleep),
            "Duration-related traits": join_unique(
                row["GWAS Trait"] for row in duration
            ),
            "Duration-related PMIDs": join_unique(
                row["PMID"] for row in duration
            ),
            "Other sleep traits": join_unique(
                row["GWAS Trait"] for row in other_sleep
            ),
            "Mixed sleep-related traits": join_unique(
                row["GWAS Trait"] for row in mixed_sleep
            ),
            "Interpretation": (
                "Catalog lookup only; not independent replication, "
                "causality, or colocalization."
            ),
        })

    # Collapse proxies within query + exact trait label + PMID.
    # Counts describe catalog records, not independent signals.
    trait_study_groups = defaultdict(list)

    for row in primary_rows:
        trait_study_groups[
            (row["Query"], row["GWAS Trait"], row["PMID"])
        ].append(row)

    trait_study_rows = []

    for (query, trait, pmid), rows in sorted(
        trait_study_groups.items()
    ):
        best = min(
            rows,
            key=lambda row: parse_decimal(row["P-value"]),
        )

        trait_study_rows.append({
            "Query SNP": query,
            "GWAS Trait": trait,
            "PMID": pmid,
            "Trait category": best["Trait category"],
            "Catalog record count": len(rows),
            "Distinct associated variants": len({
                row["RS Number"] for row in rows
            }),
            "Exact query SNP represented": any(
                row["Match type"] == "Exact query SNP"
                for row in rows
            ),
            "Minimum reported P": best["P-value"],
            "Variant at minimum P": best["RS Number"],
            "R2 at minimum P": best["R2"],
        })

    # --------------------------------------------------------
    # WORKBOOK
    # --------------------------------------------------------

    methods = [
        ("Purpose", "Consolidate ten LDtrait exports for 93 query SNPs."),
        ("Genome build", "GRCh37; user-reported query setting."),
        (
            "Population",
            "CEU, TSI, FIN, GBR, IBS; user-reported query setting. "
            "Not independently recoverable from these export columns.",
        ),
        ("Window", "±500,000 bp; user-reported query setting."),
        ("Primary LD filter", "R2 >= 0.8."),
        ("Primary association filter", "Published P < 5e-8."),
        (
            "Catalog date",
            "2026-11-19; user-reported displayed update date.",
        ),
        (
            "P-value handling",
            "Source strings preserved; Decimal used for filtering "
            "to avoid underflow for very small P-values.",
        ),
        (
            "Duplicates",
            "Only exact duplicate source records collapsed. "
            "Batch/file provenance retained.",
        ),
        (
            "Exact versus proxy",
            "Exact match requires Query == RS Number. "
            "R2 = 1 alone does not establish exact identity.",
        ),
        (
            "Trait classification",
            "Keyword-based screening; manually review sleep and "
            "mixed/multi-trait labels before publication.",
        ),
        (
            "Missing query records",
            "No exported row is not proof of no association, "
            "successful query completion, or novelty.",
        ),
        (
            "Interpretation",
            "Published catalog associations may involve overlapping "
            "samples or contributing GWAS. They are not automatically "
            "independent replication.",
        ),
        (
            "Proxy interpretation",
            "High LD does not establish a shared causal variant "
            "or colocalization.",
        ),
        (
            "Novelty",
            "No novelty classification assigned. Candidate subset "
            "requires a verified SNP-to-candidate-locus mapping.",
        ),
        (
            "Effect direction",
            "Not harmonized. Do not infer concordance from the "
            "exported effect fields.",
        ),
    ]

    qc_rows = [
        {"Metric": "Input batch files", "Value": len(batch_files)},
        {"Metric": "Submitted query SNPs", "Value": len(queries)},
        {"Metric": "Raw returned records", "Value": len(raw_rows)},
        {"Metric": "Unique returned records", "Value": len(unique_rows)},
        {
            "Metric": "Exact duplicate records collapsed",
            "Value": len(raw_rows) - len(unique_rows),
        },
        {
            "Metric": "Queries with any returned record",
            "Value": len(all_by_query),
        },
        {
            "Metric": "Queries without returned records",
            "Value": sum(not all_by_query[snp] for snp in queries),
        },
        {
            "Metric": "Primary-filter records",
            "Value": len(primary_rows),
        },
        {
            "Metric": "Queries with primary-filter records",
            "Value": len(primary_by_query),
        },
        {
            "Metric": "Sleep-related primary records",
            "Value": len(sleep_rows),
        },
        {
            "Metric": "Records requiring numeric QC review",
            "Value": len(invalid_rows),
        },
    ]

    wb = Workbook()
    wb.remove(wb.active)

    add_sheet(
        wb, "README",
        [{"Item": item, "Detail": detail} for item, detail in methods],
        ["Item", "Detail"],
    )

    add_sheet(wb, "QC Summary", qc_rows, ["Metric", "Value"])

    add_sheet(
        wb, "Batch QC", batch_qc,
        ["Batch", "File", "Returned rows",
         "Queries with returned rows", "Coverage note"],
    )

    add_sheet(
        wb, "93 SNP Summary", summary_rows,
        list(summary_rows[0]),
    )

    raw_columns = source_columns + ["Source batch", "Source file"]

    derived_columns = [
        "Source batches", "Source files", "Source record copies",
        "Match type", "Trait category", "Primary filter passed",
        "QC issue",
    ]

    result_columns = source_columns + derived_columns

    add_sheet(wb, "Raw All Batches", raw_rows, raw_columns)
    add_sheet(wb, "Unique Records", unique_rows, result_columns)
    add_sheet(wb, "Primary Associations", primary_rows, result_columns)
    add_sheet(wb, "Sleep Related", sleep_rows, result_columns)

    add_sheet(
        wb, "Trait Study Summary", trait_study_rows,
        [
            "Query SNP", "GWAS Trait", "PMID", "Trait category",
            "Catalog record count", "Distinct associated variants",
            "Exact query SNP represented", "Minimum reported P",
            "Variant at minimum P", "R2 at minimum P",
        ],
    )

    add_sheet(
        wb, "No Returned Records",
        [
            row for row in summary_rows
            if row["Unique returned records"] == 0
        ],
        list(summary_rows[0]),
    )

    add_sheet(
        wb, "Numeric QC Review", invalid_rows, result_columns
    )

    wb["README"].column_dimensions["B"].width = 100

    for row in wb["README"].iter_rows(min_row=2):
        row[1].alignment = Alignment(wrap_text=True, vertical="top")

    output_file.parent.mkdir(parents=True, exist_ok=True)
    wb.save(output_file)

    print("\nLDtrait consolidation complete")
    print("=" * 50)

    for row in qc_rows:
        print(f"{row['Metric']}: {row['Value']}")

    print("\nWorkbook:")
    print(output_file)

    print(
        "\nStart with '93 SNP Summary', then inspect "
        "'Sleep Related' and the corresponding PMIDs."
    )


if __name__ == "__main__":
    main()
