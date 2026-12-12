import csv
import gzip
import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from hpc.prepare_gctb_sumstats import convert


class PrepareGctbSumstatsTests(unittest.TestCase):
    ldm_info_header = (
        "Chrom ID GenPos PhysPos A1 A2 A2Freq Index WindStart WindEnd "
        "WindSize WindWidth N SamplVar LDsum"
    )

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def write_gzip(self, relative_path: str, content: str) -> Path:
        path = self.root / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(content)
        return path

    def write_ldm_info(self, *variants: tuple[str, str, str, str]) -> Path:
        path = self.root / "reference.ldm.sparse.info"
        rows = [self.ldm_info_header]
        for snp, allele1, allele2, a2_frequency in variants:
            rows.append(
                f"1 {snp} 0 10 {allele1} {allele2} {a2_frequency} "
                "0 0 0 1 1 50000 0 0"
            )
        path.write_text("\n".join(rows) + "\n", encoding="utf-8")
        return path

    def read_output(self, path: Path) -> list[dict[str, str]]:
        with path.open(encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_factor_uses_frequency_aligned_to_effect_allele(self):
        self.write_gzip(
            "SleepFactor_LocusBlend.b37.tsv.gz",
            "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\n"
            "rs-effect-is-a\t1\t10\tA\tG\t0.2\t0.1\t0.05\n"
            "rs-effect-is-g\t1\t20\tG\tA\t-0.1\t0.05\t0.1\n",
        )
        ldm_info = self.write_ldm_info(
            ("rs-effect-is-a", "A", "G", "0.2"),
            ("rs-effect-is-g", "A", "G", "0.2"),
        )
        output = self.root / "results/sleepfactor.ma"

        convert("sleepfactor", self.root, output, ldm_info)

        rows = self.read_output(output)
        self.assertEqual([row["freq"] for row in rows], ["0.8", "0.2"])
        self.assertEqual(
            list(rows[0]), ["SNP", "A1", "A2", "freq", "b", "se", "p", "N"]
        )
        self.assertEqual([row["N"] for row in rows], ["460003", "460003"])

    def test_dashti_skips_metadata_and_uses_per_variant_sample_size(self):
        self.write_gzip(
            "Dashti2019slepdur.chrall.CPRA_b37.tsv.gz",
            "##reference=GRCh37\n"
            "ID\tCHROM\tPOS\tREF\tALT\tAF\tTRAIT\tBETA\tSE\tZ\tP\tN\tDBSNP_ID\n"
            "1:10:A:G\t1\t10\tA\tG\t0.3\tSleep_Duration\t0.2\t0.1\t2\t0.05\t12345\trs-dashti\n",
        )
        ldm_info = self.write_ldm_info(("rs-dashti", "A", "G", "0.4"))
        output = self.root / "results/dashti.ma"

        convert("dashti", self.root, output, ldm_info)

        row = self.read_output(output)[0]
        self.assertEqual(row["SNP"], "rs-dashti")
        self.assertEqual(row["A1"], "G")
        self.assertEqual(row["freq"], "0.4")
        self.assertEqual(row["b"], "0.2")
        self.assertEqual(row["N"], "12345")

    def test_fuma_format_uses_configured_n_when_study_n_is_missing(self):
        self.write_gzip(
            "AustinZimmerman2023_ShortSleep.b37.chrall.tsv.gz",
            "SNP\tCHR\tPOS\tREF\tALT\tAF\tES\tSE\tLP\tSS\tID\n"
            "1:10:A:G\t1\t10\tA\tG\t0.3\t0.2\t0.1\t2\tNA\trs-austin\n",
        )
        ldm_info = self.write_ldm_info(("rs-austin", "A", "G", "0.4"))
        output = self.root / "results/austin_short.ma"

        convert("austin_short", self.root, output, ldm_info)

        row = self.read_output(output)[0]
        self.assertEqual(row["SNP"], "rs-austin")
        self.assertAlmostEqual(float(row["p"]), 0.01)
        self.assertEqual(row["freq"], "0.4")
        self.assertEqual(row["N"], "539349")

    def test_converter_filters_absent_variants_and_allele_mismatches(self):
        self.write_gzip(
            "SleepFactor_LocusBlend.b37.tsv.gz",
            "SNP\tA1\tA2\tBETA\tSE\tP\n"
            "rs-match\tG\tA\t0.2\t0.1\t0.05\n"
            "rs-absent\tA\tG\t0.1\t0.1\t0.2\n"
            "rs-mismatch\tC\tT\t0.1\t0.1\t0.2\n",
        )
        ldm_info = self.write_ldm_info(
            ("rs-match", "A", "G", "0.25"),
            ("rs-mismatch", "A", "G", "0.25"),
        )
        output = self.root / "results/sleepfactor.ma"
        log = io.StringIO()

        with redirect_stdout(log):
            convert("sleepfactor", self.root, output, ldm_info)

        rows = self.read_output(output)
        self.assertEqual([row["SNP"] for row in rows], ["rs-match"])
        self.assertEqual(rows[0]["freq"], "0.25")
        self.assertIn("absent from LD reference: 1", log.getvalue())
        self.assertIn("allele mismatches: 1", log.getvalue())


if __name__ == "__main__":
    unittest.main()
