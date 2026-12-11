import csv
import gzip
import tempfile
import unittest
from pathlib import Path

from hpc.prepare_gctb_sumstats import convert


class PrepareGctbSumstatsTests(unittest.TestCase):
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

    def read_output(self, path: Path) -> list[dict[str, str]]:
        with path.open(encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_factor_uses_frequency_aligned_to_effect_allele(self):
        self.write_gzip(
            "LocusBlend/SleepFactor_LocusBlend.b37.tsv.gz",
            "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\n"
            "rs-effect-is-a\t1\t10\tA\tG\t0.2\t0.1\t0.05\n"
            "rs-effect-is-g\t1\t20\tG\tA\t-0.1\t0.05\t0.1\n",
        )
        reference_freq = self.root / "reference.frq"
        reference_freq.write_text(
            "CHR SNP A1 A2 MAF NCHROBS\n"
            "1 rs-effect-is-a A G 0.2 100\n"
            "1 rs-effect-is-g A G 0.2 100\n",
            encoding="utf-8",
        )
        output = self.root / "results/sleepfactor.ma"

        convert("sleepfactor", self.root, output, reference_freq)

        rows = self.read_output(output)
        self.assertEqual([row["FREQ"] for row in rows], ["0.2", "0.8"])
        self.assertEqual([row["N"] for row in rows], ["460003", "460003"])

    def test_dashti_skips_metadata_and_uses_per_variant_sample_size(self):
        self.write_gzip(
            "Dashti2019slepdur.chrall.CPRA_b37.tsv.gz",
            "##reference=GRCh37\n"
            "ID\tCHROM\tPOS\tREF\tALT\tAF\tTRAIT\tBETA\tSE\tZ\tP\tN\tDBSNP_ID\n"
            "1:10:A:G\t1\t10\tA\tG\t0.3\tSleep_Duration\t0.2\t0.1\t2\t0.05\t12345\trs-dashti\n",
        )
        output = self.root / "results/dashti.ma"

        convert("dashti", self.root, output, None)

        row = self.read_output(output)[0]
        self.assertEqual(row["SNP"], "rs-dashti")
        self.assertEqual(row["A1"], "G")
        self.assertEqual(row["FREQ"], "0.3")
        self.assertEqual(row["N"], "12345")

    def test_fuma_format_uses_configured_n_when_study_n_is_missing(self):
        self.write_gzip(
            "AustinZimmerman2023_ShortSleep.b37.chrall.tsv.gz",
            "SNP\tCHR\tPOS\tREF\tALT\tAF\tES\tSE\tLP\tSS\tID\n"
            "1:10:A:G\t1\t10\tA\tG\t0.3\t0.2\t0.1\t2\tNA\trs-austin\n",
        )
        output = self.root / "results/austin_short.ma"

        convert("austin_short", self.root, output, None)

        row = self.read_output(output)[0]
        self.assertEqual(row["SNP"], "rs-austin")
        self.assertAlmostEqual(float(row["P"]), 0.01)
        self.assertEqual(row["N"], "539349")


if __name__ == "__main__":
    unittest.main()
