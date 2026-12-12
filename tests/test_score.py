"""Contract tests for the standalone scorer and its two input controls."""
from contextlib import redirect_stdout
import csv
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest

from teboundaudit import score


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class ScoreTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.config = self.base/"defaults.toml"
        self.config.write_text("""
[benchmark]
kind = "SYNTHETIC_BENCHMARK"
seed = 20261212
bootstrap_replicates = 50
ci_level = 0.95
events_per_scenario = 10
baseline_cds_threshold = 0.10
[overlap]
pure_cds_fraction = 0.8
min_local_cds_bp = 30
min_local_cds_fraction = 0.2
terminal_extension_bp = 60
""", encoding="utf-8")
        self.truth = self.base/"truth.tsv"
        self.pred = self.base/"audit.tsv"
        self.out = self.base/"score"
        rows = ["event_id\tscenario\ttemplate_id\texpected_label\texpected_reason_code\tgene_ids\tseqid"]
        self.predictions = ["event_id\tseqid\tgene_ids\tlabel\treason_code"]
        for s, label in score.TRUTH.items():
            genes = json.dumps(["a", "b"] if s in {"03", "08"} else ["a"])
            reason = score.REASONS.get(s, ".")
            template = "06" if s == "09" else s
            rows.append(f"e{s}\t{s}\tt{template}\t{label}\t{reason}\t{genes}\tc{s}")
            self.predictions.append(f"e{s}\tc{s}\t{genes}\t{label}\t{reason}")
        self.truth.write_text("\n".join(rows)+"\n", encoding="utf-8")

    def evaluate(self, flags=()):
        self.pred.write_text("\n".join(self.predictions)+"\n", encoding="utf-8")
        argv = ["--config", self.config, "--truth", self.truth, "--predictions", self.pred,
                "--out", self.out, *flags]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(score.main(list(map(str, argv))), 0)
        return {(r["metric"], r["group"]): r for r in read(self.out/"metrics.tsv")}

    def test_perfect_and_uncertainty(self):
        metrics = self.evaluate()
        self.assertEqual(len(read(self.out/"confusion_matrix.tsv")), 7)
        self.assertEqual(metrics["abstention", "all"]["numerator"], "4")
        self.assertEqual(metrics["unexpected_abstention", "all"]["denominator"], "8")
        self.assertEqual(metrics["paired_all_correct", "all"]["numerator"], "1")
        self.assertGreater(float(metrics["false_purge", "all"]["ci_high"]), 0)
        self.assertEqual(score.wilson(0, 0), ("NA", "NA"))
        self.assertAlmostEqual(score.wilson(0, 10)[1], 0.2775328, places=6)
        self.assertTrue(all(r["f1"] == "1.0" for r in read(self.out/"per_class.tsv")))
        self.assertTrue((self.out/"score.py").exists())
        with self.assertRaises(FileExistsError):
            self.evaluate()

    def test_redlines_are_results(self):
        for i, label in ((6, score.PURE), (8, score.SPLIT), (9, score.CLEAN),
                         (10, score.GENUINE), (12, score.SWALLOW)):
            self.predictions[i] = self.predictions[i].rsplit("\t", 2)[0] + f"\t{label}\t."
        metrics = self.evaluate()
        self.assertEqual(metrics["false_purge", "all"]["numerator"], "2")
        self.assertEqual(metrics["false_artifact", "all"]["numerator"], "1")
        self.assertEqual(metrics["tandem_paralog_false_split", "all"]["value"], "1.0")
        self.assertEqual(metrics["incorrect_clean", "09"]["numerator"], "1")
        self.assertEqual(metrics["forced_call", "10"]["numerator"], "1")
        self.assertEqual(metrics["reason_accuracy", "12"]["numerator"], "0")
        self.assertEqual(len(read(self.out/"redlines.tsv")), 4)

    def test_integrity_failure_preserves_errors(self):
        self.predictions[3] = self.predictions[3].replace('["a", "b"]', '["b", "a"]')
        self.predictions[-1] = self.predictions[-1].replace("e12", "extra")
        self.predictions.append(self.predictions[1])
        with self.assertRaises(ValueError):
            self.evaluate()
        self.assertEqual({r["error"] for r in read(self.out/"integrity_errors.tsv")},
                         {"duplicate_event", "missing_event", "extra_event", "cluster_mismatch"})
        self.assertFalse((self.out/"metrics.tsv").exists())
        self.assertTrue((self.out/"SHA256SUMS.txt").exists())

    def test_baselines_and_binary_scoring(self):
        script = Path(__file__).resolve().parents[1]/"benchmarks/tier1/baselines.py"
        spec = importlib.util.spec_from_file_location("baselines", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        path = self.base/"features.tsv"
        rows = ["\t".join(module.FIELDS)]
        for i, row in enumerate(self.predictions[1:], 1):
            prefix = row.rsplit("\t", 2)[0]
            if i in (3, 8):
                extra = "[0.8,0.1]\t[50]\t[1]\ttrue\t0"
            elif i == 4:
                extra = "[0.09]\t[29,40]\t[0.5,0.1]\tfalse\t0"
            elif i == 5:
                extra = "[0.8]\t[80]\t[0.8]\tfalse\t0"
            else:
                extra = "[0.10]\t[30]\t[0.2]\tfalse\t0"
            rows.append(prefix + "\t" + extra)
        path.write_text("\n".join(rows)+"\n", encoding="utf-8")
        folder = self.base/"baselines"
        module.main(["--config", str(self.config), "--features", str(path), "--out", str(folder)])
        naive = read(folder/"naive.tsv")
        self.assertEqual([naive[i]["label"] for i in (0, 2, 3, 4, 7)],
                         [score.SWALLOW, score.SPLIT, score.CLEAN, score.PURE, score.SPLIT])
        self.predictions = (folder/"overlap.tsv").read_text(encoding="utf-8").splitlines()
        metrics = self.evaluate(["--binary"])
        self.assertEqual(len(read(self.out/"confusion_matrix.tsv")), 2)
        self.assertEqual(metrics["false_purge", "all"]["numerator"], "2")
        self.assertEqual(metrics["abstention", "all"]["value"], "NA")
