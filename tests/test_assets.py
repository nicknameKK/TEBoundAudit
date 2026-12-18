"""Phase 2B inventory helpers use tiny, private fixtures."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch


SPEC = importlib.util.spec_from_file_location("assets", Path(__file__).resolve().parents[1]/"cluster/assets2b.py")
assets = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(assets)


class AssetsTests(unittest.TestCase):
    def test_targets(self):
        self.assertEqual(assets.classify("Chiifu", Path("/ref/白菜/Chiifu_v41.fa.mod.EDTA.TEanno.gff3")),
                         "TE_candidate")
        self.assertEqual(assets.classify("TAIR10", Path("/ref/At/TAIR10_transposable_elements.gff.gz")),
                         "TE_candidate")
        self.assertIsNone(assets.classify("TAIR10", Path("/ref/At/TAIR10.63.gff3.gz")))
        self.assertIsNone(assets.classify("Chiifu", Path("/ref/At/TAIR10.EDTA.TEanno.gff3")))
        self.assertEqual(assets.classify(assets.RG, Path("/rnaseq_expression_LB/leaf.bam")), "BAM")
        self.assertEqual(assets.classify(assets.RG, Path("/RG_Leaf/SJ.out.tab")), "STAR_SJ")

    def test_partial_is_never_flnc(self):
        self.assertEqual(assets.accession("/reads/m54168_233151_035444.subreads.bam"), "SRR17023434")
        self.assertEqual(assets.accession("/reads/SRR17023435_prefix.fastq.gz"), "SRR17023435")
        self.assertEqual(assets.molecule_type("SRR17023434.flnc.prefix.fastq.gz"), "PARTIAL")
        self.assertEqual(assets.molecule_type("SRR17023434.subreads.bam"), "RAW_NOT_FLNC")
        self.assertEqual(assets.molecule_type("SRR17023435.FLNC.fasta.gz"), "FLNC_NAME_ONLY")
        self.assertEqual(assets.molecule_type("SRR17023435.FLNC.gff3"), "DERIVED_OR_METADATA")

    def test_exact_dictionary(self):
        refs = {assets.RG: {"chr1": 12, "chr2": 17}, "legacy": {"chr1": 12, "chr2": 16}}
        self.assertEqual(assets.match({"chr1": 12}, refs), "MISMATCH")
        self.assertEqual(assets.match({"chr1": 12, "chr2": 16}, refs), "legacy")
        self.assertEqual(assets.match({"chr2": 17, "chr1": 12}, refs), assets.RG)
        self.assertEqual(assets.match({}, refs), "NO_DICTIONARY")

    def test_star_origin_and_duplicate(self):
        with tempfile.TemporaryDirectory() as t, patch.object(assets, "HOME", Path(t)):
            root = Path(t)
            sj = root/"SJ.out.tab"
            sj.write_text("c1\t2\t6\t1\t1\t0\t5\t0\t10\n")
            copy = root/"sample.SJ.out.tab"
            copy.write_bytes(sj.read_bytes())
            (root/"Log.out").write_text(f"genomeDir {root}\nreadFilesIn /reads/RG.fq.gz\n")
            (root/"chrNameLength.txt").write_text("c1\t12\n")
            (root/"genomeParameters.txt").write_text("genomeFastaFiles /ref/LB.fa\n")
            audit = assets.Inventory()
            audit.refs[assets.RG] = {"c1": 12}
            row = audit.record(sj, assets.RG, "STAR_SJ")
            audit.transcript(sj, "STAR_SJ", row)
            self.assertEqual(audit.star[0][-1], "RG_DICTIONARY_CANDIDATE")
            self.assertEqual(audit.record(copy, assets.RG, "STAR_SJ")["duplicate_of"], sj)
            self.assertEqual(audit.star[0][7], "/ref/LB.fa")

    def test_star_index_path_with_spaces_and_relative_path(self):
        with tempfile.TemporaryDirectory() as t, patch.object(assets, "HOME", Path(t)):
            root = Path(t)
            folder = root / "STAR index"
            folder.mkdir()
            (folder / "chrNameLength.txt").write_text("c1\t12\n")
            log = root / "Log.out"
            for quote in ("'", '"'):
                with self.subTest(quote=quote):
                    log.write_text(f"STAR --genomeDir relative\n--genomeDir {quote}{folder}{quote} --runThreadN 1\n")
                    audit = assets.Inventory()
                    audit.refs[assets.RG] = {"c1": 12}
                    result = audit.star_info(root / "SJ.out.tab")
                    self.assertEqual(result[:3], (assets.RG, log, folder))
            log.write_text("genomeDir relative/index\n")
            result = assets.Inventory().star_info(root / "SJ.out.tab")
            self.assertEqual(result[0], "NO_STAR_LOG")

    def test_root_budget_does_not_consume_next_target(self):
        with tempfile.TemporaryDirectory() as t, patch.object(assets, "HOME", Path(t)):
            root = Path(t)
            for i in range(4):
                (root/f"Chiifu_v31.{i}.EDTA.gff3").write_text("test")
            scope = []
            opts = dict(assets.LIMITS, entries_per_target=1)
            assets.discover("TAIR10", [root], scope, [], opts)
            self.assertEqual(len(assets.discover("Chiifu", [root], scope, [], opts)), 1)
