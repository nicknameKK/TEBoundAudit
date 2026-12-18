"""Regression tests for local GFF rejections and chromosome-scoped scans."""
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from teboundaudit.common import DATA, Stage, digest, event_id, fasta, load, readtsv, table
from teboundaudit.loci import OVERLAP_COLUMNS, REJECT_COLUMNS, models, overlap_rows, scan


def line(feature, data, start=1, end=90, phase=".", strand="+", seq="Chr1"):
    return f"{seq}\tEVM\t{feature}\t{start}\t{end}\t.\t{strand}\t{phase}\t{data}\n"


def valid(seq="Chr1", suffix="1"):
    return (line("gene", "ID=g"+suffix, seq=seq)
            + line("mRNA", f"ID=t{suffix};Parent=g{suffix}", seq=seq)
            + line("exon", "Parent=t"+suffix, seq=seq)
            + line("CDS", "Parent=t"+suffix, phase=0, seq=seq))


class RejectModelTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)

    def file(self, name, data):
        path = self.base/name
        path.write_text(data, encoding="utf-8")
        return path

    def parse(self, rows):
        issues = []
        genes = models(self.file("test.gff3", rows), rejected=issues)
        return {tx["id"]: tx for gene in genes for tx in gene["transcripts"]}, issues

    def test_discontinuous_stop_is_local_to_one_isoform(self):
        for strand in "+-":
            with self.subTest(strand=strand):
                data = valid().replace("\t+\t", f"\t{strand}\t")
                data += line("mRNA", "ID=bad;Parent=g1", strand=strand)
                if strand == "+":
                    data += line("CDS", "Parent=bad", 1, 60, 0, strand)
                else:
                    data += line("CDS", "Parent=bad", 71, 90, 0, strand)
                data += line("stop_codon", "Parent=bad", 61, 61, 0, strand)
                data += line("stop_codon", "Parent=bad", 69, 70, 2, strand)
                accepted, rows = self.parse(data)
                self.assertEqual(list(accepted), ["t1"])
                self.assertEqual(len(rows), 1)
                self.assertEqual(rows[0]["reason_code"], "split_stop_codon")
                self.assertEqual(rows[0]["gene_id"], "g1")
                self.assertEqual(rows[0]["transcript_id"], "bad")

    def test_single_stop_is_merged_once_both_strands(self):
        for strand, left, right in [("+",88,90), ("-",1,3)]:
            with self.subTest(strand=strand):
                data = valid().replace("\t+\t", f"\t{strand}\t")
                data += line("mRNA", "ID=short;Parent=g1", strand=strand)
                data += line("CDS", "Parent=short", 1 if strand == "+" else 4,
                             87 if strand == "+" else 90, 0, strand)
                data += line("stop_codon", "Parent=t1,short", left, right, 0, strand)
                accepted, rows = self.parse(data)
                self.assertFalse(rows)
                self.assertEqual(set(accepted), {"t1", "short"})
                for tx in accepted.values():
                    self.assertEqual(tx["cds"], [[0,90]])
                    self.assertEqual(tx["phases"], [0])

    def test_wrong_parent_types_unordered_records(self):
        data = valid()
        for parent in ("p", "z", "missing"):
            data += line("CDS", "Parent=t"+parent, phase=0)
            data += line("mRNA", f"ID=t{parent};Parent={parent}")
        data += line("pseudogene", "ID=p") + line("region", "ID=z")
        accepted, rows = self.parse(data)
        self.assertEqual(set(accepted), {"t1"})
        self.assertEqual({r["gene_id"]:r["reason_code"] for r in rows},
                         dict(p="parent_is_pseudogene", z="non_gene_parent", missing="missing_gene_parent"))

    def test_invalid_child_never_yields_partial_transcript(self):
        data = valid()
        broken = {
            "invalid_cds_phase": line("CDS", "Parent=x0", 40, 80, "."),
            "invalid_coordinates": line("exon", "Parent=x1", "bad", 80),
            "inconsistent_child": line("CDS", "Parent=x2", 31, 50, 0, "-"),
            "cds_outside_exons": line("exon", "Parent=x3", 50, 80),
            "overlapping_cds": line("CDS", "Parent=x4", 10, 40, 0),
            "detached_stop_codon": line("stop_codon", "Parent=x5", 60, 62, 0),
        }
        for i, bad_child in enumerate(broken.values()):
            data += line("mRNA", f"ID=x{i};Parent=g1")
            data += line("CDS", f"Parent=x{i}", 1, 30, 0) + bad_child
        accepted, rows = self.parse(data)
        self.assertEqual(set(accepted), {"t1"})
        self.assertEqual({r["reason_code"] for r in rows}, set(broken))
        self.assertTrue(all(r["gene_id"] == "g1" and r["line_no"] > 4 for r in rows))

    def run_scan(self, genes, target, directory, genome=None):
        args = SimpleNamespace(config=DATA/"config/defaults.toml", out=self.base/directory,
                               seqid=target, sample="S", species="Raphanus sativus", assembly="test",
                               genes=self.file("input.gff3", genes),
                               te=self.file("te.out", " 70 0 0 0 Chr1 9 40 (0) C a DNA/MULE\n"
                                                      " 70 0 0 0 Chr2 1 41 (0) + b LTR/Gypsy\n"),
                               fasta=self.file("genome.fa", genome or ">Chr1\n"+"A"*100+"\n>Chr2\n"+"T"*110+"\n"))
        st = Stage(args)
        scan(args, st)
        st.finish()
        return args

    def test_fasta_filter_reads_exact_records_through_eof(self):
        path = self.base/"genome.fa.gz"
        with gzip.open(path, "wt") as f:
            f.write(">Chr10\naaa\n>Chr1 first\nac\n \n tG \n>Chr2\n>Chr1 second\ng\n")
        self.assertEqual(list(fasta(path, "Chr1")), [("Chr1", "ACTG"), ("Chr1", "G")])
        self.assertEqual(list(fasta(path)), [("Chr10", "AAA"), ("Chr1", "ACTG"),
                                             ("Chr2", ""), ("Chr1", "G")])
        invalid = self.file("bad.fa", " \nac\n>Chr1\na\n")
        with self.assertRaisesRegex(ValueError, "Missing FASTA header"):
            list(fasta(invalid, "Chr1"))

    def test_scoped_scan_rejects_empty_duplicate_and_missing_target(self):
        one = ">Chr1\n"+"T"*100+"\n"
        for case, genome, msg in [
            ("empty", ">Chr1\n>Chr10\nAA\n", "Duplicate or empty"),
            ("duplicate", one+">Chr2\nA\n"+one, "Duplicate or empty"),
            ("missing", ">Chr10\nTT\n", "Requested seqid absent"),
        ]:
            with self.subTest(case=case), self.assertRaisesRegex(ValueError, msg):
                self.run_scan(valid(), "Chr1", case, genome)

    def test_overlap_bytes_and_half_open_edges(self):
        tx = dict(id="t", exons=[[10,20],[30,37]], cds=[[12,20],[30,35]])
        e = dict(event_id="E", genes=[dict(transcripts=[tx])],
                 repeats=[[2,10,"r1","LTR",True], [18,36,"r2","DNA?",False],
                          [20,30,"r3","LTR",True], [30,38,"r4","LTR",True]])
        path = self.base/"overlaps.tsv"
        table(path, overlap_rows(e), OVERLAP_COLUMNS)
        self.assertEqual(path.read_bytes(), (
            b"event_id\ttranscript_id\trepeat_id\tclassification\tconfirmed_te\tstart0\tend0\texon_bp\tcds_bp\tintron_bp\n"
            b"E\tt\tr1\tLTR\ttrue\t2\t10\t[0,0]\t[0,0]\t[0]\n"
            b"E\tt\tr2\tDNA?\tfalse\t18\t36\t[2,6]\t[2,5]\t[10]\n"
            b"E\tt\tr3\tLTR\ttrue\t20\t30\t[0,0]\t[0,0]\t[10]\n"
            b"E\tt\tr4\tLTR\ttrue\t30\t38\t[0,7]\t[0,5]\t[0]\n"))
        args = self.run_scan("", "Chr1", "no_events")
        self.assertEqual((args.out/"te_overlaps.tsv").read_bytes(), b"event_id\n")

    def test_explicit_columns_write_before_reading_next_row(self):
        def rows():
            row = {"id": 1}
            yield row
            row["id"] = 2
            yield row
        path = self.base/"rows.tsv"
        table(path, rows(), ["id"])
        self.assertEqual(path.read_bytes(), b"id\n1\n2\n")

    def test_seqid_scope_and_hash_keep_non_target_out(self):
        data = valid() + valid("Chr2", "2") + line("CDS", "Parent=t2", 5, 14, "bad", seq="Chr2")
        args = self.run_scan(data, "Chr1", "scoped")
        obj = load(args.out/"scan.json")
        self.assertEqual((args.out/"scan.json").read_text(encoding="utf8"),
                         json.dumps(obj, indent=2, ensure_ascii=False) + "\n")
        self.assertEqual(list(readtsv(args.out/"te_overlaps.tsv"))[0]["cds_bp"], "[32]")
        self.assertEqual(obj["genome_sha256"], digest(args.fasta))
        self.assertEqual([r["event_id"] for r in obj["events"]],
                         [event_id(digest(args.fasta), "Chr1", "+", [["g1",0,90]])])
        self.assertEqual(len(list(readtsv(args.out/"rejected_models.tsv"))), 0)
        self.assertEqual((args.out/"rejected_models.tsv").read_text().strip().split("\t"), REJECT_COLUMNS)
        whole = self.run_scan(data, None, "whole")
        rows = list(readtsv(whole.out/"rejected_models.tsv"))
        self.assertEqual([(r["transcript_id"], r["reason_code"]) for r in rows],
                         [("t2", "invalid_cds_phase")])
        self.assertEqual(load(whole.out/"scan.json")["events"][0]["event_id"],
                         obj["events"][0]["event_id"])

    def test_gene_outside_reference_is_quarantined(self):
        data = valid() + valid("Chr3", "3") + valid("Chr1", "4").replace("\t90\t", "\t108\t")
        args = self.run_scan(data, None, "bounds")
        rows = list(readtsv(args.out/"rejected_models.tsv"))
        self.assertEqual({r["transcript_id"]:r["reason_code"] for r in rows},
                         {"t3":"gene_contig_absent", "t4":"gene_out_of_bounds"})
        self.assertEqual([r["gene_ids"] for r in load(args.out/"scan.json")["events"]], [["g1"]])
