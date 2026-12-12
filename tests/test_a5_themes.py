"""Small records for independent whole-genome topic checks. Execute on LSF."""
from copy import deepcopy
import unittest

from cluster import a5_themes as themes


DOMAIN = dict(min_domain_fraction=.25, min_domain_aa=100, domain_i_evalue_max=1e-5,
              pure_cds_fraction=.8)
RNA = dict(min_unique_reads_per_junction=3, canonical=["GT-AG"])


def model(hits, bp=100, strong=False):
    n = themes.size(themes.merge([(int(h["start_aa"])-1, int(h["end_aa"])) for h in hits]))
    return dict(gid="g", tid="t", cds_bp=1000, bp=[bp], strong=strong, strong_hits=["h"] if strong else [],
                domain_ids=sorted({h["domain"] for h in hits}), domain_aa=n, domain_fraction=n/500)


def hit(name, a, b):
    return dict(domain=name, protein_len="500", start_aa=str(a), end_aa=str(b), i_evalue="1e-7")


def recovery_fixture():
    details = dict(event_id="e", novel_junctions0="[[10,20]]", novel_reads="[4]", novel_motifs='["GT-AG"]',
                   crossing_reads="[3,7]", edges0="[36,50]", original_reads="[1]", third_conflict_count="0",
                   terminal="false", added_bp="30", added_bp_at_threshold="30", added_te_bp="14",
                   te_bp_at_threshold="14", supported="true", limitations="[]", library_strand="unstranded")
    stronger = dict(details, novel_reads="[6]", crossing_reads="[8,9]", library_strand="fr-firststrand")
    base = dict(exported=False, genes=["g"], label="AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE",
                reason_code="homology_transcript_conflict", proposed_removal=False, event_union_ge10=False,
                seqid="Chr1", event_id="e", recovery_candidate=themes.CANDIDATES[0])
    row = dict(event_id="e", recovery_candidate=base["recovery_candidate"], draft_added_te_bp="14",
               draft_added_bp="30", draft_added_te_intervals0="[[36,50]]",
               rna_sample_order='["u","s"]', draft_novel_introns0="[[10,20]]", draft_rna_samples='["u","s"]',
               support_samples='["s","u"]', support_modes='["fr-firststrand","unstranded"]',
               evidence_flags="[]", split_subtype=".", third_conflict_samples="[]")
    return base, row, {"u": details, "s": stronger}


class ThemeChecks(unittest.TestCase):
    def test_partial_table_uses_trace_for_terminal_length(self):
        # The frozen top-level audit omits the per-model terminal attribute.
        hits = [hit("LINE-ENDO", 1, 101)]
        m = dict(model(hits), terminal=30)
        b = dict(event_id="e", label="AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE",
                 domain_ids='["LINE-ENDO"]',domain_aa="[101]",domain_fraction="[0.202]",
                 transcript_state="unobservable",suspect_interval0="[[0,30]]",suspect_host_coverage=".")
        result = themes.te_row({"event_id":"e"},b,[m],{("e","t"):hits},DOMAIN)
        self.assertTrue(result["partial_mask_rexdb"])
        self.assertEqual(result["terminal_te_bp"],30)

    def test_original_coordinate_baseline_exact_boundary_and_unions(self):
        models = [("g", "t1", [[0, 50], [60, 110]]), ("g", "t2", [[0, 50], [120, 270]])]
        repeats = [(0, 6, "LTR", True), (3, 10, "LTR", True), (0, 6, "LTR", True),
                   (50, 60, "DNA", True), (61, 110, "uncertain", False)]
        out = themes.coordinates(models, repeats)
        self.assertEqual(out["cds_te_bp"], [10, 0, 10, 0])
        self.assertEqual(out["cds_te_fraction"], [.10, .05])
        self.assertTrue(out["proposed_removal"])
        self.assertEqual(out["flagged_transcripts"], ["t1"])
        self.assertFalse(out["event_union_ge10"])
        self.assertEqual(out["overlapping_te_classes"], ["LTR"])
        row = {k: themes.packed(out[k]) for k in ("transcript_ids", "cds_bp", "cds_te_bp", "cds_te_fraction")}
        themes.check_baseline("e", out, row, row)
        with self.assertRaisesRegex(ValueError, "cds_te_bp"):
            themes.check_baseline("e", out, row, dict(row, cds_te_bp="[9,0,9,0]"))

    def test_exact_fraction_below_tenth(self):
        row = themes.coordinates([("g", "t", [[0, 101]])], [(91, 101, "TE", True)])
        self.assertFalse(row["proposed_removal"])

    def test_domain_queue_requires_joint_gates_and_non_gag_evidence(self):
        gag = hit("Ty3-GAG", 1, 100)
        rt = hit("Ty3-RT", 90, 110)
        mixed = [gag, rt]
        self.assertFalse(themes.partial_domain(model([gag]), [gag], DOMAIN)["partial"])
        out = themes.partial_domain(model(mixed), mixed, DOMAIN)
        self.assertEqual(out["domain_aa"], 110)
        self.assertTrue(out["partial"])
        self.assertFalse(out["strict_partial"])
        self.assertFalse(themes.partial_domain(model(mixed, strong=True), mixed, DOMAIN)["partial"])
        for bp in (0, 800):
            self.assertFalse(themes.partial_domain(model(mixed, bp), mixed, DOMAIN)["partial"])
        core = [hit("LINE-ENDO", 30, 129)]
        self.assertTrue(themes.partial_domain(model(core, 799), core, DOMAIN)["strict_partial"])

    def test_recovery_keeps_withheld_distinct_and_uses_one_representative(self):
        base, row, support = recovery_fixture()
        record = themes.recovery_row(base, row, support, RNA)
        self.assertEqual((record["passing"], record["stranded"]), (2, 1))
        self.assertEqual(record["representative_sample"], "s")
        self.assertEqual(record["novel_reads"], [6])
        self.assertEqual(record["crossing_reads"], [8, 9])
        published = dict(record, exported=True, event_id="f", genes=["h"], label=base["recovery_candidate"],
                         reason_code=".")
        outputs = dict(coordinate_baseline=[record, published], genuine=[], te_review=[],
                       recovery=[record, published])
        report, _ = themes.stratify(outputs)
        self.assertEqual(report["recovery"]["all"]["not_flagged"], 2)
        self.assertEqual(report["recovery"]["exported"]["not_flagged"], 1)
        self.assertEqual(report["recovery"]["withheld"]["events"], 1)

    def test_report_detects_inconsistent_positive_evidence(self):
        base, row, samples = recovery_fixture()
        for field, value in (("crossing_reads", "[2,8]"), ("third_conflict_count", "1"),
                             ("terminal", "true"), ("added_bp_at_threshold", "29")):
            with self.subTest(field=field):
                corrupt = deepcopy(samples)
                corrupt["s"][field] = value
                with self.assertRaisesRegex(ValueError, "gate mismatch"):
                    themes.recovery_row(base, row, corrupt, RNA)

    def test_genuine_requires_real_support_and_flag(self):
        row = dict(event_id="e", support_samples='["u"]', support_modes='["unstranded"]',
                   evidence_flags='["unstranded_only_support"]')
        result = themes.evidence({"u":"unstranded"}, row)
        self.assertEqual(result["support_class"], "unstranded_only")
        with self.assertRaisesRegex(ValueError, "direction flag"):
            themes.evidence({"u":"unstranded"}, dict(row, evidence_flags="[]"))
        with self.assertRaisesRegex(ValueError, "mode mismatch"):
            themes.evidence({}, row)
