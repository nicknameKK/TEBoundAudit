"""Boundary and integrity regressions independent of the Tier 1 generator."""
import hashlib
from pathlib import Path
import tempfile
import tomllib
import unittest
from teboundaudit.common import DATA, digest, dump, table
from teboundaudit.features import analyze, paralog_conflict
from teboundaudit.triage import decide, ABSTAIN, TRUNC, TRUE, PURE
from teboundaudit.projection import parse, validate_library

CFG = tomllib.loads((DATA/"config/defaults.toml").read_text())


def single():
    m = dict(strong=False,frac=.85,domain_aa=102,domain_fraction=.12,transcript_state="not_provided",
             suspects=[[100,300]],anchor=True,orf=dict(complete=True),canonical=True,
             disallow_purge=False,any_N=False,conflict=False,agrees=False,best=None,suspect_cov=0)
    return dict(models=[m],f=dict(gene_ids=["g"],n_gap_bp=0,projection_status="complete",strand="+",
                                 union_query_coverage=.90),has_te=True,competing=False,any_host=False)


class SafetyTests(unittest.TestCase):
    def test_protected_mosaic(self):
        o=single()
        self.assertEqual(decide(o,CFG)[0]["reason_code"],"te_exon_lacks_transcript_evidence")
        o["models"][0]["anchor"]=False
        self.assertEqual(decide(o,CFG)[0]["label"],PURE)
        o["f"]["projection_status"]="capped"
        self.assertEqual(decide(o,CFG)[0]["label"],ABSTAIN)

    def test_supported_local_domain_vs_whole_model(self):
        o=single()
        m=o["models"][0]
        m.update(strong=True,disallow_purge=True,transcript_state="supported",frac=.30)
        self.assertEqual(decide(o,CFG)[0]["label"],TRUE)
        m.update(frac=.80)
        self.assertEqual(decide(o,CFG)[0]["reason_code"],"te_domestication_conflict")

    def test_secondary_tandem(self):
        models=[dict(tid="A"),dict(tid="B")]
        hits=[dict(ref="Q",hit_id="bridge",segments={"A":[[0,100]],"B":[[100,200]]}),
              dict(ref="Q",hit_id="other",segments={"A":[],"B":[[85,185]]})]
        self.assertFalse(paralog_conflict(hits,models,CFG))
        hits[1]["segments"]["B"]=[[84,184]]
        self.assertEqual(paralog_conflict(hits,models,CFG),["bridge","other"])

    def test_recovery_distance(self):
        obj=single()
        m=obj["models"][0]
        m.update(suspects=[],domain_aa=0,domain_fraction=0,frac=0,best=dict(query=[[0,180]],L=200),
                 projected_ok=True,candidate=False,added=20,gain=.10,borrowed=False,cov=1,
                 restore=[[0,60]],cds=[[80,620]])
        for d,expected in [(0,TRUNC),(500,TRUNC),(501,ABSTAIN)]:
            m.update(te_dist=d)
            self.assertEqual(decide(obj,CFG)[0]["label"],expected)

    def test_no_orphan_projection(self):
        with self.assertRaisesRegex(ValueError,"PAF and mRNA"):
            parse(["##PAF\tQ\t2\t0\t2\t-\tw\t9\t3\t9\t6\t6\t0\tcg:Z:2M\n"],{})

    def test_renamed_source_and_forged_links(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            dna=folder/"cleansed.faa"
            dna.write_text(">p\nMK\n")
            prov=folder/"provenance.json"
            kept=folder/"kept_proteins.tsv"
            excluded=folder/"excluded_proteins.tsv"
            table(kept,[dict(protein_id="p",sequence_sha256=hashlib.sha256(b"MK").hexdigest())])
            table(excluded,[],["protein_id"])
            evidence=dict(species="Arabidopsis thaliana",method="domain",assembly="chr",
                          source_sha256="a"*64,release="63",te_screened=True,source_records=1,
                          clean_sha256=digest(dna),tables={p.name:digest(p) for p in (kept,excluded)})
            dump(prov,evidence)
            scan=dict(species="Raphanus sativus",events=[])
            self.assertEqual(validate_library(dna,prov,scan)[0],{"p"})
            with self.assertRaisesRegex(ValueError,"Cross-species"):
                validate_library(dna,prov,dict(species="Arabidopsis_thaliana",events=[]))
            dna.write_text(">p\nMAA\n")
            evidence["clean_sha256"]=digest(dna)
            dump(prov,evidence)
            with self.assertRaisesRegex(ValueError,"Untraced"):
                validate_library(dna,prov,scan)
