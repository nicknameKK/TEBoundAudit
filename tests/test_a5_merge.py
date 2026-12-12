"""Genome merge controls. Tiny synthetic tables, no external data or executables."""
import csv
from contextlib import redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
import tempfile
import unittest

from cluster import a5_merge as m


def put(folder,name,rows,columns=None):
    folder.mkdir(parents=True,exist_ok=True)
    m.save(folder/name,rows,columns or list(rows[0]))


def seal(folder):
    lines = [m.sha(p)+"  "+p.name+"\n" for p in sorted(folder.iterdir()) if p.name!="SHA256SUMS.txt"]
    (folder/"SHA256SUMS.txt").write_text("".join(lines))


def fixture(root):
    source = root/"genes.gff3"
    with source.open("w") as f:
        for seq in m.CHROMS:
            gid = seq+".g1"
            print(seq,".","gene",2,10,".","-",".","ID="+gid,sep="\t",file=f)
            e = m.event_key(seq,"-",[gid],{gid:(1,10,"-")})
            common = dict(event_id=e,seqid=seq,strand="-",start0=1,end0=10)
            genes = json.dumps([gid])
            event = dict(common,gene_ids=genes,sample_id="RG",assembly_id="NAU-RG")
            lineage = dict(common,parent_event_id=e,scope="candidate",gene_ids=genes,parent_gene_ids=genes,
                           local_repeat_state="confirmed",projection_status="complete",retained_hits=1)
            owner = dict(common,gene_id=gid,scope="candidate",reason=".",parent_event_id=e)
            ref = root/seq/"refined"
            put(ref,"gene_ownership.tsv",[owner])
            put(ref,"excluded.tsv",[],list(owner))
            put(ref,"events.tsv",[event])
            put(ref,"lineage.tsv",[lineage])
            put(ref,"models.tsv",[dict(event_id=e,gene_id=gid,transcript_id=gid+".t")])
            put(ref,"rejected_models.tsv",[],["seqid","line_no","reason_code","transcript_id"])
            put(ref,"reprojection.tsv",[dict(event_id=e,parent_event_id=e,scope="candidate",old_off_locus="false",
                old_status="complete",old_aligned_hits=1,eligible="false",reprojected="false",new_status="complete",
                new_aligned_hits=1)])
            seal(ref)
            for arm in m.ARMS:
                folder = root/seq/arm/"result"
                row = dict(event,trace_id=e,parent_event_id=e,config_sha256="1"*64,host_ref_ids="[]",
                           projection_ids="[]",projection_status="complete",domain_ids="[]",domain_aa="[0]",
                           cds_te_bp="[0]",cds_bp="[9]",cds_te_fraction="[0]",recovery_candidate=".",
                           te_ids='["r"]',te_classes='["LTR"]',transcript_ids=json.dumps([gid+".t"]),
                           protected="false",fix_id=".",label=m.AB if arm=="A" else "CLEAN_INTACT_BOUNDARY",
                           reason_code="insufficient_evidence" if arm=="A" else ".",
                           rna_sample_order=json.dumps([] if arm=="A" else [f"s{i}" for i in range(13)]))
                put(folder,"audit.tsv",[row])
                (folder/"proposed_fixes.gff3").write_text("##gff-version 3\n")
                seal(folder)
    return source


class GenomeMergeTests(unittest.TestCase):
    @unittest.skipUnless(os.name=="posix","requires POSIX read-only file mode")
    def test_merge_and_rerun_then_reject_stale_input(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            root = Path(tmp)
            source = fixture(root)
            report = m.merge(root,source)
            out = root/"genome"
            self.assertEqual(report["observed_genes"],9)
            self.assertEqual(report["delta_vs_historical"],9-m.HISTORICAL_COUNT)
            self.assertEqual(report["total"]["transitions"][m.AB]["CLEAN_INTACT_BOUNDARY"],9)
            self.assertEqual((out/"B/proposed_fixes.gff3").stat().st_mode & 0o777,0o444)
            with (out/"A/audit.tsv").open() as f:
                self.assertEqual([r["seqid"] for r in csv.DictReader(f,delimiter="\t")],list(m.CHROMS))
            original = m.sha(out/"SHA256SUMS.txt")
            (out/"other-stage.txt").write_text("preserved")
            m.merge(root,source)
            self.assertEqual(original,m.sha(out/"SHA256SUMS.txt"))
            self.assertEqual((out/"other-stage.txt").read_text(),"preserved")
            (root/"Chr2/B/result/audit.tsv").write_text("event_id\n")
            with self.assertRaisesRegex(ValueError,"checksum mismatch"):
                m.merge(root,source)
            self.assertEqual(original,m.sha(out/"SHA256SUMS.txt"))

    def test_wrong_coordinate_and_duplicate_source_gene(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = fixture(root)
            source.write_text(source.read_text().replace("\t2\t10\t","\t3\t10\t"))
            with self.assertRaisesRegex(ValueError,"coordinate/strand"),redirect_stdout(StringIO()):
                m.merge(root,source)
            with source.open("a") as f:
                f.write("Chr2\t.\tgene\t1\t10\t.\t+\t.\tID=Chr1.g1\n")
            with self.assertRaisesRegex(ValueError,"duplicate GFF3 gene"):
                m.gene_census(source)

    def test_minus_strand_draft_and_protected_veto(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"proposed_fixes.gff3"
            row = dict(strand="-",fix_id="review_E",gene_ids='["g"]',draft_review="HOLD_TE_OVERLAP",
                       protected="false",label=m.TRUNC)
            lines = ["##gff-version 3"]
            for kind,a,b,phase,attr in [
                ("gene",1,11,".","ID=review_E;event_id=E;Derives_from=g;status=review_only;draft_review=HOLD_TE_OVERLAP"),
                ("mRNA",1,11,".","ID=review_E.t;Parent=review_E"),
                ("exon",8,11,".","ID=review_E.e1;Parent=review_E.t"),
                ("CDS",8,11,"0","ID=review_E.cds;Parent=review_E.t"),
                ("exon",1,5,".","ID=review_E.e2;Parent=review_E.t"),
                ("CDS",1,5,"2","ID=review_E.cds;Parent=review_E.t")]:
                lines.append(f"Chr1\tTEBoundAudit\t{kind}\t{a}\t{b}\t.\t-\t{phase}\t{attr}")
            p.write_text("\n".join(lines)+"\n")
            self.assertEqual(m.drafts(p,"Chr1",{"E":row},None),1)
            with self.assertRaisesRegex(ValueError,"unsafe proposed fix"):
                m.drafts(p,"Chr1",{"E":dict(row,protected="true")},None)
            p.write_text(p.read_text().replace("\t-\t2\t","\t-\t0\t"))
            with self.assertRaisesRegex(ValueError,"invalid draft exon/CDS"):
                m.drafts(p,"Chr1",{"E":row},None)
