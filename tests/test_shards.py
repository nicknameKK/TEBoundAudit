"""LSF-only pipeline tests, including the number of parameter writes."""
import argparse
import json
from pathlib import Path
import tempfile
import tomllib
import unittest
from unittest.mock import patch

from teboundaudit import common, projection
from benchmarks.tier1.prepare import divergence_panel


class ProjectTests(unittest.TestCase):
    def test_shard_validation(self):
        events = list(range(130))
        parts = [projection.partition(events,i,12) for i in range(12)]
        self.assertEqual(sorted(sum(parts,[])),events)
        for i,n in [(-1,3),(0,0),(4,4)]:
            with self.assertRaises(ValueError):
                projection.partition(events,i,n)

    def test_core_never_infers_absence_from_a_missing_query_or_competitor(self):
        H = dict(min_aa_identity=.6,min_anchor_aa=30)
        e = dict(strand="+",genes=[dict(transcripts=[dict(cds=[[100,190]])])])
        n = dict(strand="+",identity=.8,query=[[0,30]],cds=[[0,90]])
        for hits,status,want in [([],"capped","unresolved"),([],"incomplete","unresolved"),
                                  ([n],"complete","competitor"),([],"complete","clear"),
                                  ([dict(n,cds=[[180,270]],identity=.2)],"complete","host_overlap")]:
            self.assertEqual(projection.core_check(e,hits,dict(status=status),H),want)

    def test_provenance_stream_constant_parameter_writes(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            scan = folder/"scan"
            scan.mkdir()
            common.dump(scan/"scan.json",dict(events=[dict(event_id=str(i),dna="ATG",strand="+",
                        offset=0,genes=[]) for i in range(11)]))
            for name in ("clean_host.faa","kept_proteins.tsv","excluded_proteins.tsv","provenance.json"):
                (folder/name).touch()
            args = argparse.Namespace(scan=scan, out=folder/"output",config=common.DATA/"config/defaults.toml",
                        proteins=folder/"clean_host.faa",provenance=folder/"provenance.json",
                        miniprot="miniprot",threads=1,shard_index=1,shard_count=3,recheck_empty=False)
            cfg = tomllib.loads(args.config.read_text())
            common.dump(scan/"PARAMETERS.json",dict(config_sha256=common.digest(args.config)))
            common.checksums(scan)
            def fake(cmd, stdout, **kwargs):
                stdout.write(b"##PAF\tQ\t1\t0\t0\t*\n")
            with (patch.object(common,"dump",wraps=common.dump) as log,
                  patch.object(projection.shutil,"which",return_value=str(args.config)),
                  patch.object(projection,"validate_library",return_value=({"Q"},dict(clean_sha256="digest"))),
                  patch.object(projection.subprocess,"run",side_effect=fake),
                  patch.object(projection.subprocess,"check_output",return_value=cfg["miniprot"]["version"])):
                st = common.Stage(args)
                projection.project(args,st)
                st.finish()
                self.assertEqual([c.args[0].name for c in log.call_args_list],["PARAMETERS.json"]*2)
            stream = st.out/"project_commands.jsonl"
            rows = [json.loads(line) for line in stream.read_text().splitlines()]
            self.assertEqual([r["event_id"] for r in rows],[None,"1","4","7","10"])
            self.assertEqual(st.params["commands_sha256"],common.digest(stream))
            self.assertTrue(all(r["status"]=="complete" for r in common.load(st.out/"project.json")["events"]))

    def test_history_blocks_all_pair_identifiers_before_stratifying(self):
        rows = [dict(id=f"t{i}",gene_id=f"g{i}",host_id=f"p{i}",host_gene_id=f"h{i}",
                     aa_identity=.81 if i%2 else .89) for i in range(14)]
        excluded = [dict(rows[0],**{key:rows[i][key]}) for i,key in enumerate(rows[0]) if i < 4]
        selected = divergence_panel(rows,10,"new",[],excluded)
        self.assertEqual({x["id"] for x in selected},{f"t{i}" for i in range(4,14)})
        self.assertEqual(selected,divergence_panel(rows[::-1],10,"new",[],excluded))
