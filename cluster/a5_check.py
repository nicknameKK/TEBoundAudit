"""Fail-closed A/B and a4-to-a5 reconciliation on the compute node."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path
from teboundaudit.common import digest, dump, readtsv

def check(run, seq, prior):
    d = run / seq
    def sources(p):
        return {r["path"]:r["sha256"] for r in readtsv(p) if r["path"].endswith((".bam",".bai",".csi"))}
    locked = sources(run/"prior_bam.tsv")
    libraries = {r["sample"]:r["library_strand"] for r in readtsv(run/"strand/libraries.tsv")}
    if len(locked)!=26 or len(libraries)!=13 or libraries.get("RG_Leaf")!="unstranded" or list(libraries.values()).count("fr-firststrand")!=12:
        raise ValueError("Library lock")
    report = {"seqid":seq,"verified_bam_and_index":len(locked)}
    roster = {r["event_id"]:r["gene_ids"] for r in readtsv(d/"refined/events.tsv")}
    for arm in ("A","B"):
        ev = d/arm/"evidence"
        result = d/arm/"result"
        data = json.loads((ev/"PARAMETERS.json").read_text())
        if sources(ev/"INPUT_MANIFEST.tsv") != (locked if arm=="B" else {}) or data["evidence_files"]["sj"]:
            raise ValueError("BAM/SJ evidence mismatch")
        if arm=="B" and data["library_strand"]!=libraries:
            raise ValueError("Strand mismatch")
        if (result/"proposed_fixes.gff3").stat().st_mode & 0o777 != 0o444:
            raise ValueError("GFF mode")
        old = {r["event_id"]:r for r in readtsv(prior/arm/"result/audit.tsv")} if seq=="Chr1" else {}
        if seq=="Chr1" and old.keys()!=roster.keys():
            raise ValueError("Chr1 roster")
        tags, labels, seen = Counter(),Counter(),set()
        for r in readtsv(result/"audit.tsv"):
            eid=r["event_id"]
            if eid in seen or roster[eid]!=r["gene_ids"] or r["seqid"]!=seq:
                raise ValueError("Event mismatch "+eid)
            seen.add(eid)
            labels[r["label"]]+=1
            genuine = r["label"]=="GENUINE_TE_EXONIZATION"
            if genuine:
                tags[r["mechanism_tag"]]+=1
                if r["protected"]!="true" or r["fix_id"]!=".":
                    raise ValueError("Protection lost "+eid)
            if old:
                changes = [k for k in r if old[eid][k]!=r[k] and not (genuine and k=="mechanism_tag")]
                if changes:
                    raise ValueError(f"a4 comparison failed {eid} {changes}")
        if seen!=roster.keys():
            raise ValueError("Incomplete audit")
        report[arm]=dict(events=len(seen),labels=labels,subtypes=tags,a4_rows_checked=len(old))
    dump(d/"CHECK.json",report)
    print(json.dumps(report))

if __name__=="__main__":
    csv.field_size_limit(64<<20)
    check(Path(sys.argv[1]),sys.argv[2],Path(sys.argv[3]))
