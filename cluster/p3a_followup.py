"""Descriptive only. Check sentinel IDs across feature types and inspect split candidates."""
from pathlib import Path
from collections import Counter
import gzip
import re
import sys

from p3a_checkpilot import load, save, rows, indexed, sha, check
from p3a_recheck import Union, attributes


def run(work, gff, out):
    out.mkdir()
    audit = indexed(work/"A/result/audit.tsv")
    genes = indexed(work/"topics/genes.tsv","gene_id")
    panel = indexed(Path(__file__).with_name("p3a_landmarks.tsv"),"locus")
    ids = {k for k,v in genes.items() if v["event_id"] in audit and
           (v["event_protected"]=="true" or v["label"] in ("TE_SPLIT_GENE","PURE_TE_MISANNOTATED_AS_GENE")
            or v["reason_code"]=="isoform_conflict")} | set(panel)
    check(sha(gff)==load(work/"topics/summary.json")["gff_sha256"],"original gene annotation digest")
    found, features, desc = {}, {}, []
    pat = re.compile(r"AT[12345]G\d{5}")
    with gzip.open(gff,"rt") as f:
        for i,line in enumerate(f,1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            seq,_,kind,a,b,_,strand,_,text = line.rstrip("\n").split("\t")
            for locus in set(pat.findall(text.upper())) & ids:
                at = attributes(text)
                # Exclude incidental descriptions or homology mentions.
                keys = ("gene_id","ID","Parent","transcript_id","protein_id")
                direct = {t.split(":")[-1].split(".")[0].upper() for k in keys for t in at.get(k,"").split(",")}
                if locus not in direct:
                    continue
                found.setdefault(locus,set()).add(seq)
                features.setdefault(locus,Counter())[kind] += 1
                if at.get("gene_id","").upper()==locus or at.get("ID","").split(":")[-1].upper()==locus:
                    desc.append(dict(locus=locus,seqid=seq,feature=kind,start1=a,end1=b,strand=strand,line=i,
                                     name=at.get("Name","."),biotype=at.get("biotype","."),
                                     description=at.get("description",".").replace("\t"," ").replace("\n"," ")))
    save(out/"source_annotations.tsv",desc)
    save(out/"panel_all_features.tsv",[dict(locus=k,symbol=v["symbol"],seqids=sorted(found.get(k,[])),
         features=features.get(k,{}),scope=genes.get(k,{}).get("scope",".")) for k,v in panel.items()])
    split = {e for e,r in audit.items() if r["label"]=="TE_SPLIT_GENE"}
    selected = {e["event_id"]:e for e in load(work/"refined/scan.json")["events"] if e["event_id"] in split}
    hits = []
    for record in load(work/"refined/project.json")["events"]:
        eid = record["event_id"]
        if eid not in split:
            continue
        event = selected[eid]
        for h in record["hits"]:
            overlap = {}
            for g in event["genes"]:
                cds = Union(pair for t in g["transcripts"] for pair in t["cds"])
                ov = sum(cds.overlap(a,b) for a,b in h["cds"])
                if ov:
                    overlap[g["id"]] = ov
            hits.append(dict(event_id=eid,ref=h["ref"],hit_id=h["hit_id"],strand=h["strand"],
                        start1=h["a"]+1,end1=h["b"],length_aa=h["L"],qcov=(h["qe"]-h["qs"])/h["L"],
                        identity=h["identity"],AS=h["score"],fs=h["fs"],ptc=h["ptc"],complete=h["complete"],
                        cds_overlap_bp=overlap,overlapping_members=len(overlap),projected_cds0=h["cds"]))
    hits.sort(key=lambda r:(r["event_id"],-r["overlapping_members"],-r["AS"],r["ref"]))
    save(out/"split_projections.tsv",hits)
    exclusions=[dict(r,final_scope=genes[r["gene_id"].removeprefix("gene:")]["scope"])
                for r in rows(work/"domains/translations.tsv") if r["status"]=="EXCLUDED"]
    save(out/"domain_exclusions.tsv",exclusions)
    print("Split members overlapped (retained projections only)",Counter(h["overlapping_members"] for h in hits))
    print("Domain exclusions",Counter((r["issues"],r["final_scope"]) for r in exclusions))
    print("Unmatched panel IDs",sorted(set(panel)-found.keys()))


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
