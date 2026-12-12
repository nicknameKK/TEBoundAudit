"""Independent Chr1 readback of the four previously held proposals.

Use CIGAR strings and read-name sets, without importing the classifier or
using predicted labels for selection. Freeze the four regions from the a3
report and compare with the a4 draft audit only after all recounts.
"""
import csv
from collections import Counter, defaultdict
import hashlib
import json
import os
from pathlib import Path
import re
from contextlib import ExitStack
import pysam


def read(p):
    with p.open(newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def write(p,rows):
    with Path(p).open("x",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(rows[0].keys())
        for row in rows:
            w.writerow([x if isinstance(x,str) else json.dumps(x,separators=(",",":")) for x in row.values()])


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def positions(blocks):
    return {i for a,b in blocks for i in range(a,b)}


def links(blocks):
    return {(l[1],r[0]) for l,r in zip(blocks,blocks[1:])}


def orientation(r,mode,strand):
    if not r.is_paired or not (r.is_read1 ^ r.is_read2):
        return False
    if r.has_tag("XS") and r.get_tag("XS") != strand:
        return False
    if mode=="unstranded":
        return True
    check(mode=="fr-firststrand","protocol outside frozen cohort")
    return (r.is_reverse == r.is_read1)==(strand=="+")


def raw(h,mode,strand,span,novel,old,added,edges,te,draft):
    supports, crossings, depth = defaultdict(set),defaultdict(set),defaultdict(set)
    bad=set()
    for r in h.fetch("Chr1",*span):
        if (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or
                r.is_qcfail or r.mapping_quality<20 or (r.has_tag("NH") and r.get_tag("NH")!=1)):
            continue
        key=r.query_name
        if not key or key=="*":
            continue
        if not orientation(r,mode,strand):
            bad.add(key)
            continue
        loc=r.reference_start
        pieces=[]
        for n,op in re.findall(r"([0-9]+)([A-Z=])",r.cigarstring):
            match=op in "M=X"
            after=loc+(int(n) if op in "MDN=X" else 0)
            if match and pieces and pieces[-1][0]=="M":
                pieces[-1]=("M",pieces[-1][1],after)
            else:
                pieces.append(("M" if match else op,loc,after))
            loc=after
        for i,(op,a,b) in enumerate(pieces):
            if op=="M":
                for edge in edges:
                    if a+10<=edge<=b-10:
                        crossings[edge].add(key)
                for x in added.intersection(range(a,b)):
                    depth[x].add(key)
            elif op=="N" and 0<i<len(pieces)-1:
                pre,post=pieces[i-1],pieces[i+1]
                if pre[0]==post[0]=="M" and a-pre[1]>=10 and post[2]-b>=10:
                    supports[a,b].add(key)
    def count(v):
        return len(v-bad)
    n={j:count(v) for j,v in supports.items()}
    conflicts=[]
    for j,v in sorted(n.items()):
        if v<3 or j in old | draft or (j[0]<=span[0] and j[1]>=span[1]):
            continue
        denominators=[sum(n.get(k,0) for k in old|draft if k[i]==j[i])
                      for i in (0,1) if any(k[i]==j[i] for k in old|draft)]
        if not denominators and not any(j[0]<=x<j[1] for x in te):
            continue
        c=min(denominators,default=0)
        conflicts.append(dict(edge=j,alt=v,canonical=c,ratio=v/(v+c),passes=9*v>=c))
    return dict(novel_reads=[n.get(j,0) for j in novel],original_reads=[n.get(j,0) for j in sorted(old-draft)],
                crossing_reads=[count(crossings[x]) for x in edges],
                added_covered_bp=sum(count(depth[x])>0 for x in added),
                added_bp_at_threshold=sum(count(depth[x])>=3 for x in added),
                te_covered_bp=sum(count(depth[x])>0 for x in te),te_bp_at_threshold=sum(count(depth[x])>=3 for x in te),
                third_conflict_count=sum(x["passes"] for x in conflicts),competitors=conflicts)


def main():
    run=Path(Path("SOURCE").read_text().strip())
    prior=run.parent/"a3.mK84kr9k"
    regions=prior/"report/prior_drafts.json"
    libraries=prior/"strand/libraries.tsv"
    locked={name:checksum for line in (prior/"SHA256SUMS.txt").read_text().splitlines()
            for checksum,name in [line.split("  ",1)]}
    for path in (regions,libraries):
        check(sha(path)==locked["./"+str(path.relative_to(prior))],"a3 region lock")
    cases=json.loads(regions.read_text())
    wanted={case["event_id"] for case in cases}
    scan=run/"refined/scan.json"
    genes={e["event_id"]:e for e in json.loads(scan.read_text())["events"] if e["event_id"] in wanted}
    check(len(genes)==4,"expected four unchanged event ids")
    rows=[]
    with ExitStack() as stack:
        handles=[(r,stack.enter_context(pysam.AlignmentFile(r["bam"],"rb",require_index=True))) for r in read(libraries)]
        for case in cases:
            eid=case["event_id"]
            e=genes[eid]
            models=[t["cds"] for g in e["genes"] for t in g["transcripts"]]
            old=set().union(*(links(m) for m in models))
            old_bases=set().union(*(positions(m) for m in models))
            proposed=case["prior_cds0"]
            draft=links(proposed)
            new=positions(proposed)
            added=new-old_bases
            te={x for x in added if any(a<=x<b for a,b in e["te"])}
            changes={x for mask in (added,te) for pos in mask for x in (pos,pos+1)
                     if ((x-1 in mask)!=(x in mask)) and x-1 in new and x in new}
            span=(min(old_bases|new),max(old_bases|new)+1)
            for sample,h in handles:
                data=raw(h,sample["library_strand"],e["strand"],span,sorted(draft-old),old,added,sorted(changes),te,draft)
                rows.append(dict(event_id=eid,genes=e["gene_ids"],sample=sample["sample"],**data))
    check(len(rows)==52,"readback coverage")
    results=run/"B/result/draft_support.tsv"
    audit={(r["event_id"],r["sample"]):r for r in read(results)}
    discrepancies=[]
    for row in rows:
        ref=audit[(row["event_id"],row["sample"])]
        for k,v in row.items():
            if k not in ("genes","event_id","sample","competitors") and v!=json.loads(ref[k]):
                discrepancies.append([row["genes"],row["sample"],k,v,ref[k]])
        row["review_passed"]=ref["supported"]
        row["limitations"]=json.loads(ref["limitations"])
    write("recount.tsv",rows)
    write("INPUT_MANIFEST.tsv",[dict(path=str(p),sha256=sha(p)) for p in
          (scan,regions,libraries,results,run/"B/evidence/INPUT_MANIFEST.tsv")])
    stats=dict(job=os.environ["LSB_JOBID"],rows=len(rows),fields_per_row=8,
               checks=len(rows)*8,discrepancies=discrepancies,
               supported=dict(Counter(",".join(r["genes"]) for r in rows if r["review_passed"]=="true")),
               direct_checks=["novel junctions","original junctions","within-exon crossings",
                              "added bp at 1x and 3x","TE bp at 1x and 3x","third conflicts"])
    Path("summary.json").write_text(json.dumps(stats,indent=2)+"\n")
    print(json.dumps(stats))
    check(not discrepancies,"readback mismatch")


if __name__=="__main__":
    main()
