"""Independent base-mask cross-check of the RNA-free NAU-RG pilot.

Read the underlying genome dictionary, EVM models and RepeatMasker .out without
any scanner, feature or triage imports. Review competing complete projections
for selected bridges and drafted coding models without changing any decisions.
"""
from collections import Counter,defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import tomllib

csv.field_size_limit(10000000)
inputs={}


def source(path):
    p=Path(path).resolve(strict=True)
    if p not in inputs:
        with p.open("rb") as f:
            inputs[p]=dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.file_digest(f,"sha256").hexdigest())
    return p


def read(path):
    with source(path).open() as f:
        yield from csv.DictReader(f,delimiter="\t")


def write(name,rows):
    with Path(name).open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ["event_id"],delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check(root):
    start=time.time()
    seq=source(root/"SEQID").read_text().strip()
    paths=[Path(r["path"]) for r in read(root/"scan/INPUT_MANIFEST.tsv")]
    genome,gff,rm=(next(x for x in paths if x.name==key) for key in ("LB.fa","LB_final.evm.gff3","LB.fa.out"))
    cfg=tomllib.loads(source(root/"config/defaults.toml").read_text())
    length=0
    with source(genome).open() as f:
        use=False
        for line in f:
            if line.startswith(">"):
                use=line[1:].split()[0]==seq
            elif use:
                length+=len(line.strip())
    if not length:
        raise ValueError("missing contig")
    masks={k:bytearray(length) for k in ("confirmed","uncertain","excluded")}
    counters=Counter()
    with source(rm).open() as f:
        for line in f:
            v=line.split()
            if not v or not v[0].isdigit() or v[4]!=seq:
                continue
            a,b=int(v[5])-1,int(v[6])
            if not 0<=a<b<=length:
                raise ValueError("invalid annotation")
            family=v[10].split("/")[0].upper()
            allowed={c.upper() for c in cfg["repeats"]["include_classes"]}
            skip={c.upper() for c in cfg["repeats"]["exclude_classes"]}
            if family in skip:
                kind="excluded"
            elif "?" not in v[10] and (family in allowed or family.split("_")[0] in allowed):
                kind="confirmed"
            else:
                kind="uncertain"
            masks[kind][a:b]=b"\1"*(b-a)
            counters[kind,v[10]]+=1
    write("repeat_classes.tsv",[dict(bucket=k,classification=c,records=n) for (k,c),n in counters.most_common()])
    blocks=defaultdict(list)
    genes={}
    with source(gff).open() as f:
        for line in f:
            if not line.startswith(seq+"\t"):
                continue
            r=line.rstrip().split("\t")
            attrs=dict(p.split("=",1) for p in r[8].split(";") if "=" in p)
            if r[2]=="mRNA":
                genes[attrs["ID"]]=attrs["Parent"]
            elif r[2]=="CDS":
                for t in attrs["Parent"].split(","):
                    blocks[t].append((int(r[3])-1,int(r[4])))
    models={r["transcript_id"]:r for r in read(root/"review/models.tsv")}
    audits={r["event_id"]:r for r in read(root/"result/audit.tsv")}
    rows=[]
    for t,cds in blocks.items():
        bp=sum(b-a for a,b in cds)
        scores={key:sum(mask[a:b].count(1) for a,b in cds) for key,mask in masks.items()}
        m=models.get(t,{})
        e=audits.get(m.get("event_id"),{})
        rows.append(dict(gene=genes[t],transcript=t,cds_bp=bp,te_bp=scores["confirmed"],
                         te_fraction=scores["confirmed"]/bp,uncertain_bp=scores["uncertain"],
                         excluded_bp=scores["excluded"],hmmer_aa=m.get("domain_aa","."),
                         domain_pass=m.get("domain_gate","."),strong_host=m.get("strong_host_hits","."),
                         label=e.get("label","outside_window"),reason=e.get("reason_code","."),
                         event_id=m.get("event_id","."),match=int(m.get("te_bp",0))==scores["confirmed"]
                         and int(m.get("cds_bp",bp))==bp))
    rows.sort(key=lambda r:(-r["te_fraction"],r["gene"]))
    write("cds_masks.tsv",rows)
    write("domain_positive.tsv",[r for r in rows if r["domain_pass"]=="true"])
    write("no_transcript.tsv",[r for r in rows if r["reason"]=="te_exon_lacks_transcript_evidence"])
    selected={r["event_id"] for r in read(root/"review_bridges.tsv")}
    selected.update(k for k,r in audits.items() if r["fix_id"]!="." or r["mechanism_tag"]=="tandem_intact")
    alternatives=[]
    for part in sorted((root/"project").glob("part*")):
        proj=json.loads(source(part/"project.json").read_text())
        for evt in proj["events"]:
            k=evt["event_id"]
            if k not in selected:
                continue
            r=audits[k]
            picks=json.loads(r["projection_ids"])
            ids=json.loads(r["transcript_ids"])
            for h in evt["hits"]:
                q=sum(b-a for a,b in h["query"])
                lengths=[sum(b-a for a,b in h["segments"][tid]) for tid in ids]
                if h["hit_id"] not in picks and (min(lengths)<30 or q/h["L"]<0.30 or h["identity"]<0.6):
                    continue
                introns=[[a[1],b[0]] for a,b in zip(h["cds"],h["cds"][1:])]
                between=sorted([min(a for a,b in blocks[t]),max(b for a,b in blocks[t])] for t in ids)
                gap=[[u[1],v[0]] for u,v in zip(between,between[1:])]
                te=masks["confirmed"]
                alternatives.append(dict(event_id=k,genes=",".join(json.loads(r["gene_ids"])),ref=h["ref"],
                    selected=h["hit_id"] in picks,valid=h["complete"] and not h["ptc"] and not h["fs"] and
                    all(x=="GT-AG" for x in h["motifs"]),frameshifts=h["fs"],ptc=h["ptc"],
                    aa_length=h["L"],query_aa=q,score=h["score"],identity=h["identity"],member_aa=lengths,
                    coding_te_bp=sum(te[a:b].count(1) for a,b in h["cds"]),
                    gap_te_in_intron_bp=sum(te[max(l,a):min(b,v)].count(1) for l,v in gap for a,b in introns),
                    cds0=h["cds"],hit_id=h["hit_id"]))
    write("placements.tsv",sorted(alternatives,key=lambda r:(r["genes"],not r["selected"],-r["score"])))
    # Independently read the published review-only GFF. Projected CDS may
    # introduce repeat sequence even when all original models have zero TE.
    fixes, parts = {}, defaultdict(list)
    with source(root/"result/proposed_fixes.gff3").open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c=line.rstrip().split("\t")
            a=dict(s.split("=",1) for s in c[8].split(";") if "=" in s)
            if c[2]=="gene":
                fixes[a["ID"]]=a["event_id"]
            if c[2]=="CDS":
                parts[a["Parent"]].append((int(c[3])-1,int(c[4])))
    warns=[]
    for fix,k in fixes.items():
        r=audits[k]
        members=json.loads(r["transcript_ids"])
        old={x for tid in members for a,b in blocks[tid] for x in range(a,b)}
        cds=parts[fix+".t"]
        new={x for a,b in cds for x in range(a,b)}
        chosen=[h for h in alternatives if h["event_id"]==k and h["selected"]]
        if (not new or len(chosen)!=1 or chosen[0]["cds0"]!=sorted([a,b] for a,b in cds)):
            raise ValueError("Draft not supported by selected projection "+k)
        hit=chosen[0]
        new_te=sorted(x for x in new-old if masks["confirmed"][x])
        intervals=[]
        for x in new_te:
            if intervals and x==intervals[-1][1]:
                intervals[-1][1]+=1
            else:
                intervals.append([x,x+1])
        warns.append(dict(event_id=k,genes=hit["genes"],label=r["label"],host=hit["ref"],
                          old_cds_bp=len(old),draft_cds_bp=len(new),added_bp=len(new-old),
                          lost_bp=len(old-new),added_te_bp=len(new_te),added_te_intervals0=intervals,
                          between_models_te_bp=sum(json.loads(r["intervening_te_bp"])),
                          between_te_in_intron_bp=hit["gap_te_in_intron_bp"],
                          transcript_state=r["transcript_state"],review="HOLD_TE_OVERLAP" if new_te else "REVIEW_ONLY"))
    write("draft_review.tsv",warns)
    stats=dict(drafts=len(warns),drafts_adding_te=sum(r["added_te_bp"]>0 for r in warns),
        job=os.environ["LSB_JOBID"],argv=sys.argv,started=start,ended=time.time(),seqid=seq,
        length=length,bases={k:m.count(1) for k,m in masks.items()},models=len(rows),max_cds_te=rows[0]["te_fraction"],
        overlap_models=sum(r["te_bp"]>0 for r in rows),ge50=sum(r["te_fraction"]>=.5 for r in rows),
        ge80=sum(r["te_fraction"]>=.8 for r in rows),discrepancies=sum(not r["match"] for r in rows),
        max_domain_positive_cds_te=max((r["te_fraction"] for r in rows if r["domain_pass"]=="true"),default=None),
        missing_models=sorted(set(models)-set(blocks)),review_models=len(models))
    Path("PARAMETERS.json").write_text(json.dumps(stats,indent=2)+"\n")
    write("INPUT_MANIFEST.tsv",list(inputs.values()))
    print(json.dumps(stats))


if __name__=="__main__":
    if not os.environ.get("LSB_JOBID") or Path(os.environ["CONDA_PREFIX"]).name!="liftoff_lb":
        raise SystemExit("LSF required")
    check(Path(sys.argv[1]).resolve(strict=True))
