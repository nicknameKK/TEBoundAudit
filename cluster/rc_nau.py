"""Selective independent rc1 replay on the officially accepted a6 splits only."""
from pathlib import Path
import csv
import json
import os
import sys
import tomllib
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack

import pysam
from teboundaudit.common import digest, table, readtsv, dump, load, encoded
from teboundaudit.features import analyze
from teboundaudit.triage import decide, annotate_review, SPLIT, REF_COLUMNS
from teboundaudit.support import Support

csv.field_size_limit(64<<20)
BASE=Path("/gss1/home/radishlab6014/workstation/TEBoundAudit/runs")
PREV=BASE/"a5.5Zr0SRl6"
SEALED=BASE/"a6seal.HpnJouBj/review"
OUT=Path("nau")


def check(ok,why):
    if not ok:
        raise ValueError(why)


def run():
    OUT.mkdir()
    cfg=tomllib.loads(Path("config/defaults.toml").read_text())
    manifest=SEALED/"SHA256SUMS.txt"
    check(digest(manifest)=="bd5e0aadeee1d5d05b12e0c8e48d7806947686c6935554d4cc00901b8526ce8a","a6 lock")
    pin={name.removeprefix("./"):value for value,name in
         (line.split("  ",1) for line in manifest.read_text().splitlines())}
    records=[]
    def verify(p,h):
        check(p.is_file() and digest(p)==h,str(p))
        records.append(dict(path=str(p),bytes=p.stat().st_size,sha256=h))
        return p
    def sealed(name):
        return verify(SEALED/name,pin[name])
    old=tomllib.loads(sealed("config/defaults.toml").read_text())
    old["repeats"]["include_classes"].append("MITE")
    check(cfg==old,"non-MITE parameter changes")
    all_events={r["event_id"]:r for r in readtsv(sealed("genome/B/audit.tsv"))}
    roster={e:r for e,r in all_events.items() if r["label"]==SPLIT}
    check(len(roster)==8 and len(all_events)==46718,"unexpected a6 B roster")
    lock={Path(r["path"]):r["sha256"] for r in readtsv(sealed("replay/INPUT_MANIFEST.tsv"))}
    libs=list(readtsv(sealed("replay/libraries.tsv")))
    check(len(libs)==len({r["sample"] for r in libs})==13,"wrong library roster")
    raw=[Path(r[k]) for r in libs for k in ("bam","bai")]
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda p:verify(p,lock[p]),raw))
    print("13 BAMs and indices verified",flush=True)
    results,checks,refs,review,counts=[],[],[],[],[]
    modes={r["sample"]:r["library_strand"] for r in libs}
    with ExitStack() as stack:
        handles=[(r["sample"],stack.enter_context(pysam.AlignmentFile(r["bam"],"rb",require_index=True)),
                  r["library_strand"]) for r in libs]
        for n in range(1,10):
            chrom="Chr"+str(n)
            src=PREV/chrom
            ids={e for e,r in roster.items() if r["seqid"]==chrom}
            def original(rel):
                path=src/rel
                return verify(path,lock[path])
            def selected(rel):
                return {e["event_id"]:e for e in load(original(rel))["events"] if e["event_id"] in ids}
            scan=selected("refined/scan.json")
            proj=selected("refined/project.json")
            check(ids==scan.keys()==proj.keys(),"projection/scan coverage "+chrom)
            domains=[original("domains/"+nm+".domtblout") for nm in ("viridiplantae","tir")]
            counts.append(dict(seqid=chrom,events=sum(r["seqid"]==chrom for r in all_events.values()),
                               a6_split=len(ids)))
            if not ids:
                continue
            before={(r["event_id"],r["sample"]):r for r in readtsv(sealed(chrom+"/B/result/draft_support.tsv"))
                    if r["event_id"] in ids}
            with Support(cfg,bam=[r["sample"]+"="+r["bam"] for r in libs],library_strand=modes,
                         domains=domains,input_digests=lock) as support:
                for e in sorted(ids):
                    a=roster[e]
                    obj=analyze(scan[e],proj[e],support,cfg)[0]
                    res,draft=decide(obj,cfg)
                    check(res["label"]==SPLIT and draft,"a6 structural split not reproduced "+e)
                    write,rows=annotate_review(obj,res,draft,handles,cfg,checks,ref_rows=refs)
                    for row in rows:
                        oldrow=before.pop((e,row["sample"]))
                        match=all(oldrow[k]==str(encoded(row[k])) for k in oldrow)
                        review.append(dict(**row,a6_columns_identical=match))
                        check(match,"different RNA support "+e+" "+row["sample"])
                    check(len(rows)==13,"incomplete support review")
                    results.append(dict(event_id=e,seqid=chrom,gene_ids=obj["f"]["gene_ids"],
                        bridge_ref=draft["ref"],a6_label=a["label"],rc_label=res["label"],
                        rc_reason=res["reason_code"],a6_draft_review=a["draft_review"],
                        rc_draft_review=res["draft_review"],a6_samples=json.loads(a["draft_rna_samples"]),
                        rc_samples=res["draft_rna_samples"],support_count=len(res["draft_rna_samples"]),
                        independent_split_refs=[r["ref"] for r in refs if r["event_id"]==e],
                        protected=res["protected"],flags=res["evidence_flags"],writable=write,
                        unchanged=res["label"]==a["label"] and res["draft_review"]==a["draft_review"]
                           and res["draft_rna_samples"]==json.loads(a["draft_rna_samples"])
                           and write==(a["fix_id"]!=".")))
            check(not before,"missing sample rows")
            print(chrom,len(ids),"reviewed",flush=True)
    table(OUT/"by_chromosome.tsv",counts)
    table(OUT/"splits.tsv",results)
    table(OUT/"draft_support.tsv",review)
    table(OUT/"independent_split_refs.tsv",refs,REF_COLUMNS)
    table(OUT/"original_splice_conflicts.tsv",checks)
    table(OUT/"INPUT_MANIFEST.tsv",sorted(records,key=lambda r:r["path"]))
    unchanged=sum(r["unchanged"] for r in results)
    passed=unchanged==len(results)==8 and len(review)==104
    dump(OUT/"summary.json",dict(status="PASS" if passed else "REVIEW",chromosomes=len(counts),
         unchanged=unchanged,reviewed=len(results),sample_rows=len(review),a6_B_events=len(all_events),
         job=os.getenv("LSB_JOBID"),scope="a6 B split-only replay on archived NAU-RG windows, fresh BAM and domain review"))
    (OUT/"SHA256SUMS.txt").write_text("".join(digest(p)+"  "+p.name+"\n" for p in sorted(OUT.iterdir())))
    check(passed,"review required before expanding")


if __name__=="__main__":
    run()
