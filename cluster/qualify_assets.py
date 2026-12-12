"""Read-only pairing of RG STAR outputs. No RNA data enters the 2A classifier."""
from collections import Counter,defaultdict
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys
import time
import pysam
from teboundaudit.common import checksums,digest,dump,readtsv,table

home=Path.home()
bt=home/"BrassiTrace"
full=bt/"results/radish_transfer/rg_t2t_rg_rnaseq_full_v1"
reference=home/"workstation/changeT2Tgenome/RG_T2T_reference/LB.fa"
out=Path("qualification")
files={}


def record(f,hash_file=True):
    p=Path(f).resolve(strict=True)
    files[p]=dict(path=p,bytes=p.stat().st_size,sha256=digest(p) if hash_file else None,
                  scope="file" if hash_file else "header+index probe only")
    return p


def embedded():
    stats=[]
    for assembly,path in [
        ("Chiifu3.1",bt/"data/brassica_rapa/Chiifu/Brara_Chiifu_V3.1.gff.gz"),
        ("Chiifu4.1",home/"reference_genome/白菜/Brapa_chiifu_v41_gene20230413.gff3.gz"),
        ("TAIR10.62",home/"reference_genome/At/Arabidopsis_thaliana.TAIR10.62.gff3.gz"),
        ("TAIR10.63",bt/"data/arabidopsis/TAIR10_EnsemblPlants63/Arabidopsis_thaliana.TAIR10.63.gff3.gz")]:
        count,te,keywords=Counter(),Counter(),0
        with gzip.open(record(path),"rt",errors="replace") as f:
            for line in f:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#"):
                    continue
                r=line.rstrip().split("\t")
                if len(r)!=9:
                    continue
                count[r[2]]+=1
                if re.search(r"transpos|retroelement|repeat|EDTA|helitron|LTR_|LINE_|SINE_",r[1]+" "+r[2],re.I):
                    te[r[1]+"/"+r[2]]+=1
                if re.search(r"transpos|retroelement|repeatmasker|helitron",r[8],re.I):
                    keywords+=1
        stats.append(dict(assembly=assembly,path=path,feature_counts=dict(count),repeat_source_type=dict(te),
                          attribute_hints=keywords))
    table(out/"gene_gff_checks.tsv",stats)


def run():
    embedded()
    if digest(record(reference))!="10de92de55f2628374fbdb7519f2faa59fecad7869cdfd4e27b84422d1666326":
        raise ValueError("Different RG genome")
    samples=list(readtsv(record(full/"evaluation/samples.tsv")))
    rows=list(readtsv(record("assets/RG_TRANSCRIPTS.tsv")))
    sj={Path(r["path"]):r for r in rows if r["kind"]=="STAR_SJ" and r["disposition"]=="RG_DICTIONARY_CANDIDATE"}
    sources=Counter()
    match=defaultdict(list)
    for r in rows:
        if r["kind"]!="BAM" or r["disposition"]!="RG_DICTIONARY_CANDIDATE":
            continue
        sources[r["log_or_programs"]]+=1
        if "star" not in r["log_or_programs"].lower() or r["index"]=="NO_USABLE_INDEX":
            continue
        for s in samples:
            if all(s[k] in r["read_files"].split(",") for k in ("R1","R2")):
                match[s["sample"]].append(r)
    pairs=[]
    for s in samples:
        sid=s["sample"]
        d=full/sid
        row=sj.get(d/"SJ.out.tab",{})
        ok=False
        n=0
        if row:
            record(row["path"])
            log=record(d/"Log.final.out").read_text()
            n=int(re.search(r"Number of input reads\s*\|\s*(\d+)",log)[1])
            ok=(n==int(s["input_pairs"]) and row["read_files"].split()==[s["R1"],s["R2"]]
                and Path(row["star_fasta"]).resolve()==reference.resolve()
                and row["sj_invalid_vs_RG"]=="0" and row["subset"]=="FULL_PATH_HINT")
        for r in match.get(sid,[{}]):
            probe=refs=first=None
            if r:
                with pysam.AlignmentFile(str(record(r["path"],False)), "rb",
                        index_filename=str(record(r["index"])),require_index=True) as bam:
                    refs=len(bam.references)
                    first=next(bam.fetch("Chr1"),None)
                    probe=bool(bam.check_index() and bam.header.to_dict().get("HD",{}).get("SO")=="coordinate"
                         and hashlib.sha256(str(bam.header).encode()).hexdigest()==r["header_sha256"] and first)
            pairs.append(dict(sample=sid,manifest_pairs=s["input_pairs"],star_input_pairs=n,
                        sj_full_source_ok=ok,sj=row.get("path"),sj_rows=row.get("sj_rows"),
                        indexed_bam=r.get("path"),index=r.get("index"),bam_header_sha256=r.get("header_sha256"),
                        seq_count=refs,chr1_index_probe=probe,same_reads=bool(r and ok),
                        input_r1=s["R1"],input_r2=s["R2"],decision="REVIEW_ONCE" if ok and probe else "WITHHOLD"))
    table(out/"RG_pairs.tsv",pairs)
    return dict(sample_names=len({s["sample"] for s in samples}),
                full_sj=len({r["sample"] for r in pairs if r["sj_full_source_ok"]}),
                matched_bam_sj=len({r["sample"] for r in pairs if r["decision"]=="REVIEW_ONCE"}),
                unique_input_pairs=sum(int(s["input_pairs"]) for s in samples),
                dictionary_bam_programs=dict(sources),sj_by_source=dict(Counter(str(path.parents[1]) for path in sj)))


if __name__=="__main__":
    if not os.getenv("LSB_JOBID") or Path(os.environ["CONDA_PREFIX"]).name!="liftoff_lb":
        raise SystemExit("Requires LSF in liftoff_lb")
    out.mkdir(exist_ok=False)
    shutil.copyfile(__file__,out/"qualify_assets.py")
    p=dict(start=time.time(),job=os.getenv("LSB_JOBID"),argv=sys.argv,
           limitations="BAM header + BAI and first Chr1 fetch only. Same reads are not independent. "
                       "Do not combine prefix with full or BAM counts with SJ counts. Strandedness requires validation.")
    try:
        p.update(run(),status="SUCCESS")
        print(json.dumps(p),flush=True)
    finally:
        dump(out/"PARAMETERS.json",dict(p,end=time.time()))
        table(out/"INPUT_MANIFEST.tsv",files.values())
        checksums(out)
