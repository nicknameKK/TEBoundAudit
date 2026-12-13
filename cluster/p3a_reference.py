"""Pin the Ensembl Plants 63 release and preserve the original nuclear FASTA keys."""
from pathlib import Path
import os
import json
import socket
from benchmarks.tier1 import prepare as p
from teboundaudit.projection import validate_library

GENOME = "80a13166003333ba4982b57abdb3d2b62037bc831f4da29ea378c1b776fff8e2"
HOST = "84976d307b77f1859bb68ec6ea91cf8c0a31f0b3a57b3a552fbce2cc2b89844a"


def main():
    genes = p.sources(Path.home())["col_genes"]
    source = genes.parent/"Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz"
    host = Path("review/host")
    ref = Path("reference")
    ref.mkdir()
    out = Path("review/reference")
    out.mkdir()
    paths = {"genome":(source,GENOME),"genes":(genes,p.SOURCE_LOCK["col_genes"]),
             "protein_queries":(host/"clean_host_naurg.faa",HOST)}
    manifest = []
    for name,(path,expected) in paths.items():
        digest = p.sha(path)
        if digest != expected:
            raise ValueError("source mismatch "+str(path))
        manifest.append([name,path.resolve(),path.stat().st_size,digest])
    p.table(out/"INPUT_MANIFEST.tsv",["role","path","bytes","sha256"],manifest)
    seqs,records = {},[]
    for name,header,seq in p.fasta(source):
        if name not in {"1","2","3","4","5","Mt","Pt"} or len(seq)==0:
            raise ValueError("unexpected reference ID "+name)
        if "TAIR10" not in header or f":{name}:1:{len(seq)}:" not in header:
            raise ValueError("assembly or length mismatch "+header)
        keep = name in "12345"
        records.append([name,len(seq),int(keep),p.digest(seq),header])
        if keep:
            seqs[name] = seq
    if set(seqs)!=set("12345") or len(records)!=7:
        raise ValueError("TAIR10 chromosome roster changed")
    p.table(out/"contigs.tsv",["seqid","bp","nuclear","sequence_sha256","original_header"],records)
    def emit(filename,seqs):
        path = ref/filename
        with path.open("x") as f:
            for k,v in sorted(seqs.items()):
                f.write(">"+k+"\n")
                for i in range(0,len(v),80):
                    f.write(v[i:i+80]+"\n")
        if {k:v for k,_,v in p.fasta(path)}!=seqs:
            raise ValueError("FASTA round trip failed")
        return p.sha(path)
    digests = {"Col-0.fa":emit("Col-0.fa",seqs),
               "slice.fa":emit("slice.fa",{"4":seqs["4"][:2000000]})}
    (out/"FASTA.sha256").write_text("".join(f"{v}  {k}\n" for k,v in digests.items()))
    txs = set()
    for f,attrs in p.gff(genes,{"gene","mRNA","CDS"}):
        if f[0] not in seqs:
            if f[0] not in ("Mt","Pt"):
                raise ValueError("unknown gene-annotation contig "+f[0])
            continue
        if not 1<=int(f[3])<=int(f[4])<=len(seqs[f[0]]):
            raise ValueError("annotation outside contig "+str(f))
        if f[2]=="mRNA":
            txs.add(attrs["ID"])
            txs.add(attrs["ID"].removeprefix("transcript:"))
    if not txs:
        raise ValueError("empty target mRNA roster")
    scan = dict(species="Arabidopsis thaliana",genome_sha256=GENOME,
                events=[{"genes":[{"transcripts":[{"id":t} for t in txs]}]}])
    ids,prov = validate_library(host/"clean_host_naurg.faa",host/"provenance.json",scan)
    if prov["species"]!="Raphanus sativus" or len(ids)!=53625:
        raise ValueError("host provenance drift")
    report = dict(job=os.environ["LSB_JOBID"],node=socket.gethostname(),assembly="TAIR10",release=63,
                  nuclear_bp=sum(map(len,seqs.values())),all_bp=sum(x[1] for x in records),
                  smoke="4:1-2000000",host_queries=len(ids),target_transcript_name_collisions=0,
                  ids=sorted(seqs),sha256=digests,status="PASS")
    p.write_json(out/"summary.json",report)
    print(json.dumps(report),flush=True)


if __name__=="__main__":
    main()
