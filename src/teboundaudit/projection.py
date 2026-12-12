"""One miniprot invocation per isolated window. Rebuild amino-acid sets from cg."""
from collections import Counter
import gzip
import os
from pathlib import Path
import re
import shutil
import subprocess
from .common import attrs, digest, dump, fasta, intersect, length, load, orf, table, union, readtsv


def options(c, threads):
    if not c["gff"] or not c["isolate_event_windows"] or not c["unmapped_queries"]:
        raise ValueError("Window isolation, --gff and -u are required")
    if not 1 <= threads <= min(20, int(os.getenv("LSB_DJOB_NUMPROC", "20"))):
        raise ValueError("Thread budget exceeded")
    return ["-t",str(threads),"-T",str(c["genetic_code"]),"-j",str(c["splice_model"]),
            "-e",str(c["extension_bp"]),"-p",str(c["p"]),"-G",str(c["G"]),"-N",str(c["N"]),
            *[f"--{x}={c[x]}" for x in ("outn","outs","outc")],"--gff","-u"]


def codons(cigar, q, x, strand):
    """Yield query index and forward-genome coding bases; indels don't inflate coverage."""
    sign = 1 if strand == "+" else -1
    ops = re.findall(r"(\d+)([MIDFGNUV])", cigar)
    if not ops or "".join(n+k for n,k in ops) != cigar:
        raise ValueError(f"Unrecognized miniprot CIGAR {cigar}")
    for num, k in ops:
        n = int(num)
        if k == "M":
            for _ in range(n):
                yield q, [x,x+sign,x+sign*2]
                q += 1
                x += sign*3
        elif k == "I":
            q += n
        elif k in "UV":
            l = 1 if k == "U" else 2
            yield q, [x+sign*i for i in (*range(l), *range(n-3+l,n))]
            q += 1
            x += sign*n
        elif k == "G":
            q += 1
            x += sign*n
        else:
            x += sign*n*(3 if k == "D" else 1)


def parse(lines, e):
    hits, seen, paf, h = [], Counter(), None, None
    for line in lines:
        if line.startswith("##PAF\t"):
            p = line.rstrip().split("\t")[1:]
            seen[p[0]] += 1
            h = None
            paf = p if p[4] != "*" else None
            continue
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip().split("\t")
        at = attrs(cols[8])
        if cols[2] == "mRNA":
            if not paf or paf[5] != e["event_id"] or paf[0] != at["Target"].split()[0]:
                raise ValueError("Unpaired PAF/mRNA")
            tags = {v.split(":")[0]:v.split(":",2)[2] for v in paf[12:]}
            h = dict(event_id=e["event_id"],hit_id=e["event_id"]+"."+at["ID"],ref=paf[0],
                     L=int(paf[1]),qs=int(paf[2]),qe=int(paf[3]),strand=paf[4],
                     a=int(paf[7])+e["offset"],b=int(paf[8])+e["offset"],
                     score=int(tags["AS"]),identity=int(paf[9])/max(1,int(paf[10])),
                     fs=int(tags["fs"]),ptc=int(tags["st"]),cigar=tags["cg"],cds=[],targets=[])
            hits.append(h)
        elif cols[2] == "CDS":
            if not h or h["hit_id"] != e["event_id"]+"."+at["Parent"]:
                raise ValueError("Orphan projected CDS")
            h["cds"].append([int(cols[3])-1+e["offset"],int(cols[4])+e["offset"]])
            h["targets"].append(at.get("Target","."))
    for h in hits:
        h["cds"].sort()
        status = orf(e, h["cds"])
        h.update(complete=status["complete"],motifs=status["motifs"])
        seg = {t["id"]: [] for g in e["genes"] for t in g["transcripts"]}
        aa = []
        first = h["a"] if h["strand"] == "+" else h["b"]-1
        for q,bases in codons(h["cigar"],h["qs"],first,h["strand"]):
            if q >= h["qe"]:
                raise ValueError("CIGAR exceeds query range")
            aa.append([q,q+1])
            # Majority rule assigns a split codon to at most one adjacent member.
            for g in e["genes"]:
                for t in g["transcripts"]:
                    if sum(any(l<=x<r for l,r in t["cds"]) for x in bases) >= 2:
                        seg[t["id"]].append([q,q+1])
        h["query"] = union(aa)
        h["segments"] = {k:union(v) for k,v in seg.items()}
    return hits, seen


def validate_library(path, provenance, scan):
    prov = load(provenance)
    if not prov.get("te_screened") or not prov.get("source_sha256") or prov.get("clean_sha256") != digest(path):
        raise ValueError("Missing non-TE screen or incorrect library checksum")
    def species(x):
        return " ".join(x.replace("_"," ").lower().split()[:2])
    if not prov.get("species") or not scan["species"] or species(prov["species"]) == species(scan["species"]):
        raise ValueError("Cross-species protein source required")
    ids = [k for k,s in fasta(path) if s]
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Missing or duplicate protein identifier")
    target_ids = {t["id"] for e in scan["events"] for g in e["genes"] for t in g["transcripts"]}
    if target_ids.intersection(ids):
        raise ValueError("Target transcript IDs found in query library")
    return set(ids), prov


def project(args, st):
    scan = st.previous(args.scan, "scan.json")
    lib = Path(args.proteins).resolve()
    st.record(lib, args.provenance)
    ids, prov = validate_library(lib, args.provenance, scan)
    table(st.out/"reference_provenance.tsv",[prov])
    mp = shutil.which(args.miniprot)
    if not mp:
        raise ValueError("miniprot not available")
    st.record(mp)
    c = st.cfg["miniprot"]
    cmd = [mp,*options(c, args.threads or c["threads"])]
    ver = cmd + ["--version"]
    st.params["commands"].append(ver)
    version = subprocess.check_output(ver, text=True).strip()
    if version != c["version"]:
        raise ValueError("Unexpected miniprot version "+version)
    st.params.update(miniprot_version=version, query_count=len(ids))
    rows, exons, segments, results = [], [], [], []
    raw = st.out/"raw"
    raw.mkdir()
    for i,e in enumerate(scan["events"]):
        k = e["event_id"]
        win = raw/(k+".fa")
        win.write_text(">"+k+"\n"+e["dna"]+"\n")
        argv = [*cmd,str(win),str(lib)]
        st.params["commands"].append(argv)
        dump(st.out/"PARAMETERS.json", st.params)
        file = raw/(k+".gff3")
        with open(file,"wb") as out, open(raw/(k+".log"),"wb") as err:
            subprocess.run(argv, stdin=subprocess.DEVNULL, stdout=out, stderr=err, check=True)
        with open(file) as f:
            hits, seen = parse(f,e)
        with open(file,"rb") as src, gzip.open(str(file)+".gz","wb",compresslevel=3) as dst:
            shutil.copyfileobj(src,dst)
        file.unlink()  # only the temporary output after lossless compression
        if set(seen) - ids:
            raise ValueError("Unexpected query identifiers")
        capped = [k for k,v in seen.items() if v >= min(c["N"],c["outn"])]
        status = "incomplete" if set(seen) != ids else "capped" if capped else "complete"
        rows.extend(hits)
        for h in hits:
            for a,b in h["cds"]:
                exons.append(dict(event_id=k,hit_id=h["hit_id"],start0=a,end0=b))
            for tid,qs in h["segments"].items():
                segments.append(dict(event_id=k,hit_id=h["hit_id"],transcript_id=tid,
                                     ref=h["ref"],query_intervals=qs,residues=length(qs)))
        results.append(dict(event_id=k,hits=hits,status=status,queries_seen=len(seen),capped=capped))
        print("projected",i+1,k,len(hits),status,flush=True)
    table(st.out/"hits.tsv", rows)
    table(st.out/"projected_exons.tsv",exons)
    table(st.out/"query_segments.tsv",segments)
    table(st.out/"windows.tsv",[{k:v for k,v in r.items() if k!="hits"} for r in results])
    dump(st.out/"project.json",dict(scan_sha256=digest(Path(args.scan)/"scan.json"),events=results))
