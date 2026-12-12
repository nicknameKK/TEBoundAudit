"""One miniprot invocation per isolated window. Rebuild amino-acid sets from cg."""
from collections import Counter
import hashlib
import json
import csv
from contextlib import ExitStack
from .common import encoded, seqpart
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
    mapped = 0
    for line in lines:
        if line.startswith("##PAF\t"):
            p = line.rstrip().split("\t")[1:]
            seen[p[0]] += 1
            h = None
            paf = p if p[4] != "*" else None
            mapped += int(paf is not None)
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
    if mapped != len(hits):
        raise ValueError("PAF and mRNA counts differ")
    for h in hits:
        if not h["cds"]:
            raise ValueError("Missing projected CDS")
        ops = [(int(n),k) for n,k in re.findall(r"(\d+)([MIDFGNUV])",h["cigar"])]
        dq = sum(n if k in "MI" else int(k in "GUV") for n,k in ops)
        dt = sum(n*3 if k in "MD" else (0 if k=="I" else n) for n,k in ops)
        if dq!=h["qe"]-h["qs"] or dt!=h["b"]-h["a"]:
            raise ValueError("PAF endpoints disagree with CIGAR")
        h["cds"].sort()
        status = orf(dict(e, strand=h["strand"]), h["cds"])
        h.update(complete=status["complete"],motifs=status["motifs"])
        seg = {t["id"]: [] for g in e["genes"] for t in g["transcripts"]}
        eligible = [t for g in e["genes"] for t in g["transcripts"]
                    if intersect(h["cds"], t["cds"])]
        aa = []
        first = h["a"] if h["strand"] == "+" else h["b"]-1
        for q,bases in codons(h["cigar"],h["qs"],first,h["strand"]):
            if q >= h["qe"]:
                raise ValueError("CIGAR exceeds query range")
            aa.append([q,q+1])
            # Majority rule assigns a split codon to at most one adjacent member.
            for t in eligible:
                if sum(any(l<=x<r for l,r in t["cds"]) for x in bases) >= 2:
                    seg[t["id"]].append([q,q+1])
        h["query"] = union(aa)
        h["segments"] = {k:union(v) for k,v in seg.items()}
    return hits, seen


def validate_library(path, provenance, scan):
    prov = load(provenance)
    if (prov.get("te_screened") is not True or not re.fullmatch("[0-9a-f]{64}",prov.get("source_sha256",""))
            or prov.get("clean_sha256") != digest(path) or not prov.get("release") or not prov.get("method")
            or not prov.get("assembly") or prov.get("source_sha256")==scan.get("genome_sha256")):
        raise ValueError("Missing non-TE screen or incorrect library checksum")
    def species(x):
        return " ".join(x.replace("_"," ").lower().split()[:2])
    if not prov.get("species") or not scan["species"] or species(prov["species"]) == species(scan["species"]):
        raise ValueError("Cross-species protein source required")
    folder = Path(provenance).parent
    tables = prov.get("tables",{})
    for filename in ("kept_proteins.tsv","excluded_proteins.tsv"):
        if tables.get(filename) != digest(folder/filename):
            raise ValueError("Invalid host filter table checksum")
    kept = list(readtsv(folder/"kept_proteins.tsv"))
    excluded = list(readtsv(folder/"excluded_proteins.tsv"))
    retained = {r["protein_id"]:r["sequence_sha256"] for r in kept}
    removed = {r["protein_id"] for r in excluded}
    if (len(kept)!=len(retained) or len(excluded)!=len(removed) or removed.intersection(retained)
            or len(kept)+len(excluded)!=prov["source_records"]):
        raise ValueError("Incomplete or duplicate protein provenance")
    ids = []
    for pid,sequence in fasta(path):
        if not sequence or retained.get(pid)!=hashlib.sha256(sequence.encode("ascii")).hexdigest():
            raise ValueError("Untraced protein in external library: "+pid)
        ids.append(pid)
    if set(ids)!=set(retained):
        raise ValueError("Clean library and retention table differ")
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Missing or duplicate protein identifier")
    target_ids = {t["id"] for e in scan["events"] for g in e["genes"] for t in g["transcripts"]}
    if target_ids.intersection(ids):
        raise ValueError("Target transcript IDs found in query library")
    return set(ids), prov


def partition(events, index, count):
    if not 0 <= index < count:
        raise ValueError("Require 0 <= shard-index < shard-count")
    return events[index::count]


def write_command(log, argv, kind, event_id=None):
    print(json.dumps(dict(event_id=event_id, kind=kind, argv=argv), separators=(",",":")),
          file=log, flush=True)


def run_window(e, raw, cmd, lib, ids, c, log, core=False):
    k = e["event_id"]
    name = k + (".core" if core else "")
    win = raw/(name+".fa")
    win.write_text(">"+k+"\n"+e["dna"]+"\n")
    argv = [*cmd,str(win),str(lib)]
    write_command(log,argv,"core" if core else "window",k)
    file = raw/(name+".gff3")
    with open(file,"wb") as out, open(raw/(name+".log"),"wb") as err:
        subprocess.run(argv, stdin=subprocess.DEVNULL, stdout=out, stderr=err, check=True)
    with open(file) as f:
        hits, seen = parse(f,e)
    with open(file,"rb") as src, gzip.open(str(file)+".gz","wb",compresslevel=3) as dst:
        shutil.copyfileobj(src,dst)
    file.unlink()
    if set(seen) - ids:
        raise ValueError("Unexpected query identifiers")
    capped = [q for q,v in seen.items() if v >= min(c["N"],c["outn"])]
    status = "incomplete" if set(seen) != ids else "capped" if capped else "complete"
    for h in hits:
        h["window_kind"] = "core" if core else "window"
        if core:
            h["hit_id"] += ".core"
    return hits,dict(status=status, queries_seen=len(seen), capped=capped, total_hits=len(hits))


def relevant(e, hits, H):
    aligned, neighbor = [], False
    for h in hits:
        if h["strand"] != e["strand"]:
            continue
        if any(intersect(h["cds"],t["cds"]) for g in e["genes"] for t in g["transcripts"]):
            aligned.append(h)
        elif h["identity"] >= H["min_aa_identity"] and length(h["query"]) >= H["min_anchor_aa"]:
            neighbor = True
    return aligned,neighbor


def core_check(e, core_hits, audit, H):
    # A clipped window may veto absence, never nominate a corrected boundary.
    aligned, neighbor = relevant(e, core_hits, H)
    if audit["status"] != "complete":
        return "unresolved"
    return "host_overlap" if aligned else "competitor" if neighbor else "clear"


def search_event(e,raw,cmd,lib,ids,c,H,log,recheck_empty):
    """One full-library window search, with an optional absence veto on its core."""
    hits, audit = run_window(e,raw,cmd,lib,ids,c,log)
    aligned, neighbor = relevant(e,hits,H)
    core = []
    audit.update(core_result="not_run",core_queries=None,core_hits=None,core_status=None)
    if (recheck_empty and audit["status"] == "complete" and not aligned
            and neighbor and len(e["genes"]) == 1):
        sub = dict(e,offset=e["start0"],dna=seqpart(e,e["start0"],e["end0"]))
        core, ca = run_window(sub,raw,cmd,lib,ids,c,log,core=True)
        result = core_check(e,core,ca,H)
        audit.update(core_result=result,core_queries=ca["queries_seen"],
                     core_hits=len(core),core_status=ca["status"],core_capped=ca["capped"])
        neighbor = result != "clear"
    audit.update(event_id=e["event_id"],off_locus=neighbor,aligned_hits=len(aligned))
    return hits,core,aligned,audit


def write_hits(hits, writers):
    for h in hits:
        writers[0].writerow([encoded(v) for v in h.values()])
        for a,b in h["cds"]:
            writers[1].writerow([h["event_id"],h["hit_id"],a,b])
        for tid,qs in h["segments"].items():
            writers[2].writerow([h["event_id"],h["hit_id"],tid,h["ref"],encoded(qs),length(qs)])


def project(args, st):
    scan = st.previous(args.scan, "scan.json")
    lib = Path(args.proteins).resolve()
    st.record(lib, args.provenance)
    ids, prov = validate_library(lib, args.provenance, scan)
    st.record(*(Path(args.provenance).parent/name for name in ("kept_proteins.tsv","excluded_proteins.tsv")))
    table(st.out/"reference_provenance.tsv",[prov])
    mp = shutil.which(args.miniprot)
    if not mp:
        raise ValueError("miniprot not available")
    st.record(mp)
    c = st.cfg["miniprot"]
    cmd = [mp,*options(c, args.threads or c["threads"])]
    ver = cmd + ["--version"]
    idx, count = args.shard_index, args.shard_count
    events = partition(scan["events"],idx,count)
    scan_sha = st.files[(Path(args.scan)/"scan.json").resolve()]["sha256"]
    del scan
    raw = st.out/"raw"
    raw.mkdir()
    stream = st.out/"project_commands.jsonl"
    st.params.update(query_count=len(ids), commands_path=stream.name, shard_index=idx, shard_count=count)
    H = st.cfg["homology"]
    windows = []
    with ExitStack() as stack:
        log = stack.enter_context(stream.open("x",encoding="utf8"))
        write_command(log,ver,"version")
        version = subprocess.check_output(ver, text=True).strip()
        if version != c["version"]:
            raise ValueError("Unexpected miniprot version "+version)
        st.params.update(miniprot_version=version)
        writers = [csv.writer(stack.enter_context((st.out/name).open("x",encoding="utf8",newline="")),
                              delimiter="\t",lineterminator="\n")
                   for name in ("hits.tsv","projected_exons.tsv","query_segments.tsv")]
        writers[1].writerow(["event_id","hit_id","start0","end0"])
        writers[2].writerow(["event_id","hit_id","transcript_id","ref","query_intervals","residues"])
        header = False
        dest = stack.enter_context((st.out/"project.json").open("x",encoding="utf8"))
        dest.write('{"scan_sha256":"'+scan_sha+'","query_sha256":"'+prov["clean_sha256"]+'","events":[')
        for i,e in enumerate(events):
            k = e["event_id"]
            hits,core,aligned,audit = search_event(e,raw,cmd,lib,ids,c,H,log,args.recheck_empty)
            for batch in (hits,core):
                if batch and not header:
                    writers[0].writerow(batch[0].keys())
                    header = True
                write_hits(batch,writers)
            windows.append(audit)
            if i:
                dest.write(",\n")
            json.dump(dict(audit,hits=aligned),dest,separators=(",",":"))
            print("projected",i+1,k,len(hits),audit["status"],audit["core_result"],flush=True)
        if not header:
            writers[0].writerow(["event_id","hit_id"])
        dest.write("]}\n")
    table(st.out/"windows.tsv",windows)
    st.params.update(commands_sha256=digest(stream),windows=len(events),
                     core_rechecks=sum(r["core_result"]!="not_run" for r in windows))
