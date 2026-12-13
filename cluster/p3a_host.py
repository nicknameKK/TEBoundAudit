"""Screen only the original NAU-RG proteome for outgroup projection to TAIR10."""
from collections import Counter, defaultdict
import json
import os
from pathlib import Path
import socket
import subprocess
import time
import tomllib

from benchmarks.tier1 import prepare as p
from cluster.chr_domains import PIN
from teboundaudit.common import orient
from teboundaudit.projection import validate_library


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def translations(src, proteins, genes, txs, out):
    bounds, models, parts, byseq = {}, {}, defaultdict(list), defaultdict(list)
    for f, attrs in p.gff(src["rg_genes"], {"gene","mRNA","CDS"}):
        pos = (f[0], f[6], int(f[3])-1, int(f[4]))
        if f[2] == "CDS":
            for tid in attrs["Parent"].split(","):
                parts[tid].append((*pos,f[7]))
        else:
            table = bounds if f[2]=="gene" else models
            key = attrs["ID"]
            require(key not in table, "duplicate feature "+key)
            table[key] = pos
            if table is models:
                byseq[f[0]].append(key)
    require(len(bounds)==54221 and set(bounds)==set(genes), "NAU-RG gene roster")
    require(set(proteins)==set(txs)==set(parts)==set(models), "raw protein / mRNA / CDS roster mismatch")
    checks, bad, contigs = [], {}, {}
    for seq, _, dna in p.fasta(src["rg_genome"]):
        contigs[seq] = len(dna)
        for tid in byseq.pop(seq, []):
            gid = txs[tid][0]
            ref, strand, a, b = models[tid]
            gref, gs, u, v = bounds[gid]
            require((gref,gs)==(ref,strand) and strand in "+-" and 0<=u<=a<b<=v<=len(dna), tid)
            order = sorted(parts[tid],key=lambda x:x[2])
            require(all(j[3]<=k[2] for j,k in zip(order,order[1:])), "overlapping CDS "+tid)
            chunks, size, flags = [], 0, []
            for c,s,i,j,phase in (order if strand=="+" else reversed(order)):
                require((c,s)==(ref,strand) and a<=i<j<=b, "bad CDS "+tid)
                if phase!=str((-size)%3):
                    flags.append("phase_mismatch")
                chunks.append(orient(dna[i:j],strand))
                size += j-i
            coding = "".join(chunks)
            if size%3:
                flags.append("partial_codon")
            pep = "".join(p.GENETIC_CODE.get(coding[k:k+3],"X")
                          for k in range(0,size-2,3)).removesuffix("*")
            if pep!=proteins[tid]:
                flags.append("translation_mismatch")
            if flags:
                bad[tid] = set(flags)
            checks.append([tid,gid,seq,strand,len(order),size,p.digest(coding),p.digest(pep),
                           p.digest(proteins[tid]),",".join(sorted(set(flags))) or "MATCH"])
    require(not byseq and len(checks)==len(proteins) and set(contigs)=={f"Chr{i}" for i in range(1,10)},
            "incomplete NAU-RG source")
    p.table(out/"translation_check.tsv",
            "protein_id gene_id seqid strand segments cds_bp cds_sha256 translated_sha256 source_sha256 status".split(),
            checks)
    return bad,contigs


def main():
    require(os.environ.get("LSB_JOBID") and 12<=int(os.environ["LSB_DJOB_NUMPROC"])<=16,"LSF resources")
    out = Path("host")
    out.mkdir()
    sources = p.sources(Path.home())
    keys = ("rg_genome","rg_genes","rg_translation_check_only","hmmsearch","viridiplantae","tir")
    src = {k:sources[k].resolve(strict=True) for k in keys}
    pins = dict(p.SOURCE_LOCK,**PIN)
    hashes = {k:p.sha(f) for k,f in src.items()}
    p.table(out/"INPUT_MANIFEST.tsv",["role","path","bytes","sha256","expected_sha256"],
            [[k,f,f.stat().st_size,hashes[k],pins[k]] for k,f in src.items()])
    require(all(hashes[k]==pins[k] for k in keys), "pinned input changed")
    cfg = tomllib.loads(Path("config/defaults.toml").read_text())
    cutoff = cfg["overlap"]["domain_i_evalue_max"]
    meta = dict(job=os.environ["LSB_JOBID"],host=socket.gethostname(),started=time.time(),
                revision=Path("REVISION").read_text().strip(),config_sha256=p.sha(Path("config/defaults.toml")),
                phase1_script_sha256=p.sha(Path(p.__file__)),commands=[],cutoff=cutoff)
    p.write_json(out/"PARAMETERS.json",meta)
    headers,proteins = {},{}
    raw = out/"naurg_for_screen.faa"
    with raw.open("x") as handle:
        for pid,header,aa in p.fasta(src["rg_translation_check_only"]):
            headers[pid] = header
            seq = proteins[pid] = aa.removesuffix("*")
            require(seq and pid.startswith("Chr") and "Arabidopsis" not in header,"non-RG or empty "+pid)
            handle.write(f">{pid}\n{seq}\n")
    genes,txs = p.annotations(src["rg_genes"])
    bad,contigs = translations(src,proteins,genes,txs,out)
    print("CDS checked",len(proteins),"quarantined",len(bad),flush=True)
    hits,per_db = defaultdict(list),{}
    for name in ("viridiplantae","tir"):
        target = out/(name+".domtblout")
        cmd = [str(src["hmmsearch"]),"--cpu","10","--noali","--domtblout",str(target),str(src[name]),str(raw)]
        meta["commands"].append(cmd)
        p.write_json(out/"PARAMETERS.json",meta)
        with (out/(name+".log")).open("x") as log:
            subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
        parsed = p.read_domains(target,proteins,cutoff)
        per_db[name] = len(parsed)
        for pid,v in parsed.items():
            hits[pid].extend(v)
        print(name,per_db[name],"unique proteins with hits",flush=True)
    # Preserve whole-gene quarantine and sequence-copy blocks before considering
    # translation mismatches. Re-elect the longest eligible representative last.
    detail,review,reasons = p.classify(proteins,headers,genes,txs,hits)
    elected = {}
    for pid in sorted(proteins,key=lambda k:(-len(proteins[k]),k)):
        gid = detail[pid][0]
        reasons[pid].discard("alternative_isoform")
        reasons[pid].update(bad.get(pid,()))
        if not reasons[pid]:
            if gid in elected:
                reasons[pid].add("alternative_isoform")
            else:
                elected[gid] = pid
    keep,exclude,manual = [],[],[]
    fields = ("protein_id gene_id transcript_id length_aa sequence_sha256 reason keywords "
              "domains_1based_inclusive domestication_review").split()
    clean = out/"clean_host_naurg.faa"
    with clean.open("x") as f, (out/"domestication_review.faa").open("x") as rev:
        for pid,seq in sorted(proteins.items()):
            gid,tx,terms = detail[pid]
            row = [pid,gid,tx,len(seq),p.digest(seq),",".join(sorted(reasons[pid])) or "retained",
                   terms,",".join(hits.get(pid,[])) or ".",int(gid in review)]
            if gid in review:
                manual.append(row)
                rev.write(f">{pid}\n{seq}\n")
            if reasons[pid]:
                exclude.append(row)
            else:
                require(txs[pid][0]==gid and pid not in hits and pid not in bad and terms==".",pid)
                keep.append(row)
                f.write(f">{pid}\n{seq}\n")
    for name,rows in [("kept_proteins",keep),("excluded_proteins",exclude),("domestication_review",manual)]:
        p.table(out/(name+".tsv"),fields,rows)
    require(keep and hits and len(keep)==len(elected) and len(keep)+len(exclude)==len(proteins),"invalid screen")
    prov = dict(species="Raphanus sativus",assembly="NAU-RG",accession="RG",release="NAU-RG T2T original EVM",
                method="Phase 1 linked keywords and all REXdb domains, source CDS translation check",
                source=str(src["rg_translation_check_only"]),source_sha256=hashes["rg_translation_check_only"],
                annotation_sha256=hashes["rg_genes"],genome_sha256=hashes["rg_genome"],
                clean_sha256=p.sha(clean),te_screened=True,domain_i_evalue_max=cutoff,
                hmm_sha256={k:hashes[k] for k in per_db},hmmsearch_sha256=hashes["hmmsearch"],
                isoform="longest passing per gene, tie by protein ID",source_records=len(proteins),
                kept=len(keep),excluded=len(exclude),domestication_review_records=len(manual),
                tables={x.name:p.sha(x) for x in sorted(out.glob("*.tsv"))})
    p.write_json(out/"provenance.json",prov)
    ids,_ = validate_library(clean,out/"provenance.json",{"species":"Arabidopsis thaliana","events":[]})
    require(ids==set(elected.values()) and all(p.sha(src[k])==hashes[k] for k in keys),"source or ledger drift")
    meta["completed"] = time.time()
    p.write_json(out/"PARAMETERS.json",meta)
    report = dict(status="PASS",source_proteins=len(proteins),source_genes=len(genes),contigs=contigs,
                  translation_pass=len(proteins)-len(bad),translation_excluded=len(bad),
                  db_positive=per_db,any_domain=len(hits),keyword_positive=sum(x[2]!="." for x in detail.values()),
                  reasons_nonexclusive=Counter(x for rs in reasons.values() for x in rs),
                  kept=len(keep),excluded=len(exclude),domestication_review=len(manual),
                  selected_distinct_genes=len(elected),clean_sha256=prov["clean_sha256"])
    p.write_json(out/"summary.json",report)
    print(json.dumps(report),flush=True)


if __name__=="__main__":
    main()
