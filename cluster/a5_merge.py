"""Validate and merge the nine paired NAU-RG audits. No inference-module imports.

Usage: python cluster/a5_merge.py RUN ORIGINAL_GFF3
Inputs are read-only. Re-running replaces only the files owned by this stage.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
from urllib.parse import unquote


CHROMS = tuple("Chr"+str(i) for i in range(1,10))
REFERENCE = "10de92de55f2628374fbdb7519f2faa59fecad7869cdfd4e27b84422d1666326"
HISTORICAL_COUNT = 54221  # Phase 0 inventory, never used as a validation threshold.
SW, SPLIT, TRUNC = "TE_SWALLOWED_EXON", "TE_SPLIT_GENE", "MASKING_TRUNCATED_GENE"
POS, AB = "GENUINE_TE_EXONIZATION", "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
LABELS = (SW,SPLIT,TRUNC,"PURE_TE_MISANNOTATED_AS_GENE",POS,"CLEAN_INTACT_BOUNDARY",AB)
MOVED = "outside_te_window_after_refinement"
OUT = "outside_te_window"
SCOPES = ("candidate", OUT, MOVED, "no_coding_transcript")
ARMS = ("A","B")
csv.field_size_limit(64 << 20)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def save(path,rows,fields):
    with path.open("x",encoding="utf8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_keys(actual, expected, description):
    missing = set(expected)-set(actual)
    extra = set(actual)-set(expected)
    if missing or extra:
        raise ValueError(f"{description}: missing={len(missing)} {sorted(missing)[:8]}, "
                         f"unexpected={len(extra)} {sorted(extra)[:8]}")


def attrs(text):
    result = {}
    for item in text.strip(";").split(";"):
        key,sep,value = item.partition("=")
        if sep:
            require(key not in result or key not in ("ID","Parent","Derives_from","status","event_id","draft_review"),
                    "duplicate GFF3 attribute "+key)
            result[key] = value
    return result


def gene_census(path):
    """Each raw gene is counted once, including genes without an accepted CDS."""
    genes = defaultdict(dict)
    by_id = {}
    opener = gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf8") as f:
        for i,line in enumerate(f,1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            require(len(fields)>=3,f"unreadable GFF3 feature on line {i}")
            if fields[2].lower()!="gene":
                continue
            require(len(fields)==9,f"malformed GFF3 gene on line {i}")
            seq, strand = fields[0],fields[6]
            gid = unquote(attrs(fields[8]).get("ID",""))
            a,b = int(fields[3])-1,int(fields[4])
            require(gid not in ("",".") and strand in ("+","-") and 0<=a<b,f"invalid gene on line {i}")
            require(gid not in by_id,f"duplicate GFF3 gene {gid} lines {by_id.get(gid)},{i}")
            by_id[gid] = i
            genes[seq][gid] = (a,b,strand)
    return dict(genes)


def event_key(seq,strand,members,genes):
    coords = [[g,genes[g][0],genes[g][1]] for g in members]
    payload = json.dumps([REFERENCE,seq,strand,coords],separators=(",",":"))
    return "E"+hashlib.sha256(payload.encode()).hexdigest()[:24]


def partition(seq,genes,owners,excluded,events,lineage):
    """Reconstruct child and parent identities from the original GFF3."""
    check_keys(owners,genes,seq+" gene_ownership vs GFF3")
    expected = {g:r for g,r in owners.items() if r["scope"]!="candidate"}
    check_keys(excluded,expected,seq+" exclusions")
    children,parents = defaultdict(list),defaultdict(list)
    for gid,r in owners.items():
        scope,e,p = r["scope"],r["event_id"],r["parent_event_id"]
        require(r["seqid"]==seq and (int(r["start0"]),int(r["end0"]),r["strand"])==genes[gid],
                "GFF3 coordinate/strand mismatch "+gid)
        require(scope in SCOPES and r["reason"]==("." if scope=="candidate" else scope),"bad scope/reason "+gid)
        if scope!="candidate":
            require(excluded[gid]==r, "inconsistent excluded gene "+gid)
        require((p!=".")==(scope in ("candidate",MOVED)), "unexpected parent assignment "+gid)
        if p!=".":
            parents[p].append(gid)
        children[e].append(gid)

    def canonical(e,members):
        strand = genes[members[0]][2]
        members.sort(key=genes.get,reverse=strand=="-")
        require(all(genes[g][2]==strand for g in members) and event_key(seq,strand,members,genes)==e,
                "noncanonical event "+e)
        return strand

    for p,members in parents.items():
        canonical(p,members)
    check_keys(events,{r["event_id"] for r in owners.values() if r["scope"]=="candidate"},seq+" events")
    check_keys(lineage,{r["event_id"] for r in owners.values() if r["parent_event_id"]!="."},seq+" lineage")
    states = Counter()
    for e,members in children.items():
        strand = canonical(e,members)
        first = owners[members[0]]
        scope,p = first["scope"],first["parent_event_id"]
        require(all((owners[g]["scope"],owners[g]["parent_event_id"])==(scope,p) for g in members),
                "mixed ownership "+e)
        require(scope=="candidate" or len(members)==1, "non-singleton exclusion "+e)
        if p==".":
            continue
        lin = lineage[e]
        require(lin["scope"]==scope and lin["parent_event_id"]==p
                and json.loads(lin["parent_gene_ids"])==parents[p],"inconsistent parent "+e)
        state = lin["local_repeat_state"]
        require(state in (("confirmed","uncertain_only") if scope=="candidate" else ("none",)),
                "unexpected repeat scope "+e)
        states[state] += 1
        for row in [lin]+([events[e]] if e in events else []):
            require(row["seqid"]==seq and row["strand"]==strand and json.loads(row["gene_ids"])==members
                    and int(row["start0"])==min(genes[g][0] for g in members)
                    and int(row["end0"])==max(genes[g][1] for g in members),"event span or order "+e)
    counts = Counter(r["scope"] for r in owners.values())
    stats = dict(gff_genes=len(genes),owned_genes=len(owners),candidate_genes=counts["candidate"],
                 excluded_genes=len(excluded),**{s:counts[s] for s in SCOPES[1:]},
                 parent_events=len(parents),refined_events=len(lineage),events=len(events),
                 confirmed=states["confirmed"],uncertain_only=states["uncertain_only"],
                 multi_gene_events=sum(len(children[e])>1 for e in events))
    return set(children),stats


class Inputs:
    """Verify the upstream stage digest of every TSV and GFF3 actually consumed."""
    def __init__(self):
        self.records = {}
        self.headers = {}
        self.sums = {}

    def record(self,path):
        if path not in self.records:
            self.records[path] = dict(path=str(path),bytes=path.stat().st_size,sha256=sha(path))
        return self.records[path]["sha256"]

    def verify(self,path):
        folder = path.parent
        if folder not in self.sums:
            checks = folder/"SHA256SUMS.txt"
            self.record(checks)
            items = {}
            for line in checks.read_text(encoding="utf8").splitlines():
                digest,rel = line.split("  ",1)
                rel = rel.removeprefix("./")
                require(rel not in items,"duplicate checksum "+str(checks)+" "+rel)
                items[rel] = digest
            self.sums[folder] = items
        require(self.record(path)==self.sums[folder].get(path.name),"upstream checksum mismatch "+str(path))
        return path

    def rows(self,path):
        with self.verify(path).open(encoding="utf8",newline="") as f:
            reader = csv.DictReader(f,delimiter="\t")
            fields = reader.fieldnames
            require(fields and len(fields)==len(set(fields)) and
                    self.headers.setdefault(path.name,fields)==fields,"inconsistent header "+str(path))
            for row in reader:
                require(None not in row and None not in row.values(),f"malformed row {path}:{reader.line_num}")
                yield row

    def index(self,path,key="event_id"):
        index = {}
        for r in self.rows(path):
            code = r[key]
            require(code not in (".","") and code not in index,f"invalid or duplicate {key} in {path}: {code}")
            index[code] = r
        return index


def drafts(path,seq,calls,output):
    """Check exactly the review-only hierarchy emitted by the GFF writer.

    The multipart CDS deliberately repeats its ID under the same transcript.
    """
    expected = {e:r for e,r in calls.items() if r["fix_id"]!="."}
    seen = set()
    lines = path.read_text(encoding="utf8").splitlines()
    require(lines and lines[0]=="##gff-version 3","missing draft header "+str(path))
    i = 1

    def feature(kind):
        nonlocal i
        require(i<len(lines), f"missing {kind} in {path}")
        row = lines[i].split("\t")
        i += 1
        require(len(row)==9 and row[:3]==[seq,"TEBoundAudit",kind] and row[6] in "+-"
                and 0<int(row[3])<=int(row[4]),f"unexpected {kind} in {path}:{i}")
        return (int(row[3]),int(row[4]),row[6]),attrs(row[8]),row[7]

    while i<len(lines):
        span,meta,_ = feature("gene")
        e = meta["event_id"]
        require(e in expected and e not in seen,"unexpected or duplicate GFF draft "+e)
        seen.add(e)
        r = expected[e]
        key = "review_"+e
        origin = [unquote(x) for x in meta["Derives_from"].split(",")]
        require(meta["ID"]==r["fix_id"]==key and meta["status"]=="review_only" and
                meta["draft_review"]==r["draft_review"]!="." and r["strand"]==span[2] and
                origin==json.loads(r["gene_ids"]) and r["protected"]=="false" and
                r["label"] in (SW,SPLIT,TRUNC),"unsafe proposed fix "+e)
        tx,attr,_ = feature("mRNA")
        require(tx==span and attr["ID"]==key+".t" and attr["Parent"]==key,"invalid draft mRNA "+e)
        exons,nt = [],0
        while i<len(lines) and lines[i].split("\t")[2:3]==["exon"]:
            exon,at,_ = feature("exon")
            cds,dt,phase = feature("CDS")
            require(exon==cds and exon[2]==span[2] and at["Parent"]==dt["Parent"]==key+".t"
                    and at["ID"]==key+".e"+str(len(exons)+1) and dt["ID"]==key+".cds"
                    and int(phase)==(-nt)%3,"invalid draft exon/CDS "+e)
            nt += exon[1]-exon[0]+1
            exons.append(exon[:2])
        blocks = sorted(exons)
        require(blocks and blocks[0][0]==span[0] and blocks[-1][1]==span[1] and nt%3==0
                and exons==blocks[::1 if span[2]=="+" else -1]
                and all(x[1]<y[0] for x,y in zip(blocks,blocks[1:])),"draft span/order/phase "+e)
    check_keys(seen,expected,str(path)+" drafts")
    if output is not None:
        for line in lines[1:]:
            print(line,file=output)
    return len(seen)


def check_models(rows,owners,events):
    seen = set()
    transcripts = defaultdict(list)
    for r in rows:
        e,g,t = r["event_id"],r["gene_id"],r["transcript_id"]
        require(e in events and owners[g]["event_id"]==e and (g,t) not in seen and t not in ("","."),
                "misassigned or duplicate model "+g+"/"+t)
        seen.add((g,t))
        transcripts[e].append(t)
    check_keys({g for g,t in seen},{g for g,r in owners.items() if r["scope"]=="candidate"},"model ownership")
    return transcripts


def reprojection(index,lineage):
    check_keys(index,lineage,"reprojection vs lineage")
    counts = Counter()
    for e,r in index.items():
        lin = lineage[e]
        chosen = (lin["scope"]=="candidate" and lin["local_repeat_state"]=="confirmed"
                  and r["old_status"]=="complete" and r["old_off_locus"]=="true" and int(r["old_aligned_hits"])==0)
        require(lin["parent_event_id"]==r["parent_event_id"] and lin["scope"]==r["scope"]
                and r["eligible"]==r["reprojected"]==str(chosen).lower()
                and r["new_status"]==lin["projection_status"] and r["new_aligned_hits"]==lin["retained_hits"],
                "inconsistent projection inventory "+e)
        if chosen:
            counts["attempted"] += 1
            full = (r["new_status"]=="complete" and r["queries_seen"]=="27307" and
                    (r["core_result"]=="not_run" or (r["core_status"]=="complete" and r["core_queries"]=="27307")))
            counts["complete"] += full
            counts["resolved"] += bool(full and r["effective_status"]=="complete")
    return dict(reprojected=counts["attempted"],reprojection_complete=counts["complete"],
                reprojection_resolved=counts["resolved"])


def outcome(row):
    return row["reason_code"] if row["label"]==AB else row["label"]


def paired(events,lineage,transcripts,calls,settings):
    """Compare invariant evidence before counting any A-to-B change."""
    for arm in ARMS:
        check_keys(calls[arm],events,arm+" vs events")
    invariant = ("config_sha256","host_ref_ids","projection_ids","projection_status","domain_ids","domain_aa",
                 "cds_te_bp","cds_bp","cds_te_fraction","recovery_candidate","te_ids","te_classes")
    for e,ev in events.items():
        a,b = calls["A"][e],calls["B"][e]
        for k in invariant:
            require(a[k]==b[k],"A/B differ on "+k+" "+e)
        for r in (a,b):
            require(all(r[k]==v for k,v in ev.items()) and r["trace_id"]==e
                    and r["parent_event_id"]==lineage[e]["parent_event_id"] and
                    json.loads(r["transcript_ids"])==transcripts[e], "event/model mismatch "+e)
            require(r["label"] in LABELS and r["reason_code"]!="" and (r["label"]==AB)==(r["reason_code"]!="."),
                    "invalid decision "+e)
            require(r["protected"] in ("true","false") and (r["label"]!=POS or r["protected"]=="true")
                    and (r["protected"]!="true" or r["fix_id"]=="."),"protection inconsistency "+e)
        for field in ("sample_id","assembly_id","config_sha256"):
            require(a[field] not in ("",".") and settings.setdefault(field,a[field])==a[field],
                    "inconsistent dataset or configuration "+field+" "+e)
        samples = json.loads(b["rna_sample_order"])
        require(json.loads(a["rna_sample_order"])==[] and len(samples)==len(set(samples))==13
                and samples==settings.setdefault("samples",samples),"inconsistent RNA cohort "+e)


def chromosome(folder,seq,genes,inputs,emit,gff,known,settings):
    ref = folder/"refined"
    owners = inputs.index(ref/"gene_ownership.tsv","gene_id")
    excluded = inputs.index(ref/"excluded.tsv","gene_id")
    events = inputs.index(ref/"events.tsv")
    lineage = inputs.index(ref/"lineage.tsv")
    ids,stats = partition(seq,genes,owners,excluded,events,lineage)
    require(known.isdisjoint(ids),"cross-chromosome event ID collision "+seq)
    known.update(ids)
    stats.update(reprojection(inputs.index(ref/"reprojection.tsv"),lineage))
    transcripts = check_models(inputs.rows(ref/"models.tsv"),owners,events)
    stats["candidate_models"] = sum(map(len,transcripts.values()))
    rejected = list(inputs.rows(ref/"rejected_models.tsv"))
    require(all(r["seqid"]==seq and int(r["line_no"])>0 and r["reason_code"] not in ("",".")
                for r in rejected),"inconsistent rejection record "+seq)
    stats["rejection_rows"] = len(rejected)
    stats["rejected_transcript_ids"] = len({r["transcript_id"] for r in rejected if r["transcript_id"]!="."})
    calls = {a:inputs.index(folder/a/"result/audit.tsv") for a in ARMS}
    paired(events,lineage,transcripts,calls,settings)
    labels,reasons = {},{}
    for a,records in calls.items():
        path = inputs.verify(folder/a/"result/proposed_fixes.gff3")
        stats[a+"_drafts"] = drafts(path,seq,records,gff if a=="B" else None)
        stats[a+"_protected"] = sum(r["protected"]=="true" for r in records.values())
        labels[a] = Counter(r["label"] for r in records.values())
        reasons[a] = Counter(r["reason_code"] for r in records.values() if r["label"]==AB)
        stats[a+"_abstentions"] = labels[a][AB]
        emit(a+"/audit.tsv",(records[e] for e in events))
    emit("gene_ownership.tsv",owners.values())
    emit("excluded.tsv",excluded.values())
    emit("rejected_models.tsv",rejected)
    transitions = Counter((calls["A"][e]["label"],calls["B"][e]["label"]) for e in events)
    outcomes = Counter((outcome(calls["A"][e]),outcome(calls["B"][e])) for e in events)
    stats["label_changes"] = sum(n for (a,b),n in transitions.items() if a!=b)
    stats["outcome_changes"] = sum(n for (a,b),n in outcomes.items() if a!=b)
    return dict(counts=stats,labels=labels,reasons=reasons,transitions=transitions,outcomes=outcomes,
                rejections=Counter(r["reason_code"] for r in rejected))


def summarize(results,out,settings,gff_hash):
    total = {key:Counter() for key in ("counts","transitions","outcomes","rejections")}
    total.update({key:{a:Counter() for a in ARMS} for key in ("labels","reasons")})
    for obj in results.values():
        for key,counts in total.items():
            if key in ("labels","reasons"):
                for a in ARMS:
                    counts[a].update(obj[key][a])
            else:
                counts.update(obj[key])
    results["ALL"] = total
    codes = sorted(set(total["reasons"]["A"]) | set(total["reasons"]["B"]))
    counts,labels,reasons,transitions,outcomes,rejections = [],[],[],[],[],[]
    report = {}
    for seq,obj in results.items():
        fields = dict(seqid=seq,**obj["counts"])
        n = fields["events"]
        require(n==fields["confirmed"]+fields["uncertain_only"]==sum(obj["transitions"].values())
                ==sum(obj["outcomes"].values()) and fields["gff_genes"]==fields["owned_genes"]==
                fields["candidate_genes"]+fields["excluded_genes"],"nonconserving denominators "+seq)
        for a in ARMS:
            require(sum(obj["labels"][a].values())==n and sum(obj["reasons"][a].values())==obj["labels"][a][AB],
                    "label/reason count mismatch "+seq+"/"+a)
            fields[a+"_abstention_rate"] = fields[a+"_abstentions"]/n if n else "."
        counts.append(fields)
        for values,source,destination,key in ((LABELS,"labels",labels,"label"),(codes,"reasons",reasons,"reason_code")):
            for value in values:
                a,b = (obj[source][arm][value] for arm in ARMS)
                destination.append(dict(seqid=seq,**{key:value},A=a,B=b,delta_B_minus_A=b-a,
                                        A_fraction=a/n if n else ".",B_fraction=b/n if n else "."))
        for x in LABELS:
            for y in LABELS:
                transitions.append(dict(seqid=seq,A_label=x,B_label=y,events=obj["transitions"][x,y]))
        for (x,y),number in sorted(obj["outcomes"].items()):
            outcomes.append(dict(seqid=seq,A_outcome=x,B_outcome=y,events=number))
        for code,number in sorted(obj["rejections"].items()):
            rejections.append(dict(seqid=seq,reason_code=code,records=number))
        report[seq] = dict(counts=fields,
            labels={arm:{k:obj["labels"][arm][k] for k in LABELS} for arm in ARMS},
            reasons=obj["reasons"],rejections=obj["rejections"],
            transitions={x:{y:obj["transitions"][x,y] for y in LABELS} for x in LABELS})
    save(out/"counts.tsv",counts,list(counts[0]))
    for filename,kind,rows in (("labels","label",labels),("reasons","reason_code",reasons)):
        save(out/(filename+".tsv"),rows,["seqid",kind,"A","B","delta_B_minus_A","A_fraction","B_fraction"])
    save(out/"transitions.tsv",transitions,["seqid","A_label","B_label","events"])
    save(out/"outcomes.tsv",outcomes,["seqid","A_outcome","B_outcome","events"])
    save(out/"rejections.tsv",rejections,["seqid","reason_code","records"])
    actual = total["counts"]["gff_genes"]
    summary = dict(gff_sha256=gff_hash,reference_sha256=REFERENCE,observed_genes=actual,
                   historical_gene_count=HISTORICAL_COUNT,delta_vs_historical=actual-HISTORICAL_COUNT,
                   annotation_matches_historical_count=actual==HISTORICAL_COUNT,
                   unique_gene_ownership=True,same_A_B_events=True,settings=settings,
                   denominator="refined candidate events including uncertain-only repeats",
                   chromosomes={seq:report[seq] for seq in CHROMS},total=report["ALL"])
    (out/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
    return summary


def merge(run,gff):
    run = Path(run).resolve(strict=True)
    gff = Path(gff).resolve(strict=True)
    inputs = Inputs()
    original = inputs.record(gff)
    inputs.record(Path(__file__).resolve())
    census = gene_census(gff)
    n = sum(map(len,census.values()))
    print(f"GFF genes {n}, historical count {HISTORICAL_COUNT}, delta {n-HISTORICAL_COUNT:+d}",flush=True)
    check_keys(census,CHROMS,"source gene chromosomes")
    results,settings,known = {},{},set()
    target = run/"genome"
    # Keep other reporting stages' files intact, including during a rerun.
    with tempfile.TemporaryDirectory(prefix=".merge-",dir=run) as temp:
        out = Path(temp)
        for a in ARMS:
            (out/a).mkdir()
        fix = out/"B/proposed_fixes.gff3"
        with ExitStack() as stack:
            handles = {}
            def emit(rel,rows):
                if rel not in handles:
                    f = stack.enter_context((out/rel).open("x",encoding="utf8",newline=""))
                    writer = csv.DictWriter(f,fieldnames=inputs.headers[Path(rel).name],delimiter="\t",lineterminator="\n")
                    writer.writeheader()
                    handles[rel] = writer
                handles[rel].writerows(rows)
            output = stack.enter_context(fix.open("x",encoding="utf8",newline=""))
            print("##gff-version 3",file=output)
            for seq in CHROMS:
                results[seq] = chromosome(run/seq,seq,census[seq],inputs,emit,output,known,settings)
                print(seq,results[seq]["counts"],flush=True)
        fix.chmod(0o444)
        require(fix.stat().st_mode & 0o777 == 0o444,"could not set read-only draft permissions")
        summary = summarize(results,out,settings,original)
        require(summary["observed_genes"]==n and sha(gff)==original,"source GFF3 changed during merge")
        save(out/"INPUT_MANIFEST.tsv",inputs.records.values(),["path","bytes","sha256"])
        files = sorted(p.relative_to(out) for p in out.rglob("*") if p.is_file())
        (out/"SHA256SUMS.txt").write_text("".join(sha(out/p)+"  "+p.as_posix()+"\n" for p in files),encoding="utf8")
        for folder in (target,target/"A",target/"B"):
            require(not folder.is_symlink(),"refusing symlink output "+str(folder))
            folder.mkdir(exist_ok=True)
        for rel in files+[Path("SHA256SUMS.txt")]:
            os.replace(out/rel,target/rel)
        print("ALL",summary["total"]["counts"],flush=True)
        return summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    p.add_argument("gff",type=Path)
    args = p.parse_args(argv)
    merge(args.run,args.gff)


if __name__=="__main__":
    main()
