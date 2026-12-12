"""Phase 2C independent RNA recount. Usage: python cluster/a5_recount.py RUN

Freeze a rank-stratified roster before opening any BAM. Derive the proposed
structure from arm A's GFF3 and the original CDS, repeats and DNA from the
refined windows. Verify arm B's export against A. Compare B's fragment counts
and decision only after the recount. No imports from the audit package.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import sys
from urllib.parse import unquote

import pysam


CHROMS = tuple(f"Chr{i}" for i in range(1,10))
RECOVERY = "RNA_SUPPORTED_RECOVERY"
ABSTAIN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
TYPES = {"MASKING_TRUNCATED_GENE","TE_SPLIT_GENE"}
FOCUS = {"Chr1.g1037","Chr1.g3866"}
MODES = {"fr-firststrand","fr-secondstrand","unstranded"}
PRIMARY = ("novel_reads","original_reads","crossing_reads","added_covered_bp",
           "added_bp_at_threshold","te_covered_bp","te_bp_at_threshold","third_conflict_count")
EXTRA = ("novel_junctions0","novel_motifs","replaced_junctions0","edges0","terminal",
         "added_bp","added_te_bp","third_junctions","supported","limitations")
csv.field_size_limit(64 << 20)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def packed(value):
    return json.dumps(value,separators=(",",":"),ensure_ascii=False)


def write(path, rows, fields=None):
    rows = list(rows)
    cols = fields or list(rows[0])
    with path.open("x",encoding="utf8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(cols)
        for row in rows:
            w.writerow([v if isinstance(v,str) else packed(v) for v in (row[k] for k in cols)])


def stamp(path):
    info = path.stat()
    return info.st_size,info.st_mtime_ns


class Inputs:
    """Stage hashes bind all tables to one snapshot. No rehash of BAM per event."""
    def __init__(self,root):
        self.root = root
        self.files = {}
        self.locks = {}

    def record(self,p,expected=None,delegated=False):
        p = p.resolve(strict=True)
        if p not in self.files:
            size,mtime = stamp(p)
            self.files[p] = dict(path=str(p),bytes=size,mtime_ns=mtime,
                                 sha256=expected if delegated else sha(p),
                                 verification="nine_B_manifests_and_stat" if delegated else "sha256")
        require(not expected or self.files[p]["sha256"]==expected,"input digest mismatch "+str(p))
        return p

    def path(self,rel):
        p = self.root/rel
        folder = p.parent
        if folder not in self.locks:
            path = self.record(folder/"SHA256SUMS.txt")
            self.locks[folder] = {name.removeprefix("./"):h for ln in path.read_text().splitlines()
                                  for h,name in [ln.split("  ",1)]}
        return self.record(p,self.locks[folder][p.name])

    def read(self,rel):
        with self.path(rel).open(encoding="utf8",newline="") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                require(None not in r and None not in r.values(),"malformed table "+str(rel))
                yield r

    def verify_bams(self):
        libraries = list(self.read("strand/libraries.tsv"))
        samples = {r["sample"]:r["library_strand"] for r in libraries}
        paths = {Path(r["bam"]).resolve(strict=True) for r in libraries}
        require(len(samples)==len(paths)==len(libraries)==13 and set(samples.values())<=MODES,
                "expected thirteen distinct samples and alignment paths")
        for bam in list(paths):
            paths.add(next(p.resolve() for p in (Path(str(bam)+".bai"),bam.with_suffix(".bai"),
                     Path(str(bam)+".csi"),bam.with_suffix(".csi")) if p.exists()))
        require(len(paths)==26,"missing unique BAM index")
        lib_sha = sha(self.root/"strand/libraries.tsv")
        for seq in CHROMS:
            rows = list(self.read(f"{seq}/B/evidence/INPUT_MANIFEST.tsv"))
            by_path = {r["path"]:r for r in rows}
            require(any(r["sha256"]==lib_sha for r in rows),"library table changed "+seq)
            for p in paths:
                r = by_path[str(p)]
                require(int(r["bytes"])==p.stat().st_size and re.fullmatch("[0-9a-f]{64}",r["sha256"]),
                        "invalid BAM/index fingerprint "+str(p))
                self.record(p,r["sha256"],delegated=p.suffix==".bam")
        require(len({self.files[p]["sha256"] for p in paths if p.suffix==".bam"})==13,
                "alignment files reused across samples")
        return libraries


def select(data):
    topics = list(data.read("genome/topics/recovery.tsv"))
    ranks = {r["event_id"]:int(r["rank"]) for r in topics}
    require(len(ranks)==len(topics) and sorted(ranks.values())==list(range(1,len(topics)+1)),
            "invalid topic ranking")
    calls = {}
    for seq in CHROMS:
        for r in data.read(f"{seq}/B/result/audit.tsv"):
            if r["recovery_candidate"] not in TYPES or r["draft_review"]==".":
                continue
            eid = r["event_id"]
            require(r["seqid"]==seq and eid not in calls,"duplicate or misplaced recovery "+eid)
            calls[eid] = r
    require(set(ranks)=={e for e,r in calls.items() if r["draft_review"]==RECOVERY},
            "topic cohort differs from B recovery inventory")
    for r in topics:
        row = calls[r["event_id"]]
        require(r["seqid"]==row["seqid"] and r["exported"]==packed(row["fix_id"]!=".")
                and json.loads(r["genes"])==json.loads(row["gene_ids"])
                and int(r["passing"])==len(json.loads(row["draft_rna_samples"])),
                "topic identity or sample count mismatch "+r["event_id"])
    ordered = sorted(ranks,key=ranks.get)
    official = [e for e in ordered if calls[e]["fix_id"]!="."]
    controls = [e for e in ordered if calls[e]["label"]==ABSTAIN and calls[e]["fix_id"]=="."]
    why = defaultdict(list)
    for e in official[:20]:
        why[e].append("top20_exported")
    for e in controls[:5]:
        why[e].append("top5_abstained")
    for e in [e for e in controls if calls[e]["protected"]=="true"][:5]:
        why[e].append("top5_protected")
    for group,name in ((official,"exported"),(controls,"abstained")):
        seen = set()
        for e in group:
            r = calls[e]
            for field in ("seqid","recovery_candidate"):
                key = field,r[field]
                if key not in seen:
                    why[e].append(name+"_first_"+field)
                    seen.add(key)
    for e,r in calls.items():
        genes = set(json.loads(r["gene_ids"]))
        if genes & FOCUS:
            require(e in official,"Chr1 positive control no longer exported "+e)
            why[e].append("Chr1_positive")
        if genes & {"Chr1.g479","Chr1.g478","Chr1.g887","Chr1.g3586"}:
            why[e].append("Chr1_contrast")
    require(FOCUS <= {g for e in why for g in json.loads(calls[e]["gene_ids"])},"missing Chr1 positives")
    for seq in CHROMS:
        if any(calls[e]["seqid"]==seq for e in why):
            continue
        options = [e for e,r in calls.items() if r["seqid"]==seq]
        if options:
            best = min(options,key=lambda e:(ranks.get(e,len(ranks)+1),
                       calls[e]["draft_review"]!="HOLD_TE_OVERLAP",e))
            why[best].append("chromosome_control")
    selected = []
    for e in sorted(why,key=lambda e:(ranks.get(e,len(ranks)+1),e)):
        r = calls[e]
        selected.append(dict(event_id=e,seqid=r["seqid"],genes=json.loads(r["gene_ids"]),
                             rank=ranks.get(e),selection=why[e],recovery_candidate=r["recovery_candidate"],
                             label=r["label"],reason_code=r["reason_code"],draft_review=r["draft_review"],
                             exported=r["fix_id"]!=".",protected=r["protected"]=="true",fix_id=r["fix_id"]))
    return selected,calls,dict(recoveries=len(ranks),exported=len(official),abstained=len(controls))


def proposals(data,seq,arm,wanted):
    """Read actual GFF3 hierarchy, not draft_support or evidence coordinates."""
    path = data.path(f"{seq}/{arm}/result/proposed_fixes.gff3")
    genes,transcripts,cds = {},{},defaultdict(list)
    with path.open(encoding="utf8") as f:
        for ln in f:
            if not ln.strip() or ln.startswith("#"):
                continue
            chrom,_,kind,l,r,_,strand,phase,attrs = ln.rstrip().split("\t")
            a = dict(kv.split("=",1) for kv in attrs.split(";") if "=" in kv)
            require(chrom==seq and strand in "+-","invalid proposal "+ln)
            if kind=="gene":
                require(a["ID"] not in genes,"duplicate GFF gene")
                genes[a["ID"]] = (a,strand)
            elif kind=="mRNA":
                require(a["ID"] not in transcripts,"duplicate GFF transcript")
                transcripts[a["ID"]] = a["Parent"]
            elif kind=="CDS":
                cds[a["Parent"]].append((int(l)-1,int(r),strand,int(phase)))
    result = {}
    for tid,gid in transcripts.items():
        attr,strand = genes[gid]
        eid = attr["event_id"]
        if eid not in wanted:
            continue
        require(eid not in result and cds[tid] and attr["status"]=="review_only","invalid proposed CDS "+eid)
        n = 0
        for a,b,s,phase in sorted(cds[tid],reverse=strand=="-"):
            require(a<b and s==strand and (phase+n)%3==0,"GFF phase/strand "+eid)
            n += b-a
        result[eid] = dict(blocks=sorted((a,b) for a,b,_,_ in cds[tid]),strand=strand,
                           fix_id=gid,genes=[unquote(g) for g in attr["Derives_from"].split(",")],
                           draft_review=attr["draft_review"])
    require({a["event_id"] for a,_ in genes.values()} & wanted==set(result),"GFF parent without CDS")
    return result


def introns(cds):
    return {(b,c) for (_,b),(c,_) in zip(cds,cds[1:]) if b<c}


def bases(cds):
    return {x for a,b in cds for x in range(a,b)}


def geometry(data,selected):
    """Derive junctions, within-exon edges and added bases by discrete set arithmetic."""
    answer = {}
    for seq in CHROMS:
        roster = {r["event_id"]:r for r in selected if r["seqid"]==seq}
        if not roster:
            continue
        a,b = (proposals(data,seq,arm,set(roster)) for arm in ("A","B"))
        require(set(a)==set(roster) and set(b)=={e for e,r in roster.items() if r["exported"]},
                "arm A or B exported roster differs "+seq)
        models,confirmed = defaultdict(list),defaultdict(set)
        prefix = seq+"/refined/"
        for r in data.read(prefix+"models.tsv"):
            if r["event_id"] in roster:
                models[r["event_id"]].append(sorted(json.loads(r["cds"])))
        for r in data.read(prefix+"te_overlaps.tsv"):
            if r["event_id"] in roster and r["confirmed_te"]=="true":
                confirmed[r["event_id"]].add((int(r["start0"]),int(r["end0"])))
        windows = {r["event_id"]:r for r in data.read(prefix+"windows.tsv") if r["event_id"] in roster}
        dna = defaultdict(str)
        with data.path(prefix+"windows.fa").open() as f:
            key = None
            for line in f:
                if line.startswith(">"):
                    key = line[1:].split()[0]
                elif key in roster:
                    dna[key] += line.strip().upper()
        for e,r in roster.items():
            p,w = a[e],windows[e]
            require(p["genes"]==r["genes"]==json.loads(w["gene_ids"]) and
                    p["strand"]==w["strand"] and w["seqid"]==seq and models[e],"draft membership "+e)
            if e in b:
                require(b[e]==dict(p,draft_review=r["draft_review"]) and b[e]["fix_id"]==r["fix_id"]
                        and not r["protected"],"export or protection mismatch "+e)
            cds = p["blocks"]
            old = set().union(*(introns(t) for t in models[e]))
            draft = introns(cds)
            original = set().union(*(bases(t) for t in models[e]))
            new = bases(cds)
            added = new-original
            te = {x for x in added if any(l<=x<h for l,h in confirmed[e])}
            edges = {x for subset in (added,te) for i in subset for x in (i,i+1)
                     if (x in subset)!=(x-1 in subset) and any(l<x<h for l,h in cds)}
            off = int(w["offset"])
            require(off+len(dna[e])==int(w["end"]) and off<=min(new)<=max(new)<int(w["end"]),
                    "truncated reference "+e)
            motifs = []
            for l,h in sorted(draft-old):
                intron = dna[e][l-off:h-off]
                if p["strand"]=="-":
                    intron = intron[::-1].translate(str.maketrans("ATGC","TACG"))
                motifs.append(intron[:2]+"-"+intron[-2:])
            answer[e] = dict(seqid=seq,strand=p["strand"],span=(min(original|new),max(original|new)+1),
                             old=old,draft=draft,added=added,te=te,edges=sorted(edges),motifs=motifs,
                             terminal=min(new)<min(original) or max(new)>max(original))
    return answer


def oriented(r,mode,strand):
    if r.is_paired:
        if r.is_read1==r.is_read2:
            return False
    elif r.is_read1 or r.is_read2:
        return False
    if r.has_tag("XS") and r.get_tag("XS")!=strand:
        return False
    if mode=="unstranded":
        return True
    sense = r.is_read2 if mode=="fr-firststrand" else not r.is_read2
    return (sense != r.is_reverse)==(strand=="+")


def pieces(record):
    """Decode text CIGAR directly. Insertions and clipping interrupt anchors."""
    result = []
    x = record.reference_start
    for length,op in re.findall(r"([0-9]+)([MIDNSHP=X])",record.cigarstring):
        if op in "=X":
            op = "M"
        end = x+int(length) if op in "MDN" else x
        if op=="M" and result and result[-1][0]=="M":
            result[-1] = ("M",result[-1][1],end)
        else:
            result.append((op,x,end))
        x = end
    require(x==record.reference_end,"inconsistent CIGAR reference extent")
    return result


def competitors(counts,g):
    known = g["old"]|g["draft"]
    result = []
    for (l,h),n in sorted(counts.items()):
        if (l,h) in known:
            continue
        touch = any(l<=x<h for x in g["te"])
        denominators = []
        for side,pos in enumerate((l,h)):
            neighbors = [counts[j] for j in known if j[side]==pos]
            if neighbors:
                denominators.append(sum(neighbors))
        if not (touch or denominators):
            continue
        c = min(denominators,default=0)
        bypass = l<=g["span"][0] and h>=g["span"][1]
        result.append([l,h,n,c,touch,bypass,not bypass and n>=3 and 9*n>=c])
    return result


def recount(bam,mode,g):
    # A mate with conflicting strand disqualifies its whole local fragment.
    # No operation can anchor a junction or an edge across two records.
    fragments,invalid = defaultdict(list),set()
    for r in bam.fetch(g["seqid"],*g["span"]):
        if (r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary
                or r.is_qcfail or r.mapping_quality<20 or (r.has_tag("NH") and r.get_tag("NH")!=1)):
            continue
        name = r.query_name
        if not name or name=="*":
            continue
        if not oriented(r,mode,g["strand"]):
            invalid.add(name)
        else:
            fragments[name].append(pieces(r))
    depth,links,cross = Counter(),Counter(),Counter()
    for name,reads in fragments.items():
        if name in invalid:
            continue
        covered,junctions,edges = set(),set(),set()
        for parts in reads:
            for i,(op,l,h) in enumerate(parts):
                if op=="M":
                    edges.update(x for x in g["edges"] if l+10<=x<=h-10)
                    covered.update(g["added"].intersection(range(l,h)))
                elif op=="N" and 0<i<len(parts)-1:
                    pre,post = parts[i-1],parts[i+1]
                    if pre[0]==post[0]=="M" and l-pre[1]>=10 and post[2]-h>=10:
                        junctions.add((l,h))
        depth.update(covered)
        links.update(junctions)
        cross.update(edges)
    alt = competitors(links,g)
    conflicts = sum(item[-1] for item in alt)
    added,te = g["added"],g["te"]
    novel,lost = sorted(g["draft"]-g["old"]),sorted(g["old"]-g["draft"])
    limits = []
    if conflicts:
        limits.append("third_splice_competition")
    if g["terminal"]:
        limits.append("terminal_cds_not_resolved_by_rna")
    if not novel or min(links[j] for j in novel)<3 or set(g["motifs"])!={"GT-AG"}:
        limits.append("novel_junctions_unconfirmed")
    if any(links[j]>=3 for j in lost):
        limits.append("competing_original_splice")
    if any(cross[x]<3 for x in g["edges"]):
        limits.append("within_exon_edge_unconfirmed")
    if any(depth[x]<3 for x in added):
        limits.append("added_sequence_undercovered")
    return dict(novel_junctions0=list(map(list,novel)),novel_motifs=g["motifs"],
                novel_reads=[links[j] for j in novel],replaced_junctions0=list(map(list,lost)),
                original_reads=[links[j] for j in lost],edges0=g["edges"],
                crossing_reads=[cross[x] for x in g["edges"]],terminal=g["terminal"],
                added_bp=len(added),added_covered_bp=len(depth),
                added_bp_at_threshold=sum(v>=3 for v in depth.values()),added_te_bp=len(te),
                te_covered_bp=sum(depth[x]>0 for x in te),te_bp_at_threshold=sum(depth[x]>=3 for x in te),
                third_conflict_count=conflicts,third_junctions=alt,supported=not limits,limitations=limits)


def compare(data,selected,calls,rows):
    wanted = {(r["event_id"],r["sample"]) for r in rows}
    refs = {}
    for seq in CHROMS:
        for s in data.read(seq+"/B/result/draft_support.tsv"):
            key = s["event_id"],s["sample"]
            if key in wanted:
                require(key not in refs,"duplicate B measurements "+str(key))
                refs[key] = s
    require(wanted==set(refs) and len(wanted)==len(rows),"incomplete event/sample pairs")
    differences = []
    checked = Counter()

    def check(e,s,k,ours,theirs):
        checked[k] += 1
        if ours!=theirs:
            differences.append(dict(event_id=e,sample=s,field=k,recount=ours,reported=theirs))

    approved,conflicts = defaultdict(list),defaultdict(list)
    for r in rows:
        e,s = r["event_id"],r["sample"]
        ref = refs[e,s]
        for k in ("seqid","strand","library_strand"):
            check(e,s,k,r[k],ref[k])
        for k in PRIMARY+EXTRA:
            reported = json.loads(ref[k])
            if k=="third_junctions":
                reported = [[j["start0"],j["end0"],j["alt_reads"],j["canonical_reads"],
                             j["overlaps_suspect"],j["bypasses_locus"],j["conflict"]] for j in reported]
            check(e,s,k,r[k],reported)
        i = json.loads(calls[e]["rna_sample_order"]).index(s)
        check(e,s,"audit_draft_support_reads",r["novel_reads"],json.loads(calls[e]["draft_support_reads"])[i])
        if r["supported"]:
            approved[e].append(s)
        if r["third_conflict_count"]:
            conflicts[e].append(s)
    events = []
    for r in selected:
        e = r["event_id"]
        passing = sorted(approved[e])
        third = sorted(conflicts[e])
        check(e,".","draft_rna_samples",passing,sorted(json.loads(calls[e]["draft_rna_samples"])))
        check(e,".","third_conflict_samples",third,sorted(json.loads(calls[e]["third_conflict_samples"])))
        group = [x for x in rows if x["event_id"]==e]
        recovered = bool(passing and group[0]["added_te_bp"])
        check(e,".","RNA_SUPPORTED_RECOVERY",recovered,r["draft_review"]==RECOVERY)
        events.append(dict(**r,passing=len(passing),passing_samples=passing,
                           stranded=sum(x["supported"] and x["library_strand"]!="unstranded" for x in group),
                           conflict_samples=third,added_bp=group[0]["added_bp"],added_te_bp=group[0]["added_te_bp"],
                           discrepancies=sum(d["event_id"]==e for d in differences)))
    return events,differences,checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    args = parser.parse_args()
    data = Inputs(args.run.resolve(strict=True))
    data.record(Path(__file__))
    out = data.root/"genome/recount"
    out.mkdir(exist_ok=False)
    selected,calls,cohort = select(data)
    write(out/"selection.tsv",selected)
    params = dict(job=os.getenv("LSB_JOBID"),argv=sys.argv,python=sys.version,pysam=pysam.__version__,
                  selection_sha256=sha(out/"selection.tsv"),mapq=20,anchor_bp=10,min_fragments=3,min_ratio=0.10,
                  geometry="A GFF3 plus refined CDS models, confirmed repeat intervals and window FASTA",
                  scope="The sample counts check RNA measurements. Biological accuracy remains unmeasured.",
                  third_junctions=["start0","end0","alt","canonical","overlaps_added_te","bypass","conflict"],
                  bam_sha256="Agreed across nine B evidence manifests. Current file sizes and stamps checked.",
                  strategy="Top 20 exported, top 5 abstained and top 5 protected abstained recoveries. "
                           "First per chromosome and candidate type in each group of exported and abstained "
                           "recoveries. Fixed Chr1 contrasts and chromosome fallback drafts.")
    (out/"PARAMETERS.json").write_text(json.dumps(params,indent=2)+"\n")
    libraries = data.verify_bams()
    regions = geometry(data,selected)
    rows = []
    with ExitStack() as stack:
        handles = [(s,stack.enter_context(pysam.AlignmentFile(s["bam"],"rb",require_index=True)))
                   for s in libraries]
        for r in selected:
            e = r["event_id"]
            g = regions[e]
            for s,h in handles:
                m = s["library_strand"]
                counts = recount(h,m,g)
                rows.append(dict(event_id=e,seqid=g["seqid"],strand=g["strand"],genes=r["genes"],
                                 sample=s["sample"],library_strand=m,**counts))
            print("recounted",r["seqid"],e,len(rows),flush=True)
    require(len(rows)==13*len(selected),"incomplete count matrix")
    write(out/"recount.tsv",rows)
    events,differences,checked = compare(data,selected,calls,rows)
    write(out/"events.tsv",events)
    write(out/"discrepancies.tsv",differences,["event_id","sample","field","recount","reported"])
    for path,r in data.files.items():
        require(stamp(path)==(r["bytes"],r["mtime_ns"]),"input changed "+str(path))
    write(out/"INPUT_MANIFEST.tsv",[data.files[p] for p in sorted(data.files)])
    coverage = Counter(e["seqid"] for e in events)
    stats = dict(job=params["job"],cohort=cohort,events=len(events),by_chromosome=coverage,
                 missing_chromosomes=sorted(set(CHROMS)-set(coverage)),samples=len(libraries),
                 rows=len(rows),fields_per_row=len(PRIMARY),checks=sum(checked[k] for k in PRIMARY),
                 all_checks=sum(checked.values()),by_field=checked,discrepancies=len(differences),
                 primary_discrepancies=sum(d["field"] in PRIMARY for d in differences),
                 exported=Counter(e["recovery_candidate"] for e in events if e["draft_review"]==RECOVERY
                                  and e["exported"]),
                 abstained=Counter(e["recovery_candidate"] for e in events if e["draft_review"]==RECOVERY
                                   and e["label"]==ABSTAIN),
                 controls=sum(e["draft_review"]!=RECOVERY for e in events),
                 supported={",".join(e["genes"]):e["passing"] for e in events})
    (out/"summary.json").write_text(json.dumps(stats,indent=2)+"\n")
    (out/"SHA256SUMS.txt").write_text("".join(sha(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())))
    print(json.dumps(stats),flush=True)
    require(not differences,"recount discrepancies, see genome/recount/discrepancies.tsv")


if __name__=="__main__":
    main()
