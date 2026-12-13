"""Read-only EDTA GFF3 compatibility check against the frozen rc1 reader.

python cluster/p3a_edta_check.py FASTA EDTA_GFF3 OUT
All coverage uses valid genomic coordinates and the complete input FASTA
length. Union lengths are calculated separately within each sequence.
"""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import sys
import tomllib
from urllib.parse import unquote


ROOT = Path(__file__).resolve().parents[1]
LOCK = {
    "config/defaults.toml":"9fe43125851f064057a4a3acf6bfb687670caa26f479d034f0a43ef95ccd02e7",
    "src/teboundaudit/loci.py":"4565d200de3d66528f74dd5d5bef02328f15a568e2a967c67f500d67224799b1",
    "src/teboundaudit/common.py":"92e382da3b9bc12207f94a3f79d439b4579493fa1c3c878b326dfaa5f51a0082",
}
SCOPES = ("all","retained","confirmed","uncertain","unrecognized","excluded")
METRICS = ("valid_rows","summed_bp","union_bp","coverage_fraction","union_blocks",
           "overlap_excess_bp","nested_rows","nested_union_bp","duplicate_intervals")
COUNTS = ("rows","plus","minus","dot","question","invalid_strand")


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def text(p):
    return (gzip.open if p.suffix==".gz" else open)(p,"rt",encoding="utf8")


def write(p,columns,records):
    with p.open("x",newline="",encoding="utf8") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(columns)
        for r in records:
            w.writerow([r.get(k,".") for k in columns])


def save(p,data):
    with p.open("x",encoding="utf8") as f:
        json.dump(data,f,ensure_ascii=False,indent=2,default=str)
        f.write("\n")


def coverage(intervals,size):
    """Longest interval first at equal starts. Equal spans are duplicates.

    Contained rows must have strictly shorter spans than a preceding outer
    interval. Nested bp are unioned separately. Excess counts multiplicity.
    """
    total = merged = blocks = nested = nested_bp = duplicates = 0
    prev = seqid = None
    end = inner_end = -1
    for seq,a,b in sorted(intervals,key=lambda x:(x[0],x[1],-x[2])):
        if seqid!=seq:
            seqid,end,inner_end = seq,-1,-1
        total += b-a
        if prev==(seq,a,b):
            duplicates += 1
        elif b<=end:
            nested += 1
            nested_bp += max(0,b-max(a,inner_end))
            inner_end = max(b,inner_end)
        if a>end:
            blocks += 1
        merged += max(0,b-max(a,end))
        end = max(b,end)
        prev = seq,a,b
    return dict(valid_rows=len(intervals),summed_bp=total,union_bp=merged,
                coverage_fraction=merged/size if size else ".",union_blocks=blocks,
                overlap_excess_bp=total-merged,nested_rows=nested,nested_union_bp=nested_bp,
                duplicate_intervals=duplicates)


def classify(kind,detail,known,excluded,marker):
    """Independent expectation, including the reader's case-sensitive aliases."""
    attr = {}
    for pair in detail.split(";"):
        key,sep,val = pair.partition("=")
        if sep:
            attr[key] = unquote(val)
    for field in ("Classification","class","Class"):
        if attr.get(field):
            raw = attr[field]
            break
    else:
        hit = re.search(r"#([A-Za-z]+(?:/[^\s;]+)?)",detail)
        field,raw = ("hash",hit[1]) if hit else ("feature",kind)
    name = "RC/Helitron" if raw=="helitron" else "DNA/TIR" if raw.upper().startswith("TIR_") else raw
    base = name.partition("/")[0].upper()
    if base not in known|excluded:
        base = base.partition("_")[0]
    state = ("excluded" if base in excluded else "unrecognized" if base not in known
             else "uncertain_marker" if marker in name else "confirmed")
    return attr,(field,raw,name,base,state)


class Check:
    def __init__(self,out):
        self.out = out
        self.problems,self.examples = Counter(),defaultdict(list)
        self.lengths,self.coords = {},defaultdict(list)
        self.classes,self.counts = defaultdict(list),defaultdict(Counter)
        self.features = Counter()
        self.n = Counter()

    def issue(self,level,code,line=None,detail=""):
        k = level,code
        self.problems[k] += 1
        if len(self.examples[k])<8:
            self.examples[k].append([line,str(detail)[:220]])

    def reference(self,path):
        seq = None
        with text(path) as f:
            for i,line in enumerate(f,1):
                if line.startswith(">"):
                    names = line[1:].split()
                    seq = names[0] if names else None
                    if not seq or seq in self.lengths:
                        self.issue("error","empty_or_duplicate_fasta_id",i,seq)
                        seq = None
                    else:
                        self.lengths[seq] = 0
                elif line.strip():
                    if seq is None:
                        self.issue("error","sequence_without_unique_header",i)
                    else:
                        self.lengths[seq] += len(line.strip())
        for seq,size in self.lengths.items():
            if not size:
                self.issue("error","empty_fasta_contig",None,seq)
        if not self.lengths:
            self.issue("error","empty_fasta")

    def inspect(self,path,cfg,actual):
        known = {x.upper() for x in cfg["include_classes"]}
        skip = {x.upper() for x in cfg["exclude_classes"]}
        ids,parents,duplicate = {},[],set()
        cursor = Counter()
        with text(path) as f:
            for i,line in enumerate(f,1):
                if line.startswith("##FASTA"):
                    break
                if line.startswith("##sequence-region "):
                    fields = line.split()
                    if (len(fields)!=4 or not fields[2].isdigit() or not fields[3].isdigit()
                            or not 1<=int(fields[2])<=int(fields[3])<=self.lengths.get(fields[1],0)):
                        self.issue("error","invalid_sequence_region",i,line.strip())
                if line.startswith("#") or not line.strip():
                    continue
                self.n["rows"] += 1
                fields = line.rstrip("\r\n").split("\t")
                if len(fields)!=9:
                    self.issue("error","invalid_column_count",i,len(fields))
                    continue
                seq,source,kind,left,right,_,strand,_,detail = fields
                attr,key = classify(kind,detail.rstrip(),known,skip,cfg["uncertain_marker"])
                field,raw,cls,base,state = key
                self.features[kind,field,raw,cls,state] += 1
                self.counts[key]["rows"] += 1
                self.n[state+"_rows"] += 1
                sc = {"+":"plus","-":"minus",".":"dot","?":"question"}.get(strand,"invalid_strand")
                self.counts[key][sc] += 1
                if sc=="invalid_strand":
                    self.issue("error","invalid_strand",i,strand)
                if field!="Classification":
                    self.n["classification_fallback_rows"] += 1
                if not kind or kind==".":
                    self.issue("error","missing_feature_type",i)
                if seq not in self.lengths:
                    self.issue("error","unknown_seqid",i,seq)
                try:
                    a,b = int(left)-1,int(right)
                except ValueError:
                    self.issue("error","nonnumeric_coordinates",i,(left,right))
                    continue
                ident = attr.get("ID")
                if not ident:
                    self.issue("warning","missing_feature_id",i,kind)
                elif ident in ids:
                    duplicate.add(ident)
                    self.issue("warning","reused_feature_id",i,ident)
                else:
                    ids[ident] = (seq,a,b,strand)
                if attr.get("Parent"):
                    for parent in attr["Parent"].split(","):
                        parents.append((i,seq,a,b,strand,parent))
                if state!="excluded" and actual is not None:
                    tid = attr.get("ID",attr.get("Name",kind))
                    expected = [a,b,f"{tid}@{i}",cls,state=="confirmed"]
                    records = actual.get(seq,())
                    j = cursor[seq]
                    if j>=len(records) or records[j]!=expected:
                        self.issue("error","rc1_row_mismatch",i,expected)
                    else:
                        self.n["matched_rows"] += 1
                    cursor[seq] += 1
                if not 0<=a<b or (seq in self.lengths and b>self.lengths[seq]):
                    self.issue("error","out_of_bounds",i,(seq,left,right))
                    continue
                if seq not in self.lengths:
                    continue
                interval = (seq,a,b)
                self.classes[key].append(interval)
                self.coords[seq,"all"].append(interval)
                if state!="excluded":
                    self.coords[seq,"retained"].append(interval)
                if state in ("unrecognized","uncertain_marker"):
                    self.coords[seq,"uncertain"].append(interval)
                if state!="uncertain_marker":
                    self.coords[seq,state].append(interval)
        if actual is not None:
            for seq,records in actual.items():
                if len(records)!=cursor[seq]:
                    self.issue("error","rc1_record_count_mismatch",None,(seq,len(records),cursor[seq]))
        self.n.update(unique_feature_ids=len(ids),duplicate_feature_ids=len(duplicate),parent_links=len(parents))
        for i,seq,a,b,strand,parent in parents:
            if parent not in ids:
                self.issue("warning","missing_parent",i,parent)
            elif parent not in duplicate:
                chrom,l,h,s = ids[parent]
                if chrom!=seq or not l<=a<b<=h:
                    self.issue("warning","parent_not_containing_child",i,parent)
                if strand in ("+","-") and s in ("+","-") and strand!=s:
                    self.issue("warning","parent_strand_disagreement",i,parent)

    def report(self,actual,union):
        total_bp = sum(self.lengths.values())
        records,seqids,totals = [],[],defaultdict(Counter)
        for seq,size in self.lengths.items():
            per = {}
            for scope in SCOPES:
                value = coverage(self.coords[seq,scope],size)
                per[scope] = value["union_bp"]
                totals[scope].update({k:v for k,v in value.items() if k!="coverage_fraction"})
                parsed = "."
                if actual is not None and scope in ("retained","confirmed","uncertain"):
                    hits = actual.get(seq,())
                    spans = union((a,b) for a,b,_,_,yes in hits
                                  if scope=="retained" or yes==(scope=="confirmed"))
                    parsed = sum(b-a for a,b in spans)
                    if parsed!=value["union_bp"] or len(spans)!=value["union_blocks"]:
                        self.issue("error","rc1_union_mismatch",None,(seq,scope))
                    totals[scope]["rc1_union_bp"] += parsed
                records.append(dict(seqid=seq,scope=scope,fasta_bp=size,**value,rc1_union_bp=parsed))
            shared = per["confirmed"]+per["uncertain"]-per["retained"]
            seqids.append(dict(seqid=seq,fasta_bp=size,rows=len(self.coords[seq,"all"]),
                               retained_union_bp=per["retained"],confirmed_union_bp=per["confirmed"],
                               uncertain_union_bp=per["uncertain"],confirmed_uncertain_overlap_bp=shared,
                               uncertain_only_bp=per["uncertain"]-shared))
        for scope in SCOPES:
            value = totals[scope]
            records.append(dict(seqid="ALL",scope=scope,fasta_bp=total_bp,**value,
                                coverage_fraction=value["union_bp"]/total_bp if total_bp else "."))
        write(self.out/"coverage.tsv",("seqid","scope","fasta_bp",*METRICS,"rc1_union_bp"),records)
        write(self.out/"seqids.tsv",("seqid","fasta_bp","rows","retained_union_bp","confirmed_union_bp",
                                    "uncertain_union_bp","confirmed_uncertain_overlap_bp","uncertain_only_bp"),seqids)
        groups = []
        supers,super_counts = defaultdict(list),defaultdict(Counter)
        for key,c in sorted(self.counts.items()):
            field,raw,cls,base,state = key
            supers[base,state].extend(self.classes[key])
            super_counts[base,state].update(c)
            groups.append(dict(class_source=field,raw_class=raw,rc1_class=cls,superclass=base,state=state,
                               **{k:c[k] for k in COUNTS},**coverage(self.classes[key],total_bp)))
        columns = ("class_source","raw_class","rc1_class","superclass","state",*COUNTS,*METRICS)
        write(self.out/"classes.tsv",columns,groups)
        write(self.out/"superclasses.tsv",("superclass","state",*COUNTS,*METRICS),
              (dict(superclass=base,state=state,**{k:c[k] for k in COUNTS},
                    **coverage(supers[base,state],total_bp)) for (base,state),c in sorted(super_counts.items())))
        write(self.out/"unrecognized.tsv",columns,(r for r in groups if r["state"]=="unrecognized"))
        write(self.out/"features.tsv",("type","class_source","raw_class","rc1_class","state","rows"),
              (dict(type=k,class_source=f,raw_class=r,rc1_class=c,state=s,rows=n)
               for (k,f,r,c,s),n in sorted(self.features.items())))
        if not self.n["rows"]:
            self.issue("error","no_gff_rows")
        if not totals["confirmed"]["union_bp"]:
            self.issue("error","no_confirmed_te_coverage")
        if self.n["unrecognized_rows"]:
            self.issue("warning","unrecognized_classes_retained_as_uncertain",None,self.n["unrecognized_rows"])
        write(self.out/"issues.tsv",("severity","issue","count","examples"),
              (dict(severity=l,issue=k,count=n,examples=json.dumps(self.examples[l,k],ensure_ascii=False))
               for (l,k),n in sorted(self.problems.items())))
        errors,warnings = ({k:v for (s,k),v in self.problems.items() if s==level} for level in ("error","warning"))
        stats = dict(status="FAIL" if errors else "PASS",suitable_for_audit=not errors,
                     errors=errors,warnings=warnings,fasta_bp=total_bp,seqids=len(self.lengths),
                     seqids_without_features=[r["seqid"] for r in seqids if r["rows"]==0],
                     rc1_parsed=actual is not None,parser_rows=sum(map(len,actual.values())) if actual is not None else None,
                     confirmed_uncertain_overlap_bp=sum(r["confirmed_uncertain_overlap_bp"] for r in seqids),
                     uncertain_rows=self.n["unrecognized_rows"]+self.n["uncertain_marker_rows"],
                     **{s+"_union_bp":totals[s]["union_bp"] for s in SCOPES},
                     **{k:self.n[k] for k in ("rows","confirmed_rows","uncertain_marker_rows","unrecognized_rows",
                       "excluded_rows","matched_rows","classification_fallback_rows","unique_feature_ids",
                       "duplicate_feature_ids","parent_links")})
        save(self.out/"summary.json",stats)
        return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("fasta","gff3","out"):
        parser.add_argument(arg,type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    paths = {"fasta":args.fasta.resolve(strict=True),"edta_gff3":args.gff3.resolve(strict=True),
             "checker":Path(__file__).resolve(),**{k:ROOT/k for k in LOCK}}
    inputs = [dict(role=k,path=p,bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns,sha256=sha(p))
              for k,p in paths.items()]
    write(out/"INPUT_MANIFEST.tsv",("role","path","bytes","mtime_ns","sha256"),inputs)
    for r in inputs:
        if r["role"] in LOCK and r["sha256"]!=LOCK[r["role"]]:
            raise ValueError("rc1 source or configuration digest mismatch "+r["role"])
    sys.dont_write_bytecode = True
    sys.path.insert(0,str(ROOT/"src"))
    from teboundaudit import loci,common
    cfg = tomllib.loads((ROOT/"config/defaults.toml").read_text())["repeats"]
    save(out/"PARAMETERS.json",dict(argv=sys.argv,job_id=os.getenv("LSB_JOBID"),host=socket.gethostname(),
         version="0.1.0rc1",pinned=LOCK,repeats=cfg,coordinates="GFF3 1-based closed to 0-based half-open",
         coverage="Union per seqid across strands. Per-class overlaps must not be summed across classes. "
                  "Identical spans count as duplicates. Nested rows exclude identical copies.",
         decision="Technical compatibility with rc1 on this exact FASTA. Missing or reused feature IDs are "
                  "reported because rc1 qualifies identifiers by source line. Unrecognized classes are "
                  "uncertain. Partial tracks and assembly identity need independent provenance checks."))
    check = Check(out)
    check.reference(paths["fasta"])
    try:
        actual = loci.repeats(paths["edta_gff3"],cfg)
    except (ValueError,IndexError) as exc:
        check.issue("error","rc1_parse_failure",None,repr(exc))
        actual = None
    check.inspect(paths["edta_gff3"],cfg,actual)
    for r in inputs:
        p = r["path"]
        if (p.stat().st_size,p.stat().st_mtime_ns)!=(r["bytes"],r["mtime_ns"]):
            check.issue("error","input_changed",None,p)
    summary = check.report(actual,common.union)
    (out/"SHA256SUMS.txt").write_text("".join(sha(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())))
    print(json.dumps(summary,ensure_ascii=False),flush=True)
    if not summary["suitable_for_audit"]:
        raise SystemExit(2)


if __name__=="__main__":
    main()
