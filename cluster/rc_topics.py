"""rc1 TAIR10 nuclear chromosome, arm A, read-only independent audit.

python cluster/rc_topics.py WORK ORIGINAL_ENSEMBL_PLANTS_63.gff3.gz SEQID
No biological decision is changed here. Outputs are confined to WORK/topics.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tomllib
from urllib.parse import unquote


CHROMS = tuple("12345")
REF = "1b2b999431bdca667b3181c15dcbdc6b38b64001da07eec8149b674a28848754"
HOST = "84976d307b77f1859bb68ec6ea91cf8c0a31f0b3a57b3a552fbce2cc2b89844a"
TE = "a8a206755f61432eaa7f5046528729c0c1f375513c1a416efe8b1b61a2a315b4"
GFF = "39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903"
CONFIG = Path(__file__).resolve().parents[1]/"config/defaults.toml"
CHIMERA = "reference_chimera_or_split_conflict"
MOVED = "outside_te_window_after_refinement"
AB, CLEAN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE","CLEAN_INTACT_BOUNDARY"
POS, PURE = "GENUINE_TE_EXONIZATION","PURE_TE_MISANNOTATED_AS_GENE"
STRUCT = ("TE_SWALLOWED_EXON","TE_SPLIT_GENE","MASKING_TRUNCATED_GENE")
LABELS = (*STRUCT,PURE,POS,CLEAN,AB)
ORDER = ("assembly_n_gap_in_locus","te_domestication_conflict","homology_transcript_conflict",
         "weak_positive","projection_unresolved","te_exon_lacks_transcript_evidence",
         "ambiguous_paralog_or_tandem_split","multiple_artifact_hypotheses",
         "gray_zone_overlap_or_coverage","repeat_class_unresolved",
         "no_repeat_after_refinement","insufficient_evidence")
csv.field_size_limit(64<<20)


def check(ok,why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def compact(x):
    return json.dumps(x,ensure_ascii=False,separators=(",",":"),allow_nan=False)


def val(x):
    if x is None:
        return "."
    return compact(x) if isinstance(x,(bool,dict,list,tuple)) else x


def dump(p,x):
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")


def table(p,rows,fields=None):
    rows = list(rows)
    fields = fields or list(dict.fromkeys(k for r in rows for k in r)) or ["event_id"]
    with p.open("x",encoding="utf8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(fields)
        for r in rows:
            w.writerow([val(r.get(k)) for k in fields])


def unique(rows,key,topic):
    result = {}
    for r in rows:
        k = key(r)
        check(k not in result and k not in ("","."),f"{topic} repeated or absent key {k}")
        result[k] = r
    return result


def same(a,b,topic):
    a,b = set(a),set(b)
    check(a==b,f"{topic} left-only {len(a-b)} {sorted(a-b)[:4]} right-only {len(b-a)} {sorted(b-a)[:4]}")


def union(intervals):
    merged = []
    for x,y in sorted(intervals):
        check(x>=0 and x<y,f"invalid interval {x} {y}")
        if merged and x<=merged[-1][1]:
            merged[-1][1] = max(y,merged[-1][1])
        else:
            merged.append([x,y])
    return merged


def length(blocks):
    return sum(b-a for a,b in blocks)


def overlap(cds,blocks):
    return [sum(max(0,min(b,y)-max(a,x)) for x,y in blocks) for a,b in cds]


def canonical(ref,strand,ids,genes):
    coords = [[g,genes[g]["start0"],genes[g]["end0"]] for g in ids]
    check(all(genes[g]["strand"]==strand for g in ids) and
          sorted(coords,key=lambda x:x[1:],reverse=strand=="-")==coords,"bad transcription order "+str(ids))
    seqid = genes[ids[0]]["seqid"]
    check(all(genes[g]["seqid"]==seqid for g in ids),"cross-contig members")
    raw = json.dumps([ref,seqid,strand,coords],separators=(",",":")).encode()
    return "E"+hashlib.sha256(raw).hexdigest()[:24]


def source(path,seqid):
    genes,transcripts,cds,stops = {},{},defaultdict(list),defaultdict(list)
    biotypes,chrom = Counter(),Counter()
    with gzip.open(path,"rt",encoding="utf8") as f:
        for n,line in enumerate(f,1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            x = line.rstrip("\r\n").split("\t")
            check(len(x)==9,f"bad GFF line {n}")
            seq,kind = x[0],x[2].lower()
            if kind!="gene" and (seq!=seqid or kind not in ("mrna","transcript","cds","stop_codon")):
                continue
            at = {k:unquote(v) for kv in x[8].split(";") if "=" in kv for k,v in [kv.split("=",1)]}
            key = at.get("ID",".")
            a,b = int(x[3])-1,int(x[4])
            if kind in ("mrna","transcript","cds","stop_codon"):
                parents = at.get("Parent","").split(",")
                if kind=="stop_codon":
                    for tid in parents:
                        stops[tid].append((a,b))
                elif kind=="cds":
                    for tid in parents:
                        cds[tid].append((a,b,x[7]))
                else:
                    check(key not in transcripts,"duplicate GFF transcript "+key)
                    transcripts[key] = parents
                continue
            biotype = at.get("biotype",at.get("gene_biotype","."))
            record = dict(seqid=seq,gff_id=key,gene_id=at.get("gene_id","."),name=at.get("Name","."),
                          biotype=biotype,feature=x[2],start0=a,end0=b,strand=x[6],line_no=n)
            if biotype=="protein_coding":
                chrom[seq] += 1
            if seq==seqid:
                check(key not in genes and key!=".","duplicate/missing GFF gene "+key)
                genes[key] = record
                biotypes[biotype] += 1
    coding = {g:r for g,r in genes.items() if r["biotype"]=="protein_coding"}
    check(coding and all(r["gene_id"] not in (".","") and
          r["gff_id"].removeprefix("gene:")==r["gene_id"] for r in coding.values()),
          "invalid Ensembl gene_id on a coding gene")
    unique(coding.values(),lambda r:r["gene_id"],"stable coding gene")
    original = defaultdict(set)
    for tid,parents in transcripts.items():
        for g in parents:
            if g in genes:
                original[g].add(tid)
    return genes,original,cds,stops,biotypes,chrom


def consensus(decisions):
    labels = {r["label"] for r in decisions}
    if any(r["reason_code"]==CHIMERA for r in decisions):
        check(labels=={AB} and all(r["reason_code"]==CHIMERA and r["protected"]=="true"
              for r in decisions),"partial split-conflict override")
        return AB,CHIMERA
    definite = labels-{AB}
    if len(definite)>1:
        return AB,"isoform_conflict"
    if AB in labels:
        reasons = {r["reason_code"] for r in decisions if r["label"]==AB}
        check(reasons and reasons<=set(ORDER),"invalid per-context abstention "+str(reasons))
        return AB,next(x for x in ORDER if x in reasons)
    return next(iter(definite)),"."


def combinations(audit,models,rows,trace):
    """Deduplicate the per-member rows, then require the complete Cartesian product."""
    eid = audit["event_id"]
    members = json.loads(audit["gene_ids"])
    choices,groups = defaultdict(list),defaultdict(dict)
    for m in models:
        choices[m["gene_id"]].append(m["transcript_id"])
    same(choices,members,"missing member "+eid)
    for r in rows:
        i,g = int(r["context_index"]),r["gene_id"]
        check(g in choices and g not in groups[i] and r["transcript_id"] in choices[g],"context member "+eid)
        groups[i][g] = r
    size = math.prod(len(choices[g]) for g in members)
    check(len(groups)==size==int(trace["context_count"]) and sorted(groups)==list(range(size)),"context count "+eid)
    selected,seen = [],set()
    for i in range(size):
        group = groups[i]
        same(group,members,"incomplete context "+eid)
        tids = tuple(group[g]["transcript_id"] for g in members)
        check(tids not in seen,"repeated combination "+eid)
        seen.add(tids)
        first = group[members[0]]
        check(first["label"] in LABELS and (first["label"]==AB)==(first["reason_code"]!="."),"bad label "+eid)
        for r in group.values():
            check(tuple(json.loads(r["member_transcripts"]))==tids and
                  r["representative_context"]==str(i==0).lower() and
                  all(r[k]==first[k] for k in ("label","reason_code","protected","mechanism_tag","evidence_flags")),
                  "discordant rows within context "+eid)
        selected.append(first)
    check(consensus(selected)==(audit["label"],audit["reason_code"]),"incorrect event aggregation "+eid)
    protected = any(r["protected"]=="true" for r in selected)
    check(str(protected).lower()==audit["protected"] and (not protected or audit["fix_id"]=="."),
          "protection or draft mismatch "+eid)
    check(audit["label"]!=AB or audit["fix_id"]==".","draft for abstention "+eid)
    return selected


def variation(id_list,gid,rows):
    """Keep other members fixed when attributing disagreement to a particular gene."""
    col = id_list.index(gid)
    strata = defaultdict(list)
    for row in rows:
        tids = json.loads(row["member_transcripts"])
        strata[tuple(tids[:col]+tids[col+1:])].append(row)
    groups = [{r["label"] for r in items} for items in strata.values()]
    return dict(any_label_change=any(len(x)>1 for x in groups),
                definite_conflict=any(len(x-{AB})>1 for x in groups),
                different_reason_only=any(len({r["label"] for r in rows2})==1 and
                    len({r["reason_code"] for r in rows2})>1 for rows2 in strata.values()))


class Topics:
    def __init__(self,work,gff,seqid):
        self.work,self.gff,self.seq = work,gff,seqid
        self.out = work/"topics"
        self.out.mkdir()
        self.files,self.sums,self.report = {},{},dict(status="FAILED",seqid=self.seq,arm="A",
                                                    job=os.getenv("LSB_JOBID"),argv=sys.argv)

    def record(self,p):
        if p not in self.files:
            self.files[p] = dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
        return self.files[p]["sha256"]

    def path(self,rel):
        p = self.work/rel
        stage = p.parent
        if stage not in self.sums:
            sums = stage/"SHA256SUMS.txt"
            self.record(sums)
            self.sums[stage] = {s[1].removeprefix("./"):s[0] for s in
                                (l.split("  ",1) for l in sums.read_text(encoding="utf8").splitlines())}
        check(self.record(p)==self.sums[stage].get(p.name),"unverified stage output "+str(p))
        return p

    def rows(self,rel):
        with self.path(rel).open(encoding="utf8",newline="") as f:
            for row in csv.DictReader(f,delimiter="\t"):
                check(None not in row and None not in row.values(),"malformed row "+rel)
                yield row

    def idx(self,rel,key="event_id"):
        return unique(self.rows(rel),lambda r:r[key],rel)

    def parameters_and_locks(self):
        self.cfg_sha = self.record(CONFIG)
        cfg = tomllib.loads(CONFIG.read_text(encoding="utf8"))
        check("MITE" in cfg["repeats"]["include_classes"] and
              cfg["benchmark"]["baseline_cds_threshold"]==0.1 and cfg["overlap"]["pure_cds_fraction"]==0.8,
              "expected rc1 thresholds and MITE inclusion")
        self.homology = cfg["homology"]
        self.parameters = {}
        for stage in ("scan","refined","domains","A/evidence","A/result"):
            meta = json.loads(self.path(stage+"/PARAMETERS.json").read_text(encoding="utf8"))
            check(meta["status"]=="SUCCESS" and meta["config_sha256"]==self.cfg_sha and meta["config"]==cfg,
                  "incomplete stage or different configuration "+stage)
            self.parameters[stage] = meta
        check(self.parameters["refined"]["query_sha256"]==HOST,"unexpected query library")
        self.report["domain_locks"] = self.parameters["domains"]["source_lock"]
        self.report["homology"] = self.homology

    def census(self):
        check(self.record(self.gff)==GFF,"expected the original compressed Ensembl Plants 63 GFF3")
        genes,original,cds,stops,types,chrom = source(self.gff,self.seq)
        owners = self.idx("refined/gene_ownership.tsv","gene_id")
        excluded = self.idx("refined/excluded.tsv","gene_id")
        ignored = self.idx("scan/excluded.tsv","gene_id")
        parents = self.idx("scan/events.tsv")
        events = self.idx("refined/events.tsv")
        audit = self.idx("A/result/audit.tsv")
        lineage = self.idx("refined/lineage.tsv")
        self.traces = self.idx("A/result/decision_trace.tsv")
        self.genes,self.owners,self.audit = genes,owners,audit
        same(owners,genes,"all gene records vs owners")
        same(excluded,{g for g,r in owners.items() if r["scope"]!="candidate"},"exclusion set")
        same(events,audit,"audit vs refined")
        same(events,self.traces,"trace vs refined")
        same(lineage,{o["event_id"] for o in owners.values() if o["parent_event_id"]!="."},"child roster")
        source_manifest = list(self.rows("scan/INPUT_MANIFEST.tsv"))
        ref = REF
        options = self.parameters["scan"]["options"]
        check(options["seqid"]==self.seq and options["assembly"]=="TAIR10","unexpected scan selection")
        for key,digest in (("fasta",REF),("genes",GFF),("te",TE),("config",self.cfg_sha)):
            found = [r["sha256"] for r in source_manifest if Path(r["path"]).name==Path(options[key]).name]
            check(found==[digest],"unexpected scan input "+key)
        for gid,r in owners.items():
            src = genes[gid]
            check(r["scope"] in {"candidate","outside_te_window",MOVED,"no_coding_transcript"}
                  and (r["scope"]=="candidate")==(r["reason"]==".")
                  and (r["parent_event_id"]!=".")==(r["scope"] in ("candidate",MOVED)),
                  "invalid scope or parent "+gid)
            check(r["seqid"]==self.seq and (int(r["start0"]),int(r["end0"]),r["strand"])==
                  (src["start0"],src["end0"],src["strand"]),"source coordinates "+gid)
            if gid in excluded:
                check(excluded[gid]==r and r["scope"]==r["reason"] and
                      r["event_id"]==canonical(ref,r["strand"],[gid],genes),"exclusion "+gid)
            if gid in ignored:
                check(r["scope"]==ignored[gid]["reason"] and r["parent_event_id"]==".","scan exclusion "+gid)
        for table_name,records,omit in (("scan",parents,ignored),("refined",events,excluded)):
            seen = set()
            for e,r in records.items():
                ids = json.loads(r["gene_ids"])
                check(ids and len(ids)==len(set(ids)) and seen.isdisjoint(ids) and r["seqid"]==self.seq
                      and int(r["start0"])==min(genes[g]["start0"] for g in ids)
                      and int(r["end0"])==max(genes[g]["end0"] for g in ids)
                      and canonical(ref,r["strand"],ids,genes)==e,"event identity "+e)
                seen.update(ids)
                field = "parent_event_id" if table_name=="scan" else "event_id"
                check(all(owners[g][field]==e for g in ids),"membership "+e)
                if table_name=="refined":
                    a = audit[e]
                    check(all(a[k]==v for k,v in r.items()) and a["config_sha256"]==self.cfg_sha and
                          a["parent_event_id"]==lineage[e]["parent_event_id"] and
                          all(owners[g]["parent_event_id"]==a["parent_event_id"] for g in ids),"audit identity "+e)
            same(seen,genes.keys()-omit.keys(),table_name+" coverage")
        for e,r in lineage.items():
            ids = json.loads(r["gene_ids"])
            check(r["parent_event_id"] in parents and r["parent_gene_ids"]==parents[r["parent_event_id"]]["gene_ids"]
                  and all(owners[g]["event_id"]==e and owners[g]["scope"]==r["scope"] for g in ids)
                  and ((e in events and events[e]["gene_ids"]==r["gene_ids"]) or
                       (r["scope"]==MOVED and len(ids)==1 and r["local_repeat_state"]=="none")),
                  "lineage "+e)
        self.lineage = lineage
        self.models = defaultdict(list)
        key = lambda r:(r["gene_id"],r["transcript_id"])
        before = unique(self.rows("scan/models.tsv"),key,"scan transcript")
        after = unique(self.rows("refined/models.tsv"),key,"refined transcript")
        translations = unique(self.rows("domains/translations.tsv"),key,"translation")
        self.translations = translations
        same(translations,before,"translations vs full scan")
        same(after,{k for k in before if k[0] not in excluded},"transcript conservation")
        for k,r in before.items():
            g,t = k
            check(t in original[g] and r["event_id"]==owners[g]["parent_event_id"]
                  and translations[k]["event_id"]==r["event_id"] and translations[k]["cds"]==r["cds"],
                  "source transcript or translation "+t)
            segments = sorted(cds[t])
            check(union([(a,b) for a,b,_ in segments]+stops[t])==json.loads(r["cds"]) and
                  [int(z) for _,_,z in segments]==json.loads(r["phases"]),"original CDS "+t)
            if k in after:
                m = after[k]
                check(dict(r,event_id=owners[g]["event_id"])==m,"model changed during refinement "+t)
                self.models[m["event_id"]].append(m)
        same(self.models,events,"model event roster")
        rejected = list(self.rows("scan/rejected_models.tsv"))
        check(rejected==list(self.rows("refined/rejected_models.tsv")),"rejection roster changed")
        rejected_tids = {r["transcript_id"] for r in rejected}
        self.gene_rows = {}
        source_rows = []
        for g,src in genes.items():
            owner = owners[g]
            entries = []
            for t in sorted(original[g]):
                status = ("audited" if (g,t) in after else "removed_after_refinement" if (g,t) in before
                          else "rejected" if t in rejected_tids else "no_CDS" if not cds[t]
                          else "outside_scan_scope" if g in ignored else "unaccounted")
                check(status!="unaccounted","unaccounted coding transcript "+g+"/"+t)
                entries.append(status)
                source_rows.append(dict(seqid=self.seq,gff_id=g,gene_id=src["gene_id"],transcript_id=t,
                                        cds_parts=len(cds[t]),scope=owner["scope"],disposition=status))
            self.gene_rows[g] = dict(src,scope=owner["scope"],event_id=owner["event_id"],
                   parent_event_id=owner["parent_event_id"],original_mrna=len(entries),
                   original_with_cds=sum(bool(cds[t]) for t in original[g]),
                   audited_isoforms=entries.count("audited"),rejected_isoforms=entries.count("rejected"))
        table(self.out/"source_transcripts.tsv",source_rows)
        self.report.update(reference_sha256=ref,gff_sha256=GFF,config_sha256=self.cfg_sha,te_sha256=TE,host_sha256=HOST,
            chromosome_protein_coding_counts=chrom,gene_biotypes=types,gff_genes=len(genes),
            coding_genes=types["protein_coding"],coding_gene_scope=Counter(r["scope"] for r in
            self.gene_rows.values() if r["biotype"]=="protein_coding"),all_gene_scope=Counter(r["scope"] for r in owners.values()),
            rejected_rows=len(rejected),rejection_codes=Counter(r["reason_code"] for r in rejected),
            source_transcripts=Counter(r["disposition"] for r in source_rows),parents=len(parents),
            refined_children=len(lineage),events=len(events),models=len(after),
            repeat_states=Counter(lineage[e]["local_repeat_state"] for e in events),
            unique_ownership=True,translations=Counter(v["status"] for v in translations.values()))

    def projections(self):
        """Recompute strong CDS-anchored hosts from all retained hits, not only the best."""
        project = json.loads(self.path("refined/project.json").read_text(encoding="utf8"))
        check(project["query_sha256"]==HOST and project["scan_sha256"]==
              self.parameters["refined"]["refined_scan_sha256"],"wrong refined projection source")
        records = unique(project["events"],lambda p:p["event_id"],"refined projections")
        same(records,self.audit,"projection roster")
        reproj = self.idx("refined/reprojection.tsv")
        same(reproj,self.lineage,"reprojection roster")
        reruns = 0
        for e,r in reproj.items():
            line = self.lineage[e]
            expected = (line["scope"]=="candidate" and line["local_repeat_state"]=="confirmed"
                        and r["old_status"]=="complete" and r["old_off_locus"]=="true"
                        and int(r["old_aligned_hits"])==0)
            check(r["eligible"]==r["reprojected"]==val(expected) and r["scope"]==line["scope"]
                  and r["parent_event_id"]==line["parent_event_id"],"reprojection selection "+e)
            if e not in records:
                continue
            p = records[e]
            check(p["status"]==r["new_status"]=="complete" and p["queries_seen"]==int(r["queries_seen"])==53625
                  and len(p["hits"])==int(r["new_aligned_hits"]) and not p.get("capped")
                  and not p.get("core_capped") and (r["core_result"]=="not_run" or
                  (int(r["core_queries"])==53625 and r["core_status"]=="complete")),
                  "incomplete query roster "+e)
            reruns += expected
        self.report["reprojected"] = reruns
        self.hits = {e:unique(p["hits"],lambda h:h["hit_id"],"projection "+e) for e,p in records.items()}

    def host_metrics(self,e,t,pieces):
        c,cds_bp = self.homology,length(pieces)
        metrics = {}
        for hid,h in self.hits[e].items():
            if h["strand"]!=self.audit[e]["strand"]:
                continue
            mapped = sum(overlap(pieces,union(h["cds"])))
            if not mapped:
                continue
            n = length(union(h["segments"][t]))
            q = length(union(h["query"]))
            trusted = (h["identity"]>=c["min_aa_identity"] and n>=c["min_anchor_aa"]
                       and q>=max(c["min_anchor_aa"],h["L"]*c["min_host_hit_query_fraction"]))
            strong = (trusted and mapped>=cds_bp*c["strong_model_fraction"]
                      and n/h["L"]>=c["strong_query_fraction"])
            metrics[hid] = dict(ref=h["ref"],hit_id=hid,identity=h["identity"],qcov_on_member=n/h["L"],
                                model_cds_coverage=mapped/cds_bp,complete=h["complete"],ptc=h["ptc"],fs=h["fs"],
                                trusted=trusted,strong=strong)
        return metrics

    def evidence(self):
        meta = self.parameters["A/evidence"]
        check(not any(meta["evidence_files"][k] for k in ("bam","sj","full")),"RNA supplied to A")
        check({Path(x).name for x in meta["evidence_files"]["domains"]}==
              {"viridiplantae.domtblout","tir.domtblout"},"unexpected domain resources in A")
        check(not list(self.rows("A/evidence/sample_support.tsv")),"sample rows in A")
        self.decisions,self.domains,self.repeats = defaultdict(list),defaultdict(list),defaultdict(dict)
        for row in self.rows("A/result/transcript_decisions.tsv"):
            self.decisions[row["event_id"]].append(row)
        same(self.decisions,self.audit,"transcript decisions")
        self.independent = defaultdict(list)
        for row in self.rows("A/result/independent_split_refs.tsv"):
            check(row["event_id"] in self.audit and row["blocked"] in ("true","false"),
                  "unmatched split check "+str(row))
            self.independent[row["event_id"]].append(row)
        valid = {(e,r["transcript_id"]) for e,ms in self.models.items() for r in ms}
        for name in ("domains","review_auxiliary"):
            for row in self.rows("A/evidence/"+name+".tsv"):
                key = (row["event_id"],row["transcript_id"])
                check(key in valid,"foreign domain "+str(key))
                self.domains[key].append(row)
        seen = Counter()
        for row in self.rows("refined/te_overlaps.tsv"):
            e,t,rid = row["event_id"],row["transcript_id"],row["repeat_id"]
            check((e,t) in valid,"foreign repeat "+str((e,t)))
            x = (int(row["start0"]),int(row["end0"]),row["classification"],row["confirmed_te"])
            check(x[3] in ("true","false") and self.repeats[e].setdefault(rid,x)==x,"repeat metadata "+rid)
            seen[e,t] += 1
        for e,t in valid:
            check(seen[e,t]==len(self.repeats[e]),"incomplete repeat rows "+e+" "+t)
        self.written = set()
        path = self.path("A/result/proposed_fixes.gff3")
        check(path.stat().st_mode & 0o777==0o444,"draft permissions must be 0444")
        for line in path.read_text(encoding="utf8").splitlines():
            if not line or line.startswith("#"):
                continue
            x = line.split("\t")
            check(len(x)==9 and x[0]==self.seq,"out-of-scope GFF3")
            if x[2]!="gene":
                continue
            at = dict(v.split("=",1) for v in x[8].strip(";").split(";"))
            e = at["event_id"]
            r = self.audit[e]
            check(e not in self.written and at["ID"]==r["fix_id"] and at["status"]=="review_only"
                  and r["protected"]=="false" and r["label"] in STRUCT,"unsafe draft "+e)
            self.written.add(e)
        same(self.written,{e for e,a in self.audit.items() if a["fix_id"]!="."},"draft roster")

    def check_independent(self,e,r,contexts,metrics):
        """A has no RNA override. Verify each reported set against retained alignments."""
        flags = set(json.loads(r["evidence_flags"]))
        blocked = r["reason_code"]==CHIMERA
        detail = self.independent.get(e,[])
        check(bool(detail)==blocked==("independent_split_refs" in flags),"split reference roster "+e)
        if not (blocked or r["label"]==STRUCT[1]):
            return
        groups = defaultdict(dict)
        genes = json.loads(r["gene_ids"])
        check(len(genes)>1 and r["single_projection_bridge"]=="true","expected bridge "+e)
        possible = {}
        for i,c in enumerate(contexts):
            bridges = {self.hits[e][hid]["ref"] for hid in json.loads(c["projection_ids"])}
            check(len(bridges)==1,"ambiguous bridge "+e)
            owners = defaultdict(set)
            members = list(zip(genes,json.loads(c["member_transcripts"]),strict=True))
            for g,t in members:
                for h in metrics[g,t].values():
                    if h["trusted"] and h["ref"] not in bridges:
                        owners[h["ref"]].add(g)
            eligible = {g:{hid for hid,h in metrics[g,t].items() if h["strong"] and h["fs"]==h["ptc"]==0
                           and owners[h["ref"]]=={g}} for g,t in members}
            if all(eligible.values()):
                possible[i] = eligible
        for item in detail:
            i = int(item["context_index"])
            g,t = item["gene_id"],item["transcript_id"]
            check(0<=i<len(contexts) and g in genes and g not in groups[i] and item["blocked"]=="true",
                  "invalid split evidence key "+e)
            c = contexts[i]
            check(t==json.loads(c["member_transcripts"])[genes.index(g)] and
                  item["bridge_ref"] in {self.hits[e][hid]["ref"] for hid in json.loads(c["projection_ids"])},
                  "independent evidence is from a different combination "+e)
            hit = metrics[g,t][item["hit_id"]]
            check(item["hit_id"] in possible[i][g] and hit["ref"]==item["ref"]!=item["bridge_ref"] and
                  all(val(hit[k])==item[k] or str(hit[k])==item[k] for k in ("fs","ptc","complete")) and
                  all(math.isclose(float(item[k]),hit[k],rel_tol=1e-10,abs_tol=1e-12)
                      for k in ("qcov_on_member","model_cds_coverage","identity")),
                  "alternate reference alignment mismatch "+e+" "+t)
            groups[i][g] = item
        same(groups,possible,"independent reference combinations "+e)
        if not blocked:
            return
        expected = set()
        for i,group in groups.items():
            same(group,genes,"independent evidence members "+e)
            refs = [group[g]["ref"] for g in genes]
            check(len(set(refs))==len(genes) and len({v["bridge_ref"] for v in group.values()})==1,
                  "no distinct alternatives "+e)
            expected.add("independent_split_refs:"+",".join(refs))
        codes = {v for v in flags if v.startswith("independent_split_refs:")}
        check(codes and codes==expected,"untraceable alternative pair "+e)
        for c in contexts:
            check(c["protected"]=="true" and c["reason_code"]==CHIMERA and c["label"]==AB
                  and flags==set(json.loads(c["evidence_flags"])),"unprotected split context "+e)

    def summarize_event(self,e,r):
        ids = json.loads(r["gene_ids"])
        tx = self.models[e]
        rows = self.decisions[e]
        trace = self.traces[e]
        check(all(trace[k]==r[k] for k in ("label","reason_code","protected","evidence_flags","fix_id")),
              "decision trace mismatch "+e)
        contexts = combinations(r,tx,rows,trace)
        representative = json.loads(trace["representative_tids"])
        check(representative==json.loads(contexts[0]["member_transcripts"]),"representative combination "+e)
        for context in contexts:
            self.contexts.append({"seqid":self.seq,**{k:context[k] for k in ("event_id","context_index","member_transcripts",
                "representative_context","projection_status","label","reason_code","mechanism_tag",
                "protected","evidence_flags","draft_hit")}})
        lookup = defaultdict(list)
        for item in rows:
            lookup[item["gene_id"],item["transcript_id"]].append(item)
        check(r["transcript_state"]=="not_provided" and not json.loads(r["rna_sample_order"]) and
              r["label"]!=POS,"RNA-only decision or sample in A "+e)
        check([m["transcript_id"] for m in tx]==json.loads(r["transcript_ids"]),"model order "+e)
        repeat = self.repeats[e]
        check(list(repeat)==json.loads(r["te_ids"]) and
              [info[2] for info in repeat.values()]==json.loads(r["te_classes"]),"repeat order "+e)
        definite,uncertain = (union((a,b) for a,b,_,v in repeat.values() if v==state) for state in ("true","false"))
        models = unique(json.loads(trace["models"]),lambda x:(x["gid"],x["tid"]),"trace")
        same(models,lookup,"trace vs combinations "+e)
        segments,all_bp,records,metrics = [],[],[],{}
        for m in tx:
            g,t = m["gene_id"],m["transcript_id"]
            model = models[g,t]
            pieces = json.loads(m["cds"])
            check(union(pieces)==pieces,"overlapping CDS "+t)
            segments.extend(pieces)
            cds_bp = length(pieces)
            per_piece = overlap(pieces,definite)
            te = sum(per_piece)
            all_bp.extend(per_piece)
            check(cds_bp==model["cds_bp"] and model["bp"]==per_piece,"trace CDS overlap "+t)
            domains = self.domains[e,t]
            hits = [x for x in domains if x["status"]=="accepted"]
            intervals = union((int(x["start_aa"])-1,int(x["end_aa"])) for x in hits)
            translation = self.translations[g,t]
            check(length(intervals)==model["domain_aa"] and (not hits or translation["status"] in
                  ("SEARCHED","SHARED_TARGET")),"inconsistent domain counts "+t)
            d = lookup[g,t]
            labels = sorted({x["label"] for x in d})
            metrics[g,t] = self.host_metrics(e,t,pieces)
            strong = [h for h in metrics[g,t].values() if h["strong"]]
            same([h["hit_id"] for h in strong],model["strong_hits"],"strong host hits "+t)
            check(model["strong"]==bool(strong) and len(strong)==len(model["strong_hits"]),"strong host state "+t)
            # Serialize independently verified metrics in the classifier's ranking order.
            strong = [metrics[g,t][hid] for hid in model["strong_hits"]]
            guard = bool(model["strong"] and (10*te>=8*cds_bp or model["domain_aa"]>0))
            row = dict(seqid=self.seq,event_id=e,gff_id=g,gene_id=self.genes[g]["gene_id"],name=self.genes[g]["name"],
                       transcript_id=t,cds_bp=cds_bp,confirmed_te_bp=te,cds_te_fraction=te/cds_bp,
                       cds_intervals0=pieces,cds_te_bp=per_piece,
                       overlapping_te_classes=sorted({cls for a,b,cls,v in repeat.values() if v=="true" and
                                                      any(x<b and y>a for x,y in pieces)}),
                       uncertain_bp=sum(overlap(pieces,uncertain)),naive_10pct=10*te>=cds_bp,
                       translation=translation["status"],translation_issues=json.loads(translation["issues"]),
                       orf_complete=model["orf"]["complete"],strong_host=model["strong"],
                       strong_host_hits=strong,strong_flagged=model["strong"] and 10*te>=cds_bp,
                       strong_flagged_guard=guard and 10*te>=cds_bp,split_conflict=r["reason_code"]==CHIMERA,
                       strong_hit_ids=model["strong_hits"],model_cds_coverage=model["cov"],
                       domain_aa=model["domain_aa"],domains=sorted({a["domain"] for a in hits}),
                       auxiliary=sorted({a["domain"] for a in domains if a["status"]=="auxiliary"}),
                       own_domestication_guard=guard,context_count=len(d),context_labels=labels,
                       context_reasons=sorted({x["reason_code"] for x in d if x["reason_code"]!="."}),
                       context_label_consistent=len(labels)==1,
                       all_contexts_equal_final=all((x["label"],x["reason_code"])==(r["label"],r["reason_code"]) for x in d),
                       protected_contexts=sum(x["protected"]=="true" for x in d),
                       context_indices=[int(x["context_index"]) for x in d],label=r["label"],reason_code=r["reason_code"],
                       event_protected=r["protected"]=="true",fix_id=r["fix_id"])
            records.append(row)
        check([x["cds_bp"] for x in records]==json.loads(r["cds_bp"]) and
              [x["cds_te_fraction"] for x in records]==json.loads(r["cds_te_fraction"]) and
              all_bp==json.loads(r["cds_te_bp"]),"audit overlap "+e)
        check([x["domain_aa"] for x in records]==json.loads(r["domain_aa"]),"audit domain totals "+e)
        # The public event field is a vector, in transcript_ids order. Independently
        # recalculate the a5 rule with exact integers from CDS and repeat coordinates.
        fractions = json.loads(r["cds_te_fraction"])
        official = any(x>=0.10 for x in fractions)
        any_iso = any(x["naive_10pct"] for x in records)
        check(official==any_iso,"a5 threshold vs overlap recalculation "+e)
        protected = r["protected"]=="true"
        guard = any(x["own_domestication_guard"] for x in records)
        flags = json.loads(r["evidence_flags"])
        blocked = r["reason_code"]==CHIMERA
        check((guard or blocked)==protected and not (guard and blocked) and
              guard==("domestication_guard" in flags) and blocked==(CHIMERA in flags) and
              (not protected or (r["label"]==AB and r["fix_id"]==".")),"guard mismatch "+e)
        self.check_independent(e,r,contexts,metrics)
        for context in contexts:
            members = set(json.loads(context["member_transcripts"]))
            context_guard = any(x["own_domestication_guard"] and x["transcript_id"] in members for x in records)
            check((context_guard or blocked)==(context["protected"]=="true") and
                  context_guard==("domestication_guard" in json.loads(context["evidence_flags"])),
                  "context protection "+e)
        for g in ids:
            sub = [x for x in records if x["gff_id"]==g]
            changes = variation(ids,g,contexts)
            check(len(sub)==self.gene_rows[g]["audited_isoforms"]>0,"gene model count "+g)
            self.gene_rows[g].update(**changes,naive_10pct=any(x["naive_10pct"] for x in sub),
                own_guard=any(x["own_domestication_guard"] for x in sub),event_protected=protected,
                strong_host=any(x["strong_host"] for x in sub),split_conflict=blocked,
                strong_flagged=any(x["strong_flagged"] for x in sub),
                strong_flagged_guard=any(x["strong_flagged_guard"] for x in sub),
                strong_flagged_guard_tids=[x["transcript_id"] for x in sub if x["strong_flagged_guard"]],
                context_labels=sorted({label for x in sub for label in x["context_labels"]}),
                context_reasons=sorted({q for x in sub for q in x["context_reasons"]}),
                label=r["label"],reason_code=r["reason_code"],fix_id=r["fix_id"])
        all_cds = union(segments)
        event_te = sum(overlap(all_cds,definite))
        labels = sorted({x["label"] for x in contexts})
        reasons = sorted({x["reason_code"] for x in contexts if x["reason_code"]!="."})
        decision = ("conflicting_definite_labels" if r["reason_code"]=="isoform_conflict" else
                    "decision_and_abstention" if AB in labels and len(labels)>1 else
                    "different_abstentions" if len(reasons)>1 else "concordant")
        state = ("explicit_guard" if guard else CHIMERA if blocked else "abstention_without_guard" if r["label"]==AB else
                 "clean" if r["label"]==CLEAN else "pure_TE_candidate" if r["label"]==PURE else "structural_candidate")
        result = dict(event_id=e,seqid=self.seq,start0=int(r["start0"]),end0=int(r["end0"]),strand=r["strand"],
                     gene_ids=ids,stable_gene_ids=[self.genes[g]["gene_id"] for g in ids],
                     names=[self.genes[g]["name"] for g in ids],repeat_state=self.lineage[e]["local_repeat_state"],
                     parent_event_id=r["parent_event_id"],isoform_counts=[self.gene_rows[g]["audited_isoforms"] for g in ids],
                     transcripts=len(tx),contexts=len(contexts),context_labels=labels,context_reasons=reasons,
                     context_agreement=decision,representative_label=contexts[0]["label"],
                     representative_reason=contexts[0]["reason_code"],label=r["label"],mechanism_tag=r["mechanism_tag"],
                     reason_code=r["reason_code"],protected=protected,protection_review=state,
                     domestication_guard=guard,split_conflict=blocked,
                     strong_flagged_guard_gene_ids=[self.genes[g]["gene_id"] for g in ids
                                                    if self.gene_rows[g]["strong_flagged_guard"]],
                     independent_split_refs=[f.split(":",1)[1] for f in flags if f.startswith("independent_split_refs:")],
                     guard_transcripts=[x["transcript_id"] for x in records if x["own_domestication_guard"]],
                     transcript_ids=json.loads(r["transcript_ids"]),cds_bp=json.loads(r["cds_bp"]),
                     transcript_te_bp=[x["confirmed_te_bp"] for x in records],cds_te_bp=all_bp,cds_te_fraction=fractions,
                     overlapping_te_classes=sorted({v for x in records for v in x["overlapping_te_classes"]}),
                     naive_10pct=official,proposed_removal=official,any_transcript_ge10=any_iso,
                     flagged_unprotected_abstention=official and not protected and r["label"]==AB,
                     flagged_guard_same_transcript=any(x["naive_10pct"] and x["own_domestication_guard"] for x in records),
                     representative_tids=representative,
                     representative_ge10=any(x["naive_10pct"] and x["transcript_id"] in representative for x in records),
                     flagged_transcripts=[x["transcript_id"] for x in records if x["naive_10pct"]],
                     max_cds_te_fraction=max(x["cds_te_fraction"] for x in records),union_cds_bp=length(all_cds),
                     union_te_bp=event_te,union_fraction=event_te/length(all_cds),
                     union_10pct=10*event_te>=length(all_cds),projection_status=r["projection_status"],
                     host_ref_ids=json.loads(r["host_ref_ids"]),union_query_coverage=r["union_query_coverage"],
                     strong_host_tids=[x["transcript_id"] for x in records if x["strong_host"]],
                     accepted_domains=sorted({v for x in records for v in x["domains"]}),
                     evidence_flags=flags,fix_id=r["fix_id"],draft_review=r["draft_review"],
                     draft_added_te_bp=r["draft_added_te_bp"],draft_lost_bp=r["draft_lost_bp"])
        return result,records

    def summaries(self):
        events,transcripts = [],[]
        self.contexts = []
        for e,r in self.audit.items():
            event,models = self.summarize_event(e,r)
            events.append(event)
            transcripts.extend(models)
        check(events,"empty chromosome result")
        genes = list(self.gene_rows.values())
        formal = [r for r in genes if r["scope"]=="candidate"]
        multi = [r for r in formal if r["audited_isoforms"]>1]
        flagged = [r for r in events if r["naive_10pct"]]
        changed = [r for r in events if r["context_agreement"]!="concordant"]
        conflict = [r for r in events if r["reason_code"]=="isoform_conflict"]
        protected = [r for r in events if r["protected"]]
        guarded = [r for r in events if r["domestication_guard"]]
        blocked = [r for r in events if r["split_conflict"]]
        strong_focus = [r for r in formal if r["strong_flagged_guard"]]
        check(len(guarded)+len(blocked)==len(protected),"inconsistent A protection totals")
        same([r["gene_id"] for r in strong_focus],
             [r["gene_id"] for r in transcripts if r["strong_host"] and r["naive_10pct"] and
              r["own_domestication_guard"]],"strong protected gene membership")
        counts = Counter(r["label"] for r in events)
        reasons = Counter(r["reason_code"] for r in events if r["label"]==AB)
        same({r["event_id"] for r in conflict},{r["event_id"] for r in multi if r["definite_conflict"]} |
             {r["event_id"] for r in conflict if len(r["gene_ids"])>1},"isoform conflict without contributing member")
        self.report.update(labels={x:counts[x] for x in LABELS},reasons=reasons,
            abstentions=counts[AB],abstention_fraction=counts[AB]/len(events),drafts=len(self.written),
            isoforms=dict(formal_genes=len(formal),formal_multi_isoform_genes=len(multi),
                multi_isoform_gene_label_variation=sum(r["any_label_change"] for r in multi),
                multi_isoform_gene_definite_disagreement=sum(r["definite_conflict"] for r in multi),
                events_with_multiple_contexts=sum(x["contexts"]>1 for x in events),
                contexts=sum(x["contexts"] for x in events),context_agreement=Counter(r["context_agreement"] for r in events),
                discordant_events=len(changed),isoform_conflict_events=len(conflict),
                transcripts_consistent_across_contexts=sum(x["context_label_consistent"] for x in transcripts),
                transcripts_matching_final_label_and_reason=sum(x["all_contexts_equal_final"] for x in transcripts),
                representative_label_changed=sum(x["representative_label"]!=x["label"] for x in events)),
            coordinate_baseline=dict(denominator_events=len(events),flagged_events=len(flagged),
                definition="a5 event rule: any element of audit.cds_te_fraction >= 0.10, counted once per event",
                any_isoform_recomputed=sum(r["any_transcript_ge10"] for r in events),
                representative_context_sensitivity=sum(r["representative_ge10"] for r in events),
                additional_vs_representative=sum(not r["representative_ge10"] for r in flagged),
                flagged_genes=sum(x["naive_10pct"] for x in formal),flagged_transcripts=sum(x["naive_10pct"] for x in transcripts),
                by_label={x:sum(r["label"]==x for r in flagged) for x in LABELS},
                by_reason=Counter(r["reason_code"] for r in flagged if r["label"]==AB),
                followup=Counter(r["protection_review"] for r in flagged),
                flagged_unprotected_abstentions=sum(r["flagged_unprotected_abstention"] for r in events),
                flagged_unprotected_abstention_reasons=Counter(r["reason_code"] for r in flagged
                                                            if r["flagged_unprotected_abstention"]),
                union_cds_sensitivity=sum(r["union_10pct"] for r in events)),
            formal_genes=len(formal),flagged_events=len(flagged),protected_events=len(protected),
            protected_genes=sum(x["event_protected"] for x in formal),
            explicit_guard_events=len(guarded),guard_and_flagged=sum(x["naive_10pct"] for x in guarded),
            protected_and_flagged=sum(x["naive_10pct"] for x in protected),
            split_conflict_events=len(blocked),split_conflict_genes=sum(x["split_conflict"] for x in formal),
            split_conflict_and_flagged=sum(x["naive_10pct"] for x in blocked),
            independent_split_rows=sum(map(len,self.independent.values())),
            guard_genes=sum(x["own_guard"] for x in formal),
            strong_host_genes=sum(x["strong_host"] for x in formal),
            strong_flagged_genes=sum(x["strong_flagged"] for x in formal),
            strong_flagged_guard_genes=len(strong_focus),
            strong_flagged_guard_transcripts=sum(x["strong_flagged_guard"] for x in transcripts),
            strong_flagged_guard_events=sum(bool(r["strong_flagged_guard_gene_ids"]) for r in events),
            same_transcript_guard_and_flagged=sum(bool(set(r["guard_transcripts"]) & set(r["flagged_transcripts"])) for r in events),
            projection_status=Counter(r["projection_status"] for r in events),
            evidence_flags=Counter(f for r in events for f in set(r["evidence_flags"]) if ":" not in f),
            protection_scope="protected_events includes both domestication_guard and blocked independent references. "
                "guard_genes counts genes directly triggering domestication_guard. strong_flagged_guard_genes "
                "requires a single transcript satisfying strong host, >=10% confirmed TE and own guard. "
                "Neither an unprotected abstention nor a co-member is evidence of domestication.",
            evidence_scope="No transcript input. A-only candidates and abstentions do not provide a truth set. "
                           "Coordinates use confirmed-TE union and any one model >=10% CDS. "
                           "Absence of a draft or a definite label cannot establish protection.")
        def by_status(item,chosen):
            return dict(category=item,events=len(chosen),naive_10pct=sum(r["naive_10pct"] for r in chosen),
                        protected=sum(r["protected"] for r in chosen),
                        domestication_guard=sum(r["domestication_guard"] for r in chosen),
                        split_conflict=sum(r["split_conflict"] for r in chosen),
                        protected_and_flagged=sum(r["protected"] and r["naive_10pct"] for r in chosen),
                        multi_context=sum(r["contexts"]>1 for r in chosen),drafts=sum(r["fix_id"]!="." for r in chosen))
        table(self.out/"labels.tsv",[by_status(x,[r for r in events if r["label"]==x]) for x in LABELS])
        table(self.out/"reasons.tsv",[by_status(x,[r for r in events if r["reason_code"]==x]) for x in sorted(reasons)],
              list(by_status(".",[])))
        table(self.out/"genes.tsv",genes)
        table(self.out/"transcripts.tsv",transcripts)
        table(self.out/"contexts.tsv",self.contexts)
        table(self.out/"events.tsv",events)
        table(self.out/"multi_isoform_genes.tsv",multi,list(formal[0]))
        table(self.out/"isoform_disagreements.tsv",changed,list(events[0]))
        table(self.out/"isoform_conflict.tsv",conflict,list(events[0]))
        table(self.out/"protection.tsv",[r for r in events if r["protected"] or r["naive_10pct"]],list(events[0]))
        table(self.out/"strong_flagged_guard_genes.tsv",strong_focus,list(formal[0]))
        table(self.out/"split_conflicts.tsv",blocked,list(events[0]))
        table(self.out/"coordinate_baseline.tsv",events,["seqid","event_id","stable_gene_ids","transcripts","transcript_ids",
              "cds_bp","cds_te_bp","transcript_te_bp","cds_te_fraction","overlapping_te_classes",
              "naive_10pct","proposed_removal","any_transcript_ge10",
              "flagged_transcripts","max_cds_te_fraction","representative_tids","representative_ge10",
              "union_te_bp","union_cds_bp","union_fraction","union_10pct","label",
              "reason_code","protected","domestication_guard","split_conflict","strong_flagged_guard_gene_ids",
              "guard_transcripts","protection_review","flagged_guard_same_transcript",
              "flagged_unprotected_abstention","fix_id"])
        cases = [r for r in events if r["label"] in (*STRUCT,PURE) or r["protected"] or r["naive_10pct"]
                 or r["reason_code"]=="isoform_conflict"]
        table(self.out/"cases.tsv",cases,list(events[0]))

    def run(self):
        try:
            self.record(Path(__file__).resolve())
            self.parameters_and_locks()
            self.census()
            self.projections()
            self.evidence()
            self.summaries()
            self.report["status"] = "PASS"
        except Exception as exc:
            self.report["error"] = repr(exc)
            raise
        finally:
            table(self.out/"INPUT_MANIFEST.tsv",self.files.values(),["path","bytes","sha256"])
            dump(self.out/"summary.json",self.report)
            text = "".join(f"{sha(p)}  {p.name}\n" for p in sorted(self.out.iterdir()))
            (self.out/"SHA256SUMS.txt").write_text(text,encoding="utf8")
            print(compact(self.report),flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("gff",type=Path)
    parser.add_argument("seqid",choices=CHROMS)
    args = parser.parse_args()
    Topics(args.work.resolve(strict=True),args.gff.resolve(strict=True),args.seqid).run()
