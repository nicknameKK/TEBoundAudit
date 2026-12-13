"""Phase 3A full TAIR10 chromosome 4, arm A, read-only independent audit.

python p3a_topics.py WORK ORIGINAL_ENSEMBL_PLANTS_63.gff3.gz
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
import re
import sys
from urllib.parse import unquote


SEQ = "4"
GFF = "39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903"
CFG = "f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d"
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
    raw = json.dumps([ref,SEQ,strand,coords],separators=(",",":")).encode()
    return "E"+hashlib.sha256(raw).hexdigest()[:24]


def markers(attrs):
    """Literal names and aliases only. Never classify from a family description."""
    hits = []
    for k,text in attrs.items():
        if k.lower() not in {"name","alias","gene_synonym","gene_synonyms","synonym","synonyms","gene_name"}:
            continue
        for token in re.split(r"[,|;]",text):
            name = token.strip().upper()
            if name in ("FAR1","FHY3"):
                hits.append((name,k,token.strip()))
            elif re.fullmatch(r"(?:AT[-_ ]?)?(?:MUSTANG(?:[-_ ]?\d+)?|MUG[-_ ]?\d+)",name):
                hits.append(("MUSTANG",k,token.strip()))
    return hits


def source(path):
    genes,transcripts,cds,stops = {},{},defaultdict(list),defaultdict(list)
    known,biotypes,chrom = [],Counter(),Counter()
    with gzip.open(path,"rt",encoding="utf8") as f:
        for n,line in enumerate(f,1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            x = line.rstrip("\r\n").split("\t")
            check(len(x)==9,f"bad GFF line {n}")
            seq,kind = x[0],x[2].lower()
            if kind not in ("gene","ncrna_gene","pseudogene") and (seq!=SEQ or kind not in ("mrna","transcript","cds","stop_codon")):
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
            for family,field,symbol in markers(at):
                known.append(dict(record,family=family,matched_field=field,matched_value=symbol,
                                  matched_attribute=at[field]))
            if kind!="gene":
                continue
            if biotype=="protein_coding":
                chrom[seq] += 1
            if seq==SEQ:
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
    return genes,original,cds,stops,known,biotypes,chrom


def consensus(decisions):
    labels = {r["label"] for r in decisions}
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
    def __init__(self,work,gff):
        self.work,self.gff = work,gff
        self.out = work/"topics"
        self.out.mkdir()
        self.files,self.sums,self.report = {},{},dict(status="FAILED",seqid=SEQ,arm="A",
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

    def census(self):
        check(self.record(self.gff)==GFF,"expected the original compressed Ensembl Plants 63 GFF3")
        genes,original,cds,stops,self.known,types,chrom = source(self.gff)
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
        ref = "80a13166003333ba4982b57abdb3d2b62037bc831f4da29ea378c1b776fff8e2"
        # A staged chromosome FASTA has a different digest from the original compressed archive.
        options = json.loads(self.path("scan/PARAMETERS.json").read_text())["options"]
        fastas = {r["sha256"] for r in source_manifest if Path(r["path"]).name==Path(options["fasta"]).name}
        if len(fastas)==1:
            ref = next(iter(fastas))
        else:
            check(ref in {x["sha256"] for x in source_manifest},"cannot identify reference fingerprint")
        for gid,r in owners.items():
            src = genes[gid]
            check(r["seqid"]==SEQ and (int(r["start0"]),int(r["end0"]),r["strand"])==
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
                check(ids and len(ids)==len(set(ids)) and seen.isdisjoint(ids) and r["seqid"]==SEQ
                      and canonical(ref,r["strand"],ids,genes)==e,"event identity "+e)
                seen.update(ids)
                field = "parent_event_id" if table_name=="scan" else "event_id"
                check(all(owners[g][field]==e for g in ids),"membership "+e)
                if table_name=="refined":
                    a = audit[e]
                    check(all(a[k]==v for k,v in r.items()) and a["config_sha256"]==CFG and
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
                source_rows.append(dict(gff_id=g,gene_id=src["gene_id"],transcript_id=t,
                                        cds_parts=len(cds[t]),scope=owner["scope"],disposition=status))
            self.gene_rows[g] = dict(src,scope=owner["scope"],event_id=owner["event_id"],
                   parent_event_id=owner["parent_event_id"],original_mrna=len(entries),
                   original_with_cds=sum(bool(cds[t]) for t in original[g]),
                   audited_isoforms=entries.count("audited"),rejected_isoforms=entries.count("rejected"))
        table(self.out/"source_transcripts.tsv",source_rows)
        self.report.update(reference_sha256=ref,gff_sha256=GFF,config_sha256=CFG,
            chromosome_protein_coding_counts=chrom,chr4_gene_biotypes=types,chr4_genes=len(genes),
            coding_genes=types["protein_coding"],coding_gene_scope=Counter(r["scope"] for r in
            self.gene_rows.values() if r["biotype"]=="protein_coding"),all_gene_scope=Counter(r["scope"] for r in owners.values()),
            rejected_rows=len(rejected),rejection_codes=Counter(r["reason_code"] for r in rejected),
            source_transcripts=Counter(r["disposition"] for r in source_rows),parents=len(parents),
            refined_children=len(lineage),events=len(events),models=len(after),
            repeat_states=Counter(lineage[e]["local_repeat_state"] for e in events),
            unique_ownership=True,translations=Counter(v["status"] for v in translations.values()))

    def evidence(self):
        meta = json.loads(self.path("A/evidence/PARAMETERS.json").read_text())
        check(not any(meta["evidence_files"][k] for k in ("bam","sj","full")),"RNA supplied to A")
        check({Path(x).name for x in meta["evidence_files"]["domains"]}==
              {"viridiplantae.domtblout","tir.domtblout"},"unexpected domain resources in A")
        check(not list(self.rows("A/evidence/sample_support.tsv")),"sample rows in A")
        self.decisions,self.domains,self.repeats = defaultdict(list),defaultdict(list),defaultdict(dict)
        for row in self.rows("A/result/transcript_decisions.tsv"):
            self.decisions[row["event_id"]].append(row)
        same(self.decisions,self.audit,"transcript decisions")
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
        for line in path.read_text(encoding="utf8").splitlines():
            if not line or line.startswith("#"):
                continue
            x = line.split("\t")
            check(len(x)==9 and x[0]==SEQ,"out-of-scope GFF3")
            if x[2]!="gene":
                continue
            at = dict(v.split("=",1) for v in x[8].strip(";").split(";"))
            e = at["event_id"]
            r = self.audit[e]
            check(e not in self.written and at["ID"]==r["fix_id"] and at["status"]=="review_only"
                  and r["protected"]=="false" and r["label"] in STRUCT,"unsafe draft "+e)
            self.written.add(e)
        same(self.written,{e for e,a in self.audit.items() if a["fix_id"]!="."},"draft roster")

    def summarize_event(self,e,r):
        ids = json.loads(r["gene_ids"])
        tx = self.models[e]
        rows = self.decisions[e]
        trace = self.traces[e]
        contexts = combinations(r,tx,rows,trace)
        representative = json.loads(trace["representative_tids"])
        check(representative==json.loads(contexts[0]["member_transcripts"]),"representative combination "+e)
        for context in contexts:
            self.contexts.append({k:context[k] for k in ("event_id","context_index","member_transcripts",
                "representative_context","projection_status","label","reason_code","mechanism_tag",
                "protected","evidence_flags","draft_hit")})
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
        segments,all_bp,records = [],[],[]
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
            guard = bool(model["strong"] and (10*te>=8*cds_bp or model["domain_aa"]>0))
            row = dict(event_id=e,gff_id=g,gene_id=self.genes[g]["gene_id"],name=self.genes[g]["name"],
                       transcript_id=t,cds_bp=cds_bp,confirmed_te_bp=te,cds_te_fraction=te/cds_bp,
                       cds_intervals0=pieces,cds_te_bp=per_piece,
                       overlapping_te_classes=sorted({cls for a,b,cls,v in repeat.values() if v=="true" and
                                                      any(x<b and y>a for x,y in pieces)}),
                       uncertain_bp=sum(overlap(pieces,uncertain)),naive_10pct=10*te>=cds_bp,
                       translation=translation["status"],translation_issues=json.loads(translation["issues"]),
                       orf_complete=model["orf"]["complete"],strong_host=model["strong"],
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
        check(protected==guard==("domestication_guard" in json.loads(r["evidence_flags"])),"guard mismatch "+e)
        for g in ids:
            sub = [x for x in records if x["gff_id"]==g]
            changes = variation(ids,g,contexts)
            check(len(sub)==self.gene_rows[g]["audited_isoforms"]>0,"gene model count "+g)
            self.gene_rows[g].update(**changes,naive_10pct=any(x["naive_10pct"] for x in sub),
                own_guard=any(x["own_domestication_guard"] for x in sub),event_protected=protected,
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
        state = ("explicit_guard" if protected else "abstention_without_guard" if r["label"]==AB else
                 "clean" if r["label"]==CLEAN else "pure_TE_candidate" if r["label"]==PURE else "structural_candidate")
        result = dict(event_id=e,seqid=SEQ,start0=int(r["start0"]),end0=int(r["end0"]),strand=r["strand"],
                     gene_ids=ids,stable_gene_ids=[self.genes[g]["gene_id"] for g in ids],
                     names=[self.genes[g]["name"] for g in ids],repeat_state=self.lineage[e]["local_repeat_state"],
                     parent_event_id=r["parent_event_id"],isoform_counts=[self.gene_rows[g]["audited_isoforms"] for g in ids],
                     transcripts=len(tx),contexts=len(contexts),context_labels=labels,context_reasons=reasons,
                     context_agreement=decision,representative_label=contexts[0]["label"],
                     representative_reason=contexts[0]["reason_code"],label=r["label"],mechanism_tag=r["mechanism_tag"],
                     reason_code=r["reason_code"],protected=protected,protection_review=state,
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
                     evidence_flags=json.loads(r["evidence_flags"]),fix_id=r["fix_id"],draft_review=r["draft_review"],
                     draft_added_te_bp=r["draft_added_te_bp"],draft_lost_bp=r["draft_lost_bp"])
        return result,records

    def known_markers(self):
        # A separate, predeclared lookup uses reference IDs only after predictions.
        panel=Path(__file__).with_name("p3a_landmarks.tsv")
        self.record(panel)
        with panel.open(encoding="utf8") as handle:
            loci={r["locus"]:r for r in csv.DictReader(handle,delimiter="\t")}
        matches={}
        with gzip.open(self.gff,"rt",encoding="utf8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields=line.rstrip().split("\t")
                if len(fields)!=9 or fields[2].lower() not in ("gene","pseudogene","ncrna_gene"):
                    continue
                at={k:unquote(v) for kv in fields[8].split(";") if "=" in kv for k,v in [kv.split("=",1)]}
                g=at.get("ID","")
                stable=at.get("gene_id",g.removeprefix("gene:")).upper()
                if stable not in loci:
                    continue
                check(stable not in matches,"duplicate landmark "+stable)
                rec=self.gene_rows.get(g,{}) if fields[0]==SEQ else {}
                matches[stable]=dict(**loci[stable],gff_id=g,seqid=fields[0],feature=fields[2],name=at.get("Name","."),
                             start1=fields[3],end1=fields[4],strand=fields[6],
                             scope=rec.get("scope","outside_chr4" if fields[0]!=SEQ else "not_gene_feature"),
                             **{k:rec.get(k) for k in ("event_id","label","reason_code","own_guard",
                                                        "event_protected","naive_10pct","fix_id")})
        cols="symbol locus source gff_id seqid feature name start1 end1 strand scope event_id label reason_code own_guard event_protected naive_10pct fix_id".split()
        table(self.out/"landmarks.tsv",[matches.get(k,dict(**r,scope="not_found_in_release")) for k,r in loci.items()],cols)
        self.report["landmarks"]=dict(checked=len(loci),found=len(matches),unmatched=sorted(set(loci)-set(matches)),
                                      chr4=[r["symbol"] for r in matches.values() if r["seqid"]==SEQ])
        rows = []
        for item in self.known:
            g = item["gff_id"]
            info = self.gene_rows.get(g,{}) if item["seqid"]==SEQ else {}
            scope = ("outside_chr4" if item["seqid"]!=SEQ else info.get("scope","not_gene_feature"))
            rows.append(dict(item,scope=scope,**{k:info.get(k) for k in (
                "event_id","label","reason_code","own_guard","event_protected","naive_10pct","fix_id")}))
        table(self.out/"known_names.tsv",rows,["family","matched_field","matched_value","matched_attribute",
              "seqid","gff_id","gene_id","name","feature","biotype","start0","end0","strand","line_no","scope",
              "event_id","label","reason_code","own_guard","event_protected","naive_10pct","fix_id"])
        summary = {}
        for family in ("FAR1","FHY3","MUSTANG"):
            found = {(r["seqid"],r["gff_id"]):r for r in rows if r["family"]==family}
            summary[family] = dict(gff_named_loci=len(found),chromosomes=Counter(k[0] for k in found),
                chr4_loci=sum(seq==SEQ for seq,g in found),in_denominator=sum(r["scope"]=="candidate" for r in found.values()),
                own_guard=sum(r["own_guard"] is True for r in found.values()),
                chr4_scope=Counter(r["scope"] for r in found.values() if r["seqid"]==SEQ),
                status="name_or_alias_only" if found else "no_matching_name_in_gff")
        self.report["known_names"] = summary
        self.report["marker_scope"] = ("Gene feature name/alias fields across all GFF chromosomes. "
           "Only chromosome 4 candidate events have audit outcomes. Unmatched names cannot establish family absence.")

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
            explicit_guard_events=len(protected),guard_and_flagged=sum(x["naive_10pct"] for x in protected),
            same_transcript_guard_and_flagged=sum(bool(set(r["guard_transcripts"]) & set(r["flagged_transcripts"])) for r in events),
            evidence_scope="No transcript input. A-only candidates and abstentions do not provide a truth set. "
                           "Coordinates use confirmed-TE union and any one model >=10% CDS. "
                           "No draft or no classification is not proof of protection.")
        def by_status(item,chosen):
            return dict(category=item,events=len(chosen),naive_10pct=sum(r["naive_10pct"] for r in chosen),
                        protected=sum(r["protected"] for r in chosen),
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
        table(self.out/"coordinate_baseline.tsv",events,["event_id","stable_gene_ids","transcripts","transcript_ids",
              "cds_bp","cds_te_bp","transcript_te_bp","cds_te_fraction","overlapping_te_classes",
              "naive_10pct","proposed_removal","any_transcript_ge10",
              "flagged_transcripts","max_cds_te_fraction","representative_tids","representative_ge10",
              "union_te_bp","union_cds_bp","union_fraction","union_10pct","label",
              "reason_code","protected","guard_transcripts","protection_review","flagged_guard_same_transcript",
              "flagged_unprotected_abstention","fix_id"])
        cases = [r for r in events if r["label"] in (*STRUCT,PURE) or r["protected"] or r["naive_10pct"]
                 or r["reason_code"]=="isoform_conflict"]
        table(self.out/"cases.tsv",cases,list(events[0]))
        self.known_markers()

    def run(self):
        try:
            self.record(Path(__file__).resolve())
            self.census()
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
    args = parser.parse_args()
    Topics(args.work.resolve(strict=True),args.gff.resolve(strict=True)).run()
