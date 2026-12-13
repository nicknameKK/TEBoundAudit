"""Merge only the five rc1 TAIR10 A-arm audits. Never rewrite an input.

python cluster/rc_merge.py OUT WORK1 WORK2 WORK3 WORK4 WORK5
"""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import json
import os
from pathlib import Path
import sys
from urllib.parse import unquote

from rc_topics import (AB, CHIMERA, CHROMS, CONFIG, GFF, HOST, LABELS, MOVED, PURE, REF, STRUCT, TE,
                       canonical, check, compact, dump, same, sha, table, unique, val)


BASE = ("events","genes","transcripts","contexts","source_transcripts","coordinate_baseline")
SUBSETS = ("multi_isoform_genes","isoform_disagreements","isoform_conflict","protection","cases",
           "strong_flagged_guard_genes","split_conflicts")
FILES = {"A/result/audit.tsv":"A/audit.tsv","A/result/independent_split_refs.tsv":"A/independent_split_refs.tsv",
         **{"refined/"+n+".tsv":n+".tsv" for n in ("gene_ownership","excluded","rejected_models")},
         **{"topics/"+n+".tsv":"topics/"+n+".tsv" for n in BASE+SUBSETS}}
STATUS_FIELDS = ("category","events","naive_10pct","protected","domestication_guard","split_conflict",
                 "protected_and_flagged","multi_context","drafts")
NUMERIC = ("gff_genes","coding_genes","formal_genes","events","models","parents","refined_children","reprojected",
           "rejected_rows","abstentions","drafts","flagged_events","protected_events","protected_genes",
           "explicit_guard_events","guard_genes","guard_and_flagged","protected_and_flagged",
           "same_transcript_guard_and_flagged","split_conflict_events","split_conflict_genes",
           "split_conflict_and_flagged","independent_split_rows","strong_host_genes","strong_flagged_genes",
           "strong_flagged_guard_genes","strong_flagged_guard_transcripts","strong_flagged_guard_events")
COUNTERS = ("gene_biotypes","coding_gene_scope","all_gene_scope","source_transcripts","rejection_codes",
            "translations","repeat_states","projection_status","labels","reasons","evidence_flags")


def attrs(text):
    result = {}
    for item in text.strip(";").split(";"):
        key,sep,value = item.partition("=")
        if sep:
            check(key not in result or key not in ("ID","Parent","Derives_from","status","event_id","draft_review"),
                    "duplicate GFF3 attribute "+key)
            result[key] = value
    return result


def drafts(path,seq,calls,output):
    """Check exactly the review-only hierarchy emitted by the GFF writer.

    The multipart CDS deliberately repeats its ID under the same transcript.
    """
    expected = {e:r for e,r in calls.items() if r["fix_id"]!="."}
    seen = set()
    lines = path.read_text(encoding="utf8").splitlines()
    check(lines and lines[0]=="##gff-version 3","missing draft header "+str(path))
    i = 1

    def feature(kind):
        nonlocal i
        check(i<len(lines), f"missing {kind} in {path}")
        row = lines[i].split("\t")
        i += 1
        check(len(row)==9 and row[:3]==[seq,"TEBoundAudit",kind] and row[6] in "+-"
                and 0<int(row[3])<=int(row[4]),f"unexpected {kind} in {path}:{i}")
        return (int(row[3]),int(row[4]),row[6]),attrs(row[8]),row[7]

    while i<len(lines):
        span,meta,_ = feature("gene")
        e = meta["event_id"]
        check(e in expected and e not in seen,"unexpected or duplicate GFF draft "+e)
        seen.add(e)
        r = expected[e]
        key = "review_"+e
        origin = [unquote(x) for x in meta["Derives_from"].split(",")]
        check(meta["ID"]==r["fix_id"]==key and meta["status"]=="review_only" and
                meta["draft_review"]==r["draft_review"]!="." and r["strand"]==span[2] and
                origin==json.loads(r["gene_ids"]) and r["protected"]=="false" and
                r["label"] in STRUCT,"unsafe proposed fix "+e)
        tx,attr,_ = feature("mRNA")
        check(tx==span and attr["ID"]==key+".t" and attr["Parent"]==key,"invalid draft mRNA "+e)
        exons,nt = [],0
        while i<len(lines) and lines[i].split("\t")[2:3]==["exon"]:
            exon,at,_ = feature("exon")
            cds,dt,phase = feature("CDS")
            check(exon==cds and exon[2]==span[2] and at["Parent"]==dt["Parent"]==key+".t"
                    and at["ID"]==key+".e"+str(len(exons)+1) and dt["ID"]==key+".cds"
                    and int(phase)==(-nt)%3,"invalid draft exon/CDS "+e)
            nt += exon[1]-exon[0]+1
            exons.append(exon[:2])
        blocks = sorted(exons)
        check(blocks and blocks[0][0]==span[0] and blocks[-1][1]==span[1] and nt%3==0
                and exons==blocks[::1 if span[2]=="+" else -1]
                and all(x[1]<y[0] for x,y in zip(blocks,blocks[1:])),"draft span/order/phase "+e)
    same(seen,expected,str(path)+" drafts")
    if output is not None:
        for line in lines[1:]:
            print(line,file=output)
    return len(seen)


def totals(items):
    """Sum only declared count trees. Ratios are recalculated on pooled numerators."""
    result = {}
    for key in sorted(set().union(*(d.keys() for d in items))):
        values = [d[key] for d in items if key in d]
        if all(type(x) is int for x in values):
            result[key] = sum(values)
        elif all(isinstance(x,dict) for x in values):
            result[key] = totals(values)
        else:
            check(all(x==values[0] for x in values),"incompatible definitions for "+key)
            result[key] = values[0]
    return result


def strata(events):
    labels,reasons = {k:Counter() for k in LABELS},defaultdict(Counter)
    for r in events.values():
        label,reason = r["label"],r["reason_code"]
        check(label in labels and (label==AB)==(reason!="."),"invalid result "+r["event_id"])
        count = dict(events=1,naive_10pct=int(r["naive_10pct"]=="true"),
                     protected=int(r["protected"]=="true"),domestication_guard=int(r["domestication_guard"]=="true"),
                     split_conflict=int(reason==CHIMERA),
                     protected_and_flagged=int(r["protected"]==r["naive_10pct"]=="true"),
                     multi_context=int(int(r["contexts"])>1),drafts=int(r["fix_id"]!="."))
        labels[label].update(count)
        if label==AB:
            reasons[reason].update(count)
    return {"labels":labels,"reasons":reasons}


def strata_rows(counts):
    return [dict(category=k,**{key:c[key] for key in STATUS_FIELDS[1:]}) for k,c in counts.items()]


class Merge:
    def __init__(self,out,works):
        self.out = out
        self.works = works
        self.out.mkdir()
        self.report = dict(status="FAILED",arm="A",job=os.getenv("LSB_JOBID"),argv=sys.argv)
        self.files,self.sums,self.columns,self.writers = {},{},{},{}
        self.stats = []
        self.passports,self.gff_ids,self.stable_ids,self.event_keys,self.formal_keys = {},set(),set(),set(),set()
        self.counts = dict(labels={x:Counter() for x in LABELS},reasons=defaultdict(Counter))
        self.versions = {}

    def record(self,p):
        if p not in self.files:
            self.files[p] = dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
        return self.files[p]["sha256"]

    def path(self,name):
        p = self.work/name
        folder = p.parent
        if folder not in self.sums:
            checksums = folder/"SHA256SUMS.txt"
            self.record(checksums)
            entries = {}
            for s in checksums.read_text(encoding="utf8").splitlines():
                h,rel = s.split("  ",1)
                rel = rel.removeprefix("./")
                check(rel not in entries,"duplicate checksum "+str(p))
                entries[rel] = h
            self.sums[folder] = entries
        h = self.record(p)
        check(self.sums[folder].get(p.name)==h,"input checksum mismatch "+str(p))
        if not name.startswith("topics/"):
            check(self.passports.get(name)==h,"changed after topic audit "+str(p))
        return p

    def rows(self,name):
        with self.path(name).open(encoding="utf8",newline="") as f:
            reader = csv.DictReader(f,delimiter="\t")
            fields = reader.fieldnames
            check(fields and len(set(fields))==len(fields),"invalid header "+name)
            result = list(reader)
            check(all(None not in r and None not in r.values() for r in result),"malformed "+name)
        if name in FILES:
            check(self.columns.setdefault(name,fields)==fields,"inconsistent columns "+name)
            if name not in self.writers:
                stream = self.stack.enter_context((self.out/FILES[name]).open("x",encoding="utf8",newline=""))
                writer = csv.DictWriter(stream,fields,delimiter="\t",lineterminator="\n")
                writer.writeheader()
                self.writers[name] = writer
            self.writers[name].writerows(result)
        return result

    def index(self,name,key="event_id"):
        return unique(self.rows(name),lambda r:r[key],name)

    def check_owners(self,seq,genes,owners,events):
        same(genes,owners,"GFF vs all owned gene IDs "+seq)
        parents,children = defaultdict(list),defaultdict(list)
        excluded = self.index("refined/excluded.tsv","gene_id")
        check(excluded=={g:r for g,r in owners.items() if r["scope"]!="candidate"},"incorrect exclusions "+seq)
        stable = set()
        for gid,r in owners.items():
            raw = genes[gid]
            check(raw["seqid"]==seq and all(r[k]==raw[k] for k in
                  ("seqid","start0","end0","strand","event_id","parent_event_id","scope")),"ownership drift "+gid)
            if raw["biotype"]=="protein_coding":
                check(raw["gene_id"]==gid.removeprefix("gene:") and raw["gene_id"] not in stable,
                      "duplicate or missing stable coding ID "+gid)
                stable.add(raw["gene_id"])
            check(r["scope"] in ("candidate","outside_te_window",MOVED,"no_coding_transcript") and
                  r["reason"]==("." if r["scope"]=="candidate" else r["scope"]) and
                  (r["parent_event_id"]!=".")==(r["scope"] in ("candidate",MOVED)),"invalid scope "+gid)
            children[r["event_id"]].append(gid)
            if r["parent_event_id"]!=".":
                parents[r["parent_event_id"]].append(gid)
        check(self.stable_ids.isdisjoint(stable) and self.gff_ids.isdisjoint(owners) and
              self.event_keys.isdisjoint(set(parents)|set(children)),"duplicate IDs across chromosomes")
        self.stable_ids.update(stable)
        self.gff_ids.update(owners)
        self.event_keys.update(parents)
        self.event_keys.update(children)
        self.formal_keys.update(events)
        coords = {g:dict(r,start0=int(r["start0"]),end0=int(r["end0"])) for g,r in genes.items()}
        for group in (parents,children):
            for e,members in group.items():
                strand = genes[members[0]]["strand"]
                members.sort(key=lambda g:(coords[g]["start0"],coords[g]["end0"],g),reverse=strand=="-")
                check(canonical(REF,strand,members,coords)==e,"noncanonical event ID "+e)
                if group is parents:
                    continue
                if e not in events:
                    check(len(members)==1 and members[0] in excluded,"non-singleton exclusion "+e)
                    continue
                r = events[e]
                check(members==json.loads(r["gene_ids"]) and r["strand"]==strand and r["seqid"]==seq and
                      json.loads(r["stable_gene_ids"])==[genes[g]["gene_id"] for g in members] and
                      all(g not in excluded and genes[g]["parent_event_id"]==r["parent_event_id"] and
                          genes[g]["event_protected"]==r["protected"] and
                          all(genes[g][k]==r[k] for k in ("label","reason_code","fix_id")) for g in members),
                      "incorrect member, label or parent "+e)
        same(events,{r["event_id"] for g,r in owners.items() if g not in excluded},"formal events "+seq)
        return len(stable),len(parents),len(children)-sum(r["parent_event_id"]=="." for r in owners.values())

    def check_models(self,seq,genes,events):
        tx = self.rows("topics/transcripts.tsv")
        models = unique(tx,lambda r:(r["gff_id"],r["transcript_id"]),"transcript membership")
        source = self.rows("topics/source_transcripts.tsv")
        included = {(x["gff_id"],x["transcript_id"]) for x in source if x["disposition"]=="audited"}
        same(included,models,"source model IDs")
        check(len(models)==sum(x["disposition"]=="audited" for x in source),"duplicate audited model")
        ids = defaultdict(list)
        per_gene = defaultdict(list)
        for (g,t),x in models.items():
            e = x["event_id"]
            check(x["seqid"]==seq and genes[g]["event_id"]==e and x["gene_id"]==genes[g]["gene_id"]
                  and x["event_protected"]==events[e]["protected"],"model ownership "+t)
            te,cds = int(x["confirmed_te_bp"]),int(x["cds_bp"])
            strong = bool(json.loads(x["strong_hit_ids"]))
            guard = strong and (10*te>=8*cds or int(x["domain_aa"])>0)
            check(0<=te<=cds and cds>0 and float(x["cds_te_fraction"])==te/cds and
                  x["naive_10pct"]==val(10*te>=cds) and x["strong_host"]==val(strong) and
                  x["own_domestication_guard"]==val(guard) and x["strong_flagged"]==val(strong and 10*te>=cds)
                  and x["strong_flagged_guard"]==val(guard and 10*te>=cds),"model flags "+t)
            ids[e].append(x)
            per_gene[g].append(x)
        same(per_gene,{g for g,r in genes.items() if r["scope"]=="candidate"},"candidate models")
        for g,rows in per_gene.items():
            check(int(genes[g]["audited_isoforms"])==len(rows),"isoform denominator "+g)
            for k in ("strong_host","naive_10pct","strong_flagged","strong_flagged_guard","own_guard"):
                key = "own_domestication_guard" if k=="own_guard" else k
                check(genes[g][k]==val(any(x[key]=="true" for x in rows)),"gene flag "+k+" "+g)
        contexts = self.rows("topics/contexts.tsv")
        unique(contexts,lambda x:(x["event_id"],x["context_index"]),"context key")
        context_counts = Counter(x["event_id"] for x in contexts)
        same(context_counts,events,"context IDs")
        for e,r in events.items():
            rows = ids[e]
            check(int(r["contexts"])==context_counts[e] and int(r["transcripts"])==len(rows)
                  and [x["transcript_id"] for x in rows]==json.loads(r["transcript_ids"]) and
                  [float(x["cds_te_fraction"]) for x in rows]==json.loads(r["cds_te_fraction"]),"event roster "+e)
            for key,field in (("guard_transcripts","own_domestication_guard"),("strong_host_tids","strong_host"),
                              ("flagged_transcripts","naive_10pct")):
                check([x["transcript_id"] for x in rows if x[field]=="true"]==json.loads(r[key]),"event flag "+key+" "+e)
            check(r["flagged_guard_same_transcript"]==val(any(x["strong_flagged_guard"]=="true" for x in rows)),
                  "mixed isoforms in guard count "+e)
        return len(models),len(contexts),sum(x["strong_flagged_guard"]=="true" for x in tx)

    def verify_subsets(self,events,genes):
        tests = dict(multi_isoform_genes=(genes,lambda r:int(r["audited_isoforms"])>1),
            strong_flagged_guard_genes=(genes,lambda r:r["strong_flagged_guard"]=="true"),
            isoform_disagreements=(events,lambda r:r["context_agreement"]!="concordant"),
            isoform_conflict=(events,lambda r:r["reason_code"]=="isoform_conflict"),
            split_conflicts=(events,lambda r:r["reason_code"]==CHIMERA),
            protection=(events,lambda r:r["protected"]=="true" or r["naive_10pct"]=="true"),
            cases=(events,lambda r:r["label"] in (*STRUCT,PURE) or r["protected"]=="true" or
                   r["naive_10pct"]=="true" or r["reason_code"]=="isoform_conflict"))
        for name,(source,predicate) in tests.items():
            key = "gff_id" if source is genes else "event_id"
            check(self.index("topics/"+name+".tsv",key)=={k:r for k,r in source.items() if predicate(r)},
                  "inconsistent topic subset "+name)

    def verify_counts(self,stats,events,genes,calls,models,contexts,focus_tx,ncoding,nparents,nchildren):
        ref_rows = self.rows("A/result/independent_split_refs.tsv")
        same({r["event_id"] for r in ref_rows},{e for e,a in calls.items() if a["reason_code"]==CHIMERA},
             "independent reference conflicts")
        rejected = self.rows("refined/rejected_models.tsv")
        check(all(r["seqid"]==stats["seqid"] for r in rejected),"outside-chromosome rejected model")
        checks = strata(events)
        for name,counts in checks.items():
            current = self.index("topics/"+name+".tsv","category")
            same(current,counts,"status fields "+name)
            for item in strata_rows(counts):
                key = item["category"]
                check({k:str(v) for k,v in item.items()}==current[key],"status counts "+key)
                self.counts[name][key].update(counts[key])
            check({k:v["events"] for k,v in counts.items()}==stats[name],"summary "+name)
        def n(data,key):
            return sum(r[key]=="true" for r in data.values())
        review = sum(r["fix_id"]!="." for r in calls.values())
        flags = n(events,"naive_10pct")
        ab = checks["labels"][AB]["events"]
        metrics = dict(gff_genes=len(genes),coding_genes=ncoding,models=models,
            formal_genes=sum(r["scope"]=="candidate" for r in genes.values()),events=len(events),
            parents=nparents,refined_children=nchildren,rejected_rows=len(rejected),abstentions=ab,
            drafts=review,flagged_events=flags,protected_events=n(events,"protected"),
            protected_genes=n(genes,"event_protected"),explicit_guard_events=n(events,"domestication_guard"),
            guard_genes=n(genes,"own_guard"),split_conflict_events=n(events,"split_conflict"),
            split_conflict_genes=n(genes,"split_conflict"),independent_split_rows=len(ref_rows),
            strong_host_genes=n(genes,"strong_host"),strong_flagged_genes=n(genes,"strong_flagged"),
            strong_flagged_guard_genes=n(genes,"strong_flagged_guard"),strong_flagged_guard_transcripts=focus_tx,
            strong_flagged_guard_events=n(events,"flagged_guard_same_transcript"),
            same_transcript_guard_and_flagged=n(events,"flagged_guard_same_transcript"))
        for field,key in (("guard_and_flagged","domestication_guard"),("protected_and_flagged","protected"),
                          ("split_conflict_and_flagged","split_conflict")):
            metrics[field] = sum(r["naive_10pct"]==r[key]=="true" for r in events.values())
        for k,v in metrics.items():
            check(stats[k]==v,"summary disagrees on "+k+" chromosome "+stats["seqid"])
        check(stats["isoforms"]["contexts"]==contexts and stats["coordinate_baseline"]["flagged_events"]==flags,
              "summary context or baseline mismatch")
        check(stats["gene_biotypes"]==Counter(r["biotype"] for r in genes.values()) and
              stats["coding_gene_scope"]==Counter(r["scope"] for r in genes.values() if r["biotype"]=="protein_coding")
              and stats["all_gene_scope"]==Counter(r["scope"] for r in genes.values()),"scope summary mismatch")

    def chromosome(self,seq,work):
        self.work = work
        stats = json.loads(self.path("topics/summary.json").read_text(encoding="utf8"))
        check(stats["status"]=="PASS" and stats["arm"]=="A" and stats["seqid"]==seq and
              stats["unique_ownership"],"unexpected chromosome or incomplete topic audit "+str(work))
        # Use the original work-relative names even when an intact work tree
        # was archived or moved to a different location before merging.
        original = self.rows("topics/INPUT_MANIFEST.tsv")
        self.passports = {}
        for r in original:
            p = Path(r["path"])
            depth = 3 if p.parent.name=="result" else 2
            name = "/".join(p.parts[-depth:])
            if name in FILES or name=="A/result/proposed_fixes.gff3":
                check(name not in self.passports,"duplicate upstream input "+name)
                self.passports[name] = r["sha256"]
        for k,v in self.versions.items():
            check(stats[k]==v,"reference/config mismatch "+k)
        if self.stats:
            for k in ("domain_locks","chromosome_protein_coding_counts","homology"):
                check(stats[k]==self.stats[0][k],"different data sources "+k)
        calls = self.index("A/result/audit.tsv")
        events = self.index("topics/events.tsv")
        baseline = self.index("topics/coordinate_baseline.tsv")
        same(events,calls,"A vs event IDs")
        same(events,baseline,"baseline denominator")
        for e,r in events.items():
            a = calls[e]
            check(a["config_sha256"]==self.versions["config_sha256"] and a["transcript_state"]=="not_provided"
                  and not json.loads(a["rna_sample_order"]) and all(a[k]==r[k] for k in
                  ("seqid","gene_ids","start0","end0","strand","transcript_ids","cds_bp","cds_te_bp","cds_te_fraction",
                   "label","reason_code","protected","evidence_flags","fix_id","draft_review","parent_event_id")),
                  "original A call does not match topics "+e)
            flagged = any(x>=0.10 for x in json.loads(a["cds_te_fraction"]))
            check(all(r[k]==v for k,v in baseline[e].items()) and
                  val(flagged)==r["naive_10pct"]==r["proposed_removal"]==r["any_transcript_ge10"],
                  "baseline mismatch "+e)
            flags = json.loads(a["evidence_flags"])
            guard = bool(json.loads(r["guard_transcripts"]))
            conflict = a["reason_code"]==CHIMERA
            check(guard==("domestication_guard" in flags) and conflict==(CHIMERA in flags)
                  and not (guard and conflict) and val(guard)==r["domestication_guard"] and
                  val(conflict)==r["split_conflict"] and val(guard or conflict)==a["protected"] and
                  (not (guard or conflict) or (a["fix_id"]=="." and a["label"]==AB)),"unsafe protection "+e)
        genes = self.index("topics/genes.tsv","gff_id")
        owners = self.index("refined/gene_ownership.tsv","gene_id")
        ncoding,nparents,nchildren = self.check_owners(seq,genes,owners,events)
        check(ncoding==stats["chromosome_protein_coding_counts"][seq],"coding denominator "+seq)
        models,contexts,focus_tx = self.check_models(seq,genes,events)
        self.verify_subsets(events,genes)
        self.verify_counts(stats,events,genes,calls,models,contexts,focus_tx,ncoding,nparents,nchildren)
        path = self.path("A/result/proposed_fixes.gff3")
        check(path.stat().st_mode & 0o777==0o444,"writable draft "+seq)
        check(drafts(path,seq,calls,self.draft)==stats["drafts"],"draft count "+seq)
        self.stats.append(stats)

    def summarize(self):
        check(set(self.writers)==set(FILES),"unmerged table")
        total = {k:sum(x[k] for x in self.stats) for k in NUMERIC}
        for k in COUNTERS+("isoforms","coordinate_baseline"):
            total[k] = totals([x[k] for x in self.stats])
        check(total["coding_genes"]==len(self.stable_ids)==sum(
              self.stats[0]["chromosome_protein_coding_counts"][s] for s in CHROMS)
              and total["gff_genes"]==len(self.gff_ids) and total["events"]==len(self.formal_keys)
              and total["events"]==sum(total["labels"].values()) and
              total["abstentions"]==sum(total["reasons"].values()) and
              total["protected_events"]==total["explicit_guard_events"]+total["split_conflict_events"]
              and total["strong_flagged_guard_genes"]<=total["guard_genes"]<=total["strong_host_genes"]
              and total["strong_flagged_guard_events"]==total["same_transcript_guard_and_flagged"],
              "failed nuclear totals")
        for name,counts in self.counts.items():
            table(self.out/"topics"/(name+".tsv"),strata_rows(counts),STATUS_FIELDS)
        def brief(s,seq):
            return dict(seqid=seq,**{k:s[k] for k in NUMERIC},**s["labels"],
                        abstention_fraction=s["abstentions"]/s["events"],
                        proposed_removal_fraction=s["flagged_events"]/s["events"])
        table(self.out/"by_chromosome.tsv",[brief(s,s["seqid"]) for s in self.stats]+[brief(total,"nuclear")])
        table(self.out/"reasons_by_chromosome.tsv",[
              dict(seqid=s["seqid"],**{k:s["reasons"].get(k,0) for k in sorted(total["reasons"])})
              for s in [*self.stats,dict(total,seqid="nuclear")]])
        total.update(abstention_fraction=total["abstentions"]/total["events"],
                     proposed_removal_fraction=total["flagged_events"]/total["events"])
        self.report.update(**self.versions,**total,seqids=CHROMS,unique_ownership=True,
                           chromosome_topical_reports=[str(w/"topics/summary.json") for w in self.works])
        for k in ("domain_locks","chromosome_protein_coding_counts","homology","evidence_scope","protection_scope"):
            self.report[k] = self.stats[0][k]

    def run(self):
        try:
            self.record(Path(__file__).resolve())
            self.record(Path(__file__).resolve().with_name("rc_topics.py"))
            self.versions = dict(config_sha256=self.record(CONFIG),reference_sha256=REF,
                                 host_sha256=HOST,te_sha256=TE,gff_sha256=GFF)
            check(len(set(self.works))==len(CHROMS),"expected five distinct work directories")
            for sub in ("A","topics"):
                (self.out/sub).mkdir()
            gff = self.out/"A/proposed_fixes.gff3"
            with ExitStack() as stack:
                self.stack = stack
                self.draft = stack.enter_context(gff.open("x",encoding="utf8",newline="\n"))
                print("##gff-version 3",file=self.draft)
                for seq,work in zip(CHROMS,self.works,strict=True):
                    self.chromosome(seq,work)
            gff.chmod(0o444)
            self.summarize()
            self.report["status"] = "PASS"
        except Exception as exc:
            self.report["error"] = repr(exc)
            raise
        finally:
            gff = self.out/"A/proposed_fixes.gff3"
            if gff.is_file():
                gff.chmod(0o444)
            table(self.out/"INPUT_MANIFEST.tsv",self.files.values(),["path","bytes","sha256"])
            dump(self.out/"summary.json",self.report)
            (self.out/"SHA256SUMS.txt").write_text("".join(
                f"{sha(p)}  {p.relative_to(self.out)}\n" for p in sorted(self.out.rglob("*")) if p.is_file()),
                encoding="utf8")
            print(compact(self.report),flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("works",type=Path,nargs=5)
    args = parser.parse_args()
    Merge(args.out.resolve(),[w.resolve(strict=True) for w in args.works]).run()
