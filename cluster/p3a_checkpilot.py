"""Independent Phase 3A Chr4 pilot verification. No classifier imports.

Usage: python p3a_checkpilot.py WORK FULL_SCAN HOST_DIR
"""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys


HOST = "84976d307b77f1859bb68ec6ea91cf8c0a31f0b3a57b3a552fbce2cc2b89844a"
CFG = "f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d"
MOVED = "outside_te_window_after_refinement"
COUNT = 53625
csv.field_size_limit(64 << 20)


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def load(p):
    return json.loads(p.read_text(encoding="utf8"))


def rows(p):
    with p.open(encoding="utf8",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def indexed(p,key="event_id"):
    data = {}
    for row in rows(p):
        ident = row[key]
        check(ident and ident not in data,"duplicate key "+ident+" in "+str(p))
        data[ident] = row
    return data


def packed(v):
    return json.dumps(v,separators=(",",":"))


def save(p,records):
    with p.open("x",encoding="utf8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        fields = list(dict.fromkeys(k for r in records for k in r)) or ["event_id"]
        w.writerow(fields)
        for r in records:
            w.writerow([v if isinstance(v,str) else packed(v) for v in (r.get(k,".") for k in fields)])


def canonical(ref,strand,genes):
    members = [[g["id"],g["a"],g["b"]] for g in genes]
    return "E"+hashlib.sha256(packed([ref,"4",strand,members]).encode()).hexdigest()[:24]


class Pilot:
    def __init__(self,work,full,host):
        self.work,self.full,self.host = work,full,host
        self.out = work/"check"
        self.out.mkdir()
        self.inputs,self.timings,self.searches,self.parents,self.children = [],[],[],[],[]
        self.report = dict(status="FAIL",job_id=os.getenv("LSB_JOBID"),argv=sys.argv,
                           timing_scope="Stage wall time from PARAMETERS.json. Shard wall spans overlap.")

    def record(self,path,expected=None):
        value = sha(path)
        self.inputs.append(dict(path=str(path),bytes=path.stat().st_size,sha256=value))
        check(expected is None or value==expected,"checksum mismatch "+str(path))
        return value

    def stage(self,folder,name):
        sums = folder/"SHA256SUMS.txt"
        self.record(sums)
        seen = set()
        for line in sums.read_text().splitlines():
            h,rel = line.split("  ",1)
            p = (folder/rel).resolve(strict=True)
            check(p.is_relative_to(folder) and p not in seen,"invalid stage manifest "+rel)
            self.record(p,h)
            seen.add(p)
        check(folder/"PARAMETERS.json" in seen,"missing parameter lock "+name)
        p = load(folder/"PARAMETERS.json")
        check(p["config_sha256"]==CFG,"not a6 "+name)
        check(p["status"]=="SUCCESS","incomplete stage "+name)
        if "started" in p and "ended" in p:
            a,b = p["started"],p["ended"]
            check(b>=a,"invalid timing "+name)
            self.timings.append(dict(stage=name,started=a,ended=b,wall_s=b-a,job_id=p.get("job_id")))
        return p

    def host_ids(self):
        path = self.host/"clean_host_naurg.faa"
        self.record(path,HOST)
        self.record(self.host/"provenance.json")
        prov = load(self.host/"provenance.json")
        check(prov["te_screened"] is True and prov["clean_sha256"]==HOST and prov["kept"]==COUNT and
              prov["species"]=="Raphanus sativus" and prov["assembly"]=="NAU-RG","host provenance")
        for name in ("kept_proteins.tsv","excluded_proteins.tsv"):
            self.record(self.host/name,prov["tables"][name])
        kept = indexed(self.host/"kept_proteins.tsv","protein_id")
        queries = set()
        with path.open("rb") as f:
            for line in f:
                if line.startswith(b">"):
                    name = line[1:].split()[0]
                    check(name not in queries,"repeated host query")
                    queries.add(name)
        check(len(queries)==COUNT and queries=={q.encode() for q in kept},"host ID mismatch")
        self.queries = queries
        self.report.update(host_queries=COUNT,host_sha256=HOST)

    def selection(self):
        self.stage(self.full,"full_scan")
        scan = self.work/"scan"
        view = self.stage(scan,"pilot_view")
        full = load(self.full/"scan.json")
        subset = load(scan/"scan.json")
        self.ref = full["genome_sha256"]
        check(subset["genome_sha256"]==self.ref and subset["species"]==full["species"]
              and full["species"].replace("_"," ").lower()=="arabidopsis thaliana","target mismatch")
        source,genes = {},set()
        for e in full["events"]:
            eid = e["event_id"]
            check(e["seqid"]=="4" and eid==canonical(self.ref,e["strand"],e["genes"])
                  and eid not in source and eid==e["window_id"],"invalid full scan event "+eid)
            ids = [g["id"] for g in e["genes"]]
            check(ids==e["gene_ids"] and len(ids)==len(set(ids)) and not genes.intersection(ids),
                  "full scan gene membership "+eid)
            genes.update(ids)
            source[eid] = e
        check(len(source)>=100 and set(source)==set(indexed(self.full/"events.tsv")),"full parent roster")
        expected = sorted(source)[:100]
        actual = [e["event_id"] for e in subset["events"]]
        check(actual==expected and all(source[e["event_id"]]==e for e in subset["events"]),
              "pilot is not the lexicographic first 100 intact windows")
        check((scan/"selected_event_ids.txt").read_text().splitlines()==expected,"selection lock order")
        check(view["selection_sha256"]==sha(scan/"selected_event_ids.txt") and
              view["parent_scan_sha256"]==sha(self.full/"scan.json"),"view source lock")
        selected = indexed(scan/"selection.tsv")
        check(list(selected)==expected,"selection rank roster")
        original = list(source)
        for rank,eid in enumerate(expected,1):
            row,event = selected[eid],source[eid]
            check(int(row["rank"])==rank and int(row["source_rank"])==original.index(eid)+1
                  and json.loads(row["gene_ids"])==event["gene_ids"]
                  and row["dna_sha256"]==hashlib.sha256(event["dna"].encode()).hexdigest(),
                  "selection identity "+eid)
        check(set(indexed(scan/"events.tsv"))==set(expected),"pilot event table")
        check(not list(rows(scan/"excluded.tsv")) and not list(rows(scan/"rejected_models.tsv")),
              "out-of-view genes mixed into the pilot")
        self.parents = [dict(rank=rank,event_id=eid,seqid="4",gene_ids=source[eid]["gene_ids"],
                             start0=source[eid]["start0"],end0=source[eid]["end0"],
                             window_bp=len(source[eid]["dna"])) for rank,eid in enumerate(expected,1)]
        self.report.update(full_parent_windows=len(source),full_parent_genes=len(genes),parent_windows=100,
                           selected_event_ids_sha256=sha(scan/"selected_event_ids.txt"),
                           scan_sha256=sha(scan/"scan.json"),selection_verified=True)
        return {e["event_id"]:e for e in subset["events"]}

    def raw(self,directory,stage,event,meta,core=False):
        eid = event["event_id"]
        stem = eid+(".core" if core else "")
        path = directory/"raw"/(stem+".gff3.gz")
        dna = event["dna"]
        if core:
            dna = dna[event["start0"]-event["offset"]:event["end0"]-event["offset"]]
        check((directory/"raw"/(stem+".fa")).read_text().splitlines()==[">"+eid,dna],
              "wrong isolated target "+stem)
        counts = Counter()
        mapped = 0
        with gzip.open(path,"rb") as f:
            for line in f:
                if not line.startswith(b"##PAF\t"):
                    continue
                fields = line.rstrip().split(b"\t",7)
                counts[fields[1]] += 1
                if fields[5]!=b"*":
                    check(fields[6]==eid.encode(),"PAF mapped to other window "+stem)
                    mapped += 1
        missing = len(self.queries-counts.keys())
        extra = len(counts.keys()-self.queries)
        capped = sum(n>=30 for n in counts.values())
        status = meta["core_status" if core else "status"]
        seen = meta["core_queries" if core else "queries_seen"]
        top = max(counts.values(),default=0)
        self.searches.append(dict(event_id=eid,stage=stage,window="core" if core else "padded",
                                  target_bp=len(dna),unique_queries=len(counts),missing=missing,unexpected=extra,
                                  capped=capped,max_records_per_query=top,mapped_hits=mapped,status=status,
                                  raw_path=str(path)))
        check(not (missing or extra or capped or meta.get("core_capped" if core else "capped"))
              and status=="complete" and seen==len(counts)==COUNT
              and mapped==meta["core_hits" if core else "total_hits"],"incomplete or capped search "+stem)

    def projections(self,folder,name,expected,target_sha):
        meta = self.stage(folder,name)
        proj = load(folder/"project.json")
        check(proj["query_sha256"]==HOST and proj["scan_sha256"]==target_sha,"projection inputs "+name)
        check([r["event_id"] for r in proj["events"]]==list(expected),"projection order "+name)
        searched = set()
        for r in proj["events"]:
            eid = r["event_id"]
            check(r["status"]=="complete" and r["queries_seen"]==COUNT and not r["capped"],
                  "unresolved search "+eid)
            if name=="refined" and r["projection_scope"]=="inherited_parent_window":
                continue
            self.raw(folder,name,expected[eid],r)
            searched.add(eid+".gff3.gz")
            if r["core_result"]!="not_run":
                self.raw(folder,name,expected[eid],r,core=True)
                searched.add(eid+".core.gff3.gz")
        if searched:
            c = meta["config"]["miniprot"]
            check(meta["query_count"]==COUNT and c["N"]==c["outn"]==30 and c["unmapped_queries"],
                  "query limits "+name)
        check({p.name for p in (folder/"raw").glob("*.gff3.gz")}==searched,"PAF roster mismatch "+name)
        return {r["event_id"]:r for r in proj["events"]},meta

    def shards(self,parents):
        folder = self.work/"project"
        self.record(folder/"shards.json")
        names = load(folder/"shards.json")["shards"]
        check(names and len(names)==len(set(names)),"shard roster")
        outputs = {}
        for i,name in enumerate(names):
            part = (folder/name).resolve(strict=True)
            check(part.parent==folder,"shard outside projection")
            expected = dict(list(parents.items())[i::len(names)])
            batch,p = self.projections(part,"project/"+name,expected,self.report["scan_sha256"])
            check(p["shard_index"]==i and p["shard_count"]==len(names) and not outputs.keys()&batch.keys(),
                  "duplicate or reordered shard")
            outputs.update(batch)
        check(outputs.keys()==parents.keys(),"missing parent projections")
        t = [r for r in self.timings if r["stage"].startswith("project/")]
        a,b = min(r["started"] for r in t),max(r["ended"] for r in t)
        self.timings.append(dict(stage="project_span",started=a,ended=b,wall_s=b-a))
        self.report.update(project_wall_s=b-a,shards=len(names),parent_core_rechecks=len(self.searches)-100)
        return outputs

    def refine(self,parents,parent_hits):
        folder = self.work/"refined"
        scan = load(folder/"scan.json")
        formal = {r["event_id"]:r for r in scan["events"]}
        check(len(formal)==len(scan["events"]) and scan["genome_sha256"]==self.ref,"refined roster")
        final,params = self.projections(folder,"refined",formal,sha(folder/"scan.json"))
        check(params["parent_scan_sha256"]==self.report["scan_sha256"] and params["reproject"]
              and params["selection_sha256"]==sha(folder/"reprojection_selection.tsv"),"refinement inputs")
        ownership = indexed(folder/"gene_ownership.tsv","gene_id")
        excluded = indexed(folder/"excluded.tsv","gene_id")
        lineage = indexed(folder/"lineage.tsv")
        choice = indexed(folder/"reprojection_selection.tsv")
        comparison = indexed(folder/"reprojection.tsv")
        events = indexed(folder/"events.tsv")
        check(lineage.keys()==choice.keys()==comparison.keys() and events.keys()==formal.keys(),"child tables")
        edges = {}
        for row in rows(folder/"edges.tsv"):
            key = row["parent_event_id"],row["left_gene_id"],row["right_gene_id"]
            check(key not in edges and row["keep"] in ("true","false"),"invalid or duplicate edge")
            edges[key] = row
        seen,components,removed,reruns = set(),set(),set(),set()
        states = Counter()
        for pid,p in parents.items():
            genes = p["genes"]
            groups = [[genes[0]]]
            for u,v in zip(genes,genes[1:]):
                edge = edges.pop((pid,u["id"],v["id"]))
                keep = edge["keep"]=="true"
                check(keep==bool(json.loads(edge["shared_refs"]) or json.loads(edge["bridge_hit_ids"]))
                      and keep==(edge["left_event_id"]==edge["right_event_id"])
                      and edge["left_event_id"]==ownership[u["id"]]["event_id"]
                      and edge["right_event_id"]==ownership[v["id"]]["event_id"],"edge mismatch "+pid)
                if not keep:
                    groups.append([])
                groups[-1].append(v)
            for group in groups:
                eid = canonical(self.ref,p["strand"],group)
                check(eid not in components,"duplicate component "+eid)
                components.add(eid)
                a,b = min(g["a"] for g in group),max(g["b"] for g in group)
                ids = [g["id"] for g in group]
                near = [r for r in p["repeats"] if r[0]<b+2000 and r[1]>a-2000]
                state = "confirmed" if any(r[4] for r in near) else "uncertain_only" if near else "none"
                scope = MOVED if not near and len(group)==1 else "candidate"
                l,c,r = lineage[eid],choice[eid],comparison[eid]
                check(all(x["parent_event_id"]==pid and x["scope"]==scope for x in (l,c,r))
                      and json.loads(l["gene_ids"])==ids and json.loads(l["parent_gene_ids"])==p["gene_ids"]
                      and l["local_repeat_state"]==c["local_repeat_state"]==state
                      and (int(l["start0"]),int(l["end0"]))==(a,b),"lineage drift "+eid)
                for g in group:
                    gid = g["id"]
                    owner = ownership[gid]
                    check(gid not in seen and owner["scope"]==scope and owner["event_id"]==eid
                          and owner["parent_event_id"]==pid and owner["seqid"]=="4" and owner["strand"]==p["strand"]
                          and (int(owner["start0"]),int(owner["end0"]))==(g["a"],g["b"]),"ownership "+gid)
                    seen.add(gid)
                eligible = state=="confirmed" and c["old_off_locus"]=="true" and int(c["old_aligned_hits"])==0
                check(c["old_status"]=="complete" and c["eligible"]==r["eligible"]==r["reprojected"]==packed(eligible)
                      and all(c[k]==r[k] for k in ("old_status","old_off_locus","old_aligned_hits")),
                      "selective reprojection "+eid)
                self.children.append(dict(parent_event_id=pid,event_id=eid,scope=scope,gene_ids=ids,
                                          repeat_state=state,reprojected=eligible,effective_status=r["effective_status"]))
                if scope==MOVED:
                    removed.add(ids[0])
                    check(eid not in formal and excluded[ids[0]]==ownership[ids[0]]
                          and excluded[ids[0]]["reason"]==MOVED,"failed migration "+eid)
                    continue
                states[state] += 1
                child,projection = formal[eid],final[eid]
                check(child["seqid"]=="4" and child["parent_event_id"]==pid and child["genes"]==group
                      and child["gene_ids"]==json.loads(events[eid]["gene_ids"])==ids
                      and child["strand"]==p["strand"] and child["repeats"]==near
                      and child["dna"]==p["dna"][child["offset"]-p["offset"]:
                                                child["offset"]-p["offset"]+len(child["dna"])],
                      "child content "+eid)
                source = "independent_child_window" if eligible else "inherited_parent_window"
                check(projection["projection_scope"]==source==r["projection_scope"]==l["projection_scope"]
                      and projection["parent_event_id"]==pid and r["new_status"]=="complete"
                      and int(r["queries_seen"])==COUNT,"projection lineage "+eid)
                if eligible:
                    reruns.add(eid)
                else:
                    check(all(projection[k]==parent_hits[pid][k] for k in
                              ("status","queries_seen","capped","core_result","core_status","core_queries")),
                          "inherited search metadata "+eid)
        check(not edges and components==lineage.keys() and seen==ownership.keys() and removed==excluded.keys()
              and len(components)==len(formal)+len(removed)==len(parents)+params["cut_count"]
              and len(reruns)==params["reprojected_windows"]==params["eligible_windows"]
              and params["gene_count"]==len(seen)-len(removed) and params["prior_excluded"]==0,
              "component or gene conservation")
        self.report.update(parent_genes=len(seen),components=len(components),cut_edges=params["cut_count"],
                           migrated_events=len(removed),migrated_genes=len(removed),formal_events=len(formal),
                           formal_genes=len(seen)-len(removed),unique_gene_ownership=True,
                           formal_repeat_states=states,reprojected=len(reruns),
                           reprojected_fraction_formal=len(reruns)/len(formal) if formal else None,
                           reprojected_fraction_all_components=len(reruns)/len(components),
                           parents_with_reprojection=len({lineage[e]["parent_event_id"] for e in reruns}),
                           child_core_rechecks=sum(r["stage"]=="refined" and r["window"]=="core"
                                                   for r in self.searches))
        return formal

    def audit(self,formal):
        self.stage(self.work/"domains","domains")
        evidence = self.stage(self.work/"A/evidence","A/evidence")
        self.stage(self.work/"A/result","A/result")
        files = evidence["evidence_files"]
        check(all(not files[k] for k in ("sj","full","bam")) and
              {Path(x).name for x in files["domains"]}=={"viridiplantae.domtblout","tir.domtblout"},
              "unexpected A evidence")
        check(not list(rows(self.work/"A/evidence/sample_support.tsv")),"A has sample support")
        audit = indexed(self.work/"A/result/audit.tsv")
        check(audit.keys()==formal.keys(),"audit denominator mismatch")
        labels,reasons = Counter(),Counter()
        for eid,r in audit.items():
            e = formal[eid]
            check(r["seqid"]=="4" and r["config_sha256"]==CFG and json.loads(r["gene_ids"])==e["gene_ids"]
                  and r["parent_event_id"]==e["parent_event_id"] and r["projection_status"] in
                  ("complete","off_locus_competition"),"audit event "+eid)
            labels[r["label"]] += 1
            if r["reason_code"]!=".":
                reasons[r["reason_code"]] += 1
        self.report.update(labels=labels,abstention_reasons=reasons,
                           search_windows=len(self.searches),raw_queries_checked=len(self.searches)*COUNT,
                           missing_queries=0,unexpected_queries=0,capped_queries=0,
                           stage_wall_s={r["stage"]:r["wall_s"] for r in self.timings})

    def execute(self):
        try:
            self.record(Path(__file__).resolve())
            self.host_ids()
            parents = self.selection()
            formal = self.refine(parents,self.shards(parents))
            self.audit(formal)
            self.report["status"] = "PASS"
        except Exception as exc:
            self.report["error"] = repr(exc)
            raise
        finally:
            for name,data in (("INPUT_MANIFEST",self.inputs),("stages",self.timings),("parents",self.parents),
                              ("children",self.children),("searches",self.searches)):
                save(self.out/(name+".tsv"),data)
            (self.out/"summary.json").write_text(json.dumps(self.report,indent=2)+"\n")
            (self.out/"SHA256SUMS.txt").write_text("".join(
                sha(p)+"  "+p.name+"\n" for p in sorted(self.out.iterdir())))
            print(json.dumps(self.report),flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work","full_scan","host_dir"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    Pilot(*(p.resolve(strict=True) for p in (args.work,args.full_scan,args.host_dir))).execute()
