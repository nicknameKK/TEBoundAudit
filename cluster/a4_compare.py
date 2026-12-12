"""Independent a3/a4 comparison on the identical local-repeat event set.

Read-only postprocessing. No import from inference or scoring modules. Run at
the root of an a4 job with --prior /absolute/path/to/a3.mK84kr9k --out report.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import socket
import sys
import time


SW, SPLIT, TRUNC = "TE_SWALLOWED_EXON", "TE_SPLIT_GENE", "MASKING_TRUNCATED_GENE"
PURE, TRUE = "PURE_TE_MISANNOTATED_AS_GENE", "GENUINE_TE_EXONIZATION"
CLEAN, AB = "CLEAN_INTACT_BOUNDARY", "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
ARTIFACTS = (SW, SPLIT, TRUNC, PURE)
LABELS = (*ARTIFACTS, TRUE, CLEAN, AB)
CONFLICT = "homology_transcript_conflict"
PROJ = "projection_unresolved"
EXCLUDED = "outside_te_window_after_refinement"
OUTSIDE = "outside_te_window"
RG = "10de92de55f2628374fbdb7519f2faa59fecad7869cdfd4e27b84422d1666326"
PINS = {
    "A/result/audit.tsv":"524666c5e2d01a63308a25ee709a93925a1d170f6f3c8567b98aa33a3d885b0a",
    "B/result/audit.tsv":"6d70be4d981e239b0495a4c1974c3f68ace4563eaa9543cbf60f9860f2c096cd",
    "report/events.tsv":"beb67cfba2fe4eca28d060c64cd54f4425c1697cf30ab8445d9bcac8e593c049",
    "report/gene_ownership.tsv":"256c0f55f883462488977eef0f3c1e55cd22ca78a61c254f127e692b1a5c24c9",
    "strand/libraries.tsv":"7317803bf5bf25e528252446410d983c341593d83d94b7acef51dbb073027e28",
    "B/evidence/sample_support.tsv":"0894edfcb33fbd1f0bf4d2f3008db32b6efe7d7c0ec892cb50ed8c09f4db4b1c",
    "report/prior_drafts.tsv":"ae07d3fb1627400034c443c424d3eefeae6001cb885f0f04e30ba9cba1a477c1",
}
FOUR = [(3866,), (887,), (479,478), (3586,)]
SIX = [(n,) for n in (231,1385,2159,1544,2033,3193)]
ARMS = ("a3_A","a3_B","a4_A","a4_B")
csv.field_size_limit(64 << 20)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def packed(obj):
    return json.dumps(obj, ensure_ascii=False, separators=(",",":"))


def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, default=str)+"\n", encoding="utf-8")


def table(path, rows, fields=None):
    rows = list(rows)
    fields = fields or list(dict.fromkeys(k for r in rows for k in r)) or ["event_id"]
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        for r in rows:
            w.writerow(["." if v is None else packed(v) if isinstance(v,(dict,list,tuple,bool)) else v
                        for v in (r.get(k) for k in fields)])


def parse(v):
    return [] if v in (None, "", ".") else json.loads(v)


class Data:
    def __init__(self, prior, out):
        self.prior = prior
        self.out = out
        self.files = {}

    def read(self, rel, prior=False):
        p = (self.prior/rel if prior else Path(rel)).resolve(strict=True)
        if p not in self.files:
            checksum = sha(p)
            if prior:
                require(PINS[rel] == checksum, "a3 snapshot mismatch "+rel)
            self.files[p] = dict(version="a3" if prior else "a4", path=p, bytes=p.stat().st_size,
                                 sha256=checksum, mtime_ns=p.stat().st_mtime_ns)
        with p.open(encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                require(None not in row and None not in row.values(), "malformed TSV "+str(p))
                yield row

    def index(self, rel, prior=False, field="event_id"):
        result = {}
        for r in self.read(rel,prior):
            k = r[field]
            require(k not in result and k not in ("", "."), f"{rel} invalid or duplicate {field} {k}")
            result[k] = r
        return result


def check_ownership(data, history, scope, calls):
    """Recreate each canonical key from the independently sealed a3 gene coordinates."""
    old = data.index("report/gene_ownership.tsv", True, "gene_id")
    owners = data.index("refined/gene_ownership.tsv", field="gene_id")
    excluded = data.index("refined/excluded.tsv", field="gene_id")
    events = data.index("refined/events.tsv")
    require(old.keys() == owners.keys() and len(old) == 3879, "Chr1 gene universe changed")
    require(set(events) == scope, "refined event set differs from local-repeat set")
    owners_by_event = defaultdict(set)
    scopes = Counter()
    for gid, prev in old.items():
        curr = owners[gid]
        eid = prev["event_id"]
        expected = OUTSIDE if prev["scope"] == OUTSIDE else "candidate" if eid in scope else EXCLUDED
        require(expected == curr["scope"] and curr["event_id"] == eid, "ownership changed "+gid)
        require(all(prev[k] == curr[k] for k in ("seqid","start0","end0","strand")), "moved gene "+gid)
        if expected != "candidate":
            require(excluded.get(gid)==curr and curr["reason"] == expected, "exclusion reason "+gid)
        else:
            require(gid not in excluded, "excluded candidate "+gid)
        if expected != OUTSIDE:
            require(curr["parent_event_id"] == prev["orig_event_id"], "parent changed "+gid)
        scopes[expected] += 1
        owners_by_event[eid].add(gid)
    require(set(excluded) == {g for g,r in owners.items() if r["scope"] != "candidate"}, "exclusion mismatch")
    for eid, members in owners_by_event.items():
        strand = old[next(iter(members))]["strand"]
        require(all(old[g]["strand"] == strand and old[g]["seqid"] == "Chr1" for g in members), "mixed locus "+eid)
        coords = sorted([[g,int(old[g]["start0"]),int(old[g]["end0"])] for g in members],
                        key=lambda r:r[1:], reverse=strand=="-")
        payload = packed([RG,"Chr1",strand,coords]).encode()
        require("E"+hashlib.sha256(payload).hexdigest()[:24] == eid, "canonical event ID "+eid)
        if eid not in history:
            require(len(members)==1 and owners[coords[0][0]]["scope"]==OUTSIDE, "unknown event "+eid)
            continue
        check_rows = [history[eid], calls["a3_A"][eid], calls["a3_B"][eid]]
        if eid in scope:
            check_rows += [events[eid], calls["a4_A"][eid], calls["a4_B"][eid]]
        for r in check_rows:
            require(parse(r["gene_ids"]) == [c[0] for c in coords] and r["strand"] == strand
                    and r["seqid"] == "Chr1" and int(r["start0"]) == min(c[1] for c in coords)
                    and int(r["end0"]) == max(c[2] for c in coords), "membership or span "+eid)
    require(set(history) <= set(owners_by_event) and scopes[OUTSIDE]==370, "incomplete chromosome partition")
    return dict(total_genes=len(old), genes_by_scope=scopes, excluded_genes=len(excluded),
                total_scoped_events=len(events), prior_candidate_events=len(history),
                after_refinement_excluded_events=len(history)-len(events),
                repeat_states=Counter(history[e]["local_repeat_state"] for e in scope),
                unique_gene_ownership=True, canonical_ids=True, identical_A_B_members=True)


def projection(data, history, calls, scope):
    index = data.index("refined/reprojection.tsv")
    expected = {k for k,r in calls["a3_A"].items() if r["reason_code"] == PROJ}
    require(len(expected) == 435 and expected <= scope, "unexpected a3 unresolved group")
    require(set(index)==set(history), "missing or extra projection inventory rows")
    for k in ("eligible","reprojected"):
        require({e for e,r in index.items() if r[k]=="true"} == expected, "reprojection roster "+k)
    output = []
    for eid in sorted(expected):
        row = index[eid]
        ok = (row["new_status"] == "complete" and row["queries_seen"] == "27307" and
              (row["core_result"] == "not_run" or (row["core_status"]=="complete" and row["core_queries"]=="27307")))
        output.append(dict(row, search_complete=ok, gene_ids=history[eid]["gene_ids"],
                           a4_A_status=calls["a4_A"][eid]["projection_status"],
                           a4_B_status=calls["a4_B"][eid]["projection_status"],
                           a4_A_outcome=outcome(calls["a4_A"][eid]), a4_B_outcome=outcome(calls["a4_B"][eid])))
    table(data.out/"reprojection.tsv", output)
    report = dict(expected=len(expected), attempted=len(output), complete=sum(r["search_complete"] for r in output),
                  effective_status=Counter(r["effective_status"] for r in output),
                  core_result=Counter(r["core_result"] for r in output),
                  a4_A=Counter(r["a4_A_outcome"] for r in output), a4_B=Counter(r["a4_B_outcome"] for r in output))
    return expected, report


def outcome(row):
    return row["reason_code"] if row["label"] == AB else row["label"]


def evidence(data, calls, scope, focus, summary):
    modes = {s:r["library_strand"] for s,r in data.index("strand/libraries.tsv",True,"sample").items()}
    require(len(modes)==13, "incomplete RNA library roster")
    result, chosen, draft_rows = {}, [], []
    for version in ("a3","a4"):
        audit = calls[version+"_B"]
        seen, supported = set(), defaultdict(set)
        for row in data.read("B/evidence/sample_support.tsv", version=="a3"):
            eid, sample, tid = row["event_id"], row["sample"], row["transcript_id"]
            if eid not in scope:
                require(version=="a3", "unknown a4 sample event "+eid)
                continue
            k = (eid,tid,sample)
            require(k not in seen and modes.get(sample)==row["library_strand"], "library or duplicate sample "+str(k))
            seen.add(k)
            if row["state"] == "supported":
                if version=="a4":
                    require(row["support_mode"]==modes[sample], "unexpected non-BAM support "+eid)
                supported[eid].add(sample)
            if eid in focus:
                chosen.append(dict(version=version, gene_ids=audit[eid]["gene_ids"], **row))
        expected = {(eid,t,s) for eid in scope for t in parse(audit[eid]["transcript_ids"]) for s in modes}
        require(seen==expected, "missing RNA measurements "+version)
        genuine = {}
        for eid in scope:
            names = sorted(supported[eid])
            strong = [s for s in names if modes[s] in ("fr-firststrand","fr-secondstrand")]
            result[version,eid] = dict(supported_samples=names, stranded_samples=strong)
            row = audit[eid]
            if row["label"] == TRUE:
                require(names and row["protected"]=="true" and row["fix_id"]==".", "unprotected or unsupported "+eid)
                if version=="a4":
                    require(parse(row["support_samples"])==names and
                            parse(row["support_modes"])==[modes[s] for s in names], "support list mismatch "+eid)
                    require(("unstranded_only_support" in parse(row["evidence_flags"])) == (not strong),
                            "support flag mismatch "+eid)
                genuine[eid] = "stranded" if strong else "unstranded_only"
        summary[version+"_genuine"] = dict(total=len(genuine), stranded=sum(v=="stranded" for v in genuine.values()),
                                         unstranded_only=sum(v=="unstranded_only" for v in genuine.values()),
                                         unstranded_only_genes=sorted(g for e,v in genuine.items()
                                              if v=="unstranded_only" for g in parse(audit[e]["gene_ids"])))
    draft_samples = defaultdict(set)
    approved = defaultdict(set)
    for r in data.read("B/result/draft_support.tsv"):
        eid, sample = r["event_id"], r["sample"]
        require(eid in scope and sample in modes and sample not in draft_samples[eid], "duplicate draft sample "+eid)
        draft_samples[eid].add(sample)
        if r["supported"] == "true":
            approved[eid].add(sample)
        draft_rows.append(dict(library_mode=modes[sample], **r))
    for eid in scope:
        b = calls["a4_B"][eid]
        if b["fix_id"] != "." or b["draft_review"] != ".":
            require(draft_samples[eid]==set(modes), "missing draft support "+eid)
        if eid in draft_samples:
            require(approved[eid]==set(parse(b["draft_rna_samples"])), "draft sample mismatch "+eid)
            result["a4",eid]["draft_stranded_samples"] = sorted(s for s in approved[eid] if modes[s]!="unstranded")
    table(data.out/"case_samples.tsv",chosen)
    table(data.out/"draft_samples.tsv",draft_rows)
    return result


def distributions(data, calls, scope, summary):
    labels, reasons = [], []
    counts = {a:Counter(calls[a][e]["label"] for e in scope) for a in ARMS}
    why = {a:Counter(calls[a][e]["reason_code"] for e in scope if calls[a][e]["label"]==AB) for a in ARMS}
    for arm in ARMS:
        summary[arm] = dict(n=len(scope), labels={k:counts[arm][k] for k in LABELS},
                            abstention_rate=counts[arm][AB]/len(scope), reasons=why[arm],
                            draft_reviews=Counter(calls[arm][e]["draft_review"] for e in scope
                                                  if calls[arm][e]["draft_review"]!="."))
    for items, source, target in ((LABELS,counts,labels),(sorted(set().union(*why.values())),why,reasons)):
        for k in items:
            r = {"category":k, **{a:source[a][k] for a in ARMS}}
            r.update(delta_A=r["a4_A"]-r["a3_A"],delta_B=r["a4_B"]-r["a3_B"])
            target.append(r)
    for name, rows in (("labels",labels),("reasons",reasons)):
        table(data.out/(name+".tsv"),rows)
    pairs = (("a3_A","a4_A"),("a3_B","a4_B"),("a4_A","a4_B"))
    flows = Counter((a,b,outcome(calls[a][e]),outcome(calls[b][e])) for a,b in pairs for e in scope)
    table(data.out/"transitions.tsv",[dict(source=a,target=b,old=x,new=y,events=n)
                                      for (a,b,x,y),n in sorted(flows.items())])
    return labels, reasons


def gene_name(row):
    return "/".join(g.removeprefix("Chr1.") for g in parse(row["gene_ids"]))


def cohorts(data, calls, history, scope, reproj, evidence_by_id, summary, key_ids):
    """Do not count removal of an out-of-scope child as resolving a conflict."""
    conflicts = {e for e,r in calls["a3_B"].items() if r["reason_code"]==CONFLICT}
    former_clean = {e for e in conflicts if calls["a3_A"][e]["label"]==CLEAN}
    require(len(conflicts)==821 and len(former_clean)==171, "unexpected historical conflict cohort")
    old_review = data.index("report/prior_drafts.tsv",True)
    require(set(old_review)==set(key_ids[:4]), "prior draft review ID mismatch")
    rows = {}
    for e in sorted(history,key=lambda e:int(history[e]["start0"])):
        r = {k:history[e][k] for k in ("event_id","gene_ids","seqid","start0","end0","strand","local_repeat_state")}
        r.update(scope="candidate" if e in scope else EXCLUDED, reprojected=e in reproj,
                 old_conflict=e in conflicts, old_clean_to_conflict=e in former_clean)
        for a in ARMS:
            x = calls[a].get(e)
            r[a+"_outcome"] = outcome(x) if x else EXCLUDED
            for k in ("label","reason_code","projection_status","protected","fix_id","draft_review"):
                r[a+"_"+k] = x[k] if x else None
        if e in scope:
            row = calls["a4_B"][e]
            r.update(changed_A=r["a3_A_outcome"]!=r["a4_A_outcome"],
                     changed_B=r["a3_B_outcome"]!=r["a4_B_outcome"],
                     review_changed_B=r["a3_B_draft_review"]!=r["a4_B_draft_review"],
                     new_to_B=row["label"] in ARTIFACTS and r["a3_B_label"]!=row["label"],
                     new_to_both=row["label"] in ARTIFACTS and row["label"] not in (r["a3_A_label"],r["a3_B_label"]),
                     new_to_A=r["a4_A_label"] in ARTIFACTS and r["a4_A_label"]!=r["a3_A_label"],
                     **evidence_by_id["a4",e])
            for k in ("mechanism_tag","evidence_flags","recovery_candidate","split_subtype","third_conflict_samples",
                      "remote_alternative_count","draft_added_bp","draft_lost_bp","draft_added_te_bp",
                      "draft_added_te_intervals0","draft_te_in_intron_bp","draft_rna_samples",
                      "transcript_state","host_ref_ids","model_cds_coverage","union_query_coverage","coverage_gain",
                      "recovered_aa","recovered_intervals0","cds_te_fraction","suspect_interval0","suspect_host_coverage"):
                r[k] = row[k]
            r["genuine_support"] = ("stranded" if r["stranded_samples"] else "unstranded_only") if row["label"]==TRUE else None
            if e in old_review:
                r.update(a3_external_review=old_review[e]["draft_review"],
                         a3_external_samples=old_review[e]["draft_rna_samples"])
        rows[e] = r
    common = [r for e,r in rows.items() if e in scope]
    fields = list(dict.fromkeys(k for r in common for k in r))
    table(data.out/"events.tsv",common,fields)
    table(data.out/"changes.tsv",(r for r in common if r["changed_A"] or r["changed_B"] or r["review_changed_B"]),fields)
    table(data.out/"removed.tsv",(r for e,r in rows.items() if e not in scope))
    for group,ids in (("conflicts",conflicts),("conflict171",former_clean)):
        outcomes = Counter(rows[e]["a4_B_outcome"] for e in sorted(ids))
        summary[group] = dict(original=len(ids), kept=len(ids&scope), removed=len(ids-scope),
                              a4_B=outcomes, remaining_conflict=outcomes[CONFLICT], clean=outcomes[CLEAN],
                              still_abstained=sum(rows[e]["a4_B_label"]==AB for e in ids&scope),
                              decided=sum(rows[e]["a4_B_label"]!=AB for e in ids&scope))
        table(data.out/(group+".tsv"),(r for e,r in rows.items() if e in ids),fields)
    summary["new_conflicts"] = sum(r["a4_B_reason_code"]==CONFLICT and not r["old_conflict"] for r in common)
    genuine = [r for r in common if r["a4_B_label"]==TRUE]
    old_true = {r["event_id"] for r in common if r["a3_B_label"]==TRUE}
    new_true = {r["event_id"] for r in genuine}
    summary["genuine_changes"] = dict(retained=len(old_true&new_true),
        lost={gene_name(rows[e]):rows[e]["a4_B_outcome"] for e in sorted(old_true-new_true)},
        gained={gene_name(rows[e]):rows[e]["genuine_support"] for e in sorted(new_true-old_true)},
        six_restored=sum(e in new_true for e in key_ids[4:]))
    table(data.out/"genuine.tsv",genuine,fields)
    cases = [rows[e] for e in key_ids]
    table(data.out/"key_cases.tsv",cases,fields)
    summary["key_cases"] = [{k:r.get(k) for k in (
        "event_id","gene_ids","a3_A_outcome","a3_B_outcome","a4_A_outcome","a4_B_outcome",
        "a3_external_review","a4_A_draft_review","a4_B_draft_review","a4_B_fix_id","a4_B_protected",
        "draft_rna_samples","draft_stranded_samples","genuine_support","supported_samples","stranded_samples",
        "third_conflict_samples","evidence_flags","draft_added_te_bp")} for r in cases]
    candidates = [r for r in common if any(r[a+"_label"] in ARTIFACTS for a in ARMS)]
    table(data.out/"candidates.tsv",candidates,fields)
    table(data.out/"new_candidates.tsv",(r for r in candidates if r["new_to_A"] or r["new_to_B"]),fields)
    summary["candidates"] = {}
    for label in ARTIFACTS:
        by_arm = {a:{r["event_id"] for r in candidates if r[a+"_label"]==label} for a in ARMS}
        old, current = by_arm["a3_A"]|by_arm["a3_B"], by_arm["a4_A"]|by_arm["a4_B"]
        def genes(ids):
            return [gene_name(r) for r in candidates if r["event_id"] in ids]
        summary["candidates"][label] = dict(
            **{a:genes(ids) for a,ids in by_arm.items()},
            first_observed=not old and bool(current),
            new_either=genes(current-old), new_A=genes(by_arm["a4_A"]-by_arm["a3_A"]),
            new_B=genes(by_arm["a4_B"]-by_arm["a3_B"]), new_B_vs_either=genes(by_arm["a4_B"]-old),
            lost_B=genes(by_arm["a3_B"]-by_arm["a4_B"]))
    return cases, genuine, candidates


def verify_gff(data, calls):
    sizes = {}
    for arm in ("A","B"):
        p = Path(arm,"result","proposed_fixes.gff3").resolve(strict=True)
        data.files[p] = dict(version="a4",path=p,bytes=p.stat().st_size,sha256=sha(p),mtime_ns=p.stat().st_mtime_ns)
        expected = {e:r for e,r in calls["a4_"+arm].items() if r["fix_id"]!="."}
        seen = set()
        for line in p.read_text(encoding="utf-8").splitlines():
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if cols[2]!="gene":
                continue
            attrs = dict(pair.split("=",1) for pair in cols[8].strip(";").split(";"))
            eid = attrs["event_id"]
            require(eid in expected and eid not in seen and attrs["status"]=="review_only", "unexpected draft "+eid)
            row = expected[eid]
            require(row["fix_id"]==attrs["ID"] and row["draft_review"]==attrs["draft_review"] and
                    row["protected"]=="false" and row["label"] in (SW,SPLIT,TRUNC), "unsafe GFF draft "+eid)
            seen.add(eid)
        require(seen==set(expected), "missing GFF draft in arm "+arm)
        sizes[arm] = dict(written=len(seen),reviews_without_gff=Counter(
            r["draft_review"] for e,r in calls["a4_"+arm].items() if e not in seen and r["draft_review"]!="."))
    return sizes


def markdown(data, summary, labels, reasons, cases, genuine, candidates):
    own, project = summary["ownership"], summary["reprojection"]
    scopes, states = own["genes_by_scope"], own["repeat_states"]
    report = ["# NAU-RG Chr1 事件对照 · a3 → a4","",
              f"固定 {own['total_scoped_events']:,} 个事件 ID，含 {states['confirmed']:,} 个明确 TE 邻近事件和 "
              f"{states['uncertain_only']} 个仅含未确定重复的事件。两版 A 组使用同源证据，B 组另加 13 个 RNA-seq 文库。",
              f"全染色体 {own['total_genes']:,} 个基因逐个核对坐标、链、事件 ID 与唯一归属。"
              f"纳入 {scopes['candidate']:,} 个基因，原窗口外 {scopes[OUTSIDE]} 个，拆簇后移出 {scopes[EXCLUDED]} 个。",
              "真实样本缺少独立真值。以下标签描述候选与证据，不能据此推算准确率。",""]
    def join(values):
        return "、".join(values) or "—"
    def counts(items):
        return join(f"{k} {n}" for k,n in sorted(items.items()))
    def grid(title, headings, records):
        report.extend(["## "+title,"","| "+" | ".join(headings)+" |","|"+"---|"*len(headings)])
        for r in records:
            report.append("| "+" | ".join(str(v) if v not in (None,".") else "—" for v in r)+" |")
        report.append("")
    for title,items in (("七类分布",labels),("弃权原因",reasons)):
        grid(title,["类别或原因","a3 A","a4 A","ΔA","a3 B","a4 B","ΔB"],
             ([r["category"],r["a3_A"],r["a4_A"],f"{r['delta_A']:+d}",
               r["a3_B"],r["a4_B"],f"{r['delta_B']:+d}"] for r in items))
    for arm in ("A","B"):
        a, b = (summary[v+"_"+arm]["abstention_rate"] for v in ("a3","a4"))
        report.append(f"{arm} 组弃权率由 {a:.2%} 变为 {b:.2%}，变化 {(b-a)*100:+.2f} 个百分点。")
    report.extend(["","## 独立补投影与原冲突事件","",
                   f"原 A 组 {project['expected']} 个未决事件，独立搜索 {project['attempted']} 个，"
                   f"完成规定查询 {project['complete']} 个。实际投影状态为 {counts(project['effective_status'])}。",
                   f"补投影后的 B 组去向为 {counts(project['a4_B'])}。",""])
    for text,group in (("原 B 组冲突","conflicts"),("其中原 A 组完整且 B 组冲突","conflict171")):
        obj = summary[group]
        report.extend([f"{text}共 {obj['original']} 个，保留 {obj['kept']} 个。a4 B 组去向含移出分母的记录，"
                       f"分别为 {counts(obj['a4_B'])}。",""])
    report.extend([f"另有 {summary['new_conflicts']} 个事件在 a4 B 组首次触发该冲突。",""])
    grid("重点事件",["基因","a3 B 结果","a4 A 结果","a4 B 结果","a4 B 审查标签","草案支持样本数",
                      "第三方冲突样本数","B 组 GFF","外显子化支持"],
         ([gene_name(r),r["a3_B_outcome"],r["a4_A_outcome"],r["a4_B_outcome"],r["a4_B_draft_review"],
           len(parse(r["draft_rna_samples"])) if r["a4_B_draft_review"]!="." else None,
           len(parse(r["third_conflict_samples"])),"是" if r["a4_B_fix_id"]!="." else "否",r["genuine_support"]] for r in cases))
    report.extend(["弃权时显示原因代码。草案审查独立记录，带有 RNA 支持的恢复方案仍可能因其他样本竞争而受保护并弃权。"
                   "GFF 仅供人工复核。",""])
    old, new, change = (summary[k] for k in ("a3_genuine","a4_genuine","genuine_changes"))
    report.extend(["## GENUINE_TE_EXONIZATION","",
                   f"B 组由 {old['total']} 个变为 {new['total']} 个，其中 {new['stranded']} 个有链特异文库支持，"
                   f"{new['unstranded_only']} 个仅获非链特异文库支持。指定六例中恢复 {change['six_restored']} 例。"
                   f"保留原候选 {change['retained']} 个，新增 {len(change['gained'])} 个，移出 {len(change['lost'])} 个。",""])
    for support,title in (("stranded","有链特异支持"),("unstranded_only","仅非链特异支持")):
        report.extend([title+"的基因为 "+join(gene_name(r) for r in genuine if r["genuine_support"]==support)+"。",""])
    grid("候选增减",["类别","a4 A","a4 B","相对 a3 B 新增","相对 a3 两组均新增且进入 B","B 移出"],
         ([k,len(v["a4_A"]),len(v["a4_B"]),join(v["new_B"]),join(v["new_B_vs_either"]),join(v["lost_B"])]
          for k,v in summary["candidates"].items()))
    grid("候选逐例追踪",["基因","补投影","a3 A","a3 B","a4 A","a4 B","B 审查","草案新增 TE bp"],
         ([gene_name(r),"是" if r["reprojected"] else "否",*[r[a+"_outcome"] for a in ARMS],
           r["a4_B_draft_review"],r["draft_added_te_bp"]] for r in candidates))
    report.extend(["候选按相同事件 ID 和类别比较。详情见 [全部事件](events.tsv)、[重点事件](key_cases.tsv)、"
                   "[补投影](reprojection.tsv)、[RNA 分样本记录](case_samples.tsv) 和 [草案复核](draft_samples.tsv)。",""])
    (data.out/"REPORT.md").write_text("\n".join(report),encoding="utf-8")


def compare(data):
    history = data.index("report/events.tsv",True)
    scope = {e for e,r in history.items() if r["local_repeat_state"]!="none"}
    require(len(history)==3439 and len(scope)==3224, "unexpected baseline event universe")
    calls = {a:data.index(a[-1]+"/result/audit.tsv",a.startswith("a3")) for a in ARMS}
    for arm,audit in calls.items():
        require(set(audit)==(set(history) if arm.startswith("a3") else scope), "event roster mismatch "+arm)
        for e,r in audit.items():
            require(r["label"] in LABELS and (r["label"]==AB)==(r["reason_code"] not in ("",".")),
                    "invalid decision "+arm+" "+e)
            for k in ("transcript_ids","cds_bp","cds_te_fraction","parent_event_id"):
                require(r[k]==calls["a3_A"][e][k], "changed "+k+" "+arm+" "+e)
    summary = dict(ownership=check_ownership(data,history,scope,calls),drafts=verify_gff(data,calls))
    reproj,summary["reprojection"] = projection(data,history,calls,scope)
    labels,reasons = distributions(data,calls,scope,summary)
    lookup = {tuple(parse(history[e]["gene_ids"])):e for e in scope}
    key_ids = [lookup[tuple("Chr1.g"+str(n) for n in gids)] for gids in FOUR+SIX]
    focus = set(key_ids) | {e for e in scope if any(calls[a][e]["label"] in (*ARTIFACTS,TRUE) for a in ARMS)}
    by_id = evidence(data,calls,scope,focus,summary)
    cases,genuine,candidates = cohorts(data,calls,history,scope,reproj,by_id,summary,key_ids)
    markdown(data,summary,labels,reasons,cases,genuine,candidates)
    dump(data.out/"summary.json",summary)
    require(summary["reprojection"]["complete"]==len(reproj), "incomplete independent query roster")
    print("Verified",len(scope),"events and",summary["ownership"]["total_genes"],"genes",flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args = parser.parse_args(argv)
    data = Data(args.prior.resolve(strict=True),args.out.resolve())
    data.out.mkdir(parents=True,exist_ok=False)
    params = dict(prior=data.prior,cwd=Path.cwd(),host=socket.gethostname(),job_id=os.environ.get("LSB_JOBID"),
                  script_sha256=sha(Path(__file__)),argv=sys.argv,python=sys.version,started=time.time(),
                  required_query_count=27307,genome_sha256=RG,reference_pins=PINS,status="failed")
    try:
        shutil.copyfile(__file__,data.out/"a4_compare.py")
        compare(data)
        params["status"] = "complete"
    except Exception as exc:
        params["error"] = str(exc)
        raise
    finally:
        table(data.out/"INPUT_MANIFEST.tsv",data.files.values(),["version","path","bytes","mtime_ns","sha256"])
        dump(data.out/"PARAMETERS.json",dict(params,finished=time.time()))
        sums = [sha(p)+"  "+p.name+"\n" for p in sorted(data.out.iterdir()) if p.is_file()]
        (data.out/"SHA256SUMS.txt").write_text("".join(sums),encoding="utf-8")


if __name__ == "__main__":
    main()
