"""Independent, descriptive review of a real chromosome pilot. No truth labels.

Read tabular evidence, not the classifier or its serialized decision objects.
Each audit event contributes exactly once. For events with isoforms, show both
the transcript-level checks and the representative anchor combination.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import hashlib
from itertools import combinations, groupby
import json
import math
import os
from pathlib import Path
import re
import shutil
import socket
import sys
import tomllib

csv.field_size_limit(128 * 1024**2)
SWALLOW, SPLIT, TRUNC, PURE, TRUE, CLEAN, ABSTAIN = LABELS = (
    "TE_SWALLOWED_EXON", "TE_SPLIT_GENE", "MASKING_TRUNCATED_GENE",
    "PURE_TE_MISANNOTATED_AS_GENE", "GENUINE_TE_EXONIZATION",
    "CLEAN_INTACT_BOUNDARY", "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE")
PURGES = {SWALLOW, PURE}
# Deliberately inspect domain tokens rather than family names. E.g. neither
# "Ty3-CHD" nor "Helitron-HEL1" by itself establishes a catalytic TE domain.
CORE_DOMAIN = re.compile(
    r"(?<![a-z0-9])(?:GAG|POL|RT|RVT(?:_[12])?|INT|integrase|RH|rnase[-_ ]?H|AP|PROT|"
    r"transposase|transp|tpase|tnp|DDE|MuDR|reverse[-_ ]?transcriptase|rve)(?![a-z0-9])", re.I)
INPUTS = {}


def sha(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def record(path):
    p = Path(path)
    if str(p) not in INPUTS:
        INPUTS[str(p)] = dict(path=str(p), bytes=p.stat().st_size, sha256=sha(p))
    return p


def load(path):
    return json.loads(record(path).read_text(encoding="utf-8"))


def tsv(path):
    with record(path).open(encoding="utf-8", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def value(x):
    if x is None:
        return "."
    if isinstance(x, (list, dict, bool)):
        return json.dumps(x, separators=(",", ":"), ensure_ascii=False)
    return str(x)


def write(out, name, rows, cols=None):
    rows = list(rows)
    cols = cols or list(dict.fromkeys(k for row in rows for k in row)) or ["event_id"]
    with (out/name).open("x", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows([value(r.get(k)) for k in cols] for r in rows)


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, default=str)+"\n", encoding="utf-8")


def arr(r, k):
    return json.loads(r[k]) if r.get(k) not in (None, ".", "") else []


def true(x):
    return str(x).lower() in {"true", "1", "yes"}


def pct(n, d):
    return f"{100*n/d:.2f}%" if d else "NA"


def merge(xs):
    result = []
    for a, b in sorted(xs):
        if b <= a:
            continue
        if not result or result[-1][1] < a:
            result.append([a, b])
        else:
            result[-1][1] = max(result[-1][1], b)
    return result


def size(xs):
    return sum(b-a for a, b in merge(xs))


def shared(a, b):
    return size((max(x,u), min(y,v)) for x,y in a for u,v in b if y > u and v > x)


def ratio(a, b):
    return a / b if b else 0.0


def equivalent(a, b):
    return len(a) == len(b) and all(math.isclose(x,y,abs_tol=1e-10) for x,y in zip(a,b))


def label_row(records, key, column):
    rows = [r for r in records if r[column] == key]
    return {column:key, "events":len(rows), "single":sum(r["n_genes"] == 1 for r in rows),
            "multi":sum(r["n_genes"] > 1 for r in rows),
            "genes":len({g for r in rows for g in r["gene_ids"]}),
            "protected":sum(r["protected"] for r in rows),
            "drafts":sum(r["draft"] for r in rows),
            "fraction":ratio(len(rows),len(records))}


def read_drafts(path):
    docs, children = {}, defaultdict(list)
    with record(path).open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            a = line.rstrip().split("\t")
            at = dict(v.split("=",1) for v in a[8].split(";") if "=" in v)
            if a[2] == "gene":
                eid = at.get("event_id", ".")
                if eid in docs:
                    docs[eid]["duplicate"] = True
                else:
                    docs[eid] = dict(seqid=a[0], strand=a[6], id=at.get("ID"), status=at.get("status"))
            elif a[2] == "CDS":
                children[at.get("Parent")].append([int(a[3])-1, int(a[4])])
    for d in docs.values():
        d["cds"] = sorted(children[str(d["id"])+".t"])
    return docs


def data_tables():
    models = defaultdict(dict)
    for r in tsv("scan/models.tsv"):
        models[r["event_id"]][r["transcript_id"]] = dict(gid=r["gene_id"], cds=arr(r,"cds"),
                                                          repeats=[], domains=[], complete=False, aa=None)
    for r in tsv("scan/te_overlaps.tsv"):
        if true(r["confirmed_te"]):
            models[r["event_id"]][r["transcript_id"]]["repeats"].append((int(r["start0"]),int(r["end0"])))
    for r in tsv("evidence/orf_checks.tsv"):
        models[r["event_id"]][r["transcript_id"]].update(aa=int(r["aa"]), complete=true(r["complete"]))
    for r in tsv("evidence/domains.tsv"):
        models[r["event_id"]][r["transcript_id"]]["domains"].append(r)
    representatives = {}
    decisions = defaultdict(list)
    for r in tsv("result/transcript_decisions.tsv"):
        eid = r["event_id"]
        if true(r["representative_context"]):
            representatives[eid] = arr(r, "member_transcripts")
        decisions[eid].append((true(r["protected"]), r["label"]))
    return models, representatives, decisions


def projections():
    """Stream shards and keep only one event's raw placements in memory."""
    folder = Path("project")
    if (folder/"shards.json").is_file():
        shards = load(folder/"shards.json")["shards"]
        if any(Path(s).name != s or s in ("", ".", "..") for s in shards):
            raise ValueError("Invalid shard names")
        dirs = [folder/s for s in shards]
    else:
        dirs = [folder]
    for part in dirs:
        n = int(load(part/"PARAMETERS.json")["query_count"])
        windows = {r["event_id"]:r for r in tsv(part/"windows.tsv")}
        for eid, group in groupby(tsv(part/"hits.tsv"), lambda r:r["event_id"]):
            window = windows.pop(eid, None)
            if not window:
                raise ValueError(f"Repeated or unknown raw event {eid} in {part}")
            yield eid, window, group, n
        for eid, window in windows.items():
            yield eid, window, (), n


def trusted_domains(m, c):
    """Use localized accepted domain calls, independently rechecking bounds/E and union."""
    accepted = []
    for d in m["domains"]:
        if d["status"] != "accepted":
            continue
        a, b = int(d["start_aa"])-1, int(d["end_aa"])
        if (0 <= float(d["i_evalue"]) <= c["domain_i_evalue_max"] and
                m["aa"] and 0 <= a < b <= m["aa"]):
            accepted.append((a,b,d["domain"]))
    aa = size((a,b) for a,b,_ in accepted)
    classic = size((a,b) for a,b,name in accepted if CORE_DOMAIN.search(name))
    return aa, classic, sorted({token for _,_,token in accepted})


def recheck_hits(raw, models, strand, cfg):
    h = cfg["homology"]
    focal, neighbors, total = [], Counter(), Counter()
    for r in raw:
        kind = r.get("window_kind","window")
        total[kind] += 1
        if strand != r["strand"]:
            continue
        cds, q = arr(r, "cds"), size(arr(r,"query"))
        L, identity = int(r["L"]), float(r["identity"])
        anchored = q >= h["min_anchor_aa"] and identity >= h["min_aa_identity"]
        overlaps = {tid:shared(cds, m["cds"]) for tid,m in models.items()}
        if not any(overlaps.values()):
            neighbors[kind] += int(anchored)
            continue
        segments = arr(r,"segments")
        focal.append(dict(hit=r["hit_id"], ref=r["ref"], L=L, identity=identity, overlap=overlaps,
                          kind=kind, cds=cds, seg=segments, score=int(r["score"]),
                          aa={t:size(x) for t,x in segments.items()}, qualified=(
                              anchored and q >= h["min_host_hit_query_fraction"]*L),
                          intact=true(r["complete"]) and not int(r["ptc"]) and not int(r["fs"]) and
                          all(x in cfg["transcript"]["canonical"] for x in arr(r,"motifs"))))
    return focal, neighbors, total


def pairs(member_ids, model, hits, cfg):
    """Search independent hits on the same protein, including alternatives to the chosen bridge."""
    h, s = cfg["homology"], cfg["split"]
    per_ref = defaultdict(lambda:defaultdict(list))
    for hit in hits:
        if not hit["qualified"]:
            continue
        for tid in member_ids:
            if hit["aa"].get(tid,0) >= h["min_anchor_aa"]:
                per_ref[hit["ref"]][tid].append(hit)
    best = None
    n_overlap = 0
    for ref, by_tid in per_ref.items():
        for a,b in combinations(member_ids,2):
            for x in by_tid.get(a,[]):
                for y in by_tid.get(b,[]):
                    if x["hit"] == y["hit"]:
                        continue
                    u, v = x["aa"][a], y["aa"][b]
                    overlap = shared(x["seg"][a],y["seg"][b])/min(u,v)
                    n_overlap += int(overlap > s["max_shorter_segment_overlap"])
                    fraction = min(u/x["L"], v/y["L"])
                    same = min(x["overlap"][a]/size(model[a]["cds"]), y["overlap"][b]/size(model[b]["cds"]))
                    models_ok = model[a]["complete"] and model[b]["complete"]
                    hits_ok = x["intact"] and y["intact"]
                    good = (models_ok and hits_ok and fraction >= h["strong_query_fraction"] and
                            same >= h["strong_model_fraction"] and overlap >= s["min_tandem_overlap"])
                    rank = (good, models_ok, min(fraction,overlap,same), fraction, overlap, hits_ok,
                            x["score"]+y["score"], ref)
                    if not best or rank > best[0]:
                        best = (rank, dict(pair_ref=ref,pair_transcripts=[a,b],
                                          pair_hits=[x["hit"],y["hit"]], pair_overlap=overlap,
                                          pair_min_query=fraction,pair_min_model=same,
                                          pair_models_complete=models_ok,pair_projections_complete=hits_ok,
                                          pair_strong=good))
    return dict(pair_competitors=n_overlap, **(best[1] if best else {}))


def bridge(members, hits, selected, cfg):
    h, s = cfg["homology"], cfg["split"]
    options = [x for x in hits if x["qualified"] and all(
        x["aa"].get(t,0) >= h["min_anchor_aa"] for t in members)]
    x = next((hit for hit in options if hit["hit"] in selected), None)
    if not x:
        return dict(bridge_candidates=len(options),bridge_selected=False,geometry_ok=False)
    seg = [merge(x["seg"][t]) for t in members]
    covered = [size(z) for z in seg]
    L = x["L"]
    ordered = all(a[0][0] < b[0][0] and a[-1][1] < b[-1][1] for a,b in zip(seg,seg[1:]))
    overlap = max(shared(a,b)/min(size(a),size(b)) for a,b in combinations(seg,2))
    gap = max(max(0,b[0][0]-a[-1][1]) for a,b in zip(seg,seg[1:]))/L
    union_aa = size(elem for group in seg for elem in group)
    gain = (union_aa-max(covered))/L
    end = max(seg[0][0][0], L-seg[-1][-1][1])/L
    passed = (x["intact"] and ordered and min(covered)/L >= s["min_segment_query_fraction"] and
              overlap <= s["max_shorter_segment_overlap"] and union_aa/L >= s["min_union_query_fraction"]
              and gain >= s["min_gain_fraction"] and gap <= s["max_intersegment_query_gap"]
              and end <= s["max_uncovered_end_fraction"])
    return dict(bridge_candidates=len(options),bridge_selected=True,bridge_ref=x["ref"],
                bridge_id=x["hit"],bridge_aa=covered, bridge_ordered=ordered,bridge_overlap=overlap,
                bridge_gain=gain,bridge_end=end,bridge_gap=gap,bridge_union=union_aa/L,geometry_ok=passed)


def raw_domains(models, cfg):
    """Rebuild target-domain calls from HMMER, not from triage scores."""
    cutoff = cfg["overlap"]["domain_i_evalue_max"]
    recognized = {r["name"] for r in tsv("domains/profile_coverage.tsv") if true(r["recognized"])}
    search = Counter()
    for r in tsv("domains/translations.tsv"):
        m = models[r["event_id"]][r["transcript_id"]]
        m["searched"] = r["status"] in ("SEARCHED","SHARED_TARGET")
        search[r["status"]] += 1
    calls = defaultdict(set)
    for db in ("tir","viridiplantae"):
        with record(f"domains/{db}.domtblout").open(encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                d = line.split()
                a,b = int(d[17])-1,int(d[18])
                if d[3] in recognized and 0 <= a < b <= int(d[2]) and 0 <= float(d[12]) <= cutoff:
                    calls[d[0]].add((a,b,d[3]))
    for event in models.values():
        for tid,m in event.items():
            m["raw"] = sorted(calls[tid]) if m.get("searched") else []
    return search


def domain_gate(aa, length, c):
    return bool(aa >= c["min_domain_aa"] or (length and aa >= c["min_domain_fraction"] * length))


def review_one(r, window, raw, qn, model, rep, dec, draft, cfg):
    eid, label, strand = r["event_id"],r["label"],r["strand"]
    genes, tids = arr(r,"gene_ids"),arr(r,"transcript_ids")
    h, c = cfg["homology"], cfg["overlap"]
    focal, neighbor, totals = recheck_hits(raw,model,strand,cfg)
    hits = [x for x in focal if x["kind"]=="window"]
    core = window.get("core_result","not_run")
    enough = window["status"] == "complete" and int(window["queries_seen"]) == qn
    recheck = (core=="clear" and int(window["core_queries"]) == qn and window["core_status"]=="complete"
               and not neighbor["core"])
    absent = (enough and not focal and (not neighbor["window"] or recheck)
              and core in ("not_run", "clear") and not true(window.get("off_locus")))
    risk, caution = [], []
    if totals["window"] != int(window["total_hits"]) or totals["core"] != int(window.get("core_hits","0").replace(".","0")):
        risk.append("window_count_mismatch")
    if len(hits) != int(window["aligned_hits"]):
        risk.append("hit_intersection_mismatch")
    if len(rep) != len(genes) or any(t not in model for t in rep):
        risk.append("representative_mismatch")
        rep = [next(t for t in tids if model[t]["gid"]==g) for g in genes]
    detail = []
    for tid in tids:
        m = model[tid]
        length = size(m["cds"])
        bp = shared(m["cds"],m["repeats"])
        aa = size((a,b) for a,b,_ in m["raw"])
        classic = size((a,b) for a,b,k in m["raw"] if CORE_DOMAIN.search(k) and not
                       re.search(r"[-_:](?:CHD|HEL[12])$",k,re.I))
        tokens = sorted({k for _,_,k in m["raw"]})
        aa_evidence, _, names = trusted_domains(m,c)
        if aa != aa_evidence or tokens != names:
            risk.append("hmm_evidence_mismatch")
        strong = [x for x in hits if x["qualified"] and
                  x["aa"].get(tid,0) >= max(h["min_anchor_aa"], x["L"]*h["strong_query_fraction"])
                  and x["overlap"][tid] >= length*h["strong_model_fraction"]]
        detail.append(dict(event_id=eid,gene_id=m["gid"],transcript_id=tid,cds_bp=length,te_bp=bp,
                           te_fraction=ratio(bp,length),aa=m["aa"],orf_complete=m["complete"],
                           searched=m.get("searched",False),domain_aa=aa,domain_fraction=ratio(aa,m["aa"]),
                           classical_aa=classic,domains=tokens,strong_host_hits=len(strong),
                           high_te=bp>=length*c["pure_cds_fraction"],domain_gate=domain_gate(aa,m["aa"],c),
                           classical_gate=domain_gate(classic,m["aa"],c),no_host=absent))
    for key, source in (("cds_te_fraction","te_fraction"),("domain_aa","domain_aa"),("domain_fraction","domain_fraction")):
        if not equivalent(arr(r,key),[m[source] for m in detail]):
            risk.append("mismatch_"+key)
    high = all(m["high_te"] for m in detail)
    domain = all(m["domain_gate"] for m in detail)
    protected = true(r["protected"])
    dom_guard = any((m["high_te"] or m["domain_aa"]) and m["strong_host_hits"] for m in detail)
    strong_expr = r["transcript_state"] in ("weak_positive","supported","conflict")
    if (dom_guard or strong_expr or any(p for p,_ in dec)) and not protected:
        risk.append("missing_protection")
    if (r["reason_code"] == "te_domestication_conflict" or label == TRUE) and not protected:
        risk.append("unprotected_biology")
    if protected and (label in PURGES or draft):
        risk.append("protected_call_with_purge_or_draft")
    if (label == ABSTAIN) != (r["reason_code"] not in (".","")):
        risk.append("invalid_abstention_reason")
    if bool(draft) != (r["fix_id"] not in (".","")):
        risk.append("draft_missing_or_unlinked")
    if draft:
        valid_draft = (label in cfg["fixes"]["labels"] and not draft.get("duplicate") and
                       (draft["id"],draft["seqid"],draft["strand"],draft["status"]) ==
                       (r["fix_id"],r["seqid"],strand,"review_only") and
                       any(x["intact"] and x["cds"]==draft["cds"] and x["hit"] in arr(r,"projection_ids")
                           for x in hits))
        if not valid_draft:
            risk.append("draft_links_or_projection")
    if label == PURE:
        if not (high and domain and absent):
            risk.append("pure_three_gate_failure")
        if any(m["classical_aa"]==0 for m in detail):
            caution.append("auxiliary_or_atypical_only")
        if not all(m["classical_gate"] for m in detail):
            caution.append("depends_on_atypical_domain")
        if core=="clear":
            caution.append("off_locus_neighbor_rechecked")
        if any(m["domain_fraction"] < c["min_domain_fraction"] for m in detail):
            caution.append("absolute_aa_route_only")
    if label == SWALLOW and r["transcript_state"] != "observable_zero":
        caution.append("structural_without_observable_zero")
    if label in PURGES and r["transcript_state"] in ("not_provided","unobservable","low_expression"):
        caution.append("no_decisive_transcript_evidence")
    if label in PURGES and int(r["uncertain_repeat_bp"])>0:
        caution.append("uncertain_repeats_nearby")
    multi = len(genes)>1
    split = bridge(rep,hits,arr(r,"projection_ids"),cfg) if multi else {}
    pair = pairs(rep,model,hits,cfg) if multi else {}
    if label == SPLIT:
        if (not split.get("geometry_ok") or pair.get("pair_competitors") or not enough or
                any(m["te_bp"] or m["domain_aa"] for m in detail)):
            risk.append("split_bridge_or_paralog_check")
    if r["mechanism_tag"] == "tandem_intact" and not pair.get("pair_strong"):
        caution.append("tandem_pair_not_independently_confirmed")
    if pair.get("pair_strong") and label == ABSTAIN:
        caution.append("strong_tandem_abstention")
    result = dict(event_id=eid,seqid=r["seqid"],start1=int(r["start0"])+1,end1=int(r["end0"]),strand=strand,
                  gene_ids=genes,n_genes=len(genes),transcript_ids=tids,representatives=rep,
                  label=label,mechanism=r["mechanism_tag"],reason=r["reason_code"],
                  protected=protected,draft=bool(draft),projection_status=r["projection_status"],
                  core_result=core,queries_seen=int(window["queries_seen"]),overlapping_hits=len(hits),
                  off_target_hits=neighbor["window"],core_overlapping_hits=len(focal)-len(hits),
                  strong_host_hits=sum(m["strong_host_hits"] for m in detail),
                  host_refs=arr(r,"host_ref_ids"),identity=arr(r,"aa_identity"),
                  member_query=arr(r,"member_query_coverage"),model_coverage=arr(r,"model_cds_coverage"),
                  union_query=r["union_query_coverage"],gain=r["coverage_gain"],recovered_aa=r["recovered_aa"],
                  cds_bp=[m["cds_bp"] for m in detail],te_bp=[m["te_bp"] for m in detail],
                  te_fraction=[m["te_fraction"] for m in detail],
                  domain_ids=sorted({x for m in detail for x in m["domains"]}),
                  domain_aa=[m["domain_aa"] for m in detail],domain_fraction=[m["domain_fraction"] for m in detail],
                  classical_aa=[m["classical_aa"] for m in detail],transcript_state=r["transcript_state"],
                  model_orfs=[m["orf_complete"] for m in detail],intervening_te_bp=arr(r,"intervening_te_bp"),
                  n_gap_bp=int(r["n_gap_bp"]),gate_high_te=high,gate_domain=domain,gate_absent=absent,
                  three_gates=high and domain and absent,protection_expected=bool(dom_guard or strong_expr),
                  risks=sorted(set(risk)),review_flags=caution,**split,**pair)
    return result,detail


def select_examples(rows):
    answer = []
    for label in LABELS:
        group = [r for r in rows if r["label"] == label]
        # Select across mechanisms, reasons and risk profiles before taking
        # additional examples in coordinate order. Never filter inconvenient cases.
        distinct, remainder, seen = [], [], set()
        for r in group:
            k = (r["reason"],r["mechanism"],r["protected"],tuple(r["review_flags"]))
            (remainder if k in seen else distinct).append(r)
            seen.add(k)
        answer.extend((distinct+remainder)[:3])
    return answer


def pair_review(rows):
    """Prioritize abstentions with two complete models and independent shared hits."""
    candidates = [r for r in rows if r["label"]==ABSTAIN and r["n_genes"]==2]
    def rank(r):
        return (r.get("pair_strong", False), r.get("pair_models_complete",False),
                all(r["model_orfs"]), "pair_ref" in r,
                min(r.get("pair_overlap",0), r.get("pair_min_model",0), r.get("pair_min_query",0)),
                r.get("pair_overlap",0), r["strong_host_hits"])
    return sorted(candidates, key=rank, reverse=True)[:3]


def show_pct(xs):
    return "/".join(f"{100*x:.1f}%" for x in xs) or "NA"


def describe(r):
    if r["label"] == PURE:
        return "无同链 CDS 命中核验" + ("通过" if r["gate_absent"] else "待查")
    if r["label"] == SPLIT:
        return f"合并增益 {float(r['gain']):.3f}，短段重叠 {r.get('bridge_overlap','NA')}"
    if r["label"] == TRUNC:
        return f"{r['mechanism']}，新增 {r['recovered_aa']} aa，增益 {float(r['gain']):.3f}"
    if r["label"] == ABSTAIN:
        return r["reason"]
    return (r["mechanism"] if r["mechanism"] != "." else r["label"]) + "，" + r["transcript_state"]


def markdown(out, summary, labels, reasons, examples, disputed):
    s = summary
    seq = Path("SEQID").read_text().strip()
    lines = [f"# NAU-RG {seq} 边界审计复核", "",
             f"共 {s['events']} 个审计事件，覆盖 {s['covered_genes']} 个不重复基因。"
             f"其中单基因事件 {s['single']} 个，多基因事件 {s['multi']} 个。"
             f"弃权 {s['abstentions']} 个，占 {pct(s['abstentions'],s['events'])}。", "",
             f"扫描表可追溯的基因分母为 {s['covered_or_excluded_genes']}，含进入审计或列在排除表的基因。"
             f"拒收表另有 {s['rejection_rows']} 条记录，可能包括同一基因的不同转录本，不直接加入分母。", "",
             "本次为真实材料的描述性核验。没有独立真值，无法据此估计误杀率或准确率。"
             "同源、结构域和重复重叠仅是候选证据。所有结构草案均需人工复核。","",
             "| 分类 | 事件 | 单基因 | 多基因 | 涉及基因 | 保护 | 草案 |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for r in labels:
        lines.append("| "+" | ".join(str(r[k]) for k in
                ("label","events","single","multi","genes","protected","drafts"))+" |")
    lines += ["", "## 证据与风险", "",
              f"- 保护事件 {s['protected']} 个，草案 {s['drafts']} 项。保护事件中出现吞并或纯 TE 判定的有 "
              f"{s['protected_purges']} 个，涉及草案的有 {s['protected_drafts']} 个。"
              f"共有 {s['risk_events']} 个事件需核对规则或数据一致性。",
              f"- 纯 TE 候选共有 {s['labels'][PURE]} 个，其中 {s['pure_reconfirmed']} 个同时通过 CDS 重叠、域并集与同源检索三项复算。"
              f"其中仅见辅助或非典型域标记的有 {s['pure_atypical_only']} 个。"
              "另列去掉非典型域后不再达标的候选，辅助域包括 CHD、HEL1、HEL2。域敏感性分析不改动原标签。",
              f"- 裂分候选共有 {s['labels'][SPLIT]} 个，其中 {s['split_geometry_pass']} 个通过单条投影与 N→C 区间复算。"
              f"检测到独立投影重叠竞争的裂分候选有 {s['split_with_competitors']} 个。"
              f"串联完整标签共 {s['tandem_calls']} 个。"
              f"两成员均有完整模型及同一参考的强重叠独立投影、但仍弃权的双基因事件有 {s['strong_tandem_abstentions']} 个。",
              "- 归档后请查看 direct/draft_review.tsv。HOLD_TE_OVERLAP 表示草案新增了明确 TE 编码碱基，应暂缓采用。",
              "- 复核以原始扫描坐标、已接受的 HMM 名单与 HMMER 对齐区间、分片窗口和投影氨基酸区间为准。"
              "对同一查询只计算区间并集，分段顺序按转录方向。未重跑比对或证明直系同源关系。",
              "", "## 弃权原因", "", "| 原因 | 事件 | 占弃权 | 单基因 | 多基因 |", "|---|---:|---:|---:|---:|"]
    for r in reasons:
        lines.append(f"| {r['reason']} | {r['events']} | {pct(r['events'],s['abstentions'])} | "
                     f"{r['single']} | {r['multi']} |")
    lines += ["","## 实例","",
              "每类最多列 3 个事件，优先展示不同机制、弃权原因或保护情况。基因组区间为 1 基闭区间，斜线依次分隔成员或转录本。","",
              "| 标签 | 基因与位置 | 宿主参考及成员覆盖 | CDS 内 TE | 域并集 aa | 判据 |",
              "|---|---|---|---|---|---|"]
    for r in examples:
        ref = ",".join(r["host_refs"]) or "无入选投影"
        lines.append(f"| {r['label']} | {','.join(r['gene_ids'])} {r['seqid']} {r['start1']}–{r['end1']}"
                     f" ({r['strand']}) | {ref} {show_pct(r['member_query'])} | {show_pct(r['te_fraction'])} | "
                     f"{'/'.join(map(str,r['domain_aa']))} | {describe(r)} |")
    lines += ["","## 相邻同链基因的人工核对","",
              "优先列出完整模型且共享宿主投影的弃权事件。若不足三例，则补充其他双基因弃权事件。"
              "需进一步核对共线性、独立转录本和近缘旁系，不能仅凭相邻关系确认串联或裂分。",""]
    if not disputed:
        lines.append("未观察到符合筛选条件的事件。")
    for r in disputed:
        pair = (f"参考 {r['pair_ref']}，两段较短者重叠 {r['pair_overlap']:.3f}，"
                f"较低查询覆盖 {r['pair_min_query']:.3f}" if "pair_ref" in r else "未找到可比较的同参考独立投影对")
        lines.append(f"- {','.join(r['gene_ids'])}，{r['seqid']} {r['start1']}–{r['end1']}，"
                     f"完整 ORF {sum(r['model_orfs'])}/{len(r['model_orfs'])}。{pair}。弃权原因 {r['reason']}。")
    lines += ["", "## 表格索引", "",
              "events.tsv 和 models.tsv 支持逐事件和逐转录本复算。pure_te.tsv、split.tsv 和 tandem.tsv "
              "分别列出全部纯 TE、裂分和完整串联判定。tandem_candidates.tsv 包含有同参考独立投影对的其他事件。"
              "controversial_purges.tsv 收录有复核标记或规则不一致的吞并和纯 TE 判定。"
              "review_flags 表示需要专家复核的条件，risks 记录原表或门控不一致。"]
    (out/"REPORT.md").write_text("\n".join(lines)+"\n",encoding="utf-8")


def review(out):
    cfg_file = record("config/defaults.toml")
    cfg = tomllib.loads(cfg_file.read_text(encoding="utf-8"))
    scan = {r["event_id"]:r for r in tsv("scan/events.tsv")}
    dropped = list(tsv("scan/excluded.tsv"))
    rejected = list(tsv("scan/rejected_models.tsv"))
    models, reps, decisions = data_tables()
    translation = raw_domains(models,cfg)
    audits = {}
    duplicates = Counter()
    for r in tsv("result/audit.tsv"):
        eid = r["event_id"]
        duplicates[eid] += 1
        audits[eid] = r
    drafts = read_drafts("result/proposed_fixes.gff3")
    seen, events, transcripts = set(), [], []
    for eid, window, raw, n in projections():
        if eid in seen:
            raise ValueError(f"Duplicate projection event {eid}")
        seen.add(eid)
        if eid not in audits:
            continue
        row, detail = review_one(audits[eid],window,raw,n,models[eid],reps.get(eid,[]),
                                 decisions[eid],drafts.get(eid),cfg)
        if eid not in scan or arr(scan[eid],"gene_ids") != row["gene_ids"]:
            row["risks"].append("scan_membership")
        if audits[eid]["config_sha256"] != INPUTS[str(cfg_file)]["sha256"]:
            row["risks"].append("different_threshold_file")
        events.append(row)
        transcripts.extend(detail)
    events.sort(key=lambda x:(x["seqid"],x["start1"],x["end1"],x["event_id"]))
    labels = [label_row(events,k,"label") for k in LABELS]
    by_label = {k:[r for r in events if r["label"]==k] for k in LABELS}
    unknown = by_label[ABSTAIN]
    reasons = [label_row(unknown,k,"reason") for k,_ in Counter(r["reason"] for r in unknown).most_common()]
    copies = Counter(g for e in events for g in e["gene_ids"])
    denominator = set(copies) | {x["gene_id"] for x in dropped}
    examples, disputed = select_examples(events), pair_review(events)
    tandem = [r for r in events if r["mechanism"]=="tandem_intact"]
    risks = [r for r in events if r["risks"]]
    suspect = [r for r in events if r["label"] in PURGES and (r["risks"] or r["review_flags"])]
    summary = dict(events=len(events),scan_events=len(scan),projection_events=len(seen),
                   audit_rows=sum(duplicates.values()),audit_unique=len(audits),
                   duplicate_audit_ids=[k for k,v in duplicates.items() if v>1],
                   missing_from_audit=sorted(scan.keys()-audits.keys()),
                   missing_from_projection=sorted(audits.keys()-seen),
                   extra_predictions=sorted(audits.keys()-scan.keys()),
                   labels={r["label"]:r["events"] for r in labels},
                   single=sum(r["n_genes"] == 1 for r in events),multi=sum(r["n_genes"]>1 for r in events),
                   cluster_sizes=Counter(r["n_genes"] for r in events),
                   covered_genes=len(copies),covered_or_excluded_genes=len(denominator),
                   gene_coverage=ratio(len(copies),len(denominator)),
                   repeated_gene_ids=sorted(k for k,v in copies.items() if v>1),
                   excluded=Counter(r["reason"] for r in dropped),rejection_rows=len(rejected),
                   rejected=Counter(r["reason_code"] for r in rejected),
                   translations=translation,transcript_count=len(transcripts),
                   protected=sum(r["protected"] for r in events),drafts=len(drafts),
                   unlinked_drafts=sorted(drafts.keys()-audits.keys()),
                   protected_purges=sum(r["protected"] and r["label"] in PURGES for r in events),
                   protected_drafts=sum(r["protected"] and r["draft"] for r in events),
                   abstentions=len(unknown),abstention_rate=ratio(len(unknown),len(events)),
                   reasons={r["reason"]:r["events"] for r in reasons},
                   mechanisms=Counter(r["mechanism"] for r in events if r["mechanism"]!="."),
                   transcript_states=Counter(r["transcript_state"] for r in events),
                   projection_states=Counter(r["projection_status"] for r in events),
                   core_results=Counter(r["core_result"] for r in events),
                   pure_reconfirmed=sum(r["three_gates"] for r in by_label[PURE]),
                   pure_atypical_only=sum("auxiliary_or_atypical_only" in r["review_flags"] for r in by_label[PURE]),
                   pure_depends_atypical=sum("depends_on_atypical_domain" in r["review_flags"] for r in by_label[PURE]),
                   split_geometry_pass=sum(bool(r.get("geometry_ok")) for r in by_label[SPLIT]),
                   split_with_competitors=sum(bool(r.get("pair_competitors")) for r in by_label[SPLIT]),
                   tandem_calls=len(tandem),
                   strong_tandem_abstentions=sum(bool(r.get("pair_strong")) and r["n_genes"]==2 for r in unknown),
                   risk_events=len(risks),risks=Counter(x for r in risks for x in r["risks"]),
                   controversial_purges=len(suspect),review_flags=Counter(x for r in events for x in r["review_flags"]))
    cols = list(dict.fromkeys(k for row in events for k in row)) or ["event_id"]
    for name, rows in (("events",events),("pure_te",by_label[PURE]),("split",by_label[SPLIT]),
                       ("pure_atypical",[r for r in by_label[PURE] if "depends_on_atypical_domain" in r["review_flags"]]),
                       ("tandem",tandem),("tandem_candidates",[r for r in events if r.get("pair_ref")]),
                       ("tandem_review",disputed),("controversial_purges",suspect),("examples",examples),
                       ("risk_flags",risks),("drafts",[r for r in events if r["draft"]]),
                       ("protected",[r for r in events if r["protected"]])):
        write(out,name+".tsv",rows,cols)
    write(out,"models.tsv",transcripts)
    write(out,"label_counts.tsv",labels)
    write(out,"abstention_reasons.tsv",reasons,
          ["reason","events","single","multi","genes","protected","drafts","fraction"])
    save(out/"summary.json",summary)
    markdown(out,summary,labels,reasons,examples,disputed)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=False)
    params = dict(argv=sys.argv, host=socket.gethostname(), job=os.getenv("LSB_JOBID"),
                  started=datetime.now().astimezone().isoformat(), script_sha256=sha(Path(__file__)),
                  inputs="Scan, raw projection windows and hits, raw HMMER tables, evidence and final calls",
                  limitation="Descriptive checks without truth. Domain recognition uses frozen profile flags.",
                  auxiliary_review_pattern=CORE_DOMAIN.pattern)
    try:
        shutil.copyfile(__file__,out/"chr_review.py")
        summary = review(out)
        print(json.dumps(summary,ensure_ascii=False),flush=True)
        params["status"] = "FINISHED"
    except Exception as error:
        params.update(status="FAILED", error=repr(error))
        raise
    finally:
        params["ended"] = datetime.now().astimezone().isoformat()
        write(out,"INPUT_MANIFEST.tsv",INPUTS.values(),["path","bytes","sha256"])
        save(out/"PARAMETERS.json",params)
        (out/"run.log").write_text(f"{params['started']} started\n{params['ended']} {params['status']}\n")
        (out/"SHA256SUMS.txt").write_text("".join(
            f"{sha(p)}  {p.name}\n" for p in sorted(out.iterdir()) if p.is_file() and p.name!="SHA256SUMS.txt"))


if __name__ == "__main__":
    main()
