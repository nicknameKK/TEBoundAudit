"""Describe the frozen a2 Chr1 REXdb cohort. Never feed results back to triage."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import shutil
from urllib.parse import unquote

from teboundaudit.common import Stage, checksums, digest, dump, intersect, length, load, readtsv, table, union


PINS = {
    "review/models.tsv": "a3236298c1a54b9d9be5e15ead4d6c1cc0025946c095e1f5953281647aafa7d0",
    "review/events.tsv": "0c24f6b4ae6ad5a3854895dd8d9a256a9ff076094dec795837e32c5f32cd529c",
    "scan/INPUT_MANIFEST.tsv": "6e36502507b866281bd5bba74e0a55d600892cc3a300e31165e71192a5936890",
    "qualification/RG_pairs.tsv": "a947ecbe475552dc883b261048ffe55870995a44dd0ccffb756bab86d9877635",
}
RM = "f076ca652fc0a7378c0029dde5bd85eded130669a8b07d90b6ce0283a557b578"
CATALYTIC = {"RT", "RH", "ARH", "INT", "PROT", "AP", "TPASE", "ENDO", "REP", "DDE", "INTEGRASE"}


def index(records, field):
    data = {}
    for row in records:
        if row[field] in data:
            raise ValueError("duplicate " + row[field])
        data[row[field]] = row
    return data


def regions(st, pilot, tracked, locations):
    """Recompute per-model coding overlap directly from the original RepeatMasker rows."""
    source, = [Path(r["path"]) for r in readtsv(pilot/"scan/INPUT_MANIFEST.tsv") if r["sha256"] == RM]
    st.record(source)
    if st.files[source.resolve()]["sha256"] != RM:
        raise ValueError("RepeatMasker source changed")
    cfg = st.cfg["repeats"]
    explicit = {x.upper() for x in cfg["include_classes"]}
    excluded = {x.upper() for x in cfg["exclude_classes"]}
    masks = defaultdict(lambda: defaultdict(list))
    intervals = [(tid, locations[tid]["cds"]) for tid in sorted(tracked)]
    hits = []
    with source.open() as f:
        for i, line in enumerate(f, 1):
            row = line.split()
            if not row or not row[0].isdigit() or row[4] != "Chr1":
                continue
            a, b = int(row[5])-1, int(row[6])
            name, cls = row[9], row[10]
            group = cls.split("/")[0].upper()
            if group in excluded:
                category = "excluded"
            elif group in explicit and cfg["uncertain_marker"] not in cls:
                category = "confirmed_te"
            elif group == "UNKNOWN":
                category = "unknown"
            else:
                category = "other_uncertain"
            for tid, cds in intervals:
                if a >= cds[-1][1] or b <= cds[0][0]:
                    continue
                overlap = intersect(cds, [[a,b]])
                if not overlap:
                    continue
                masks[tid][category].extend(overlap)
                hits.append(dict(transcript_id=tid, event_id=locations[tid]["event_id"], line_no=i,
                                 repeat_id=name, classification=cls, category=category, start0=a, end0=b,
                                 cds_intervals0=overlap, cds_overlap_bp=length(overlap)))
    # Check against the refined scan's annotation-derived mask, never summing nested hits.
    refined = defaultdict(lambda: defaultdict(list))
    for r in readtsv("refined/te_overlaps.tsv"):
        tid = r["transcript_id"]
        if tid not in tracked:
            continue
        if r["event_id"] != locations[tid]["event_id"]:
            raise ValueError("wrong repeat event " + tid)
        blocks = intersect(locations[tid]["cds"], [[int(r["start0"]),int(r["end0"])]])
        group = ("confirmed_te" if r["confirmed_te"] == "true" else
                 "unknown" if r["classification"].split("/")[0].upper() == "UNKNOWN" else "other_uncertain")
        refined[tid][group].extend(blocks)
    result = {}
    for tid in tracked:
        d = masks[tid]
        for group in ("confirmed_te", "unknown", "other_uncertain"):
            if union(d[group]) != union(refined[tid][group]):
                raise ValueError("repeat overlap mismatch " + tid + " " + group)
        d["uncertain"] = d["unknown"] + d["other_uncertain"]
        d["confirmed_or_unknown"] = d["confirmed_te"] + d["unknown"]
        d["confirmed_or_uncertain"] = d["confirmed_te"] + d["uncertain"]
        result[tid] = {k+"_bp":length(d[k]) for k in ("confirmed_te", "unknown", "other_uncertain",
                       "uncertain", "confirmed_or_unknown", "confirmed_or_uncertain", "excluded")}
    table(st.out/"repeat_hits.tsv", hits)
    return result


def domains(old, cfg):
    hits = defaultdict(list)
    for name in ("domains", "review_auxiliary"):
        for row in readtsv(f"B/evidence/{name}.tsv"):
            tid = row["transcript_id"]
            token = row["domain"].rsplit(":", 1)[-1]
            code = token.rsplit("-",1)[-1].upper()
            hits[tid].append(dict(row, domain_token=token, catalytic_class=code if code in CATALYTIC else None))
    detail = {}
    for tid, prev in old.items():
        accepted = [r for r in hits[tid] if r["status"] == "accepted"]
        for r in accepted:
            if (not 0 <= float(r["i_evalue"]) <= cfg["domain_i_evalue_max"] or
                    not 1 <= int(r["start_aa"]) <= int(r["end_aa"]) <= int(prev["aa"])):
                raise ValueError("bad domain bounds or i-E " + tid)
        blocks = [[int(r["start_aa"])-1,int(r["end_aa"])] for r in accepted]
        aa = length(blocks)
        detail[tid] = dict(domain_aa=aa, domain_fraction=aa/int(prev["aa"]) if int(prev["aa"]) else None,
                           domain_gate=aa >= cfg["min_domain_aa"] or (bool(aa) and aa >= cfg["min_domain_fraction"]*int(prev["aa"])),
                           accepted_types=sorted({r["domain_token"] for r in accepted}),
                           catalytic_types=sorted({r["catalytic_class"] for r in accepted if r["catalytic_class"]}),
                           auxiliary_types=sorted({r["domain_token"] for r in hits[tid] if r["status"] == "auxiliary"}))
    return detail, hits


def describe(st, pilot):
    for rel, expected in PINS.items():
        path = pilot/rel
        st.record(path)
        if st.files[path.resolve()]["sha256"] != expected:
            raise ValueError("different a2 cohort " + rel)
    old = index(readtsv(pilot/"review/models.tsv"), "transcript_id")
    parent = index(readtsv(pilot/"review/events.tsv"), "event_id")
    samples = sorted(index(readtsv(pilot/"qualification/RG_pairs.tsv"), "sample"))
    frozen = {tid for tid, r in old.items() if r["domain_gate"] == "true"}
    cfg = st.cfg["overlap"]
    if len(frozen) != 33 or len(samples) != 13 or cfg["pure_cds_fraction"] != 0.80:
        raise ValueError("expected the frozen 33-model, 13-sample cohort and 80% threshold")
    st.record(__file__, "refined/scan.json", "refined/te_overlaps.tsv", "B/evidence/domains.tsv",
              "B/evidence/review_auxiliary.tsv", "B/evidence/sample_support.tsv", "B/evidence/evidence.json",
              "A/evidence/features.tsv", "B/evidence/features.tsv", "A/result/audit.tsv", "B/result/audit.tsv")
    detail, hits = domains(old, cfg)
    current = {tid for tid, r in detail.items() if r["domain_gate"]}
    tracked = frozen | current
    loc = {}
    for e in load("refined/scan.json")["events"]:
        for g in e["genes"]:
            for tx in g["transcripts"]:
                tid = tx["id"]
                if tid not in tracked:
                    continue
                if (tid in loc or e["parent_event_id"] != old[tid]["event_id"] or e["seqid"] != "Chr1"
                        or g["id"] != old[tid]["gene_id"] or length(tx["cds"]) != int(old[tid]["cds_bp"])):
                    raise ValueError("gene ownership or CDS mismatch " + tid)
                attrs = dict(x.split("=",1) for x in g["attrs"].split(";") if "=" in x)
                loc[tid] = dict(gene_id=g["id"], gene_name=unquote(attrs.get("Name", ".")), transcript_id=tid,
                                seqid=e["seqid"], strand=e["strand"], start1=g["a"]+1, end1=g["b"],
                                parent_event_id=e["parent_event_id"], event_id=e["event_id"],
                                parent_size=int(parent[e["parent_event_id"]]["n_genes"]), child_size=len(e["gene_ids"]),
                                cds=tx["cds"], cds_bp=length(tx["cds"]))
    if set(loc) != tracked:
        raise ValueError("incomplete refined cohort")
    masks = regions(st, pilot, tracked, loc)
    calls, features = {}, {}
    for arm in "AB":
        calls[arm] = index(readtsv(f"{arm}/result/audit.tsv"),"event_id")
        features[arm] = index(readtsv(f"{arm}/evidence/features.tsv"),"event_id")
    host = {}
    for event in load("B/evidence/evidence.json"):
        for m in event["models"]:
            tid = m["tid"]
            if tid not in tracked:
                continue
            if tid in host or event["f"]["event_id"] != loc[tid]["event_id"]:
                raise ValueError("host evidence linkage " + tid)
            h = m["best"]
            host[tid] = dict(any_host_overlap=m["any_host"], strong_host=m["strong"],
                             strong_hit_ids=m["strong_hits"], best_reference=h["ref"] if h else None,
                             best_hit=h["hit_id"] if h else None, identity=h["identity"] if h else None,
                             model_cds_coverage=m["cov"] if h else None,
                             model_query_coverage=length(h["segments"][tid])/h["L"] if h else None,
                             competing=m["competing"], projection_status=event["f"]["projection_status"])
    by_tid = defaultdict(dict)
    for r in readtsv("B/evidence/sample_support.tsv"):
        tid, sample = r["transcript_id"], r["sample"]
        if tid not in tracked:
            continue
        if sample in by_tid[tid] or loc[tid]["event_id"] != r["event_id"]:
            raise ValueError("sample linkage " + tid)
        by_tid[tid][sample] = r
    profiles, raw, domain_rows = [], [], []
    for tid in sorted(tracked, key=lambda k:loc[k]["start1"]):
        prev, info, rows = old[tid], loc[tid], by_tid[tid]
        eid = info["event_id"]
        if sorted(rows) != samples or int(prev["te_bp"]) != masks[tid]["confirmed_te_bp"]:
            raise ValueError("incomplete samples or altered mask " + tid)
        for arm in "AB":
            f = features[arm][eid]
            i = json.loads(f["transcript_ids"]).index(tid)
            if json.loads(f["domain_aa"])[i] != detail[tid]["domain_aa"]:
                raise ValueError("domain union mismatch " + arm + " " + tid)
        cohort = "retained" if tid in frozen and tid in current else "lost" if tid in frozen else "added"
        domain_rows.extend(dict(r, gene_id=info["gene_id"], cohort=cohort) for r in hits[tid])
        raw.extend(dict(rows[s], gene_id=info["gene_id"], cohort=cohort) for s in samples)
        observed = {s:int(r["overlapping_fragments"]) for s,r in rows.items() if r["overlapping_fragments"] != "."}
        positive = sorted(s for s,n in observed.items() if n > 0)
        support = dict(observed_samples=len(observed), cds_signal_samples=len(positive), signal_sample_ids=positive,
                       cds_fragments_total=sum(observed.values()) if observed else None,
                       max_cds_fragments=max(observed.values(), default=None),
                       samples_host_active=sum(r.get("host_active")=="true" for r in rows.values()),
                       samples_junction_support=sum(int(r["supported_junctions"]) > 0 for r in rows.values()
                                                    if r.get("supported_junctions",".") != "."),
                       sample_states=dict(Counter(r["state"] for r in rows.values())))
        labels = {arm+"_"+k:calls[arm][eid][k] for arm in "AB" for k in ("label","reason_code","protected")}
        profiles.append(dict(**info, cohort=cohort, **masks[tid],
                             confirmed_te_fraction=masks[tid]["confirmed_te_bp"]/info["cds_bp"],
                             uncertain_fraction=masks[tid]["uncertain_bp"]/info["cds_bp"],
                             high_confirmed_te=masks[tid]["confirmed_te_bp"]*5 >= info["cds_bp"]*4,
                             a2_domain_aa=int(prev["domain_aa"]), a2_domains=json.loads(prev["domains"]),
                             a2_label=parent[prev["event_id"]]["label"], **detail[tid], **host[tid], **support, **labels))
    original = [p for p in profiles if p["cohort"] != "added"]
    table(st.out/"models.tsv", original)
    table(st.out/"changes.tsv", [p for p in profiles if p["cohort"] != "retained"], list(original[0]))
    table(st.out/"samples.tsv", raw)
    table(st.out/"domains.tsv", domain_rows)
    summary = dict(frozen_models=len(original), a3_domain_gate=len(current), added=sorted(current-frozen),
                   lost=sorted(frozen-current), samples=samples, domain_min_aa=cfg["min_domain_aa"],
                   domain_min_fraction=cfg["min_domain_fraction"], pure_cds_fraction=cfg["pure_cds_fraction"],
                   a2_events=len({p["parent_event_id"] for p in original}),
                   a3_events=len({p["event_id"] for p in original}),
                   singleton_models=sum(p["child_size"] == 1 for p in original),
                   high_confirmed_te=sum(p["high_confirmed_te"] for p in original),
                   partial_confirmed_te=sum(0 < p["confirmed_te_fraction"] < 0.80 for p in original),
                   with_unknown=sum(p["unknown_bp"]>0 for p in original),
                   unknown_without_confirmed=sum(p["unknown_bp"]>0 and not p["confirmed_te_bp"] for p in original),
                   with_uncertain=sum(p["uncertain_bp"]>0 for p in original),
                   catalytic_types=Counter(k for p in original for k in p["catalytic_types"]),
                   strong_host=sum(p["strong_host"] for p in original),
                   best_reference_present=sum(bool(p["best_reference"]) for p in original),
                   any_cds_signal=sum(bool(p["cds_signal_samples"]) for p in original),
                   zero_all_13=sum(p["observed_samples"] == 13 and p["cds_fragments_total"] == 0 for p in original),
                   support_by_state=Counter(r["state"] for r in raw if r["cohort"] != "added"),
                   A_labels=Counter(p["A_label"] for p in original), B_labels=Counter(p["B_label"] for p in original))
    dump(st.out/"summary.json", summary)
    report = ["# Chr1 的 33 个 REXdb 域阳性模型", "",
              f"固定 a2 达到域门槛的 33 个模型。a3 将其分配至 {summary['a3_events']} 个事件，"
              f"其中 {summary['singleton_models']} 个模型单独成簇。域门槛新增 {len(current-frozen)} 个，"
              f"退出 {len(frozen-current)} 个。以下各项均以原 33 个模型为分母。", "",
              f"明确 TE 覆盖部分 CDS 但不足 80% 的有 {summary['partial_confirmed_te']} 个，"
              f"达到 80% 的有 {summary['high_confirmed_te']} 个。{summary['with_unknown']} 个与 Unknown 相交，"
              f"其中 {summary['unknown_without_confirmed']} 个没有明确 TE 重叠。"
              f"有强宿主匹配的有 {summary['strong_host']} 个。", "",
              f"{summary['any_cds_signal']} 个模型在至少一个样本中观察到 CDS 相交片段，"
              f"{summary['zero_all_13']} 个在全部 13 个样本均观测为零。表达和零读数均不能单独判定模型真伪。"
              "域类型来自 HMM 命名，不证明酶活性。投影支持不证明直系同源。", "",
              "明确 TE、Unknown 和全部不确定重复分别在 CDS 上取区间并集。Unknown 是不确定重复的子集，"
              "各类可能重叠，不可直接求和。正式 80% 门槛仅计算明确 TE。样本数指观察到至少一个相交片段的样本数。"
              "宿主列显示最佳合格匹配，星号表示存在强匹配。详见 models.tsv、samples.tsv、repeat_hits.tsv 和 domains.tsv。", "",
              "| 基因 | 明确 TE / CDS bp | Unknown bp | 全部不确定 bp | 接受域 | 宿主 | 样本数 |",
              "|---|---:|---:|---:|---|---|---:|"]
    for p in original:
        report.append(f"| {p['gene_id']} | {p['confirmed_te_bp']}/{p['cds_bp']} | {p['unknown_bp']} | "
                      f"{p['uncertain_bp']} | {', '.join(p['accepted_types']) or '无'} | "
                      f"{p['best_reference'] or '无'}{'＊' if p['strong_host'] else ''} | "
                      f"{p['cds_signal_samples']}/{p['observed_samples']} |")
    (st.out/"REPORT.md").write_text("\n".join(report)+"\n",encoding="utf8")
    st.params.update(frozen_models=len(original), samples=samples, interpretation="Review only. No threshold changes.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--config", type=Path, default="config/defaults.toml")
    args = parser.parse_args()
    st = Stage(args)
    try:
        shutil.copyfile(__file__, st.out/"profile_domains.py")
        describe(st, args.pilot)
        st.params["status"] = "SUCCESS"
        st.finish()
    except Exception as exc:
        st.params.update(status="FAILED", error=repr(exc))
        st.log("failed")
        checksums(st.out)
        raise


if __name__ == "__main__":
    main()
