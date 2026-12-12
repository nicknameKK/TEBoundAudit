"""Derive per-event and transcript evidence, independent of benchmark labels."""
from pathlib import Path
from .common import (digest, dump, table, union, length, intersect, minus, distance, gaps, orf, seqpart)
from .support import Support


def ratio(n, d):
    return n/d if d else 0.0


def split_metrics(segments, L):
    """All member intervals are on one query, in transcript order."""
    shared = max((ratio(length(intersect(x,y)), min(length(x),length(y)))
                  for i,x in enumerate(segments) for y in segments[:i]), default=0.0)
    complete = all(segments)
    ordered = complete and all(x[0][0] < y[0][0] and x[-1][1] < y[-1][1]
                               for x,y in zip(segments,segments[1:]))
    sizes = [length(s) for s in segments]
    merged = union([u for s in segments for u in s])
    return dict(query_segments0=segments, member_query_coverage=[n/L for n in sizes],
                union_query_coverage=length(merged)/L, coverage_gain=(length(merged)-max(sizes))/L,
                max_shorter_overlap=shared, ordered_n_to_c=ordered,
                max_query_gap_fraction=max((max(0,y[0][0]-x[-1][1])/L
                                            for x,y in zip(segments,segments[1:]) if x and y),default=0),
                end_missing=max(merged[0][0],L-merged[-1][1])/L if merged else 1,
                min_segment_aa=min(sizes))


def on_model(h, t):
    return length(intersect(h["cds"],t["cds"]))


def hit_order(h):
    return h["score"], h["identity"], length(h["query"]), h["ref"]


def hits_for(e, hits, c):
    aligned = [h for h in hits if h["strand"] == e["strand"] and any(
        on_model(h,t) for g in e["genes"] for t in g["transcripts"])]
    trusted = [h for h in aligned if h["identity"] >= c["min_aa_identity"]
               and length(h["query"]) >= max(c["min_anchor_aa"],c["min_host_hit_query_fraction"] * h["L"])]
    return sorted(trusted,key=hit_order,reverse=True), aligned


def agree(t, h, c):
    if not h:
        return False
    a,b = t["cds"],h["cds"]
    return (length(intersect(a,b)) >= max(length(a),length(b))*c["min_projected_cds_concordance"]
            and gaps(a) == gaps(b)
            and max(abs(a[0][0]-b[0][0]), abs(a[-1][1]-b[-1][1])) <= c["max_boundary_delta_bp"])


def valid_hit(h, cfg):
    return bool(h and h["complete"] and not h["ptc"] and not h["fs"]
                and all(m in cfg["transcript"]["canonical"] for m in h["motifs"]))


def paralog_conflict(hits, models, cfg):
    """An independent overlapping pair can veto even a higher scoring spanning alignment."""
    minimum = cfg["homology"]["min_anchor_aa"]
    for i,left in enumerate(models):
        for right in models[i+1:]:
            a,b = left["tid"],right["tid"]
            for x in hits:
                u = x["segments"][a]
                if length(u) < minimum:
                    continue
                for y in hits:
                    if x["ref"] != y["ref"] or x["hit_id"] == y["hit_id"]:
                        continue
                    v = y["segments"][b]
                    if length(v) >= minimum and (length(intersect(u,v)) >
                            min(length(u),length(v))*cfg["split"]["max_shorter_segment_overlap"]):
                        return [x["hit_id"],y["hit_id"]]
    return []


def analyze(e, projection, support, cfg):
    H, O = cfg["homology"], cfg["overlap"]
    hits, aligned = hits_for(e, projection["hits"], H)
    models, jrows, drows, checks = [], [], [], []
    for g in e["genes"]:
        for t in g["transcripts"]:
            cds = t["cds"]
            status = orf(e, cds, t["phases"])
            suspects = intersect(cds, e["te"])
            r = support.evaluate(e["seqid"],e["strand"],t["id"],cds,suspects,status["aa"],
                                 attributes=t["attrs"]+";"+g["attrs"])
            for key, out in [("junction_rows",jrows),("domain_rows",drows)]:
                for row in r.pop(key):
                    out.append({**row,"event_id":e["event_id"]})
            checks.append(dict(event_id=e["event_id"],transcript_id=t["id"],**status))
            # Use CDS anchors, not just an interval spanning an intronic TE.
            candidates = [h for h in hits if length(h["segments"][t["id"]]) >= H["min_anchor_aa"]]
            best = candidates[0] if candidates else None
            other = next((h for h in candidates[1:] if h["ref"] == best["ref"] and h["cds"] != best["cds"]),None)
            margin = (best["score"]-other["score"])/max(1,best["score"]) if other else None
            bp = [length(intersect([s], suspects)) for s in cds]
            local = [n/(b-a) for n,(a,b) in zip(bp,cds)]
            terminal = max((b-a for a,b in suspects if a==cds[0][0] or b==cds[-1][1]), default=0)
            nonte = minus(cds, e["te"]+e["uncertain"])
            hc = best["cds"] if best else []
            cov = length(intersect(hc,cds))/length(cds)
            strong_hits = [h["hit_id"] for h in candidates
                           if on_model(h,t) >= length(cds)*H["strong_model_fraction"] and
                           length(h["segments"][t["id"]])/h["L"] >= H["strong_query_fraction"]]
            strong = bool(strong_hits)
            # A non-TE part of the same unspliced exon alone cannot prove exonization.
            host_anchor = any(
                (intersect([x],suspects) and length(intersect([y],nonte)) >= 3)
                or (intersect([y],suspects) and length(intersect([x],nonte)) >= 3)
                for x,y in zip(cds,cds[1:]))
            restore = minus(hc,cds)
            recovered = length(best["query"])-length(best["segments"][t["id"]]) if best else 0
            canonical = all(x in cfg["transcript"]["canonical"] for x in status["motifs"])
            # Direct boundary termination, or a spliced alignment skipping the entire TE segment.
            match = False
            if best and suspects and nonte:
                target = minus(cds, suspects)
                match = agree({"cds":target}, best, H)
                if not terminal:
                    match &= all(any(x <= a and b <= y for x,y in gaps(hc)) for a,b in suspects)
            m = dict(**r,tid=t["id"],gid=g["id"],scope=t["scope"],cds=cds,orf=status,
                     canonical=canonical, suspects=suspects,cds_bp=length(cds), bp=bp,local=local,
                     exon_bp=[length(intersect([x],e["te"])) for x in t["exons"]],
                     intron_bp=[length(intersect([x],e["te"])) for x in gaps(t["exons"])],
                     frac=sum(bp)/length(cds),terminal=terminal,anchor=host_anchor,strong_hits=strong_hits,
                     candidate=bool(terminal >= O["terminal_extension_bp"] or any(
                         n >= O["min_local_cds_bp"] and f >= O["min_local_cds_fraction"] for n,f in zip(bp,local))),
                     best=best,margin=margin, strong=strong, agrees=agree(t,best,H),cov=cov,
                     boundary_match=match, suspect_cov=ratio(length(intersect(suspects,hc)),length(suspects)),
                     gain=ratio(recovered, best["L"] if best else 0), added=recovered,restore=restore,
                     te_dist=distance(restore,e["te"]), borrowed=bool(intersect(restore,[g[:2] for g in e["others"]])),
                     any_N=any("N" in seqpart(e,a,b) for a,b in restore),
                     host_length=length(nonte),projected_ok=valid_hit(best,cfg))
            models.append(m)
    reps = [next(m for m in models if m["gid"] == gid) for gid in e["gene_ids"]]
    def refs(m):
        return {h["ref"] for h in hits if length(h["segments"][m["tid"]])>=H["min_anchor_aa"]}
    shared = set.intersection(*(refs(m) for m in reps)) if len(reps)>1 else set()
    bridge = next((h for h in hits if len(reps)>1 and
                   all(h["segments"][m["tid"]] for m in reps)),None)
    by_member = [m["best"] for m in reps]
    separate = False
    tandem = None
    if shared:
        choices = []
        for ref in sorted(shared):
            hs = [next(h for h in hits if h["ref"] == ref and
                       length(h["segments"][m["tid"]])>=H["min_anchor_aa"]) for m in reps]
            choices.append((sum(h["score"] for h in hs),ref,hs))
        by_member = max(choices)[2]
        separate = len(set(h["hit_id"] for h in by_member))==len(reps)
        if separate:
            tandem = split_metrics([h["segments"][m["tid"]] for m,h in zip(reps,by_member)],by_member[0]["L"])
    rivals = paralog_conflict(hits,reps,cfg) if bridge else []
    focus = bridge or reps[0]["best"]
    chosen = [bridge]*len(reps) if bridge else by_member
    segs = [h["segments"][m["tid"]] if h else [] for h,m in zip(chosen,reps)]
    single_ref = len(set(h["ref"] for h in chosen if h)) == 1
    if single_ref and any(chosen):
        sm = split_metrics(segs, next(h["L"] for h in chosen if h))
    else:
        sm = dict(query_segments0=segs, member_query_coverage=[length(seg)/h["L"] if h else 0
                   for seg,h in zip(segs,chosen)], union_query_coverage=None,coverage_gain=None,
                   max_shorter_overlap=None,max_query_gap_fraction=None,ordered_n_to_c=False)
    if len(reps)==1:
        sm["coverage_gain"] = reps[0]["gain"]
        if focus:
            sm["union_query_coverage"] = length(focus["query"])/focus["L"]
    selected = {h["hit_id"]:h for h in chosen if h}
    m0 = models[0]
    f = {k:e[k] for k in ("event_id","seqid","assembly_id","sample_id","strand","start0","end0",
                            "gene_ids","intergene_gaps_bp","intervening_te_bp","window_id","n_gap_bp")}
    def flat(k):
        return [v for m in models for v in m[k]]
    f.update(**sm,transcript_ids=[m["tid"] for m in models],model_scope=[m["scope"] for m in models],
             te_ids=[r[2] for r in e["repeats"]],te_classes=[r[3] for r in e["repeats"]],
             te_distance_bp=distance([[e["start0"],e["end0"]]],e["te"]),
             uncertain_repeat_bp=length(intersect([[e["start0"],e["end0"]]],e["uncertain"])),
             exon_te_bp=flat("exon_bp"),cds_te_bp=flat("bp"),intron_te_bp=flat("intron_bp"),
             cds_bp=[m["cds_bp"] for m in models],cds_te_fraction=[m["frac"] for m in models],
             suspect_interval0=flat("suspects"),local_te_fraction=flat("local"),
             terminal_te_bp=max(m["terminal"] for m in models),has_shared_ref=bool(shared),
             projection_status=projection["status"],host_ref_ids=[h["ref"] for h in selected.values()],
             projection_ids=list(selected),query_length_aa=[h["L"] for h in selected.values()],
             aa_identity=[h["identity"] for h in selected.values()],score_margin=[m["margin"] for m in models],
             model_cds_coverage=[m["cov"] for m in models],single_projection_bridge=bool(bridge),
             suspect_host_coverage=m0["suspect_cov"] if m0["best"] and m0["suspects"] else None,
             boundary_delta_bp=[[m["best"]["cds"][0][0]-m["cds"][0][0],
                                 m["best"]["cds"][-1][1]-m["cds"][-1][1]] if m["best"] else None for m in models],
             recovered_intervals0=m0["restore"] if len(reps)==1 else [],
             recovered_aa=m0["added"] if len(reps)==1 else None,
             orf_complete=[m["orf"]["complete"] for m in models]+[h["complete"] for h in selected.values()],
             ptc_counts=[m["orf"]["ptc"] for m in models]+[h["ptc"] for h in selected.values()],
             frameshift_counts=[h["fs"] for h in selected.values()],
             splice_motifs=[m["orf"]["motifs"] for m in models]+[h["motifs"] for h in selected.values()],
             transcript_state=m0["transcript_state"] if len({m["transcript_state"] for m in models})==1 else "mixed",
             domain_ids=flat("domain_ids"),domain_fraction=[m["domain_fraction"] for m in models],
             domain_aa=[m["domain_aa"] for m in models])
    for k in ("host_junction_reads","te_junction_reads","skip_junction_reads","terminal_crossing_reads","full_length_molecules"):
        f[k] = [m[k] for m in models]
    unassigned = not aligned and any(
        h["strand"] == e["strand"] and h["identity"] >= H["min_aa_identity"]
        and length(h["query"]) >= H["min_anchor_aa"] for h in projection["hits"])
    if unassigned:
        f["projection_status"] = "off_locus_competition"
    obj = dict(f=f,models=models,bridge=bridge,bridge_ok=valid_hit(bridge,cfg),tandem=tandem,
               rival_pair=rivals,
               distinct=separate,others=e["others"],te=e["te"],any_host=bool(aligned),has_te=bool(e["te"]),
               competing=any(m["margin"] is not None and m["margin"]<H["min_score_margin_fraction"] for m in models))
    return obj,jrows,drows,checks


def evidence(args, st):
    scan = st.previous(args.scan,"scan.json")
    proj = st.previous(args.project,"project.json")
    if digest(Path(args.scan)/"scan.json") != proj["scan_sha256"]:
        raise ValueError("Projection attached to another scan")
    paths = {}
    for k in ("sj","full","bam","domains"):
        paths[k] = []
        seen = set()
        for p in getattr(args,k):
            src = Path(p.split("=",1)[-1])
            st.record(src)
            sha = st.files[src.resolve()]["sha256"]
            if sha not in seen:
                paths[k].append(p)
                seen.add(sha)
    st.params["evidence_files"] = paths
    sup = Support(st.cfg,**paths)
    data, js, ds, os = [], [], [], []
    for e,pr in zip(scan["events"],proj["events"],strict=True):
        if e["event_id"] != pr["event_id"]:
            raise ValueError("Event mismatch")
        obj,j,d,o = analyze(e,pr,sup,st.cfg)
        data.append(obj)
        js.extend(j)
        ds.extend(d)
        os.extend(o)
    for name,rows in [("features",[x["f"] for x in data]),("junctions",js),("domains",ds),("orf_checks",os)]:
        table(st.out/(name+".tsv"),rows)
    dump(st.out/"evidence.json",data)
