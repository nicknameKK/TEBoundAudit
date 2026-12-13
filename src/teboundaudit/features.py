"""Derive per-event and transcript evidence, independent of benchmark labels."""
from itertools import product
from copy import copy
import json
import csv
import os
import multiprocessing
from contextlib import ExitStack
from concurrent.futures import ThreadPoolExecutor
from .common import encoded, readtsv, orient
from pathlib import Path
from .common import (digest, load, table, union, length, intersect, minus, distance, gaps, orf, seqpart)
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


def hit_order(h, cfg):
    """Only the reference and the DNA alignment may affect hit ordering."""
    qcov = length(h["query"]) / h["L"]
    return (valid_hit(h, cfg), qcov >= cfg["homology"]["strong_query_fraction"],
            h["score"] * qcov, h["score"], h["identity"], h["ref"])


def hits_for(e, hits, cfg):
    c = cfg["homology"]
    aligned = [h for h in hits if h["strand"] == e["strand"] and any(
        on_model(h,t) for g in e["genes"] for t in g["transcripts"])]
    trusted = [h for h in aligned if h["identity"] >= c["min_aa_identity"]
               and length(h["query"]) >= max(c["min_anchor_aa"],c["min_host_hit_query_fraction"] * h["L"])]
    return sorted(trusted,key=lambda h: hit_order(h,cfg),reverse=True), aligned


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


def independent_split_refs(reps, hits, bridge, cfg):
    """One strong non-bridging protein per member, in transcription order.

    The hits are trusted same-strand alignments. Count distinct reference
    proteins, not alignments. A reference with anchors on multiple members
    anywhere in this context cannot act as an independent witness.
    """
    if not bridge or len(reps) < 2:
        return []
    c = cfg["homology"]
    owners = {}
    candidates = [[] for _ in reps]
    for h in hits:
        ref = h["ref"]
        if ref == bridge["ref"] or h["identity"] < c["min_aa_identity"]:
            continue
        for i,m in enumerate(reps):
            aa = length(union(h["segments"][m["tid"]]))
            if aa < c["min_anchor_aa"]:
                continue
            owners.setdefault(ref,set()).add(i)
            if h["fs"] != 0 or h["ptc"] != 0:
                continue
            qcov = aa / h["L"]
            mcov = on_model(h,m) / length(m["cds"])
            if qcov >= c["strong_query_fraction"] and mcov >= c["strong_model_fraction"]:
                candidates[i].append(dict(gene_id=m["gid"], transcript_id=m["tid"],
                    bridge_ref=bridge["ref"], ref=ref, hit_id=h["hit_id"], identity=h["identity"],
                    qcov_on_member=qcov, model_cds_coverage=mcov, complete=h["complete"],
                    fs=h["fs"], ptc=h["ptc"]))
    chosen = []
    for group in candidates:
        witness = next((r for r in group if len(owners[r["ref"]]) == 1), None)
        if witness is None:
            return []
        chosen.append(witness)
    return chosen


def model_order(m, cfg):
    """Choose a display representative, never a shortcut for isoform decisions."""
    return (hit_order(m["best"], cfg) if m["best"] else (),
            m["orf"]["complete"], m["canonical"], m["cds_bp"], m["cds"])


def select_context(reps, hits, cfg, projection_status, off_locus):
    """One transcript per member, in transcription order. Hits are already ranked."""
    minimum = cfg["homology"]["min_anchor_aa"]
    tids = [m["tid"] for m in reps]
    by_member = [m["best"] for m in reps]
    bridge, tandem, rivals, shared = None, None, [], set()
    separate = False
    if len(reps) > 1:
        per_ref = []
        for tid in tids:
            choices = {}
            for h in hits:
                if length(h["segments"][tid]) >= minimum:
                    choices.setdefault(h["ref"], h)
            per_ref.append(choices)
        shared = set.intersection(*(set(d) for d in per_ref))
        # A weak second copy is still evidence. Never floor it by the primary AS.
        bridge = next((h for h in hits if all(
            length(h["segments"][tid]) >= minimum for tid in tids)), None)
        if shared:
            groups = ([d[ref] for d in per_ref] for ref in sorted(shared))
            # Compare the weakest member first, with exactly the same six fields.
            by_member = max(groups, key=lambda group: sorted(hit_order(h,cfg) for h in group))
            separate = len({h["hit_id"] for h in by_member}) == len(reps)
            if separate:
                tandem = split_metrics([h["segments"][tid] for tid,h in zip(tids,by_member)],
                                       by_member[0]["L"])
        if bridge:
            rivals = paralog_conflict(hits,reps,cfg)
    chosen = [bridge]*len(reps) if bridge else by_member
    segs = [h["segments"][tid] if h else [] for h,tid in zip(chosen,tids)]
    if len({h["ref"] for h in chosen if h}) == 1:
        sm = split_metrics(segs, next(h["L"] for h in chosen if h))
    else:
        sm = dict(query_segments0=segs, member_query_coverage=[length(seg)/h["L"] if h else 0
                   for seg,h in zip(segs,chosen)], union_query_coverage=None,coverage_gain=None,
                   max_shorter_overlap=None,max_query_gap_fraction=None,ordered_n_to_c=False)
    if len(reps)==1:
        sm["coverage_gain"] = reps[0]["gain"]
        if chosen[0]:
            sm["union_query_coverage"] = length(chosen[0]["query"])/chosen[0]["L"]
    selected = {h["hit_id"]:h for h in chosen if h}
    any_host = any(m["any_host"] for m in reps)
    if not any_host and off_locus:
        projection_status = "off_locus_competition"
    sm.update(has_shared_ref=bool(shared), projection_status=projection_status,
              host_ref_ids=[h["ref"] for h in selected.values()],
              projection_ids=list(selected),query_length_aa=[h["L"] for h in selected.values()],
              aa_identity=[h["identity"] for h in selected.values()],single_projection_bridge=bool(bridge))
    return dict(member_tids=tids, f=sm, bridge=bridge, bridge_ok=valid_hit(bridge,cfg),
                independent_split_refs=independent_split_refs(reps,hits,bridge,cfg),
                tandem=tandem, rival_pair=rivals, distinct=separate, any_host=any_host,
                competing=any(m["competing"] for m in reps)), list(selected.values())


def canonical_edges(e,cds,cfg):
    edges = gaps(cds) + [[a[1],b[0]] for a,b in zip(cds,cds[2:])]
    motifs = cfg["transcript"]["canonical"]
    return {(l,r) for l,r in edges if r-l>=4 and
            (lambda x: x[:2]+"-"+x[-2:] in motifs)(
            orient(seqpart(e,l,l+2)+seqpart(e,r-2,r),e["strand"]))}


def candidate_introns(obj, hit):
    """Only a structurally validated repair can explain an apparent splice clash."""
    original = {tuple(j) for m in obj["models"] for j in gaps(m["cds"])}
    proposed = {tuple(j) for j in gaps(hit["cds"])}
    prior = [block for m in obj["models"] for block in m["cds"]]
    span = union(hit["cds"]+prior)
    extra = minus(hit["cds"],prior)
    return dict(draft_introns=proposed, draft_novel_introns=proposed-original,
                model_introns=original, draft_te_intervals=intersect(extra,obj["te"]),
                draft_span=(span[0][0],span[-1][1]))


def analyze(e, projection, support, cfg):
    # The first pass sees all structural evidence but cannot access any sample.
    # Only the second pass queries BAM, SJ or full-length molecules.
    from .triage import recovery_candidate
    if not isinstance(support,Support):
        return _analyze(e,projection,support,cfg,{})
    structural = copy(support)
    structural.samples = {}
    first = _analyze(e,projection,structural,cfg,{})
    candidate, hit = recovery_candidate(first[0],cfg)
    opts = candidate_introns(first[0],hit) if hit else {}
    result = _analyze(e,projection,support,cfg,opts) if support.samples else first
    obj = result[0]
    obj["structural_draft"] = hit
    obj["f"]["recovery_candidate"] = candidate
    obj["f"]["rna_sample_order"] = sorted(support.samples)
    obj["f"]["draft_novel_introns0"] = sorted(opts.get("draft_novel_introns",()))
    obj["f"]["draft_support_reads"] = (obj["models"][0].get("draft_support_reads",[]) if hit else [])
    obj["f"]["remote_alternative_count"] = sum(m.get("remote_alternative_count",0) for m in obj["models"])
    return result


def _analyze(e, projection, support, cfg, splice_context):
    H, O = cfg["homology"], cfg["overlap"]
    hits, aligned = hits_for(e, projection["hits"], cfg)
    models, jrows, drows, checks = [], [], [], []
    for g in e["genes"]:
        for t in g["transcripts"]:
            cds = t["cds"]
            status = orf(e, cds, t["phases"])
            suspects = intersect(cds, e["te"])
            r = support.evaluate(e["seqid"],e["strand"],t["id"],cds,suspects,status["aa"],
                                 attributes=t["attrs"]+";"+g["attrs"],
                                 canonical_junctions=canonical_edges(e,cds,cfg),**splice_context)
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
                     hit_order=hit_order(best,cfg) if best else None,
                     any_host=any(on_model(h,t) for h in aligned),
                     competing=margin is not None and margin < H["min_score_margin_fraction"],
                     boundary_match=match, suspect_cov=ratio(length(intersect(suspects,hc)),length(suspects)),
                     gain=ratio(recovered, best["L"] if best else 0), added=recovered,restore=restore,
                     te_dist=distance(restore,e["te"]), borrowed=bool(intersect(restore,[g[:2] for g in e["others"]])),
                     any_N=any("N" in seqpart(e,a,b) for a,b in restore),
                     host_length=length(nonte),projected_ok=valid_hit(best,cfg))
            models.append(m)
    off_locus = projection.get("off_locus",False) or any(
        h["strand"] == e["strand"] and h["identity"] >= H["min_aa_identity"]
        and length(h["query"]) >= H["min_anchor_aa"] for h in projection["hits"])
    groups = [sorted((m for m in models if m["gid"] == gid),
                     key=lambda m: model_order(m,cfg), reverse=True) for gid in e["gene_ids"]]
    contexts = product(*groups)
    reps = next(contexts)
    obj, selected = select_context(reps,hits,cfg,projection["status"],off_locus)
    # Distinct isoforms only compete within their own contexts. In particular the
    # transcript chosen for the summary never decides the fate of its siblings.
    obj["alternatives"] = [select_context(group,hits,cfg,projection["status"],off_locus)[0]
                           for group in contexts]
    m0 = reps[0]
    f = {k:e[k] for k in ("event_id","seqid","assembly_id","sample_id","strand","start0","end0",
                            "gene_ids","intergene_gaps_bp","intervening_te_bp","window_id","n_gap_bp")}
    f["parent_event_id"] = e.get("parent_event_id",e["event_id"])
    def flat(k):
        return [v for m in models for v in m[k]]
    f.update(**obj["f"],transcript_ids=[m["tid"] for m in models],model_scope=[m["scope"] for m in models],
             te_ids=[r[2] for r in e["repeats"]],te_classes=[r[3] for r in e["repeats"]],
             te_distance_bp=distance([[e["start0"],e["end0"]]],e["te"]),
             uncertain_repeat_bp=length(intersect([[e["start0"],e["end0"]]],e["uncertain"])),
             exon_te_bp=flat("exon_bp"),cds_te_bp=flat("bp"),intron_te_bp=flat("intron_bp"),
             cds_bp=[m["cds_bp"] for m in models],cds_te_fraction=[m["frac"] for m in models],
             suspect_interval0=flat("suspects"),local_te_fraction=flat("local"),
             terminal_te_bp=max(m["terminal"] for m in models),score_margin=[m["margin"] for m in models],
             model_cds_coverage=[m["cov"] for m in models],
             suspect_host_coverage=m0["suspect_cov"] if m0["best"] and m0["suspects"] else None,
             boundary_delta_bp=[[m["best"]["cds"][0][0]-m["cds"][0][0],
                                 m["best"]["cds"][-1][1]-m["cds"][-1][1]] if m["best"] else None for m in models],
             recovered_intervals0=m0["restore"] if len(reps)==1 else [],
             recovered_aa=m0["added"] if len(reps)==1 else None,
             orf_complete=[m["orf"]["complete"] for m in models]+[h["complete"] for h in selected],
             ptc_counts=[m["orf"]["ptc"] for m in models]+[h["ptc"] for h in selected],
             frameshift_counts=[h["fs"] for h in selected],
             splice_motifs=[m["orf"]["motifs"] for m in models]+[h["motifs"] for h in selected],
             transcript_state=m0["transcript_state"] if len({m["transcript_state"] for m in models})==1 else "mixed",
             domain_ids=flat("domain_ids"),domain_fraction=[m["domain_fraction"] for m in models],
             domain_aa=[m["domain_aa"] for m in models])
    for k in ("host_junction_reads","te_junction_reads","skip_junction_reads","terminal_crossing_reads","full_length_molecules"):
        f[k] = [m[k] for m in models]
    obj.update(f=f,models=models,others=e["others"],te=e["te"],has_te=bool(e["te"]),
               member_ranges=[[g.get("a",min(x[0] for t in g["transcripts"] for x in t["cds"])),
                               g.get("b",max(x[1] for t in g["transcripts"] for x in t["cds"]))]
                              for g in e["genes"]])
    return obj,jrows,drows,checks


def projection_rows(st, project, scan_sha256, events):
    """Verify each shard, including its own scan order, and restore global scan order."""
    folder = Path(project).resolve()
    index = folder / "shards.json"
    folders = [folder]
    if index.exists():
        st.record(index)
        names = load(index)["shards"]
        if (not isinstance(names,list) or not names or
                any(not isinstance(n,str) or not n or Path(n).name != n or n == ".." for n in names)):
            raise ValueError("Invalid project shard names")
        folders = [(folder/n).resolve(strict=True) for n in names]
        if any(p.parent != folder for p in folders) or len(set(folders)) != len(folders):
            raise ValueError("Duplicate or external project shard")
        st.params["project_shards"] = names
    order = {e["event_id"]:i for i,e in enumerate(events)}
    if len(order) != len(events):
        raise ValueError("Duplicate scan event")
    rows = {}
    libraries = set()
    for part in folders:
        proj = st.previous(part,"project.json")
        libraries.add(proj.get("query_sha256"))
        if len(libraries) > 1:
            raise ValueError("Mixed host libraries across projection shards")
        if scan_sha256 != proj["scan_sha256"]:
            raise ValueError(f"Projection attached to another scan: {part.name}")
        last = -1
        for row in proj["events"]:
            eid = row["event_id"]
            if eid not in order or eid in rows:
                raise ValueError(f"Unknown or duplicate projection event: {eid}")
            if order[eid] <= last:
                raise ValueError(f"Projection order differs from scan in {part.name}")
            rows[eid] = row
            last = order[eid]
    if len(rows) != len(events):
        raise ValueError(f"Missing {len(events) - len(rows)} projection events")
    del proj
    for eid in order:
        yield rows.pop(eid)


def libraries(path):
    """One BAM per biological library. Never mix an SJ export with these BAMs."""
    from .support import LIBRARY_STRANDS
    rows = []
    names, paths = set(), set()
    for r in readtsv(path):
        sample, mode = r["sample"], r["library_strand"]
        bam = Path(r["bam"]).resolve(strict=True)
        if (not sample or "=" in sample or mode not in LIBRARY_STRANDS or
                sample in names or bam in paths):
            raise ValueError("Duplicate or invalid library "+sample)
        names.add(sample)
        paths.add(bam)
        rows.append((sample,bam,mode))
    if not rows:
        raise ValueError("No libraries")
    return rows


def _open_worker(cfg, opts):
    global _support, _cfg
    _cfg = cfg
    _support = Support(cfg,**opts)


def _worker(task):
    return analyze(*task,_support,_cfg)


class Stream:
    def __init__(self,stack,path):
        self.out = csv.writer(stack.enter_context(path.open("x",encoding="utf8",newline="")),
                              delimiter="\t",lineterminator="\n")
        self.cols = []
        stack.callback(self.end)

    def end(self):
        if not self.cols:
            self.out.writerow(["event_id"])

    def add(self,row):
        if not self.cols:
            self.cols = list(row)
            self.out.writerow(self.cols)
        if row.keys() != set(self.cols):
            raise ValueError(f"Unexpected field change {row.keys() ^ set(self.cols)}")
        self.out.writerow([encoded(row[k]) for k in self.cols])


def evidence(args, st):
    workers = getattr(args,"workers",1)
    if not 1 <= workers <= min(20,int(os.getenv("LSB_DJOB_NUMPROC","20"))):
        raise ValueError("Exceeded worker budget")
    paths = {k:list(getattr(args,k)) for k in ("sj","full","bam","domains")}
    modes = getattr(args,"library_strand",None)
    if getattr(args,"libraries",None):
        if paths["bam"] or paths["sj"] or modes:
            raise ValueError("Provide the library table alone for BAM evidence")
        st.record(args.libraries)
        records = libraries(args.libraries)
        paths["bam"] = [f"{s}={p}" for s,p,_ in records]
        modes = {s:m for s,_,m in records}
    files = [Path(x.split("=",1)[-1]).resolve(strict=True) for group in paths.values() for x in group]
    bams = [Path(x.split("=",1)[-1]).resolve(strict=True) for x in paths["bam"]]
    for p in bams:
        files.append(next(x for x in (Path(str(p)+".bai"),p.with_suffix(".bai"),
                                     Path(str(p)+".csi"),p.with_suffix(".csi")) if x.is_file()))
    files = list(dict.fromkeys(files))
    stamps = {p:(p.stat().st_size,p.stat().st_mtime_ns) for p in files}
    with ThreadPoolExecutor(max_workers=min(4,workers)) as pool:
        list(pool.map(st.record,files))
    hashes = {p:st.files[p]["sha256"] for p in files}
    if getattr(args,"libraries",None) and len({hashes[p] for p in bams}) != len(bams):
        raise ValueError("Duplicate BAM under different samples")
    st.params.update(evidence_files=paths,library_strand=modes or st.cfg["transcript"]["library_strand"],
                     workers=workers)
    opts = dict(**paths,library_strand=modes,input_digests=hashes)
    scan = st.previous(args.scan,"scan.json")
    projections = projection_rows(st,args.project,digest(Path(args.scan)/"scan.json"),scan["events"])
    tasks = zip(scan["events"],projections,strict=True)
    with ExitStack() as stack:
        if workers == 1:
            sup = Support(st.cfg,**opts)
            stack.callback(sup.close)
            results = (analyze(e,p,sup,st.cfg) for e,p in tasks)
        else:
            pool = stack.enter_context(multiprocessing.get_context("fork").Pool(
                workers,initializer=_open_worker,initargs=(st.cfg,opts)))
            results = pool.imap(_worker,tasks,chunksize=12)
        features = []
        tables = {k:Stream(stack,st.out/(k+".tsv")) for k in
                  ("junctions","domains","review_auxiliary","orf_checks","sample_support")}
        out = stack.enter_context((st.out/"evidence.json").open("x",encoding="utf8"))
        out.write("[")
        for i,(obj,j,d,o) in enumerate(results):
            eid = obj["f"]["event_id"]
            if eid != scan["events"][i]["event_id"]:
                raise ValueError("Event mismatch")
            for m in obj["models"]:
                for sample in m.pop("sample_rows",[]):
                    tables["sample_support"].add(dict(event_id=eid,**sample))
            if i:
                out.write(",\n")
            json.dump(obj,out,ensure_ascii=False,separators=(",",":"))
            features.append(obj["f"])
            for row in j:
                tables["junctions"].add(row)
            for row in d:
                tables["review_auxiliary" if row["status"]=="auxiliary" else "domains"].add(row)
            for row in o:
                tables["orf_checks"].add(row)
            if (i+1)%100==0:
                print("audited",i+1,flush=True)
        out.write("]\n")
    table(st.out/"features.tsv",features)
    if any((p.stat().st_size,p.stat().st_mtime_ns)!=stamp for p,stamp in stamps.items()):
        raise ValueError("Evidence changed while processing")
