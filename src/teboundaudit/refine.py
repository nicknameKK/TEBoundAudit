"""Partition scan components on evidence from the original, isolated projections.

Child windows and repeat masks are computed from the scan. By default alignments
are inherited. Optional targeted reprojection never changes component membership.
"""
from collections import defaultdict
from contextlib import ExitStack
import csv
import json
from pathlib import Path
import re
import shutil

from .common import (attrs, digest, encoded, event_id, gaps, intersect, length, load,
                     open_text, readtsv, seqpart, table, union)
from .features import hits_for, projection_rows
from .loci import REJECT_COLUMNS
from .reproject import comparison, eligible, rerun_windows


EVENT_FIELDS = ("event_id", "sample_id", "assembly_id", "seqid", "start0", "end0", "strand",
                "gene_ids", "window_id", "intergene_gaps_bp", "intervening_te_bp", "n_gap_bp")
EDGE_FIELDS = ("parent_event_id", "seqid", "strand", "left_gene_id", "right_gene_id",
               "start0", "end0", "te_bp", "n_gap_bp", "keep", "reason", "shared_refs",
               "bridge_hit_ids", "left_anchors", "right_anchors", "left_event_id", "right_event_id")


def key_for(refhash, parent, group):
    members = [[g["id"],g["a"],g["b"]] for g in group]
    return event_id(refhash,parent["seqid"],parent["strand"],members)


def n_runs(parent, start, end, cfg):
    return [[start + m.start(), start + m.end()] for m in
            re.finditer("N+",seqpart(parent,start,end),re.I)
            if len(m.group()) >= cfg["scan"]["min_gap_n_run_bp"]]


def partition(parent, projection, cfg):
    """Cut unsupported *adjacent* edges in transcription order, including on minus."""
    if projection["event_id"] != parent["event_id"]:
        raise ValueError("Projection and parent differ")
    genes = parent["genes"]
    if (not genes or parent["gene_ids"] != [g["id"] for g in genes] or
            len(set(parent["gene_ids"])) != len(genes)):
        raise ValueError("Invalid parent membership")
    if len(genes) == 1:
        return [genes],[]
    trusted,_ = hits_for(parent,projection["hits"],cfg)
    minimum = cfg["homology"]["min_anchor_aa"]
    support = defaultdict(list)
    lengths = {}
    for h in trusted:
        if lengths.setdefault(h["ref"],h["L"]) != h["L"]:
            raise ValueError("Inconsistent length for one host reference")
        for g in genes:
            for t in g["transcripts"]:
                q = h["segments"][t["id"]]
                if q:
                    support[g["id"]].append(dict(transcript_id=t["id"],hit_id=h["hit_id"],
                                                  ref=h["ref"],anchor_aa=length(q),query_intervals=q))
    groups, edges = [[genes[0]]], []
    for left,right in zip(genes,genes[1:]):
        up,down = support[left["id"]],support[right["id"]]
        a,b = ((left["b"],right["a"]) if parent["strand"] == "+"
               else (right["b"],left["a"]))
        if a >= b:
            raise ValueError("Parent genes not ordered and separated")
        refs = [{r["ref"] for r in records if r["anchor_aa"] >= minimum} for records in (up,down)]
        shared = sorted(refs[0] & refs[1])
        # A true crossing alignment needs assigned residues on each side. Merely
        # spanning the genomic interval (e.g. in an intron) is insufficient.
        # Short flanks may retain an edge, never relax the final split gate.
        bridges = sorted({r["hit_id"] for r in up} & {r["hit_id"] for r in down})
        keep = bool(shared or bridges)
        reason = ("shared_and_bridge" if shared and bridges else "shared_reference" if shared
                  else "single_projection_bridge" if bridges else "no_shared_reference_or_bridge")
        edges.append(dict(parent_event_id=parent["event_id"],seqid=parent["seqid"],strand=parent["strand"],
                          left_gene_id=left["id"],right_gene_id=right["id"],start0=a,end0=b,
                          te_bp=length(intersect([[a,b]],parent["te"])),
                          n_gap_bp=length(n_runs(parent,a,b,cfg)),keep=keep,reason=reason,
                          shared_refs=shared,bridge_hit_ids=bridges,left_anchors=up,right_anchors=down))
        if not keep:
            groups.append([])
        groups[-1].append(right)
    return groups,edges


def child_event(parent, group, refhash, cfg):
    """Use the exact scan conventions, retaining even a now-isolated gene."""
    eid = key_for(refhash,parent,group)
    ids = [g["id"] for g in group]
    start,end = min(g["a"] for g in group),max(g["b"] for g in group)
    flank,pad = (cfg["scan"][k] for k in ("te_flank_bp","projection_pad_bp"))
    l = max(parent["offset"],start-pad)
    r = min(parent["offset"] + len(parent["dna"]),end+pad)
    if not l <= start < end <= r:
        raise ValueError("Gene outside parent window")
    near = [row for row in parent["repeats"] if row[0] < end+flank and row[1] > start-flank]
    te = union(row[:2] for row in near if row[4])
    uncertain = union(row[:2] for row in near if not row[4])
    siblings = [[g["a"],g["b"],g["id"]] for g in parent["genes"] if g["id"] not in ids]
    others = sorted(row for row in parent["others"] + siblings if row[0] < r and row[1] > l)
    inter = gaps(sorted([g["a"],g["b"]] for g in group))
    if parent["strand"] == "-":
        inter.reverse()
    runs = n_runs(parent,start,end,cfg)
    child = dict(event_id=eid,sample_id=parent["sample_id"],assembly_id=parent["assembly_id"],
                 seqid=parent["seqid"],start0=start,end0=end,strand=parent["strand"],
                 gene_ids=ids,window_id=eid,intergene_gaps_bp=[b-a for a,b in inter],
                 intervening_te_bp=[length(intersect([d],te)) for d in inter],n_gap_bp=length(runs),
                 genes=group,offset=l,dna=seqpart(parent,l,r),others=others,te=te,
                 uncertain=uncertain,repeats=near,parent_event_id=parent["event_id"],
                 parent_window_id=parent["window_id"])
    return child,runs


def inherit_projection(parent, child, projection, cfg):
    """Remap overlapping alignments, without trimming or joining them."""
    H = cfg["homology"]
    pid,eid = parent["event_id"],child["event_id"]
    transcripts = [t for g in child["genes"] for t in g["transcripts"]]
    siblings = [g for g in parent["genes"] if g["id"] not in child["gene_ids"]]
    sibling_cds = union(x for g in siblings for t in g["transcripts"] for x in t["cds"])
    offset,end = child["offset"],child["offset"]+len(child["dna"])
    neighbor = bool(projection.get("off_locus",False))
    retained, lineage, seen = [], [], set()
    for h in projection["hits"]:
        old = h["hit_id"]
        if h.get("event_id",pid) != pid or old in seen:
            raise ValueError("Duplicate or misplaced parent projection")
        seen.add(old)
        a,b = h["cds"][0][0],h["cds"][-1][1]
        new = None
        if h["strand"] != child["strand"]:
            state = "opposite_strand"
        elif not any(intersect(h["cds"],t["cds"]) for t in transcripts):
            state = "other_locus"
            if h["identity"] >= H["min_aa_identity"] and length(h["query"]) >= H["min_anchor_aa"]:
                neighbor = True
        elif intersect(h["cds"],sibling_cds):
            # Crossing a cut through an unrelated member cannot repair this child.
            state,neighbor = "sibling_competition",True
        elif min(a,h.get("a",a)) < offset or max(b,h.get("b",b)) > end:
            state,neighbor = "outside_child_window",True
        else:
            state = "retained"
            new = old if eid == pid else eid+"."+old.removeprefix(pid+".")
            segments = {t["id"]:h["segments"][t["id"]] for t in transcripts}
            retained.append(dict(h,event_id=eid,hit_id=new,segments=segments,
                                 parent_event_id=pid,parent_hit_id=old))
        lineage.append(dict(parent_event_id=pid,event_id=eid,parent_hit_id=old,hit_id=new,
                            ref=h["ref"],state=state,start0=a,end0=b,
                            parent_offset0=parent["offset"],child_offset0=offset))
    if len({h["hit_id"] for h in retained}) != len(retained):
        raise ValueError("Duplicate refined hit ID")
    # Preserve parent completeness/caps, including independent core checks.
    # There was no separate search of any new child window.
    result = dict(projection, event_id=eid,hits=retained,off_locus=neighbor,
                  aligned_hits=len(retained),parent_event_id=pid,parent_window_id=parent["window_id"],
                  parent_offset0=parent["offset"],projection_scope="inherited_parent_window")
    return result,lineage


def scan_tables(child,runs,writers):
    rec = {k:child[k] for k in EVENT_FIELDS}
    writers["events"](rec)
    writers["windows"](dict(rec,offset=child["offset"],end=child["offset"]+len(child["dna"])))
    for x,y in runs:
        writers["gaps"](dict(event_id=child["event_id"],start0=x,end0=y))
    for g in child["genes"]:
        for t in g["transcripts"]:
            writers["models"](dict(event_id=child["event_id"],gene_id=g["id"],transcript_id=t["id"],
                                   cds=t["cds"],phases=t["phases"],exons=t["exons"],scope=t["scope"]))
            for a,b,rid,cls,confirmed in child["repeats"]:
                row = dict(event_id=child["event_id"],transcript_id=t["id"],repeat_id=rid,
                           classification=cls,confirmed_te=confirmed,start0=a,end0=b)
                for key,blocks in (("exon",t["exons"]),("cds",t["cds"]),("intron",gaps(t["exons"]))):
                    row[key+"_bp"] = [length(intersect([seg],[[a,b]])) for seg in blocks]
                writers["te_overlaps"](row)


def writer(stack,out,name,fields):
    handle = stack.enter_context((out/(name+".tsv")).open("x",encoding="utf8",newline=""))
    w = csv.writer(handle,delimiter="\t",lineterminator="\n")
    w.writerow(fields)
    return lambda row: w.writerow([encoded(row[k]) for k in fields])


MOVED = "outside_te_window_after_refinement"
OWNER_FIELDS = ("gene_id","scope","reason","event_id","parent_event_id","seqid","strand","start0","end0")


def child_scope(child):
    """Uncertain repeats remain in scope. A discarded edge alone is not a repeat."""
    return MOVED if len(child["gene_ids"]) == 1 and not child["repeats"] else "candidate"


def previous_ownership(src,refhash,st):
    """Recover coordinates omitted from legacy excluded.tsv via its verified GFF3."""
    path = src/"excluded.tsv"
    if not path.is_file():
        return {}
    st.record(path)
    rows = list(readtsv(path))
    if not rows:
        return {}
    requested = {r["gene_id"]:r["reason"] for r in rows}
    if len(requested) != len(rows):
        raise ValueError("Duplicate excluded gene")
    parameters = load(src/"PARAMETERS.json")
    options = parameters["options"]
    source = Path(options["genes"])
    if not source.is_absolute():
        source = src.parent/source
    source = source.resolve(strict=True)
    manifest = src/"INPUT_MANIFEST.tsv"
    st.record(source,manifest)
    expected = {r["path"]:r["sha256"] for r in readtsv(manifest)}
    if expected.get(str(source)) != st.files[source]["sha256"]:
        raise ValueError("GFF3 differs from the original scan manifest")
    ownership = {}
    with open_text(source) as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if (len(fields)!=9 or fields[2].lower()!="gene" or
                    (options.get("seqid") and fields[0]!=options["seqid"])):
                continue
            gid = attrs(fields[8]).get("ID")
            if gid not in requested:
                continue
            if gid in ownership:
                raise ValueError(f"Ambiguous excluded gene {gid}")
            seq,strand,a,b = fields[0],fields[6],int(fields[3])-1,int(fields[4])
            eid = event_id(refhash,seq,strand,[[gid,a,b]])
            ownership[gid] = dict(gene_id=gid,scope=requested[gid],reason=requested[gid],event_id=eid,
                                  parent_event_id=None,seqid=seq,strand=strand,start0=a,end0=b)
    if ownership.keys() != requested.keys():
        raise ValueError("Could not trace all excluded genes to the scanned annotation")
    return ownership


def refine(args,st):
    src,project = Path(args.scan),Path(args.project)
    scan = st.previous(src,"scan.json")
    scan_sha = digest(src/"scan.json")
    parents = scan["events"]
    rows = projection_rows(st,project,scan_sha,parents)
    refhash = scan["genome_sha256"]
    reproject = bool(getattr(args,"reproject",False))
    st.params.update(parent_scan_sha256=scan_sha,edge_order="transcription_5prime_to_3prime",
                     projection_scope="targeted_reprojection" if reproject else "inherited_parent_window",
                     parent_count=len(parents),reproject=reproject,
                     selection="confirmed TE, complete parent search, no local hit, off-locus competition")
    rejected = src/"rejected_models.tsv"
    if rejected.is_file():
        st.record(rejected)
        shutil.copyfile(rejected,st.out/rejected.name)
    else:
        table(st.out/rejected.name,[],REJECT_COLUMNS)
    ownership = previous_ownership(src,refhash,st)
    excluded_ids = {r["event_id"] for r in ownership.values()}
    prior_excluded = len(ownership)
    if len(excluded_ids) != prior_excluded:
        raise ValueError("Nonunique original excluded event IDs")
    tables = {
        "events":EVENT_FIELDS, "windows":(*EVENT_FIELDS,"offset","end"),
        "edges":EDGE_FIELDS,"gaps":("event_id","start0","end0"),
        "models":("event_id","gene_id","transcript_id","cds","phases","exons","scope"),
        "te_overlaps":("event_id","transcript_id","repeat_id","classification","confirmed_te",
                       "start0","end0","exon_bp","cds_bp","intron_bp"),
        "hit_lineage":("parent_event_id","event_id","parent_hit_id","hit_id","ref","state","start0",
                       "end0","parent_offset0","child_offset0"),
        "lineage":("parent_event_id","event_id","parent_gene_ids","gene_ids","seqid","strand",
                   "start0","end0","parent_window_id","window_id","parent_offset0","offset",
                   "local_repeat_state","projection_status","off_locus","retained_hits","scope",
                   "projection_scope"),
    }
    components, ids, pending, selected = set(),set(),[],[]
    edge_count,cut_count = 0,0
    with ExitStack() as stack:
        writers = {name:writer(stack,st.out,name,fields) for name,fields in tables.items()}
        fa = stack.enter_context((st.out/"windows.fa").open("x"))
        with (st.out/"scan.json").open("x",encoding="utf8") as sfile:
            sfile.write('{"events":[')
            for parent,pr in zip(parents,rows,strict=True):
                pid = parent["event_id"]
                if pid != key_for(refhash,parent,parent["genes"]):
                    raise ValueError(f"Invalid parent event identity {pid}")
                groups,edges = partition(parent,pr,st.cfg)
                for group in groups:
                    child,runs = child_event(parent,group,refhash,st.cfg)
                    eid = child["event_id"]
                    if (eid in components or eid in excluded_ids or
                            any(gid in ownership for gid in child["gene_ids"])):
                        raise ValueError("Duplicate refined event or gene ownership")
                    scope = child_scope(child)
                    components.add(eid)
                    for gene in group:
                        gid = gene["id"]
                        ownership[gid] = dict(gene_id=gid,scope=scope,event_id=eid,parent_event_id=pid,
                                              reason=scope if scope!= "candidate" else None,
                                              seqid=child["seqid"],strand=child["strand"],
                                              start0=gene["a"],end0=gene["b"])
                    entry,mapping = inherit_projection(parent,child,pr,st.cfg)
                    for row in mapping:
                        writers["hit_lineage"](row)
                    state = "confirmed" if child["te"] else "uncertain_only" if child["uncertain"] else "none"
                    metadata = {k:child[k] for k in tables["lineage"] if k in child}
                    metadata.update(parent_gene_ids=parent["gene_ids"],parent_offset0=parent["offset"],
                                    local_repeat_state=state,scope=scope)
                    choose = scope == "candidate" and eligible(child,entry)
                    pending.append((metadata,entry,choose))
                    if scope != "candidate":
                        continue
                    if choose and reproject:
                        selected.append(child)
                    scan_tables(child,runs,writers)
                    print(">"+eid,child["dna"],sep="\n",file=fa)
                    if ids:
                        sfile.write(",\n")
                    json.dump(child,sfile,separators=(",",":"))
                    ids.add(eid)
                for edge in edges:
                    edge["left_event_id"] = ownership[edge["left_gene_id"]]["event_id"]
                    edge["right_event_id"] = ownership[edge["right_gene_id"]]["event_id"]
                    if edge["keep"] != (edge["left_event_id"] == edge["right_event_id"]):
                        raise ValueError("Inconsistent partition")
                    writers["edges"](edge)
                    edge_count += 1
                    cut_count += int(not edge["keep"])
            sfile.write('],"species":'+json.dumps(scan["species"])+',"genome_sha256":'+json.dumps(refhash)+'}\n')
        if (len(ownership) != prior_excluded+sum(len(p["genes"]) for p in parents)
                or len(components) != len(parents)+cut_count):
            raise ValueError("Refinement did not conserve membership")
        all_genes = sorted(ownership.values(),key=lambda r:(r["seqid"],r["start0"],r["end0"],r["gene_id"]))
        excluded = [r for r in all_genes if r["scope"] != "candidate"]
        if (len(excluded) != prior_excluded+len(components)-len(ids)
                or any((r["event_id"] in ids) != (r["scope"] == "candidate") for r in all_genes)):
            raise ValueError("Audit and exclusion scopes overlap or lose records")
        table(st.out/"gene_ownership.tsv",all_genes,OWNER_FIELDS)
        table(st.out/"excluded.tsv",excluded,OWNER_FIELDS)
        # projection_rows has verified every shard and their common query hash.
        first = project/st.params["project_shards"][0] if st.params.get("project_shards") else project
        query_sha = load(first/"project.json").get("query_sha256")
        prov = first/"reference_provenance.tsv"
        if prov.is_file():
            st.record(prov)
            shutil.copyfile(prov,st.out/prov.name)
            with prov.open(encoding="utf8") as f:
                recorded = next(csv.DictReader(f,delimiter="\t"))["clean_sha256"]
            if query_sha and query_sha != recorded:
                raise ValueError("Host library provenance disagrees with projection")
            query_sha = recorded
        refined_sha = digest(st.out/"scan.json")
        table(st.out/"reprojection_selection.tsv",[
            dict(event_id=old["event_id"],scope=meta["scope"],eligible=choose,
                 parent_event_id=old["parent_event_id"],old_status=old["status"],
                 local_repeat_state=meta["local_repeat_state"],old_off_locus=old["off_locus"],
                 old_aligned_hits=len(old["hits"])) for meta,old,choose in pending])
        st.params.update(selection_sha256=digest(st.out/"reprojection_selection.tsv"),
                         eligible_windows=sum(choose for _,_,choose in pending),
                         reprojected_windows=len(selected),core_rechecks=0)
        updates = rerun_windows(args,st,scan,query_sha,selected) if reproject else {}
        changes = []
        with (st.out/"project.json").open("x",encoding="utf8") as pfile:
            pfile.write('{"scan_sha256":'+json.dumps(refined_sha)+',"query_sha256":'+json.dumps(query_sha)+',"events":[')
            written = 0
            for meta,old,choose in pending:
                eid = old["event_id"]
                entry = updates.get(eid,old)
                if (eid in updates) != (reproject and choose):
                    raise ValueError("Reprojection roster mismatch")
                changes.append(comparison(meta["scope"],old,entry,choose,eid in updates))
                writers["lineage"](dict(meta,projection_status=entry["status"],off_locus=entry["off_locus"],
                                        retained_hits=len(entry["hits"]),projection_scope=entry["projection_scope"]))
                if eid not in ids:
                    continue
                if written:
                    pfile.write(",\n")
                json.dump(entry,pfile,separators=(",",":"))
                written += 1
            if written != len(ids):
                raise ValueError("Projection and final scan count differ")
            pfile.write("]}\n")
        table(st.out/"reprojection.tsv",changes)
    st.params.update(refined_scan_sha256=refined_sha,query_sha256=query_sha,
                     refined_count=len(ids),component_count=len(components),gene_count=len(ownership)-len(excluded),
                     total_genes=len(ownership),prior_excluded=prior_excluded,
                     excluded_after_refinement=len(components)-len(ids),edge_count=edge_count,cut_count=cut_count)
