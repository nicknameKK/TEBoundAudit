"""Post-decision review of proposed CDS. Counts never feed host ranking."""
from collections import Counter, defaultdict
from .common import gaps, length, intersect, minus, union
from .support import read_strand, _aligned, splice_competition


def geometry(obj, hit):
    old = union(x for m in obj["models"] for x in m["cds"])
    new = hit["cds"]
    added = minus(new,old)
    te = intersect(added,obj["te"])
    between = intersect(gaps(sorted(obj["member_ranges"])),obj["te"])
    subtype = None
    if len(obj["f"]["gene_ids"]) > 1:
        subtype = ("repeat_masked_exon_split" if intersect(new,between)
                   else "intronic_te_split" if between and not minus(between,gaps(new))
                   else "split_te_unresolved")
    return dict(split_subtype=subtype, draft_added_bp=length(added),draft_lost_bp=length(minus(old,new)),
                draft_added_te_bp=length(te),draft_added_te_intervals0=te,
                draft_te_in_intron_bp=length(intersect(between,gaps(new))),
                draft_review="HOLD_TE_OVERLAP" if te else "REVIEW_ONLY",draft_rna_samples=[])


def read_features(handle, seqid, strand, mode, cds, cfg):
    """Collect fragment-local blocks. An insert between mates cannot cross a boundary."""
    pairs = defaultdict(list)
    denied = set()
    for r in handle.fetch(seqid,cds[0][0],cds[-1][1]):
        if (r.flag & 0xF04 or r.mapping_quality < cfg["min_bam_mapq"] or
                (r.has_tag("NH") and r.get_tag("NH")!=1) or r.query_name in (None,"*")):
            continue
        name = r.query_name
        if read_strand(r,mode) not in (strand,"."):
            denied.add(name)
            continue
        pairs[name].append(_aligned(r.reference_start,r.cigartuples or (),cfg["min_anchor_bp"]))
    for name,alignments in pairs.items():
        if name not in denied:
            yield ([x for blocks,_ in alignments for x in blocks],
                   {x for _,links in alignments for x in links})


def assess(obj, hit, sample, fragments, cfg):
    """Require same-sample support at all changed junctions and within-exon edges.

    Terminal RNA coverage cannot locate a coding start or stop. A minority
    alternative supported at a replaced splice is retained as an explicit caveat.
    """
    f = obj["f"]
    cds = hit["cds"]
    old = union(s for m in obj["models"] for s in m["cds"])
    added = minus(cds,old)
    te = intersect(added,obj["te"])
    original = {tuple(g) for m in obj["models"] for g in gaps(m["cds"])}
    projected = [tuple(g) for g in gaps(cds)]
    motifs = dict(zip(projected,hit["motifs"][::1 if f["strand"]=="+" else -1],strict=True))
    novel = sorted(set(projected)-original)
    lost = sorted(original-set(projected))
    terminal = bool(added and (added[0][0] < old[0][0] or added[-1][1] > old[-1][1]))
    edges = sorted({x for ab in added+te for x in ab if any(a<x<b for a,b in cds)})
    depth, links, cross = Counter(),Counter(),Counter()
    anchor = cfg["min_anchor_bp"]
    threshold = cfg["min_unique_reads_per_junction"]
    for blocks,splice in fragments:
        links.update(splice)
        for x in edges:
            if any(a<=x-anchor and b>=x+anchor for a,b in blocks):
                cross[x] += 1
        for a,b in intersect(blocks,added):
            depth.update(range(a,b))
    def coverage(ranges,n):
        return sum(depth[x]>=n for a,b in ranges for x in range(a,b))
    alternatives = splice_competition(links,original,projected,novel,min_reads=threshold,
                                      min_fraction=cfg["min_alt_junction_ratio"],suspect_intervals=te,
                                      locus_span=(min(old[0][0],cds[0][0]),max(old[-1][1],cds[-1][1])))
    third = [v for v in alternatives if v["conflict"]]
    reasons = []
    if third:
        reasons.append("third_splice_competition")
    if terminal:
        reasons.append("terminal_cds_not_resolved_by_rna")
    if not novel or not all(motifs[j] in cfg["canonical"] and links[j]>=threshold for j in novel):
        reasons.append("novel_junctions_unconfirmed")
    if any(links[j]>=threshold for j in lost):
        reasons.append("competing_original_splice")
    if any(cross[x]<threshold for x in edges):
        reasons.append("within_exon_edge_unconfirmed")
    if coverage(added,threshold)<length(added):
        reasons.append("added_sequence_undercovered")
    return dict(event_id=f["event_id"],genes=f["gene_ids"],sample=sample,seqid=f["seqid"],
                strand=f["strand"],novel_junctions0=novel,novel_motifs=[motifs[j] for j in novel],
                novel_reads=[links[j] for j in novel],replaced_junctions0=lost,
                original_reads=[links[j] for j in lost],edges0=edges,crossing_reads=[cross[x] for x in edges],
                added_bp=length(added),added_covered_bp=coverage(added,1),added_bp_at_threshold=coverage(added,threshold),
                added_te_bp=length(te),te_covered_bp=coverage(te,1),te_bp_at_threshold=coverage(te,threshold),
                terminal=terminal,supported=not reasons,limitations=reasons,
                third_conflict_count=len(third),third_junctions=alternatives,
                draft_support_reads=[links[j] for j in novel])


def review(obj,hit,handles,cfg):
    fields = geometry(obj,hit)
    rows = []
    f = obj["f"]
    for sample,h,mode in handles:
        scope = union(hit["cds"]+[s for m in obj["models"] for s in m["cds"]])
        frags = read_features(h,f["seqid"],f["strand"],mode,scope,cfg)
        r = assess(obj,hit,sample,frags,cfg)
        r["library_strand"] = mode
        rows.append(r)
        if r["supported"]:
            fields["draft_rna_samples"].append(sample)
    if fields["draft_rna_samples"] and fields["draft_added_te_bp"]:
        fields["draft_review"] = "RNA_SUPPORTED_RECOVERY"
    return fields,rows
