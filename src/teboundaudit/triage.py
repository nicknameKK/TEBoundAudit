"""Conservative mutually exclusive decisions. No reference to scenario or truth."""
from urllib.parse import quote
from contextlib import ExitStack
from pathlib import Path
from .draft import review
from .support import Support, original_splice_checks, sj_splice_rows
from .common import digest, load
from .common import DATA, dump, gaps, length, intersect, readtsv, table

ABSTAIN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
SWALLOW = "TE_SWALLOWED_EXON"
SPLIT = "TE_SPLIT_GENE"
TRUNC = "MASKING_TRUNCATED_GENE"
PURE = "PURE_TE_MISANNOTATED_AS_GENE"
TRUE = "GENUINE_TE_EXONIZATION"
CLEAN = "CLEAN_INTACT_BOUNDARY"


def split_pass(f, cfg):
    c = cfg["split"]
    return (f["single_projection_bridge"] and f["ordered_n_to_c"]
            and f["min_segment_aa"] >= cfg["homology"]["min_anchor_aa"]
            and min(f["member_query_coverage"]) >= c["min_segment_query_fraction"]
            and f["max_shorter_overlap"] <= c["max_shorter_segment_overlap"]
            and f["union_query_coverage"] >= c["min_union_query_fraction"]
            and f["coverage_gain"] >= c["min_gain_fraction"]
            and f["max_query_gap_fraction"] <= c["max_intersegment_query_gap"]
            and f["end_missing"] <= c["max_uncovered_end_fraction"])


def domain_pass(m, c):
    return m["domain_aa"] >= c["min_domain_aa"] or m["domain_fraction"] >= c["min_domain_fraction"]


def exonization_tag(model, overlap):
    """Describe a protected exon, never use the description for classification.

    best is selected only from trusted, same-strand, CDS-anchored hits
    (features.hits_for and analyze). Missing evidence differs from zero overlap.
    """
    cov = model.get("suspect_cov")
    if model.get("best") and cov is not None:
        if cov <= overlap["max_host_coverage_of_suspect"]:
            return "lineage_specific_te_exonization"
        if cov >= 0.50:
            return "conserved_host_or_ancient_te_exon"
    return "supported_coding_exon"


def _decide_context(obj, cfg):
    """Apply the frozen rules to one transcript from each gene."""
    f, ms = obj["f"],obj["models"]
    c, s, h, r = (cfg[k] for k in ("overlap","split","homology","recovery"))
    flags = []
    whole_dom = any(m["strong"] and m["frac"] >= c["pure_cds_fraction"] for m in ms)
    dom = whole_dom or any(m["strong"] and m["domain_aa"]>0 for m in ms)
    supported = [m["transcript_state"] == "supported" and bool(m["suspects"]) and m["anchor"]
                 and m["orf"]["complete"] and m["canonical"] for m in ms]
    weak = any(m["transcript_state"] == "weak_positive" for m in ms)
    veto = any(m["disallow_purge"] for m in ms)
    if dom:
        flags.append("domestication_guard")
    if weak:
        flags.append("weak_positive")
    if any(supported):
        flags.append("independent_chain")
    if obj["competing"]:
        flags.append("competing_hits")
    if f["n_gap_bp"] or any(m["any_N"] for m in ms):
        flags.append("assembly_gap")
    if veto:
        flags.append("transcript_veto")
    def emit(label, reason=None, tag=None, draft=None):
        return dict(label=label,reason_code=reason,mechanism_tag=tag,protected=bool(dom or weak or veto or any(supported)),
                    evidence_flags=flags,fix_id=None),draft
    def abstain(reason):
        return emit(ABSTAIN,reason)
    if "assembly_gap" in flags:
        return abstain("assembly_n_gap_in_locus")
    if whole_dom:
        return abstain("te_domestication_conflict")
    if any(m["conflict"] for m in ms):
        return abstain("homology_transcript_conflict")
    if any(supported):
        if len(f["gene_ids"])>1:
            return abstain("ambiguous_paralog_or_tandem_split")
        return emit(TRUE,tag=exonization_tag(ms[0],c))
    if dom:
        return abstain("te_domestication_conflict")
    if weak:
        return abstain("weak_positive")
    if veto:
        return abstain("homology_transcript_conflict")
    if not obj["has_te"]:
        return abstain("repeat_class_unresolved" if f.get("te_ids",True) else "no_repeat_after_refinement")
    if f["projection_status"] != "complete":
        return abstain("projection_unresolved")
    intact = all(m["strong"] and m["agrees"] and m["canonical"] and m["orf"]["complete"]
                 and m["projected_ok"] and not m["suspects"] for m in ms)
    if len(f["gene_ids"]) > 1:
        tm = obj["tandem"]
        if (intact and len(ms)==2 and obj["distinct"] and tm
                and tm["max_shorter_overlap"]>=s["min_tandem_overlap"]
                and min(tm["member_query_coverage"])>=h["strong_query_fraction"]):
            return emit(CLEAN,tag="tandem_intact")
        if (obj["competing"] or obj["distinct"] or obj.get("rival_pair") or not obj["bridge_ok"]
                or any(m["suspects"] or m["domain_aa"] for m in ms)):
            return abstain("ambiguous_paralog_or_tandem_split")
        bridge = obj["bridge"]
        if split_pass(f,cfg) and not intersect(bridge["cds"],[g[:2] for g in obj["others"]]):
            return emit(SPLIT,tag="ordered_protein_bridge",draft=bridge)
        if (f["ordered_n_to_c"] and f["max_shorter_overlap"] <= s["max_shorter_segment_overlap"]
                and s["gray_gain_floor"]<=f["coverage_gain"]<s["min_gain_fraction"]):
            return abstain("gray_zone_overlap_or_coverage")
        return abstain("ambiguous_paralog_or_tandem_split")

    m = ms[0]
    if obj["competing"]:
        return abstain("ambiguous_paralog_or_tandem_split")
    if intact:
        return emit(CLEAN,tag="intronic_te" if sum(f["intron_te_bp"]) else "nearby_te")
    hit = m["best"]
    has_domain = domain_pass(m,c)
    pure = m["frac"]>=c["pure_cds_fraction"] and has_domain and not obj["any_host"]
    if pure and not m["anchor"]:
        return emit(PURE,tag="te_coding_model")
    if (m["suspects"] and m["orf"]["complete"] and m["canonical"]
            and m["transcript_state"]!="observable_zero" and (not hit or m["suspect_cov"]<=c["max_host_coverage_of_suspect"])):
        return abstain("te_exon_lacks_transcript_evidence")
    if pure:
        return emit(PURE,tag="te_coding_model")
    good = bool(hit and length(hit["query"])/hit["L"]>=h["strong_query_fraction"] and m["projected_ok"])
    hard = not m["canonical"] or (has_domain and m.get("domain_in_suspect",False))
    swallowed = (m["candidate"] and m["boundary_match"] and good
                 and m["suspect_cov"]<=c["max_host_coverage_of_suspect"] and not m["borrowed"]
                 and (m["transcript_state"]=="observable_zero" or hard))
    recovery = (good and m["added"]>=r["min_added_aa"] and m["gain"]>=r["min_gain_fraction"]
                and f["union_query_coverage"]>=r["min_recovered_query_fraction"]
                and m["te_dist"] is not None and m["te_dist"]<=r["max_te_distance_bp"]
                and not m["domain_aa"] and not m["borrowed"] and not m["suspects"]
                and m["cov"]>=h["min_projected_cds_concordance"]
                and not intersect(m["restore"],m["suspects"]))
    if recovery and swallowed:
        return abstain("multiple_artifact_hypotheses")
    if swallowed:
        flags.append("host_expressed_zero" if m["transcript_state"]=="observable_zero" else "structural")
        return emit(SWALLOW,tag="terminal_te_extension" if m["terminal"] else "internal_te_pseudo_exon",draft=hit)
    if recovery:
        left = m["restore"][0][0] < m["cds"][0][0]
        right = m["restore"][-1][1] > m["cds"][-1][1]
        where = "internal" if not (left or right) else "N" if left == (f["strand"]=="+") else "C"
        return emit(TRUNC,tag=where+"_coding_recovery",draft=hit)
    if m["suspects"] or m["gain"]>=r["gray_gain_floor"]:
        return abstain("gray_zone_overlap_or_coverage")
    return abstain("insufficient_evidence")


def contexts(obj, cfg):
    """Yield one decision input per simultaneous choice of member transcripts."""
    if not obj.get("alternatives"):
        if len(obj["models"]) == len(obj["f"]["gene_ids"]):
            yield obj
            return
        # An old single-gene evidence file contains enough per-model data to
        # replay the decisions. Old clusters lack per-isoform bridge metrics.
        if len(obj["f"]["gene_ids"]) > 1:
            raise ValueError("Run audit-evidence again for multi-isoform clusters")
        for m in obj["models"]:
            f = dict(obj["f"])
            h = m.get("best")
            if h:
                f["union_query_coverage"] = length(h["query"])/h["L"]
            f["intron_te_bp"] = m.get("intron_bp",f.get("intron_te_bp",[]))
            competing = (m.get("margin") is not None and
                         m["margin"] < cfg["homology"]["min_score_margin_fraction"])
            yield dict(obj, models=[m], f=f, competing=m.get("competing",competing),
                       any_host=m.get("any_host",obj.get("any_host",bool(h))))
        return
    by_tid = {m["tid"]:m for m in obj["models"]}
    for group in [obj,*obj["alternatives"]]:
        members = [by_tid[tid] for tid in group["member_tids"]]
        if [m["gid"] for m in members] != obj["f"]["gene_ids"]:
            raise ValueError("Transcript context disagrees with event members")
        f = {**obj["f"], **group["f"]}
        f["intron_te_bp"] = [bp for m in members for bp in m["intron_bp"]]
        yield {**obj, **group, "f": f, "models": members}


def decide(obj, cfg, transcript_rows=None):
    """Aggregate top-level labels. No vote can override a protected isoform."""
    decisions, drafts = [], []
    for index, unit in enumerate(contexts(obj,cfg)):
        res, draft = _decide_context(unit,cfg)
        decisions.append(res)
        drafts.append(draft)
        if transcript_rows is not None:
            members = [m["tid"] for m in unit["models"]]
            for m in unit["models"]:
                h = m.get("best")
                transcript_rows.append(dict(
                    event_id=unit["f"]["event_id"], gene_id=m["gid"], transcript_id=m["tid"],
                    context_index=index, member_transcripts=members, representative_context=index==0,
                    best_hit=h["hit_id"] if h else None, best_hit_order=m.get("hit_order"),
                    projection_ids=unit["f"]["projection_ids"], bridge_ok=unit["bridge_ok"],
                    distinct=unit["distinct"], rival_pair=unit["rival_pair"], tandem=unit["tandem"],
                    projection_status=unit["f"]["projection_status"],
                    query_segments0=unit["f"]["query_segments0"], any_host=unit["any_host"],
                    competing=unit["competing"], **res,
                    draft_hit=draft["hit_id"] if draft else None))
    if len(decisions) == 1:
        return decisions[0],drafts[0]

    aggregate = decisions[0].copy()
    aggregate["protected"] = any(d["protected"] for d in decisions)
    aggregate["evidence_flags"] = sorted({v for d in decisions for v in d["evidence_flags"]})
    labels = {d["label"] for d in decisions}
    if len(labels - {ABSTAIN}) > 1:
        aggregate.update(label=ABSTAIN, reason_code="isoform_conflict", mechanism_tag=None)
        return aggregate,None
    if ABSTAIN in labels:
        # Missing evidence is not a competing boundary. Keep the specific veto.
        aggregate.update(label=ABSTAIN, mechanism_tag=None)
        # Different causes of abstention are compatible. Keep them all in the
        # transcript table and use the existing safety priorities for display.
        priority = ("assembly_n_gap_in_locus", "te_domestication_conflict",
                    "homology_transcript_conflict", "weak_positive", "projection_unresolved",
                    "te_exon_lacks_transcript_evidence", "ambiguous_paralog_or_tandem_split",
                    "multiple_artifact_hypotheses", "gray_zone_overlap_or_coverage",
                    "repeat_class_unresolved", "no_repeat_after_refinement", "insufficient_evidence")
        reasons = {d["reason_code"] for d in decisions}
        aggregate["reason_code"] = next(r for r in priority if r in reasons)
        return aggregate,None
    # The audit coverage is for the representative transcript (context 0).
    # Keep that tag for genuine calls and all individual tags in the detail file.
    if aggregate["label"] != TRUE and len({d["mechanism_tag"] for d in decisions}) > 1:
        aggregate["mechanism_tag"] = None
    if (aggregate["protected"] or not all(drafts) or
            any(d["cds"] != drafts[0]["cds"] for d in drafts[1:])):
        return aggregate,None
    return aggregate,drafts[0]


def eligible_draft(obj,res,hit,cfg):
    return bool(hit and res["label"] in cfg["fixes"]["labels"] and not res["protected"]
                and not obj["competing"] and hit["complete"] and not hit["ptc"] and not hit["fs"]
                and all(m in cfg["transcript"]["canonical"] for m in hit["motifs"])
                and not intersect(hit["cds"],[g[:2] for g in obj["others"]]))


def recovery_candidate(obj,cfg):
    """Use the same structural vetoes and isoform consensus as the actual GFF writer."""
    res,hit = decide(obj,cfg)
    if res["label"] in (TRUNC,SPLIT) and eligible_draft(obj,res,hit,cfg):
        return res["label"],hit
    return None,None


CHIMERA = "reference_chimera_or_split_conflict"
REF_COLUMNS = ["event_id","context_index","gene_id","transcript_id","bridge_ref","ref","hit_id",
               "identity","qcov_on_member","model_cds_coverage","complete","fs","ptc","blocked"]


def bridge_molecules(obj, candidate, full_samples, cfg):
    """Require distinct full-length molecules spanning the entire projected CDS chain."""
    from .support import _covers
    f = obj["f"]
    key = f["seqid"],f["strand"]
    return {name:sorted(ident for ident,chain in sample.full.get(key,{}).items()
                        if _covers(chain,candidate["cds"]))
            for name,sample in (full_samples or {}).items()}


def review_split_refs(obj,res,candidate,rows,cfg,flags,samples,full_samples,ref_rows):
    """Evaluate the veto after structural consensus and same-sample RNA review.

    Do not suppress a structural candidate in the RNA-blind pass. Even one
    decomposable isoform combination can veto an otherwise unanimous merge.
    """
    groups = [(i,g["independent_split_refs"]) for i,g in enumerate([obj,*obj.get("alternatives",[])])
              if g.get("independent_split_refs")]
    if not groups:
        return
    flags.append("independent_split_refs")
    for _,group in groups:
        flags.append("independent_split_refs:"+",".join(r["ref"] for r in group))
    # Pre-existing review required added TE bases for an RNA upgrade. A
    # fully intronic split can also be confirmed by the same strict reads
    # or full molecules, but only for a novel splice across each boundary.
    if candidate and obj["f"].get("recovery_candidate")==SPLIT and res["label"]==SPLIT:
        old = {tuple(j) for m in obj["models"] for j in gaps(m["cds"])}
        novel = {tuple(j) for j in gaps(candidate["cds"])} - old
        between = gaps(sorted(obj["member_ranges"]))
        spans = (len(between)==len(obj["f"]["gene_ids"])-1 and
                 all(any(a<r and b>l for a,b in novel) for l,r in between))
        if spans:
            samples.update({r["sample"]:r["library_strand"] for r in rows if r["supported"]})
            for name,ids in bridge_molecules(obj,candidate,full_samples,cfg).items():
                if len(ids)>=cfg["min_full_length_molecules"]:
                    samples[name] = "full_length"
                    flags.append("full_bridge_molecules:"+name+":"+str(len(ids)))
            if samples:
                res.update(draft_review="RNA_SUPPORTED_RECOVERY",draft_rna_samples=sorted(samples))
                if "HOLD_TE_OVERLAP" in flags:
                    flags.remove("HOLD_TE_OVERLAP")
    blocked = res["label"]==SPLIT and res.get("draft_review")!="RNA_SUPPORTED_RECOVERY"
    if blocked:
        flags.append(CHIMERA)
        res.update(label=ABSTAIN,reason_code=CHIMERA,mechanism_tag=None,protected=True,fix_id=None)
    if ref_rows is not None:
        for index,group in groups:
            ref_rows.extend(dict(event_id=obj["f"]["event_id"],context_index=index,**m,blocked=blocked)
                            for m in group)


def annotate_review(obj,res,draft,handles,cfg,splice_rows=None,sj_samples=None,full_samples=None,ref_rows=None):
    """Report RNA support independently of whether a protected GFF can be emitted."""
    res.update(split_subtype=None, draft_added_bp=None, draft_lost_bp=None,
               draft_added_te_bp=None, draft_added_te_intervals0=None,
               draft_te_in_intron_bp=None, draft_review=None, draft_rna_samples=None)
    flags = list(res["evidence_flags"])
    conflicts = {s for m in obj["models"] for s in m.get("third_conflict_samples",[])}
    split_call = res['label']==SPLIT
    write = eligible_draft(obj,res,draft,cfg)
    candidate = draft if write else obj.get("structural_draft")
    samples, rows = {}, []
    if candidate:
        annotations,rows = review(obj,candidate,handles,cfg["transcript"])
        if annotations["draft_review"]=="RNA_SUPPORTED_RECOVERY" and not obj["f"].get("recovery_candidate"):
            annotations["draft_review"] = "HOLD_TE_OVERLAP"
        res.update(annotations)
        if write and res["split_subtype"]:
            res["mechanism_tag"] = res["split_subtype"]
        if res["draft_review"]=="HOLD_TE_OVERLAP":
            flags.append("HOLD_TE_OVERLAP")
        if res["draft_review"]=="RNA_SUPPORTED_RECOVERY":
            samples = {r["sample"]:r["library_strand"] for r in rows if r["supported"]}
        conflicts.update(r["sample"] for r in rows if r["third_conflict_count"])
        if any("competing_original_splice" in r["limitations"] for r in rows):
            flags.append("competing_original_splice")
        if obj["f"].get("recovery_candidate") in (SPLIT,TRUNC):
            checks = [check for r in rows for check in original_splice_checks(r,cfg["transcript"])]
            if sj_samples:
                for r in sj_splice_rows(obj,candidate,sj_samples):
                    checks.extend(original_splice_checks(r,cfg["transcript"]))
            if splice_rows is not None:
                splice_rows.extend(checks)
            if checks:
                flags.append("competing_original_splice")
            if cfg["transcript"].get("original_splice_veto",True) and any(c["conflict"] for c in checks):
                # A positive sample cannot override disagreement in another sample.
                # Keep draft annotations as evidence even when a prior veto already applies.
                write = False
                flags.append("original_splice_veto")
                res.update(label=ABSTAIN,reason_code="homology_transcript_conflict",
                           mechanism_tag=None,protected=True,fix_id=None)
        if any(t["alt_reads"]>=cfg["transcript"]["min_unique_reads_per_junction"]
               and not t["conflict"] and t["scope"]=="third" for r in rows for t in r["third_junctions"]):
            flags.append("minor_third_splice")
    if split_call:
        review_split_refs(obj,res,candidate if write else None,rows,cfg["transcript"],flags,samples,full_samples,ref_rows)
        if res["label"] != SPLIT:
            write = False
    if conflicts:
        flags.append("third_splice_competition")
    if res["label"]==TRUE:
        for m in obj["models"]:
            if m["transcript_state"]=="supported" and m.get("anchor") and m.get("suspects"):
                samples.update(zip(m["support_samples"],m["support_modes"],strict=True))
    if samples and set(samples.values())=={"unstranded"}:
        flags.append("unstranded_only_support")
    res.update(third_conflict_samples=sorted(conflicts),support_samples=sorted(samples),
               support_modes=[samples[s] for s in sorted(samples)],evidence_flags=list(dict.fromkeys(flags)))
    return write,rows


def write_draft(f,hit,out,review_state="REVIEW_ONLY"):
    prefix = "review_"+f["event_id"]
    start,end = hit["cds"][0][0]+1,hit["cds"][-1][1]
    def add(kind,a,b,phase,attributes):
        print(f["seqid"],"TEBoundAudit",kind,a,b,".",f["strand"],phase,attributes,sep="\t",file=out)
    origin = ",".join(quote(x,safe="._-") for x in f["gene_ids"])
    add("gene",start,end,".",f"ID={prefix};Derives_from={origin};event_id={f['event_id']};status=review_only;draft_review={review_state}")
    add("mRNA",start,end,".",f"ID={prefix}.t;Parent={prefix}")
    n = 0
    for i,(a,b) in enumerate(hit["cds"][::1 if f["strand"]=="+" else -1],1):
        add("exon",a+1,b,".",f"ID={prefix}.e{i};Parent={prefix}.t")
        add("CDS",a+1,b,(-n)%3,f"ID={prefix}.cds;Parent={prefix}.t")
        n += b-a
    return prefix


def independent_sj(inputs, bam_samples, prior, st):
    """Use the original sample IDs and never sum SJ and BAM for one library."""
    selected = []
    for item in inputs:
        name, sep, source = item.partition("=")
        if not sep:
            name, source = "default",name
        if name in bam_samples:
            continue
        path = Path(source).resolve(strict=True)
        st.record(path)
        if prior.get(str(path)) != st.files[path]["sha256"]:
            raise ValueError("Draft review requires the original STAR junction file")
        selected.append(f"{name}={path}")
    return selected


def triage(args,st):
    data = st.previous(args.evidence,"evidence.json")
    fields = [r["field"] for r in readtsv(DATA/"docs/AUDIT_SCHEMA.tsv")]
    st.record(DATA/"docs/AUDIT_SCHEMA.tsv")
    output, trace, transcripts = [], [], []
    path = st.out/"proposed_fixes.gff3"
    draft_rows, splice_rows, ref_rows = [], [], []
    with ExitStack() as stack:
        out = stack.enter_context(path.open("x"))
        handles = []
        config = load(Path(args.evidence)/"PARAMETERS.json")
        sources = config.get("evidence_files",{})
        bam_inputs = sources.get("bam",[])
        prior = {r["path"]:r["sha256"] for r in readtsv(Path(args.evidence)/"INPUT_MANIFEST.tsv")}
        if getattr(args,"libraries",None) or bam_inputs:
            import pysam
            from .features import libraries
            if getattr(args,"libraries",None):
                st.record(args.libraries)
                if prior.get(str(Path(args.libraries).resolve())) != digest(args.libraries):
                    raise ValueError("Draft review requires the same library table as audit-evidence")
                records = libraries(args.libraries)
            else:
                modes = config["library_strand"]
                records = []
                for item in bam_inputs:
                    name,sep,source = item.partition("=")
                    if not sep:
                        name,source = "default",name
                    mode = modes[name] if isinstance(modes,dict) else modes
                    records.append((name,Path(source).resolve(strict=True),mode))
                if len({s for s,p,m in records}) != len(records):
                    raise ValueError("Independent draft review requires one BAM per sample")
            for sample,bam,mode in records:
                if str(bam) not in prior:
                    raise ValueError("Unexpected draft review BAM")
                handles.append((sample,stack.enter_context(pysam.AlignmentFile(str(bam),"rb",require_index=True)),mode))
        sj = independent_sj(sources.get("sj",[]),{s for s,_,_ in handles},prior,st)
        sj_samples = stack.enter_context(Support(st.cfg,sj=sj)).samples if sj else {}
        full_inputs = sources.get("full",[])
        for spec in full_inputs:
            source = Path(spec.split("=",1)[-1]).resolve(strict=True)
            st.record(source)
            if prior.get(str(source)) != st.files[source]["sha256"]:
                raise ValueError("Split review requires the original full-length molecules")
        full_samples = stack.enter_context(Support(st.cfg,full=full_inputs)).samples if full_inputs else {}
        print("##gff-version 3",file=out)
        for obj in data:
            f = obj["f"]
            start = len(transcripts)
            res,draft = decide(obj,st.cfg,transcripts)
            writable,rows = annotate_review(obj,res,draft,handles,st.cfg,splice_rows,sj_samples,full_samples,ref_rows)
            if res["reason_code"] == CHIMERA:
                for t in transcripts[start:]:
                    t.update(label=ABSTAIN,reason_code=CHIMERA,mechanism_tag=None,protected=True,
                             fix_id=None,draft_hit=None,evidence_flags=res["evidence_flags"])
            if "original_splice_veto" in res["evidence_flags"]:
                for t in transcripts[start:]:
                    t.update(label=ABSTAIN,reason_code=res["reason_code"],mechanism_tag=None,
                             protected=True,fix_id=None,draft_hit=None,
                             evidence_flags=list(dict.fromkeys(t["evidence_flags"]+[
                                 "competing_original_splice","original_splice_veto"])))
            draft_rows.extend(rows)
            if writable:
                res["fix_id"] = write_draft(f,draft,out,res["draft_review"])
            row = dict(**f,**res,trace_id=f["event_id"],config_sha256=st.hash)
            trace.append(dict(event_id=f["event_id"],**res,bridge_ok=obj["bridge_ok"],distinct=obj["distinct"],
                              representative_tids=obj.get("member_tids",f["transcript_ids"]),
                              context_count=1+len(obj.get("alternatives",[])),
                              rival_pair=obj["rival_pair"],models=[{k:v for k,v in m.items() if k not in ("best","cds")} for m in obj["models"]]))
            output.append({k:row[k] for k in fields})
    path.chmod(int(st.cfg["fixes"]["file_mode"],8))
    table(st.out/"audit.tsv",output,fields)
    dump(st.out/"audit.json",output)
    table(st.out/"decision_trace.tsv",trace)
    table(st.out/"transcript_decisions.tsv",transcripts)
    table(st.out/"draft_support.tsv",draft_rows)
    table(st.out/"independent_split_refs.tsv",ref_rows,REF_COLUMNS)
    table(st.out/"original_splice_conflicts.tsv",splice_rows,
          ["event_id","sample","start0","end0","orig_reads","min_novel_reads","ratio","conflict"])
    table(st.out/"draft_review.tsv",[r for r in output if r.get("draft_review")],
          ["event_id","gene_ids","label","reason_code","fix_id","recovery_candidate","split_subtype","third_conflict_samples","evidence_flags"]+[k for k in fields if k.startswith("draft_")])
