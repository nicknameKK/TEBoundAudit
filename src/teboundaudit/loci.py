"""GFF, EDTA and RepeatMasker readers. All internal intervals are 0-based half-open."""
from bisect import bisect_left
from collections import defaultdict
import re
from pathlib import Path
from .common import (IO_BUFFER, attrs, event_id, dump, table, fasta, open_text, union, length, intersect, gaps)


REJECT_COLUMNS = ["gene_id", "transcript_id", "seqid", "line_no", "feature", "reason_code", "detail"]
OVERLAP_COLUMNS = ("event_id", "transcript_id", "repeat_id", "classification", "confirmed_te",
                   "start0", "end0", "exon_bp", "cds_bp", "intron_bp")


def _rejection(gid, tid, seq, line, kind, reason, detail):
    return dict(gene_id=gid or None, transcript_id=tid or None, seqid=seq,
                line_no=line, feature=kind, reason_code=reason, detail=detail)


def models(path, rejected=None, seqid=None):
    """Resolve parent links after parsing, isolating malformed coding models.

    Parent order is arbitrary in GFF3. A bad child invalidates its transcript,
    never only that one segment. Other transcripts of the gene remain eligible.
    The optional rejection list is used by scan; standalone callers are warned.
    """
    genes, tx, parts = {}, {}, defaultdict(list)
    kinds, broken = {}, set()
    rows = [] if rejected is None else rejected
    coding_parts = {"cds", "exon", "stop_codon"}
    hierarchy = {"gene", "mrna", "transcript"}
    with open_text(path) as f:
        for i, line in enumerate(f, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            seq = fields[0]
            if seqid is not None and seq != seqid:
                continue
            kind = fields[2].lower() if len(fields) >= 3 else "."
            text = fields[8] if len(fields) >= 9 else ""
            at = attrs(text)
            name = at.get("ID") or None
            parents = list(dict.fromkeys(p.strip() for p in at.get("Parent", "").split(",") if p.strip()))
            parent = ",".join(parents) or None
            reason = None
            a = b = strand = phase = None
            if len(fields) != 9:
                reason = "malformed_gff_row"
            else:
                strand, phase = fields[6:8]
                try:
                    a, b = int(fields[3])-1, int(fields[4])
                    if not 0 <= a < b:
                        reason = "invalid_coordinates"
                except ValueError:
                    reason = "invalid_coordinates"
                if not reason and kind in hierarchy | coding_parts and strand not in ("+", "-"):
                    reason = "invalid_strand"
                if not reason and kind == "cds" and phase not in ("0", "1", "2"):
                    reason = "invalid_cds_phase"
            if kind in coding_parts:
                if not parents:
                    rows.append(_rejection(None, None, seq, i, kind, reason or "missing_child_parent",
                                           text or line.rstrip()))
                    continue
                for tid in parents:
                    parts[tid].append((a, b, kind, phase, seq, strand, i, reason))
                continue
            if kind not in hierarchy:
                if name:
                    kinds.setdefault(name, kind)
                if reason:
                    rows.append(_rejection(name, None, seq, i, kind, reason, line.rstrip()))
                continue
            if not name:
                reason = reason or "missing_id"
            elif name in kinds:
                reason = "duplicate_id"
            if name:
                kinds.setdefault(name, kind)
            if reason:
                if name:
                    broken.add(name)
                rows.append(_rejection(name if kind == "gene" else parent, None if kind == "gene" else name,
                                       seq, i, kind, reason, line.rstrip()))
                continue
            d = dict(id=name, seqid=seq, strand=strand, a=a, b=b, attrs=text, line_no=i)
            if kind == "gene":
                genes[name] = dict(**d, transcripts=[])
            else:
                tx[name] = dict(**d, parents=parents)

    for tid, items in parts.items():
        if tid in tx or tid in broken:
            continue
        # Exons of noncoding transcripts are outside this audit. Orphan coding
        # segments are always reported, including CDS directly under a gene.
        bad = next((r for r in items if r[2] in ("cds", "stop_codon") or r[7]), None)
        if bad is None and tid not in kinds:
            bad = items[0]
        if bad is not None:
            rows.append(_rejection(tid if tid in genes else None, tid, bad[4], bad[6], bad[2],
                                   bad[7] or "missing_mrna", f"Parent={tid}, type={kinds.get(tid, 'missing')}"))

    for tid, t in tx.items():
        if tid in broken:
            continue
        valid = []
        for gid in t["parents"] or [None]:
            g = genes.get(gid)
            reason = None
            if not gid:
                reason = "missing_gene_parent"
            elif gid in broken:
                reason = "invalid_gene_parent"
            elif g is None:
                reason = ("parent_is_pseudogene" if kinds.get(gid) == "pseudogene"
                          else "non_gene_parent" if gid in kinds else "missing_gene_parent")
            elif (g["seqid"] != t["seqid"] or g["strand"] != t["strand"]
                  or not g["a"] <= t["a"] < t["b"] <= g["b"]):
                reason = "inconsistent_gene_parent"
            if reason:
                rows.append(_rejection(gid, tid, t["seqid"], t["line_no"], kinds[tid], reason,
                                       f"Parent={gid}, type={kinds.get(gid, 'missing')}"))
            else:
                valid.append(gid)
        if not valid:
            continue
        t["parents"] = valid
        items = parts.get(tid, [])
        bad = False
        for a, b, k, phase, seq, strand, line, reason in items:
            if not reason and (seq != t["seqid"] or strand != t["strand"]
                               or not t["a"] <= a < b <= t["b"]):
                reason = "inconsistent_child"
            if reason:
                rows.append(_rejection(",".join(valid), tid, t["seqid"], line, k, reason,
                                       f"{seq}:{a}-{b} strand={strand} phase={phase}"))
                bad = True
        if bad or not any(x[2] == "cds" for x in items):
            continue
        items.sort(key=lambda x: x[:3])
        cds = [[a,b] for a,b,k,*_ in items if k == "cds"]
        phases = [int(x[3]) for x in items if x[2] == "cds"]
        stops = [[a,b] for a,b,k,*_ in items if k == "stop_codon"]
        exons = [[a,b] for a,b,k,*_ in items if k == "exon"]
        reason = None
        merged = union(cds + stops)
        if len(union(cds)) != len(cds):
            reason = "overlapping_cds"
        elif len(union(stops)) > 1:
            reason = "split_stop_codon"
        elif len(merged) != len(cds):
            reason = "detached_stop_codon"
        elif stops:
            # Deduplicate a stop already included in the terminal CDS.
            end = merged[-1][1] if t["strand"] == "+" else merged[0][0] + 3
            if union(stops) != [[end-3, end]]:
                reason = "invalid_terminal_stop_codon"
        if not reason and exons and length(intersect(exons, merged)) != length(merged):
            reason = "cds_outside_exons"
        if not reason and exons and len(union(exons)) != len(exons):
            reason = "overlapping_exons"
        if reason:
            form = "stop_codon" if "stop_codon" in reason else "exon" if "exons" in reason else "cds"
            line = next((x[6] for x in items if x[2] == form), t["line_no"])
            rows.append(_rejection(",".join(valid), tid, t["seqid"], line, form, reason,
                                   f"CDS={cds}, stops={stops}, exons={exons}"))
            continue
        t.update(cds=merged, phases=phases, exons=exons or merged, scope="exon" if exons else "CDS_proxy")
        for gid in valid:
            genes[gid]["transcripts"].append(t)
    result = [g for gid, g in genes.items() if gid not in broken]
    for g in result:
        g["transcripts"].sort(key=lambda x: x["id"])
    if rejected is None and rows:
        import warnings
        warnings.warn(f"{len(rows)} GFF rejection records; pass rejected=[] to models() for details",
                      RuntimeWarning, stacklevel=2)
    return result


def repeats(path, cfg, seqid=None):
    classes = {x.upper() for x in cfg["include_classes"]}
    skip = {x.upper() for x in cfg["exclude_classes"]}
    ans = defaultdict(list)
    rm = str(path).removesuffix(".gz").endswith(".out")
    with open_text(path) as f:
        for i, line in enumerate(f, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            if rm:
                p = line.split()
                if not p[0].isdigit():
                    if i <= 4 or "no repetitive sequences" in line.lower():
                        continue
                    raise ValueError(f"Malformed RepeatMasker row {i}")
                if seqid is not None and p[4] != seqid:
                    continue
                seq, a, b, cls, tid = p[4], int(p[5])-1, int(p[6]), p[10], p[9]
            else:
                if seqid is not None and not line.startswith(seqid+"\t"):
                    continue
                seq, _, kind, l, r, _, _, _, detail = line.rstrip().split("\t", 8)
                a, b = int(l)-1, int(r)
                at = attrs(detail)
                tid = at.get("ID", at.get("Name", kind))
                cls = at.get("Classification") or at.get("class") or at.get("Class")
                if not cls:
                    match = re.search(r"#([A-Za-z]+(?:/[^\s;]+)?)", detail)
                    cls = match[1] if match else kind
                if cls == "helitron":
                    cls = "RC/Helitron"
                elif cls.upper().startswith("TIR_"):
                    cls = "DNA/TIR"
            base = cls.split("/")[0].upper()
            if base not in skip and base not in classes:
                base = base.split("_")[0]
            if base in skip:
                continue
            if not 0 <= a < b:
                raise ValueError(f"Bad repeat at {i}")
            certain = base in classes and cfg["uncertain_marker"] not in cls
            ans[seq].append([a, b, f"{tid}@{i}", cls, certain])
    return ans


class Index:
    def __init__(self, records):
        self.items = sorted(records)
        self.starts = [r[0] for r in self.items]
        self.high = []
        for rec in self.items:
            self.high.append(max(rec[1], self.high[-1] if self.high else 0))

    def query(self, a, b):
        j = bisect_left(self.starts, b)
        i = bisect_left(self.high, a+1)
        return [r for r in self.items[i:j] if r[1] > a]


def clusters(genes, rep, cfg):
    last = None
    group = []
    for g in sorted(genes, key=lambda x: (x["a"], x["b"], x["id"])):
        joined = False
        if last is not None:
            x, y = last["b"], g["a"]
            if 0 < y-x <= cfg["max_intergene_gap_bp"]:
                tes = [r[:2] for r in rep.query(x, y) if r[4]]
                joined = length(intersect([[x,y]], tes)) >= cfg["min_intervening_te_bp"]
        if group and not joined:
            yield group
            group = []
        group.append(g)
        last = g
    if group:
        yield group


def overlap_rows(event):
    """Emit one row per transcript/repeat pair, including flanking repeats."""
    for gene in event["genes"]:
        for t in gene["transcripts"]:
            blocks = (("exon_bp", t["exons"]), ("cds_bp", t["cds"]), ("intron_bp", gaps(t["exons"])))
            for x, y, rid, cls, confirmed in event["repeats"]:
                row = dict(event_id=event["event_id"], transcript_id=t["id"], repeat_id=rid,
                           classification=cls, confirmed_te=confirmed, start0=x, end0=y)
                for field, segments in blocks:
                    # Each pair is two half-open intervals, with no union to compute.
                    row[field] = [max(0, min(b, y) - max(a, x)) for a, b in segments]
                yield row


def scan(args, st):
    st.record(args.fasta, args.genes, args.te)
    refhash = st.files[Path(args.fasta).resolve()]["sha256"]
    cfg = st.cfg["scan"]
    target = getattr(args, "seqid", None)
    gs, ignored, rejected = defaultdict(list), [], []
    for g in models(args.genes, rejected=rejected, seqid=target):
        if g["transcripts"]:
            gs[g["seqid"]].append(g)
        else:
            ignored.append(dict(gene_id=g["id"], reason="no_coding_transcript"))
    repeat = repeats(args.te, st.cfg["repeats"], seqid=target)
    def reject_gene(g, reason):
        for t in g["transcripts"]:
            rejected.append(_rejection(g["id"], t["id"], g["seqid"], g["line_no"], "gene",
                                        reason, f"interval0={g['a']}-{g['b']}"))
    events, windows, mods, ns = [], [], [], []
    seen = set()
    for seq, dna in fasta(args.fasta, seqid=target):
        if seq in seen or not dna:
            raise ValueError(f"Duplicate or empty contig {seq}")
        seen.add(seq)
        chromosomes = []
        for g in gs[seq]:
            if g["b"] > len(dna):
                reject_gene(g, "gene_out_of_bounds")
            else:
                chromosomes.append(g)
        if any(r[1] > len(dna) for r in repeat[seq]):
            raise ValueError(f"Repeat out of range on {seq}")
        gene_idx = Index([[g["a"],g["b"],g["id"]] for g in chromosomes])
        idx = Index(repeat[seq])
        for strand in "+-":
            for group in clusters([g for g in chromosomes if g["strand"] == strand], idx, cfg):
                a, b = group[0]["a"], group[-1]["b"]
                near = idx.query(a-cfg["te_flank_bp"], b+cfg["te_flank_bp"])
                if not near:
                    ignored.extend(dict(gene_id=g["id"], reason="outside_te_window") for g in group)
                    continue
                if strand == "-":
                    group = group[::-1]
                members = [[g["id"],g["a"],g["b"]] for g in group]
                ids = [m[0] for m in members]
                eid = event_id(refhash, seq, strand, members)
                l, r = max(0,a-cfg["projection_pad_bp"]), min(len(dna),b+cfg["projection_pad_bp"])
                others = [g for g in gene_idx.query(l,r) if g[2] not in ids]
                te = union(t[:2] for t in near if t[4])
                uncertain = union(t[:2] for t in near if not t[4])
                inter = gaps(sorted(m[1:] for m in members))
                if strand == "-":
                    inter.reverse()
                nrun = [[m.start()+a,m.end()+a] for m in re.finditer("N+", dna[a:b])
                        if len(m.group()) >= cfg["min_gap_n_run_bp"]]
                for x,y in nrun:
                    ns.append(dict(event_id=eid,start0=x,end0=y))
                rec = dict(event_id=eid, sample_id=args.sample, assembly_id=args.assembly, seqid=seq,
                           start0=a,end0=b,strand=strand,gene_ids=ids,window_id=eid,
                           intergene_gaps_bp=[y-x for x,y in inter],
                           intervening_te_bp=[length(intersect([g],te)) for g in inter], n_gap_bp=length(nrun))
                for g in group:
                    for t in g["transcripts"]:
                        mods.append(dict(event_id=eid,gene_id=g["id"],transcript_id=t["id"],cds=t["cds"],
                                         phases=t["phases"],exons=t["exons"],scope=t["scope"]))
                windows.append(dict(**rec,offset=l,end=r))
                events.append(dict(**rec, genes=group,offset=l,dna=dna[l:r],others=others,te=te,
                                   uncertain=uncertain, repeats=near))
    if target is not None and target not in seen:
        raise ValueError(f"Requested seqid absent from FASTA: {target}")
    for seq in sorted(set(gs)-seen):
        for g in gs[seq]:
            reject_gene(g, "gene_contig_absent")
    table(st.out/"rejected_models.tsv", rejected, REJECT_COLUMNS)
    if set(repeat) - seen:
        raise ValueError("Repeat contig absent from FASTA")
    if len({e["event_id"] for e in events}) != len(events):
        raise ValueError("Duplicate event")
    dump(st.out/"scan.json", dict(events=events, species=args.species, genome_sha256=refhash))
    table(st.out/"events.tsv", [dict(list(w.items())[:-2]) for w in windows])
    # The legacy empty table contains only the event_id header.
    table(st.out/"te_overlaps.tsv", (row for e in events for row in overlap_rows(e)),
          OVERLAP_COLUMNS if events else ("event_id",))
    for name, rows in [("windows",windows),("models",mods),("gaps",ns),("excluded",ignored)]:
        table(st.out/(name+".tsv"), rows)
    with open(st.out/"windows.fa","w", buffering=IO_BUFFER) as f:
        for e in events:
            print(">"+e["event_id"],e["dna"],sep="\n",file=f)
