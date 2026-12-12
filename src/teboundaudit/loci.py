"""GFF, EDTA and RepeatMasker readers. All internal intervals are 0-based half-open."""
from bisect import bisect_left
from collections import defaultdict
import re
from pathlib import Path
from .common import (attrs, event_id, dump, table, fasta, open_text, union, length, intersect, gaps)


def models(path):
    genes, tx, parts = {}, {}, defaultdict(list)
    with open_text(path) as f:
        for i, line in enumerate(f, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GFF row {i}")
            seq, _, kind, l, r, _, strand, phase, text = fields
            kind = kind.lower()
            at = attrs(text)
            name, parents = at.get("ID"), at.get("Parent", "").split(",")
            a, b = int(l)-1, int(r)
            if a < 0 or b <= a:
                raise ValueError(f"Invalid coordinates at {i}")
            if kind in ("gene", "mrna", "transcript"):
                if not name or name in genes or name in tx or strand not in "+-":
                    raise ValueError(f"Invalid or duplicate GFF ID at {i}")
                d = dict(id=name, seqid=seq, strand=strand, a=a, b=b, attrs=text)
                if kind == "gene":
                    genes[name] = dict(**d, transcripts=[])
                else:
                    tx[name] = dict(**d, parents=parents)
            elif kind in ("cds", "exon", "stop_codon"):
                for tid in parents:
                    parts[tid].append((a, b, kind, int(phase) if kind == "cds" else None, seq, strand))
    for tid, items in parts.items():
        if tid not in tx:
            if any(x[2] == "cds" for x in items):
                raise ValueError(f"Missing mRNA for CDS {tid}")
            continue
        t = tx[tid]
        if not any(x[2] == "cds" for x in items):
            continue
        items.sort()
        if any(x[4:] != (t["seqid"], t["strand"]) or x[0] < t["a"] or x[1] > t["b"] for x in items):
            raise ValueError(f"Inconsistent children: {tid}")
        cds = [[a,b] for a,b,k,*_ in items if k == "cds"]
        phases = [x[3] for x in items if x[2] == "cds"]
        stops = [[a,b] for a,b,k,*_ in items if k == "stop_codon"]
        exons = [[a,b] for a,b,k,*_ in items if k == "exon"]
        if len(union(cds)) != len(cds) or any(p not in (0, 1, 2) for p in phases):
            raise ValueError(f"Invalid CDS/phase: {tid}")
        cds = union(cds + stops)
        if len(cds) != len(phases):
            raise ValueError(f"Detached stop_codon: {tid}")
        if exons and length(intersect(exons, cds)) != length(cds):
            raise ValueError(f"CDS outside exons: {tid}")
        t.update(cds=cds, phases=phases, exons=exons or cds, scope="exon" if exons else "CDS_proxy")
        for gid in t["parents"]:
            g = genes[gid]
            if g["seqid"] != t["seqid"] or g["strand"] != t["strand"] or g["a"] > t["a"] or g["b"] < t["b"]:
                raise ValueError(f"Invalid gene parent for {tid}")
            g["transcripts"].append(t)
    for g in genes.values():
        g["transcripts"].sort(key=lambda x: x["id"])
    return list(genes.values())


def repeats(path, cfg):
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
                seq, a, b, cls, tid = p[4], int(p[5])-1, int(p[6]), p[10], p[9]
            else:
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


def scan(args, st):
    st.record(args.fasta, args.genes, args.te)
    refhash = st.files[Path(args.fasta).resolve()]["sha256"]
    cfg = st.cfg["scan"]
    gs, ignored = defaultdict(list), []
    for g in models(args.genes):
        if g["transcripts"]:
            gs[g["seqid"]].append(g)
        else:
            ignored.append(dict(gene_id=g["id"], reason="no_coding_transcript"))
    repeat = repeats(args.te, st.cfg["repeats"])
    events, windows, overlaps, mods, ns = [], [], [], [], []
    seen = set()
    for seq, dna in fasta(args.fasta):
        if seq in seen or not dna:
            raise ValueError(f"Duplicate or empty contig {seq}")
        seen.add(seq)
        chromosomes = gs[seq]
        if any(g["b"] > len(dna) for g in chromosomes) or any(r[1] > len(dna) for r in repeat[seq]):
            raise ValueError(f"Out of range on {seq}")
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
                        for x,y,rid,cls,valid in near:
                            row = dict(event_id=eid,transcript_id=t["id"],repeat_id=rid,
                                       classification=cls,confirmed_te=valid,start0=x,end0=y)
                            for k,segments in [("exon",t["exons"]),("cds",t["cds"]),("intron",gaps(t["exons"]))]:
                                row[k+"_bp"] = [length(intersect([s],[[x,y]])) for s in segments]
                            overlaps.append(row)
                windows.append(dict(**rec,offset=l,end=r))
                events.append(dict(**rec, genes=group,offset=l,dna=dna[l:r],others=others,te=te,
                                   uncertain=uncertain, repeats=near))
    if (set(gs) | set(repeat)) - seen:
        raise ValueError("Annotation contig absent from FASTA")
    if len({e["event_id"] for e in events}) != len(events):
        raise ValueError("Duplicate event")
    dump(st.out/"scan.json", dict(events=events, species=args.species, genome_sha256=refhash))
    table(st.out/"events.tsv", [dict(list(w.items())[:-2]) for w in windows])
    for name, rows in [("windows",windows),("models",mods),("te_overlaps",overlaps),("gaps",ns),("excluded",ignored)]:
        table(st.out/(name+".tsv"), rows)
    with open(st.out/"windows.fa","w") as f:
        for e in events:
            print(">"+e["event_id"],e["dna"],sep="\n",file=f)
