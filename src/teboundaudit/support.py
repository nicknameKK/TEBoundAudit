"""Read-only, sample-resolved transcript and protein-domain evidence.

Coordinates inside this module are genomic, zero-based half-open, including on
the negative strand. The full-length channel accepts independent molecules,
not an annotated gene set or a catalog of predicted transcript isoforms.
"""
from __future__ import annotations

import gzip
import hashlib
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote


def _records(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if line.strip() and not line.startswith(("#", "track ", "browser ")):
                yield line.rstrip("\r\n").split("\t")


def _attrs(s):
    return {k: unquote(v) for k, sep, v in (item.partition("=") for item in s.split(";")) if sep}


def _union(intervals):
    out = []
    for a, b in sorted(intervals):
        if a < 0 or a >= b:
            raise ValueError(f"Invalid interval [{a}, {b})")
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(b, out[-1][1]))
        else:
            out.append((a, b))
    return out


def _introns(exons):
    return [(a[1], b[0]) for a, b in zip(exons, exons[1:])]


def _covers(chain, cds):
    return (bool(cds) and set(_introns(cds)) <= set(_introns(chain))
            and all(any(x <= a and b <= y for x, y in chain) for a, b in cds))


def _negative_chain(chain, retained, extensions, suspects, anchor):
    """Allow terminal jitter but require a complete, TE-negative host path.

    Blocks are on the forward genome on either strand. UTRs on the opposite
    end or additional UTR exons must not disturb the retained coding chain.
    The anchor threshold is exclusive for a negative call.
    """
    if not _covers(chain, retained):
        return False
    for x, side in extensions:
        if side == "right" and chain[-1][1] >= x + anchor:
            return False
        if side == "left" and chain[0][0] <= x - anchor:
            return False
    # A second suspect fragment elsewhere in the same chain can still
    # provide direct contrary evidence even if the terminal edge is clean.
    return not any(min(b, y) - max(a, x) >= anchor
                   for a, b in chain for x, y in suspects)


# Coordinate-free hits and unrecognized domain names are review clues only.
_TE = re.compile(
    r"(?<![A-Za-z0-9])(?:gag|pol|rt|rvt(?:_[12])?|int|integrase|rh|rnase[-_ ]?h|"
    r"transposase|transposon|transp|tpase|tnp|dde|mule|mudr|helitron|prot|ap|"
    r"reverse[-_ ]?transcriptase|rve|ty1[-_]copia|ty3[-_]gypsy)(?![A-Za-z0-9])", re.I)


def _domains(path):
    """Normalized TSV, hmmsearch --domtblout, TEsorter protein GFF3 or hints."""
    header = None
    for row in _records(path):
        if row[0] == "transcript_id" and "domain" in row:
            header = row
            continue
        if header:
            r = dict(zip(header, row, strict=True))
            yield (r["transcript_id"], r["domain"], int(r["start_aa"]), int(r["end_aa"]),
                   float(r["i_evalue"]))
        elif len(row) == 9 and row[1].lower() == "tesorter":
            attr = _attrs(row[8])
            name = attr.get("gene") or attr.get("Name") or attr.get("ID", ".")
            # Only protein-mode coordinates are in amino acids.
            if row[7] == "." and row[6] == "+" and "evalue" in attr:
                yield row[0], name, int(row[3]), int(row[4]), float(attr["evalue"])
            else:
                yield row[0], name, None, None, None
        elif len(row) == 1 and len(row[0].split()) >= 22:
            d = row[0].split()
            # hmmsearch: target sequence, query HMM, independent E, target ali interval.
            yield d[0], d[3], int(d[17]), int(d[18]), float(d[12])
        elif len(row) >= 2:
            # TEsorter .dom.tsv and .cls.tsv do not establish residue positions.
            ident, _, dom = row[0].partition("|")
            yield ident, dom or row[-1], None, None, None
        else:
            raise ValueError(f"Unsupported domain row in {path}: {row[0][:80]}")


def _molecules(path):
    gff = defaultdict(list)
    aliases = {}
    for f in _records(path):
        if len(f) >= 12:
            a, b, n = int(f[1]), int(f[2]), int(f[9])
            sizes, offsets = (list(map(int, v.rstrip(",").split(","))) for v in f[10:12])
            if n < 1 or len(sizes) != n or len(offsets) != n:
                raise ValueError(f"Invalid BED12 block count in {path}")
            chain = tuple((a + off, a + off + size) for off, size in zip(offsets, sizes))
            if chain[0][0] != a or chain[-1][1] != b:
                raise ValueError(f"Inconsistent BED12 bounds in {path}")
            yield f[0], f[5], f[3], chain
        elif len(f) == 9:
            attr = _attrs(f[8])
            if f[2] in {"mRNA", "transcript"} and "ID" in attr:
                aliases[attr["ID"]] = attr.get("molecule_id", attr["ID"])
            if f[2] == "exon":
                for ident in attr["Parent"].split(","):
                    gff[(f[0], f[6], ident)].append((int(f[3]) - 1, int(f[4])))
        else:
            raise ValueError(f"Expected molecule BED12 or GFF3 in {path}")
    for (seq, strand, name), chain in gff.items():
        yield seq, strand, aliases.get(name, name), tuple(sorted(set(chain)))


class _Sample:
    def __init__(self):
        self.sj = defaultdict(Counter)
        self.sj_by_endpoint = defaultdict(set)
        self.weak = defaultdict(Counter)
        self.full = defaultdict(dict)
        self.bams = []
        self.types = set()

    def load(self, kind, path, minimum):
        self.types.add(kind)
        if kind == "sj":
            for f in _records(path):
                if len(f) < 9:
                    raise ValueError(f"Invalid STAR SJ row in {path}")
                a, b, sign, motif, _, unique, multi, over = map(int, f[1:9])
                if not 1 <= a <= b or min(unique, multi, over) < 0 or sign not in (0, 1, 2):
                    raise ValueError(f"Invalid STAR SJ coordinates or count in {path}")
                if not unique:
                    continue
                for strand in {0: "+-", 1: "+", 2: "-"}[sign]:
                    valid = sign and motif == sign and over >= minimum
                    target = (self.sj if valid else self.weak)[f[0], strand]
                    # Do not add counts from duplicate exports or library subsets.
                    target[a-1, b] = max(target[a-1, b], unique)
                    if valid:
                        for edge in (a-1, b):
                            self.sj_by_endpoint[f[0], strand, edge].add((a-1, b))
        elif kind == "full":
            for seq, strand, ident, chain in _molecules(path):
                if not ident or ident == "." or strand not in ("+", "-"):
                    raise ValueError(f"Independent molecule ID and strand required in {path}")
                if len(_union(chain)) != len(chain) or tuple(sorted(chain)) != chain:
                    raise ValueError(f"Invalid molecule chain in {path}: {ident}")
                known = self.full[seq, strand].setdefault(ident, chain)
                if known != chain:
                    raise ValueError(f"Conflicting full-length molecule ID {ident} in {path}")
        elif kind == "bam":
            self.bams.append(path)

    def read_counts(self, key, span, boundaries, cfg):
        """Use fragment IDs in BAM. Deduplicate overlapping paired read counts."""
        import pysam
        junctions, crosses, reaches = (defaultdict(set) for _ in range(3))
        anchor = cfg["min_anchor_bp"]
        for path in self.bams:
            with pysam.AlignmentFile(str(path), "rb", require_index=True) as h:
                if key[0] not in h.references:
                    continue
                for r in h.fetch(key[0], *span):
                    if (r.flag & 0xF04 or r.mapping_quality < cfg["min_bam_mapq"] or
                            (r.has_tag("NH") and r.get_tag("NH") != 1)):
                        continue
                    strand = r.get_tag("XS") if r.has_tag("XS") else "-" if r.is_reverse else "+"
                    if strand != key[1]:
                        continue
                    blocks, gaps = [], []
                    pos = r.reference_start
                    for op, length in r.cigartuples or ():
                        if op in {0, 7, 8}:
                            blocks.append((pos, pos + length))
                        elif op == 3:
                            gaps.append((pos, pos + length))
                        if op in {0, 2, 3, 7, 8}:
                            pos += length
                    for x, y in gaps:
                        if (any(b == x and b-a >= anchor for a, b in blocks) and
                                any(a == y and b-a >= anchor for a, b in blocks)):
                            junctions[x, y].add(r.query_name)
                    for edge, side in boundaries:
                        for a, b in blocks:
                            if a <= edge-anchor and b >= edge+anchor:
                                crosses[edge].add(r.query_name)
                            if ((side == "right" and a <= edge-anchor and b >= edge) or
                                    (side == "left" and a <= edge and b >= edge+anchor)):
                                reaches[edge].add(r.query_name)
        return tuple(Counter({k: len(v) for k, v in d.items()}) for d in (junctions, crosses, reaches))


class Support:
    def __init__(self, cfg, sj=(), full=(), bam=(), domains=()):
        self.cfg = cfg["transcript"]
        self.max_evalue = cfg["overlap"]["domain_i_evalue_max"]
        self.samples = defaultdict(_Sample)
        self.hits = defaultdict(list)
        seen = set()
        for kind, paths in (("sj", sj), ("full", full), ("bam", bam), ("domains", domains)):
            if isinstance(paths, (str, Path)):
                paths = [paths]
            for arg in paths or ():
                sample, sep, filename = str(arg).partition("=")
                if not sep:
                    sample, filename = "default", sample
                with open(filename, "rb") as f:
                    digest = hashlib.file_digest(f, "sha256").hexdigest()
                if (kind, digest) in seen:
                    continue
                seen.add((kind, digest))
                if kind == "domains":
                    for ident, name, left, right, ev in _domains(filename):
                        self.hits[ident].append((name, left, right, ev, filename))
                else:
                    self.samples[sample].load(kind, filename, self.cfg["min_anchor_bp"])

    def _domain_summary(self, tid, length, attributes):
        hits = list(self.hits.get(tid, []))
        if attributes:
            for hint in sorted(set(_TE.findall(str(attributes)))):
                hits.append((hint, None, None, None, "attribute"))
        rows, intervals, names = [], [], set()
        for name, a, b, ev, source in hits:
            if a is None or ev is None:
                status = "unlocalized"
            elif not _TE.search(name):
                status = "unclassified"
            elif not math.isfinite(ev) or not 0 <= ev <= self.max_evalue:
                status = "low_confidence"
            elif not length or not 1 <= a <= b <= length:
                status = "out_of_bounds"
            else:
                status = "accepted"
                names.add(name)
                intervals.append((a-1, b))
            rows.append(dict(transcript_id=tid, domain=name, start_aa=a, end_aa=b, i_evalue=ev,
                             source=source, status=status, protein_len=length))
        aa = sum(b-a for a, b in _union(intervals))
        return dict(domain_ids=sorted(names), domain_fraction=aa/length if length else 0.0,
                    domain_aa=aa, domain_rows=rows)

    def evaluate(self, seqid, strand, tid, cds, suspects, protein_len, attributes=""):
        """Classify observability; ORF, genomic motifs and host anchor are separate gates."""
        cfg = self.cfg
        cds = sorted(map(tuple, cds))
        if strand not in {"+", "-"} or not cds or len(_union(cds)) != len(cds):
            raise ValueError(f"Invalid coding chain for {tid}")
        parts = _union(suspects)
        n = len(cds)
        touched, extension = set(), []
        shortened = list(cds)
        for i, (a, b) in enumerate(cds):
            for x, y in parts:
                if x >= b or y <= a:
                    continue
                touched.add(i)
                if i == 0 and x <= a < y < b:
                    extension.append((y, "left"))
                    shortened[i] = (y, b)
                if i == n-1 and a < x < b <= y:
                    extension.append((x, "right"))
                    shortened[i] = (a, x)
        introns = _introns(cds)
        internal = sorted(i for i in touched if 0 < i < n-1)
        skip = [(cds[i-1][1], cds[i+1][0]) for i in internal]
        retained = [v for i, v in enumerate(shortened) if i not in internal]
        te_exons = set(touched)
        for _, side in extension:
            te_exons.discard(0 if side == "left" else n-1)
        required = [j for i, j in enumerate(introns) if i in te_exons or i+1 in te_exons]
        host = [j for j in introns if j not in required]
        span = cds[0][0], cds[-1][1]
        model = set(introns)
        key = (seqid, strand)
        rows = []
        fields = ("host_junction_reads", "te_junction_reads", "skip_junction_reads",
                  "terminal_crossing_reads", "full_length_molecules")
        result = {field: [] for field in fields}
        states = set()
        for sample, s in sorted(self.samples.items()):
            unique, cross, reach = Counter(), Counter(), Counter()
            has_rna = bool({"bam", "sj"} & s.types)
            if s.bams:
                unique, cross, reach = s.read_counts(key, span, extension, cfg)
            # Restrict STAR work to this chain even on chromosomes with millions of junctions.
            counts = unique
            source = s.sj.get(key, {})
            for edge in {x for j in introns for x in j}:
                for j in s.sj_by_endpoint.get((*key, edge), ()):
                    counts[j] = max(counts[j], source[j])
            weak = s.weak.get(key, Counter())
            full = s.full.get(key, {})
            matched, negative, partial = [], [], []
            full_sj = Counter()
            full_alternative = Counter()
            for ident, chain in sorted(full.items()):
                if chain[-1][1] <= span[0] or chain[0][0] >= span[1]:
                    continue
                links = set(_introns(chain))
                full_sj.update(links)
                if _covers(chain, cds):
                    matched.append(ident)
                    continue
                if (extension or skip) and _negative_chain(
                        chain, retained, extension, parts, cfg["min_anchor_bp"]):
                    negative.append(ident)
                elif (set(required) & links or
                      any(a < edge < b for edge, _ in extension for a, b in chain)):
                    partial.append(ident)
                full_alternative.update(links - model - set(skip))
            alternatives = [j for j in sorted(counts.keys() | full_alternative.keys())
                            if j not in model and j not in skip and
                            any(j[0] == a or j[1] == b for a, b in introns)]
            clash = any(counts[j] >= cfg["min_unique_reads_per_junction"] or
                        full_alternative[j] >= cfg["min_full_length_molecules"] for j in alternatives)
            has_full = "full" in s.types
            fcount = len(matched)
            if has_full:
                result["full_length_molecules"].append(fcount)
            if has_rna:
                for field, js in zip(fields[:3], (host, required, skip)):
                    result[field].extend(counts[j] for j in js)
            if s.bams:
                result["terminal_crossing_reads"].extend(cross[x] for x, _ in extension)

            # Same-exon extensions cannot be resolved by a STAR junction table alone.
            threshold = cfg["min_unique_reads_per_junction"]
            adjacent = [introns[-1 if side == "right" else 0] for _, side in extension if introns]
            splice_positive = bool(required or adjacent) and all(
                counts[j] >= threshold for j in required + adjacent)
            rna_positive = splice_positive and all(cross[x] >= threshold or fcount > 0
                                                    for x, _ in extension)
            sufficient = (fcount >= cfg["min_full_length_molecules"] or rna_positive)
            any_signal = (fcount or partial or any(counts[j] or weak[j] for j in required)
                          or any(cross[x] for x, _ in extension))
            host_min = cfg["min_unique_host_reads"]
            host_active = max((counts[j] for j in host+skip), default=0) >= host_min
            can_see = (bool(skip or extension)
                       and all(counts[j] >= host_min for j in skip)
                       and all(reach[x] >= host_min for x, _ in extension))
            full_negative = len(negative) >= cfg["min_host_full_length_negative"]
            if clash:
                state = "conflict"
            elif touched and sufficient:
                state = "supported"
            elif touched and any_signal:
                state = "weak_positive"
            elif touched and (full_negative or (host_active and can_see)):
                state = "observable_zero"
            elif not host_active and not negative and not matched:
                state = "low_expression"
            else:
                state = "unobservable"
            states.add(state)
            common = dict(transcript_id=tid, sample=sample, seqid=seqid, strand=strand,
                          state=state, full_support_ids=matched, full_negative_ids=negative,
                          partial_support_ids=partial)
            for kind, js in (("host", host), ("te", required), ("skip", skip),
                             ("alternative", alternatives)):
                for a, b in js:
                    j = a, b
                    rows.append(dict(**common, kind=kind, start0=a, end0=b,
                                     unique_reads=counts[j] if has_rna else None,
                                     filtered_reads=weak[j] if has_rna else None,
                                     full_count=full_sj[j] if has_full else None,
                                     host_edge_reads=None))
            for x, _ in extension:
                rows.append(dict(**common, kind="terminal_boundary", start0=x, end0=x,
                                 unique_reads=cross[x] if s.bams else None, filtered_reads=None,
                                 full_count=fcount if has_full else None,
                                 host_edge_reads=reach[x] if s.bams else None))
            if not introns and not extension:
                rows.append(dict(**common, kind="single_exon", start0=span[0], end0=span[1],
                                 unique_reads=None, filtered_reads=None,
                                 full_count=fcount if has_full else None, host_edge_reads=None))
        order = ("conflict", "supported", "weak_positive", "observable_zero",
                 "unobservable", "low_expression")
        state = next((v for v in order if v in states), "not_provided")
        result.update(transcript_state=state, conflict=state == "conflict",
                      disallow_purge=state in {"weak_positive", "supported", "conflict"},
                      junction_rows=rows)
        result.update(self._domain_summary(tid, protein_len, attributes))
        # Map protein residues to concatenated CDS offsets in biological orientation.
        # Domain coincidence requires at least one whole aligned codon in the TE.
        offset = 0
        suspect_aa = []
        for a, b in (cds if strand == "+" else reversed(cds)):
            for x, y in parts:
                lo, hi = max(a, x), min(b, y)
                if lo >= hi:
                    continue
                left, right = (lo-a, hi-a) if strand == "+" else (b-hi, b-lo)
                suspect_aa.append(((offset + left + 2)//3, (offset + right)//3))
            offset += b - a
        result["domain_in_suspect"] = any(
            max(left, hit["start_aa"]-1) < min(right, hit["end_aa"])
            for hit in result["domain_rows"] if hit["status"] == "accepted"
            for left, right in suspect_aa)
        return result
