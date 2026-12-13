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
from bisect import bisect_right
from collections import Counter, defaultdict
from collections.abc import Mapping
from pathlib import Path
from urllib.parse import unquote

from .common import minus

LIBRARY_STRANDS = ("unstranded", "fr-firststrand", "fr-secondstrand")


def _check_mode(mode):
    if mode not in LIBRARY_STRANDS:
        raise ValueError(f"Invalid library_strand {mode!r}, expected one of {LIBRARY_STRANDS}")
    return mode


def read_strand(r, library_strand):
    """Transcript strand for one alignment, '.' if unknown, None if inconsistent.

    A first-strand library sequences antisense R1 and sense R2. A single-end
    read follows R1. A valid XS resolves an unstranded read, but a disagreement
    with a stranded protocol disqualifies the fragment.
    """
    _check_mode(library_strand)
    if getattr(r, "is_unmapped", False):
        return None
    if r.is_paired:
        if r.is_read1 == r.is_read2:
            return None
    elif r.is_read1 or r.is_read2:
        return None
    xs = None
    if r.has_tag("XS"):
        xs = r.get_tag("XS")
        if xs not in ("+", "-"):
            return None
    if library_strand == "unstranded":
        return xs or "."
    antisense = (library_strand == "fr-firststrand") != r.is_read2
    strand = "-" if r.is_reverse != antisense else "+"
    return strand if xs is None or xs == strand else None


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


def original_splice_checks(row, cfg):
    """Compare each lost splice to the weakest required novel splice in THIS library."""
    weakest = min(row["novel_reads"], default=0)
    for (start, end), count in zip(row["replaced_junctions0"], row["original_reads"], strict=True):
        if count < cfg["min_unique_reads_per_junction"]:
            continue
        ratio = count / (count + weakest)
        yield dict(event_id=row["event_id"], sample=row["sample"], start0=start, end0=end,
                   orig_reads=count, min_novel_reads=weakest, ratio=ratio,
                   conflict=weakest == 0 or ratio >= cfg["min_alt_junction_ratio"])


def sj_splice_rows(obj, hit, samples):
    """Use canonical, uniquely mapped STAR counts only for junction competition."""
    f = obj["f"]
    key = f["seqid"], f["strand"]
    old = {tuple(j) for m in obj["models"] for j in _introns(m["cds"])}
    new = set(map(tuple, _introns(hit["cds"])))
    lost, novel = sorted(old-new), sorted(new-old)
    for name, sample in samples.items():
        counts = sample.sj.get(key, {})
        yield dict(event_id=f["event_id"], sample=name, replaced_junctions0=lost,
                   original_reads=[counts.get(j,0) for j in lost],
                   novel_reads=[counts.get(j,0) for j in novel])


def splice_competition(counts, model_introns, draft_introns=(), draft_novel_introns=None,
                       local_introns=None, min_reads=3, min_fraction=.10, suspect_intervals=(),
                       skip_introns=(), locus_span=None):
    """Evaluate alternative junctions for one sample, using genomic half-open introns.

    A shared left boundary is compared only to other left boundaries, including
    on the minus strand. For an alternative sharing both ends with different
    accepted junctions, retain both denominators. Either endpoint can establish
    a conflict. A junction through a suspect segment can compete without sharing
    an endpoint. A planned exon skip without a recovery draft is a separate
    negative-evidence channel.
    """
    model = set(map(tuple, model_introns))
    draft = set(map(tuple, draft_introns or ()))
    novel = draft-model if draft_novel_introns is None else set(map(tuple, draft_novel_introns))
    if not novel <= draft or novel & model:
        raise ValueError("Draft additions must be projected and absent from the input models")
    # A validated projection may itself be intronless while replacing an
    # original splice. Its explicitly supplied (empty) difference still counts.
    has_draft = bool(draft) or (draft_introns is not None and draft_novel_introns is not None)
    accepted = model | draft
    local = accepted if has_draft else set(map(tuple, local_introns or ()))
    ignore = accepted if has_draft else accepted | set(map(tuple, skip_introns))
    totals = Counter()
    for intron in accepted:
        for endpoint in enumerate(intron):
            totals[endpoint] += counts.get(intron, 0)
    local_edges = {endpoint for intron in local for endpoint in enumerate(intron)}
    details = []
    for j, reads in sorted(counts.items()):
        if not reads or j in ignore:
            continue
        shared = [edge for edge in enumerate(j) if edge in totals]
        overlap = any(j[0] < b and j[1] > a for a, b in suspect_intervals)
        if not shared and not overlap:
            continue
        nearby = [edge for edge in shared if edge in local_edges]
        # Region fetch also returns CIGAR N operations enclosing the *entire*
        # locus. Neither flanking block is local, so a genomic interval overlap
        # alone cannot assign that splice to this gene. Keep it for inspection.
        bypass = bool(locus_span and j[0] <= locus_span[0] and j[1] >= locus_span[1])
        scope = ("third" if has_draft else "te_local") if (nearby or overlap) and not bypass else "remote"
        endpoints = []
        for side, coordinate in shared:
            canonical = totals[side, coordinate]
            endpoints.append(dict(side="left" if side == 0 else "right", coordinate0=coordinate,
                                  canonical_reads=canonical, alt_ratio=reads/(reads+canonical),
                                  local=(side, coordinate) in local_edges))
        relevant = [r for r in endpoints if r["local"]] or endpoints
        canonical = min((r["canonical_reads"] for r in relevant), default=0)
        ratio = reads/(reads+canonical)
        conflict = scope != "remote" and reads >= min_reads and (not canonical or ratio >= min_fraction)
        details.append(dict(start0=j[0], end0=j[1], alt_reads=reads, canonical_reads=canonical,
                            alt_ratio=ratio, endpoint_counts=endpoints, overlaps_suspect=overlap,
                            scope=scope, bypasses_locus=bypass, conflict=conflict))
    return details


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


# Match domain tokens, never infer a domain from a family in the database
# path. In particular a Ty3_gypsy prefix also occurs on CHD profiles.
_TE = re.compile(
    r"(?<![A-Za-z0-9])(?:gag|pol|rt|rvt(?:_[12])?|int|integrase|a?rh|rnase[-_ ]?h|"
    r"transposase|transp|tpase|tnp|dde|prot|ap|line[-_]endo|helitron[-_]rep|"
    r"reverse[-_ ]?transcriptase|rve)(?![A-Za-z0-9])", re.I)
_AUX = re.compile(r"(?<![A-Za-z0-9])(?:chd(?:cr)?|chromo[-_ ]?domain|hel[12])(?![A-Za-z0-9])", re.I)


def domain_kind(name):
    """Separate shared accessory domains from positioned TE coding evidence."""
    token = name.rsplit(":", 1)[-1]
    if _AUX.search(token):
        return "auxiliary"
    return "core" if _TE.search(token) else "unclassified"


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


def _aligned(start, cigar, anchor):
    """Continuous reference/query matches and directly anchored CIGAR N gaps."""
    blocks, gaps = [], []
    pos = start
    previous_match = False
    for idx, (op, length) in enumerate(cigar):
        if op in (0, 7, 8):
            if previous_match:
                blocks[-1] = (blocks[-1][0], pos+length)
            else:
                blocks.append((pos, pos+length))
            pos += length
        elif op == 3:
            if (previous_match and blocks[-1][1]-blocks[-1][0] >= anchor
                    and idx+1 < len(cigar) and cigar[idx+1][0] in (0, 7, 8)):
                gaps.append((pos, pos+length, len(blocks)))
            pos += length
        elif op == 2:
            pos += length
        previous_match = op in (0, 7, 8)
    return blocks, [(x, y) for x, y, i in gaps if i < len(blocks)
                    and blocks[i][0] == y and blocks[i][1]-y >= anchor]


def _intersections(left, right, intervals, ends):
    i = bisect_right(ends, left)
    while i < len(ends) and intervals[i][0] < right:
        a, b = intervals[i]
        yield max(left, a), min(right, b)
        i += 1


class _Sample:
    def __init__(self):
        self.sj = defaultdict(Counter)
        self.sj_by_bin = defaultdict(set)
        self.weak = defaultdict(Counter)
        self.full = defaultdict(dict)
        self.bams = []
        self.handles = {}
        self.cached_span = self.cached_fragments = None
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
                        # Include junctions crossing a suspect interval even
                        # when neither splice site matches the annotation.
                        for tile in range((a-1)//4096, (b-1)//4096+1):
                            self.sj_by_bin[f[0], strand, tile].add((a-1, b))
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

    def close(self):
        for handle in self.handles.values():
            handle.close()
        self.handles.clear()
        self.cached_span = self.cached_fragments = None

    def _fragments(self, key, span, cfg, mode):
        """Retain one record per fragment for both splice and coverage statistics."""
        import pysam
        anchor = cfg["min_anchor_bp"]
        fragments = defaultdict(list)
        excluded, invalid = set(), set()
        available = False
        for path in self.bams:
            if path not in self.handles:
                self.handles[path] = pysam.AlignmentFile(str(path), "rb", require_index=True)
            h = self.handles[path]
            if h.get_tid(key[0]) < 0:
                continue
            available = True
            for r in h.fetch(key[0], *span):
                if (r.flag & 0xF04 or r.mapping_quality < cfg["min_bam_mapq"] or
                        (r.has_tag("NH") and r.get_tag("NH") != 1)):
                    continue
                name = r.query_name
                if not name or name == "*":
                    continue
                strand = read_strand(r, mode)
                if strand is None:
                    invalid.add(name)
                elif strand not in (key[1], "."):
                    excluded.add(name)
                else:
                    fragments[name].append((r.reference_start, r.cigartuples or ()))

        # If one mate has a contradictory XS, the untagged mate cannot
        # independently contribute to the opposite transcript in this window.
        junctions, paths = Counter(), []
        for name, reads in fragments.items():
            if name in excluded or name in invalid:
                continue
            blocks, splice = [], set()
            for start, cigar in reads:
                aligned, links = _aligned(start, cigar, anchor)
                blocks.extend(aligned)
                splice.update(links)
            junctions.update(splice)
            paths.append(blocks)
        return available, len(invalid), junctions, paths

    def read_counts(self, key, cds, host_cds, boundaries, cfg, mode, span, cache=False):
        """Reuse an expanded split-draft window across its member transcripts."""
        signature = key, span, mode, cfg["min_bam_mapq"], cfg["min_anchor_bp"]
        if cache and signature == self.cached_span:
            data = self.cached_fragments
        else:
            self.cached_span = self.cached_fragments = None
            data = self._fragments(key, span, cfg, mode)
            if cache:
                self.cached_span, self.cached_fragments = signature, data
        available, invalid_count, junctions, paths = data
        crosses, reaches = defaultdict(set), defaultdict(set)
        anchor = cfg["min_anchor_bp"]
        cds_ends = [b for a, b in cds]
        host_ends = [b for a, b in host_cds]
        covered = set()
        overlapping = host_fragments = 0
        for name, blocks in enumerate(paths):
            on_cds = on_host = False
            for a, b in blocks:
                if not on_cds and next(_intersections(a, b, cds, cds_ends), None):
                    on_cds = True
                for overlap in _intersections(a, b, host_cds, host_ends):
                    covered.add(overlap)
                    on_host = True
                for edge, side in boundaries:
                    if a <= edge-anchor and b >= edge+anchor:
                        crosses[edge].add(name)
                    if ((side == "right" and a <= edge-anchor and b >= edge) or
                            (side == "left" and a <= edge and b >= edge+anchor)):
                        reaches[edge].add(name)
            overlapping += on_cds
            host_fragments += on_host
        counts = [Counter({k: len(v) for k, v in d.items()}) for d in (crosses, reaches)]
        stats = dict(bam_contig_present=available, invalid_strand_fragments=invalid_count,
                     overlapping_fragments=overlapping, host_fragments=host_fragments,
                     host_covered_bp=sum(b-a for a, b in _union(covered)))
        return (junctions.copy(), *counts, stats)


class Support:
    def __init__(self, cfg, sj=(), full=(), bam=(), domains=(), library_strand=None,
                 input_digests=None):
        self.cfg = cfg["transcript"]
        self.max_evalue = cfg["overlap"]["domain_i_evalue_max"]
        self.default_mode = self.cfg.get("library_strand", "unstranded")
        self.modes = {}
        if isinstance(library_strand, Mapping):
            self.modes = {k: _check_mode(v) for k, v in library_strand.items()}
        elif library_strand is not None:
            self.default_mode = library_strand
        _check_mode(self.default_mode)
        self.samples = defaultdict(_Sample)
        self.hits = defaultdict(list)
        digests = dict(input_digests or {})
        seen = set()
        for kind, paths in (("bam", bam), ("sj", sj), ("full", full), ("domains", domains)):
            if isinstance(paths, (str, Path)):
                paths = [paths]
            for arg in paths or ():
                sample, sep, filename = str(arg).partition("=")
                if not sep:
                    sample, filename = "default", sample
                # Do not count the same library twice or let pre-aggregated
                # STAR counts bypass this sample's BAM orientation filters.
                if kind == "sj" and sample in self.samples and self.samples[sample].bams:
                    continue
                resolved = Path(filename).resolve(strict=True)
                if resolved not in digests:
                    with resolved.open("rb") as f:
                        digests[resolved] = hashlib.file_digest(f, "sha256").hexdigest()
                digest = digests[resolved]
                if (kind, digest) in seen:
                    continue
                seen.add((kind, digest))
                if kind == "domains":
                    for ident, name, left, right, ev in _domains(filename):
                        self.hits[ident].append((name, left, right, ev, filename))
                else:
                    self.samples[sample].load(kind, filename, self.cfg["min_anchor_bp"])

    def close(self):
        for sample in self.samples.values():
            sample.close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def _domain_summary(self, tid, length, attributes):
        hits = list(self.hits.get(tid, []))
        if attributes:
            hints = _TE.findall(str(attributes)) + _AUX.findall(str(attributes))
            for hint in sorted(set(hints)):
                hits.append((hint, None, None, None, "attribute"))
        rows, intervals, names = [], [], set()
        for name, a, b, ev, source in hits:
            kind = domain_kind(name)
            if kind == "auxiliary":
                status = "auxiliary"
            elif a is None or ev is None:
                status = "unlocalized"
            elif kind != "core":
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

    def evaluate(self, seqid, strand, tid, cds, suspects, protein_len, attributes="",
                 canonical_junctions=None, draft_introns=None, draft_novel_introns=None,
                 model_introns=None, draft_te_intervals=(), draft_span=None):
        """Assess each sample separately. Optional canonical introns are genomic, half-open."""
        cfg = self.cfg
        cds = sorted(map(tuple, cds))
        if strand not in {"+", "-"} or not cds or len(_union(cds)) != len(cds):
            raise ValueError(f"Invalid coding chain for {tid}")
        parts = _union(suspects)
        host_cds = minus(cds, parts)
        host_bp = sum(b-a for a, b in host_cds)
        n = len(cds)
        touched, extension, boundaries = set(), [], []
        host_lengths = []
        shortened = list(cds)
        for i, (a, b) in enumerate(cds):
            host_lengths.append(b-a)
            for x, y in parts:
                if x >= b or y <= a:
                    continue
                touched.add(i)
                host_lengths[-1] -= min(y, b) - max(x, a)
                if a < x < b:
                    boundaries.append((x, "right"))
                if a < y < b:
                    boundaries.append((y, "left"))
                if i == 0 and x <= a < y < b:
                    extension.append((y, "left"))
                    shortened[i] = (y, b)
                if i == n-1 and a < x < b <= y:
                    extension.append((x, "right"))
                    shortened[i] = (shortened[i][0], x)
        within = [edge for edge in boundaries if edge not in extension]
        host_anchor = any(0 <= j < n and host_lengths[j] >= 3
                          for i in touched for j in (i-1, i+1))
        introns = _introns(cds)
        internal = sorted(i for i in touched if 0 < i < n-1)
        skip = [(cds[i-1][1], cds[i+1][0]) for i in internal]
        retained = [v for i, v in enumerate(shortened) if i not in internal]
        te_exons = set(touched)
        for _, side in extension:
            te_exons.discard(0 if side == "left" else n-1)
        required = [j for i, j in enumerate(introns) if i in te_exons or i+1 in te_exons]
        host = [j for j in introns if j not in required]
        adjacent = [introns[-1 if side == "right" else 0] for _, side in extension if introns]
        span = cds[0][0], cds[-1][1]
        model = set(introns) | set(map(tuple, model_introns or ()))
        has_draft = draft_introns is not None
        draft = set(map(tuple, draft_introns or ()))
        novel = sorted(draft-model if draft_novel_introns is None else set(map(tuple, draft_novel_introns)))
        if not set(novel) <= draft or set(novel) & model:
            raise ValueError(f"Inconsistent novel draft junctions for {tid}")
        windows = [span, *draft, *model]
        if draft_span is not None:
            windows.append(tuple(draft_span))
        query_span = min(a for a, b in windows), max(b for a, b in windows)
        threshold = cfg["min_unique_reads_per_junction"]
        competition = dict(model_introns=model, draft_introns=draft if has_draft else None,
                           draft_novel_introns=novel if has_draft else None,
                           local_introns=required+adjacent, skip_introns=skip, locus_span=query_span,
                           suspect_intervals=_union(draft_te_intervals) if has_draft else parts,
                           min_fraction=cfg.get("min_alt_junction_ratio", .10))
        key = (seqid, strand)
        rows, sample_rows = [], []
        fields = ("host_junction_reads", "te_junction_reads", "skip_junction_reads",
                  "terminal_crossing_reads", "full_length_molecules")
        result = {field: [] for field in fields}
        states = set()
        for sample, s in sorted(self.samples.items()):
            unique, cross, reach = Counter(), Counter(), Counter()
            has_rna = bool({"bam", "sj"} & s.types)
            mode = self.modes.get(sample, self.default_mode)
            stats = dict(bam_contig_present=None, invalid_strand_fragments=None,
                         overlapping_fragments=None, host_fragments=None, host_covered_bp=None)
            if s.bams:
                unique, cross, reach, raw = s.read_counts(key, cds, host_cds, boundaries, cfg, mode,
                                                          query_span, cache=has_draft)
                if raw["bam_contig_present"]:
                    stats = raw
                else:
                    stats["bam_contig_present"] = False
                    has_rna = False
            # Retrieve exact draft links, shared splice sites, and unshared
            # alternatives spanning a suspect in a single regional query.
            counts = unique
            source = s.sj.get(key, {})
            if source:
                for tile in range(query_span[0]//4096, (query_span[1]-1)//4096+1):
                    for j in s.sj_by_bin.get((*key, tile), ()):
                        if j[0] < query_span[1] and j[1] > query_span[0]:
                            counts[j] = max(counts[j], source[j])
            # Draft review compares the complete original and projected paths.
            # Per-model motif filtering below applies to positive transcription
            # claims; it must not give the two members different denominators.
            competing_counts = counts.copy() if has_draft else counts
            weak = Counter()
            for j in introns + skip:
                weak[j] = s.weak.get(key, {}).get(j, 0)
                if canonical_junctions is not None and j not in canonical_junctions and j not in draft:
                    # Competing alternative junctions are outside the candidate
                    # motif set and must remain available for the conflict veto.
                    weak[j] = max(weak[j], counts.pop(j, 0))
            full = s.full.get(key, {})
            matched, negative, partial = [], [], []
            full_sj = Counter()
            for ident, chain in sorted(full.items()):
                if chain[-1][1] <= query_span[0] or chain[0][0] >= query_span[1]:
                    continue
                links = set(_introns(chain))
                full_sj.update(links)
                if chain[-1][1] <= span[0] or chain[0][0] >= span[1]:
                    continue
                if _covers(chain, cds):
                    matched.append(ident)
                    continue
                valid_skip = canonical_junctions is None or all(
                    j in canonical_junctions for j in skip if j in links)
                if (extension or skip) and valid_skip and _negative_chain(
                        chain, retained, extension, parts, cfg["min_anchor_bp"]):
                    negative.append(ident)
                elif (set(required) & links or
                      any(a < edge < b for edge, _ in boundaries for a, b in chain)):
                    partial.append(ident)
            # The independent-molecule and RNA fragment thresholds must not
            # borrow counts from one another or from a different library.
            rna_alt = {(d["start0"], d["end0"]): d for d in
                       splice_competition(competing_counts, min_reads=threshold, **competition)}
            fl_alt = {(d["start0"], d["end0"]): d for d in
                      splice_competition(full_sj, min_reads=cfg["min_full_length_molecules"],
                                         **competition)} if full_sj else {}
            alternatives = sorted(rna_alt.keys() | fl_alt.keys())
            clashes = {j for j in alternatives if rna_alt.get(j, {}).get("conflict")
                       or fl_alt.get(j, {}).get("conflict")}
            remote = {j for j in alternatives if (rna_alt.get(j) or fl_alt[j])["scope"] == "remote"}
            has_full = "full" in s.types
            fcount = len(matched)
            if has_full:
                result["full_length_molecules"].append(fcount)
            if has_rna:
                for field, js in zip(fields[:3], (host, required, skip)):
                    result[field].extend(counts[j] for j in js)
            if stats["bam_contig_present"]:
                result["terminal_crossing_reads"].extend(cross[x] for x, _ in extension)

            # Junctions flanking an exon do not establish transcription through
            # one or more TE fragments inside it. Require direct spanning reads
            # at each within-exon edge, or a molecule covering the whole chain.
            splice_positive = bool(required or adjacent) and all(
                counts[j] >= threshold for j in required + adjacent)
            rna_positive = splice_positive and (fcount > 0 or all(
                cross[x] >= threshold for x, _ in boundaries))
            sufficient = host_anchor and (fcount >= cfg["min_full_length_molecules"] or rna_positive)
            any_signal = (fcount or partial or any(counts[j] or weak[j] for j in required)
                          or any(cross[x] for x, _ in boundaries))
            host_min = cfg["min_unique_host_reads"]
            host_active = max((counts[j] for j in host+skip), default=0) >= host_min
            can_see = (bool(skip or extension)
                       and not within
                       and all(counts[j] >= host_min for j in skip)
                       and all(reach[x] >= host_min for x, _ in extension))
            full_negative = len(negative) >= cfg["min_host_full_length_negative"]
            if clashes:
                state = "conflict"
            elif touched and sufficient:
                state = "supported"
            elif touched and any_signal:
                state = "weak_positive"
            elif touched and (full_negative or (host_active and can_see)):
                state = "observable_zero"
            elif stats["bam_contig_present"] is False and not has_full:
                state = "unobservable"
            elif not host_active and not negative and not matched:
                state = "low_expression"
            else:
                state = "unobservable"
            states.add(state)
            sampled = stats["bam_contig_present"]
            support_mode = None
            if state == "supported":
                support_mode = "full_length" if fcount else mode if sampled else "sj"
            sample_rows.append(dict(
                sample=sample, transcript_id=tid, seqid=seqid, strand=strand, state=state,
                support_mode=support_mode, draft_novel_introns0=novel,
                draft_support_reads=[counts[j] for j in novel] if has_rna else None,
                third_conflict_count=len(clashes) if has_draft else 0,
                local_conflict_count=0 if has_draft else len(clashes),
                remote_alternative_count=len(remote),
                minor_alternative_count=len(alternatives)-len(remote)-len(clashes),
                max_alt_ratio=max((d["alt_ratio"] for d in rna_alt.values()
                                   if d["scope"] != "remote"), default=None),
                library_strand=mode if s.bams else None, **stats, host_bp=host_bp,
                host_coverage_fraction=stats["host_covered_bp"]/host_bp if sampled and host_bp else None,
                host_active=host_active, host_anchor=host_anchor,
                model_junction_reads=[counts[j] for j in introns] if has_rna else None,
                host_junction_reads=[counts[j] for j in host] if has_rna else None,
                te_junction_reads=[counts[j] for j in required] if has_rna else None,
                skip_junction_reads=[counts[j] for j in skip] if has_rna else None,
                supported_junctions=sum(counts[j] >= threshold for j in introns) if has_rna else None,
                canonical_junctions=(sum(j in canonical_junctions for j in introns)
                                     if canonical_junctions is not None else None),
                terminal_crossing_reads=[cross[x] for x, _ in extension] if sampled else None,
                terminal_reach_reads=[reach[x] for x, _ in extension] if sampled else None,
                internal_crossing_reads=[cross[x] for x, _ in within] if sampled else None,
                full_length_molecules=fcount if has_full else None,
                full_negative_molecules=len(negative) if has_full else None))
            common = dict(transcript_id=tid, sample=sample, seqid=seqid, strand=strand,
                          state=state, full_support_ids=matched, full_negative_ids=negative,
                          partial_support_ids=partial, scope=None, alt_reads=None,
                          canonical_reads=None, alt_ratio=None, endpoint_counts=None,
                          full_alt_ratio=None, full_endpoint_counts=None,
                          overlaps_suspect=None, bypasses_locus=False, conflict=False)
            for kind, js in (("host", host), ("te", required), ("skip", skip),
                             ("draft_support", novel)):
                for a, b in js:
                    j = a, b
                    rows.append(dict(**common, kind=kind, start0=a, end0=b,
                                     unique_reads=counts[j] if has_rna else None,
                                     filtered_reads=weak[j] if has_rna else None,
                                     full_count=full_sj[j] if has_full else None,
                                     host_edge_reads=None))
            for j in alternatives:
                alt, fl = rna_alt.get(j, {}), fl_alt.get(j, {})
                row = dict(**common, kind="remote_alternative" if j in remote else "alternative",
                           start0=j[0], end0=j[1], unique_reads=competing_counts[j] if has_rna else None,
                           filtered_reads=None, full_count=full_sj[j] if has_full else None,
                           host_edge_reads=None)
                row.update(alt)
                row.update(scope=(alt or fl)["scope"], overlaps_suspect=(alt or fl)["overlaps_suspect"],
                           bypasses_locus=(alt or fl)["bypasses_locus"],
                           full_alt_ratio=fl.get("alt_ratio"), full_endpoint_counts=fl.get("endpoint_counts"),
                           conflict=j in clashes)
                rows.append(row)
            for x, side in boundaries:
                kind = "terminal_boundary" if (x, side) in extension else "internal_boundary"
                rows.append(dict(**common, kind=kind, start0=x, end0=x,
                                 unique_reads=cross[x] if sampled else None, filtered_reads=None,
                                 full_count=fcount if has_full else None,
                                 host_edge_reads=reach[x] if sampled else None))
            if not introns and not boundaries:
                rows.append(dict(**common, kind="single_exon", start0=span[0], end0=span[1],
                                 unique_reads=None, filtered_reads=None,
                                 full_count=fcount if has_full else None, host_edge_reads=None))
        order = ("conflict", "supported", "weak_positive", "observable_zero",
                 "unobservable", "low_expression")
        state = next((v for v in order if v in states), "not_provided")
        supported = [r for r in sample_rows if r["state"] == "supported"]
        modes = [r["support_mode"] for r in supported]
        result.update(transcript_state=state, conflict=state == "conflict",
                      disallow_purge=state in {"weak_positive", "supported", "conflict"},
                      support_samples=[r["sample"] for r in supported], support_modes=modes,
                      unstranded_only_support=set(modes) == {"unstranded"},
                      draft_novel_introns0=novel,
                      draft_support_reads=[r["draft_support_reads"] for r in sample_rows],
                      third_conflict_samples=[r["sample"] for r in sample_rows if r["third_conflict_count"]],
                      junction_rows=rows, sample_rows=sample_rows)
        for k in ("third_conflict_count", "local_conflict_count", "remote_alternative_count",
                  "minor_alternative_count"):
            result[k] = sum(r[k] for r in sample_rows)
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
