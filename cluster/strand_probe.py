"""Calibrate paired-end RNA library orientation on an independent Chr1 panel.

Use only indexed primary paired STAR BAM records. No SJ file is opened.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import socket
import sys
import time
from urllib.parse import unquote


LOCK = {
    "qualification/RG_pairs.tsv": "a947ecbe475552dc883b261048ffe55870995a44dd0ccffb756bab86d9877635",
    "qualification/INPUT_MANIFEST.tsv": "ad6e07282dd8b3185de6c00e6cd9918aa333852467d261a708a76f327a15b421",
    "assets/INPUT_MANIFEST.tsv": "83d7635151426ad0a978ff96a228f3ef7298eb073f7f955bd7aee3c4922f20d6",
    "assets/REFERENCE_LENGTHS.tsv": "69455f78951e4ea95a0c2895d1fe6ec2f263ad457321afd590e134a530533f25",
    "review/models.tsv": "a3236298c1a54b9d9be5e15ead4d6c1cc0025946c095e1f5953281647aafa7d0",
    "scan/models.tsv": "0556e5a463389dd7e4e6eafa1c449a6dc35f52a1d2482922d41625efece47d82",
    "scan/events.tsv": "ad341b0ba78611b339ad754ce292a73372f8bf5888c876e421773e2088ee5dea",
    "scan/INPUT_MANIFEST.tsv": "6e36502507b866281bd5bba74e0a55d600892cc3a300e31165e71192a5936890",
}
GENES = "8c7eeefb6ba11430f48b106e50248b9fbde9cafdbfa4d9559ce9f4c0d51f3a44"
RULES = dict(panel_per_strand=80, min_distinct_pairs_per_gene=30, min_genes_per_strand=5,
             min_pairs_per_strand=200, min_mapq=20, min_aligned_bp=30, min_cds_bp=450,
             min_xs_informative=50, min_xs_agreement=0.90, directional=0.90,
             unstranded_min=0.40, unstranded_max=0.60)
FIRST, SECOND = "fr-firststrand", "fr-secondstrand"
COUNTS = ("pairs", "read1_sense", "read1_antisense", "read2_sense", "read2_antisense",
          "xs_sense", "xs_antisense", "xs_conflict", "xs_missing", "spliced_pairs")


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, data, fields=None):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fields or list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def stamp(path):
    st = path.stat()
    return (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)


def record(files, path, expected=None, header=None):
    path = path.resolve(strict=True)
    state = stamp(path)
    value = digest(path) if header is None else "."
    if expected and value != expected:
        raise ValueError(f"pilot checksum mismatch: {path}")
    if stamp(path) != state:
        raise ValueError(f"input changed: {path}")
    files.append(dict(path=path, bytes=state[2], mtime_ns=state[3], sha256=value,
                      header_sha256=header or ".", scope="BAM header and metadata" if header else "file"))
    return state


def intervals(gff):
    loci = {}
    with gff.open() as f:
        for line in f:
            if not line.startswith("Chr1\t"):
                continue
            fields = line.rstrip().split("\t")
            if fields[2] != "gene":
                continue
            attrs = dict(x.split("=", 1) for x in fields[8].split(";") if "=" in x)
            gene = unquote(attrs["ID"])
            if gene in loci:
                raise ValueError("duplicate Chr1 gene ID")
            loci[gene] = (int(fields[3])-1, int(fields[4]), fields[6])
    return loci


def isolated(loci):
    """Exclude all gene overlaps, including antisense and unscanned genes."""
    active, blocked = {}, set()
    for gene, (start, end, _) in sorted(loci.items(), key=lambda x: x[1]):
        active = {g: right for g, right in active.items() if right > start}
        if active:
            blocked.update(active)
            blocked.add(gene)
        active[gene] = end
    return set(loci)-blocked


def spaced(candidates, n):
    pool = sorted(candidates, key=lambda g: (g["start0"], g["gene_id"]))
    k = min(len(pool), n)
    return [pool[((2*i+1)*len(pool))//(2*k)] for i in range(k)]


def panel(pilot, files):
    refs = rows(pilot/"scan/INPUT_MANIFEST.tsv")
    gff, = [Path(r["path"]) for r in refs if r["sha256"] == GENES]
    record(files, gff, GENES)
    loci = intervals(gff)
    clean = isolated(loci)
    events = {r["event_id"]: r for r in rows(pilot/"scan/events.tsv")}
    review = {r["transcript_id"]: r for r in rows(pilot/"review/models.tsv")}
    models = rows(pilot/"scan/models.tsv")
    multiplicity = Counter(r["gene_id"] for r in models)
    chosen = defaultdict(list)
    for row in models:
        tid, gid = row["transcript_id"], row["gene_id"]
        info, event = review[tid], events[row["event_id"]]
        exons = json.loads(row["exons"])
        if (gid not in clean or multiplicity[gid] != 1 or len(exons) < 2 or row["scope"] != "exon"
                or info["event_id"] != row["event_id"] or info["gene_id"] != gid
                or event["seqid"] != "Chr1" or event["n_gap_bp"] != "0"
                or info["orf_complete"] != "true" or info["searched"] != "true"
                or int(info["cds_bp"]) < RULES["min_cds_bp"] or int(info["te_bp"]) or int(info["domain_aa"])
                or int(info["strong_host_hits"]) < 1):
            continue
        left, right, strand = loci[gid]
        if strand != event["strand"] or not left <= exons[0][0] < exons[-1][1] <= right:
            raise ValueError("gene interval conflict for " + gid)
        chosen[strand].append(dict(gene_id=gid, transcript_id=tid, strand=strand, seqid="Chr1",
                                   start0=exons[0][0], end0=exons[-1][1], exons=exons,
                                   event_id=info["event_id"], cds_bp=info["cds_bp"]))
    frozen = [g for s in "+-" for g in spaced(chosen[s], RULES["panel_per_strand"])]
    return sorted(frozen, key=lambda g: g["start0"]), {s: len(chosen[s]) for s in "+-"}


def classify(c, n_genes):
    """Independent read1/read2 checks. XS reflects intron strand, not protocol."""
    n = c["pairs"]
    if n_genes < RULES["min_genes_per_strand"] or n < RULES["min_pairs_per_strand"]:
        return ".", "insufficient_depth"
    for m in ("read1", "read2"):
        if c[m+"_sense"] + c[m+"_antisense"] != n:
            return ".", "mate_accounting"
    xs = c["xs_sense"] + c["xs_antisense"] + c["xs_conflict"]
    if xs >= RULES["min_xs_informative"] and c["xs_sense"]/xs < RULES["min_xs_agreement"]:
        return ".", "xs_conflict"
    r1, r2 = c["read1_sense"]/n, c["read2_sense"]/n
    threshold = RULES["directional"]
    if c["read1_antisense"]/n >= threshold and r2 >= threshold:
        return FIRST, "pass"
    if r1 >= threshold and c["read2_antisense"]/n >= threshold:
        return SECOND, "pass"
    if all(RULES["unstranded_min"] <= r <= RULES["unstranded_max"] for r in (r1, r2)):
        return "unstranded", "pass"
    return ".", "intermediate_or_conflicting_orientation"


def admissible(read, exons, gaps):
    if (read.flag & 0xF0C or not read.is_proper_pair or not read.is_paired
            or read.is_read1 == read.is_read2 or read.reference_id != read.next_reference_id
            or read.mapping_quality < RULES["min_mapq"] or not read.has_tag("NH")
            or read.get_tag("NH") != 1):
        return False
    pos, aligned = read.reference_start, 0
    for op, n in read.cigartuples or ():
        if op in (0, 7, 8):
            if not any(l <= pos and pos+n <= r for l, r in exons):
                return False
            aligned += n
        elif op == 3:
            if (pos, pos+n) not in gaps:
                return False
        elif op == 2:
            if not any(l <= pos and pos+n <= r for l, r in exons):
                return False
        elif op in (1, 4, 5):
            continue
        else:
            return False
        pos += n
    return aligned >= RULES["min_aligned_bp"]


def counts(reads, gene):
    exons, strand = gene["exons"], gene["strand"]
    junctions = {(r, a) for (_, r), (a, _) in zip(exons, exons[1:])}
    stats, pending, done, positions = Counter(), {}, set(), set()
    for read in reads:
        stats["alignments"] += 1
        if not admissible(read, exons, junctions):
            stats["excluded_alignments"] += 1
            continue
        key = read.query_name
        if not key or key in done:
            stats["repeated_names"] += 1
            continue
        xs = read.get_tag("XS") if read.has_tag("XS") else "."
        mate = (read.is_read1, "-" if read.is_reverse else "+", read.reference_start,
                read.reference_end, read.next_reference_start, xs, read.cigarstring)
        if key not in pending:
            pending[key] = mate
            continue
        other = pending.pop(key)
        done.add(key)
        a, b = (mate, other) if mate[0] else (other, mate)
        if a[0] == b[0] or a[2] != b[4] or b[2] != a[4] or a[1] == b[1]:
            stats["inconsistent_mates"] += 1
            continue
        signature = (a[1:4], b[1:4], a[6], b[6])
        if signature in positions:
            stats["coordinate_duplicates"] += 1
            continue
        positions.add(signature)
        stats["pairs"] += 1
        stats["spliced_pairs"] += int("N" in a[6] or "N" in b[6])
        for i, x in enumerate((a, b), 1):
            stats[f"read{i}_" + ("sense" if x[1] == strand else "antisense")] += 1
        tags = {x[5] for x in (a,b) if x[5] in ("+", "-")}
        xs_state = ("missing" if not tags else "conflict" if len(tags) > 1
                    else "sense" if strand in tags else "antisense")
        stats["xs_"+xs_state] += 1
    stats["orphan_mates"] = len(pending)
    return stats


def summarize(sample, strand, stats, n_genes):
    call, reason = classify(stats, n_genes)
    n = stats["pairs"]
    xs = n-stats["xs_missing"]
    return dict(sample=sample, gene_strand=strand, expressed_genes=n_genes,
                **{k:stats[k] for k in COUNTS},
                read1_sense_fraction=stats["read1_sense"]/n if n else ".",
                read2_sense_fraction=stats["read2_sense"]/n if n else ".",
                xs_agreement=stats["xs_sense"]/xs if xs else ".", library_strand=call, reason=reason)


def probe(pilot, out, params, files):
    import pysam
    params["pysam"] = pysam.__version__
    for rel, sha in LOCK.items():
        record(files, pilot/rel, sha)
    pairs = rows(pilot/"qualification/RG_pairs.tsv")
    if (len(pairs) != 13 or any(len({r[k] for r in pairs}) != 13 for k in
                               ("sample","indexed_bam","index","input_r1","input_r2")) or
            any(r["decision"] != "REVIEW_ONCE" or
                any(r[k] != "true" for k in ("chr1_index_probe", "sj_full_source_ok", "same_reads"))
                for r in pairs)):
        raise ValueError("expected 13 uniquely qualified BAM pairs")
    qual = {r["path"]:r for r in rows(pilot/"qualification/INPUT_MANIFEST.tsv")}
    meta = {r["path"]:r for r in rows(pilot/"assets/INPUT_MANIFEST.tsv")}
    ref = {r["seqid"]:int(r["length"]) for r in rows(pilot/"assets/REFERENCE_LENGTHS.tsv")
           if r["assembly"] == "NAU-RG"}
    genes, params["eligible"] = panel(pilot, files)
    params["panel"] = Counter(g["strand"] for g in genes)
    if any(params["panel"][s] < RULES["min_genes_per_strand"] for s in "+-"):
        raise ValueError("insufficient clean genes")
    write(out/"panel.tsv", [dict(g, exons=json.dumps(g["exons"], separators=(",",":"))) for g in genes])
    stats_rows, diagnostics, libraries = [], [], []
    for row in pairs:
        sid = row["sample"]
        print("Probing", sid, flush=True)
        bam, bai = Path(row["indexed_bam"]), Path(row["index"])
        for path in (bam, bai):
            old = meta[str(path)]
            if (str(path.resolve()) != old["resolved_path"] or path.stat().st_size != int(old["bytes"])
                    or path.stat().st_mtime_ns != int(old["mtime_ns"])
                    or int(qual[str(path.resolve())]["bytes"]) != path.stat().st_size):
                raise ValueError("BAM/BAI metadata changed " + sid)
        idx = record(files, bai, qual[str(bai.resolve())]["sha256"])
        raw = record(files, bam, header=row["bam_header_sha256"])
        totals = {s:Counter() for s in ("+", "-", "both")}
        expressed = Counter()
        with pysam.AlignmentFile(str(bam), "rb", index_filename=str(bai), require_index=True) as align:
            if (not align.check_index() or dict(zip(align.references, align.lengths)) != ref or
                    hashlib.sha256(str(align.header).encode()).hexdigest() != row["bam_header_sha256"]):
                raise ValueError("unverified BAM header/index " + sid)
            for g in genes:
                stats = counts(align.fetch("Chr1", g["start0"], g["end0"]), g)
                include = stats["pairs"] >= RULES["min_distinct_pairs_per_gene"]
                fields = COUNTS + ("alignments", "excluded_alignments", "repeated_names", "inconsistent_mates",
                                   "coordinate_duplicates", "orphan_mates")
                stats_rows.append(dict(sample=sid, gene_id=g["gene_id"], strand=g["strand"],
                                       retained=int(include), **{k:stats[k] for k in fields}))
                if include:
                    for s in (g["strand"], "both"):
                        totals[s].update(stats)
                        expressed[s] += 1
        if stamp(bam) != raw or stamp(bai) != idx:
            raise ValueError("BAM/BAI changed during probe " + sid)
        checks = [summarize(sid, s, totals[s], expressed[s]) for s in ("+", "-", "both")]
        diagnostics.extend(checks)
        calls = {r["library_strand"] for r in checks}
        if len(calls) == 1 and "." not in calls:
            libraries.append(dict(sample=sid, bam=bam, library_strand=calls.pop()))
        else:
            params["withheld"].append(sid)
    write(out/"per_gene.tsv", stats_rows)
    write(out/"diagnostics.tsv", diagnostics)
    if params["withheld"] or len(libraries) != 13:
        raise ValueError("insufficient or conflicting strand evidence for " + ",".join(params["withheld"]))
    params["calls"] = Counter(r["library_strand"] for r in libraries)
    write(out/"libraries.tsv", libraries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if (not os.getenv("LSB_JOBID") or os.getenv("LSB_DJOB_NUMPROC") != "2" or
            os.getenv("LSB_QUEUE") != "normal" or Path(os.getenv("CONDA_PREFIX","")).name != "liftoff_lb"):
        raise SystemExit("Requires LSF normal, two slots and liftoff_lb")
    pilot = args.pilot.resolve(strict=True)
    out = args.out.resolve()
    if out.is_relative_to(pilot):
        raise ValueError("output cannot be inside the pilot")
    out.mkdir(parents=True, exist_ok=False)
    files = []
    params = dict(start=time.time(), argv=sys.argv, cwd=str(Path.cwd()), pilot=str(pilot),
                  job=os.environ["LSB_JOBID"], slots=2, queue=os.environ["LSB_QUEUE"], host=socket.gethostname(),
                  python=sys.version, conda=os.environ["CONDA_PREFIX"], withheld=[], rules=RULES, lock=LOCK,
                  evidence="BAM only. The SJ tables use the same reads and were never opened.",
                  selection="Exact pilot cohort, no other overlapping gene, multi-exon, full ORF, strong host, "
                            "zero CDS TE and TE domain. Equally spaced coordinate ranks per strand, then depth gate.",
                  counting="Primary proper paired reads with NH=1 and no QC/duplicate flags. Annotated exons and "
                           "introns only. One fragment per name and unique paired alignment geometry and CIGAR. "
                           "XS is an independent consistency check. BAM SHA-256 delegated to full evidence job.",
                  status="FAILED")
    try:
        record(files, Path(__file__))
        shutil.copyfile(__file__, out/"strand_probe.py")
        probe(pilot, out, params, files)
        params["status"] = "SUCCESS"
    except Exception as exc:
        params["error"] = repr(exc)
        raise
    finally:
        params["end"] = time.time()
        write(out/"INPUT_MANIFEST.tsv", files, ["path","bytes","mtime_ns","sha256","header_sha256","scope"])
        (out/"PARAMETERS.json").write_text(json.dumps(params, indent=2)+"\n")
        (out/"run.log").write_text(f"{params['start']} start\n{params['end']} {params['status']} {params.get('error','')}\n")
        (out/"SHA256SUMS.txt").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(out.iterdir())))


if __name__ == "__main__":
    main()
