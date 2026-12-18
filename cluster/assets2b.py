"""Read-only, bounded discovery of existing Phase 2B assets. No indexing or mapping."""
import argparse
from collections import Counter, deque
import csv
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import socket
import sys
import time


HOME = Path.home()
WORK = HOME/"workstation"
BT = HOME/"BrassiTrace"
REF = HOME/"reference_genome"
CHANGE = WORK/"changeT2Tgenome"
RG = "NAU-RG"
V3, V4, AT = "Chiifu_v3.1", "Chiifu_v4.1", "Col-0_TAIR10"
REFERENCES = {
    RG: (CHANGE/"RG_T2T_reference/LB.fa", "10de92de55f2628374fbdb7519f2faa59fecad7869cdfd4e27b84422d1666326"),
    V3: (BT/"data/brassica_rapa/Chiifu/Brara_Chiifu_V3.1.fa.gz",
         "73d31dffe130244983b1a9182f22469d70c5125c7f0dee4dc7a1f4bcbb4a09e6"),
    V4: (REF/"白菜/Brapa_chiifu_v41_genome20230413.fasta.gz",
         "2250647801298f12834546bc4e3ca5747ac22f5bdea1587bca203fb101719c41"),
    AT: (BT/"data/arabidopsis/TAIR10_EnsemblPlants63/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz",
         "80a13166003333ba4982b57abdb3d2b62037bc831f4da29ea378c1b776fff8e2"),
    "legacy_LB": (WORK/"T2T/4_Assembly/LB_t2t.fa", None),
}
MOVIES = {"SRR17023434": "m54168_233151_035444", "SRR17023435": "m54217_180801_081331"}
CHI = r"chiifu|chiifu[-_]?401|brara|brapa|brassica.?rapa|白菜|cra008542|crr58912"
ARAB = r"tair|araport|thaliana|arabidopsis|/at/|col[-_]?0|拟南芥"
RNA = r"rna.?seq|transcript|iso.?seq|flnc|star|hisat|转录|radish_transfer|/rg[-_]|/lb[._]|cra007992"
TE = r"edta|repeat|transpos|teanno|(?:^|[._/-])tes?(?:[._/-]|$)|\.fa(?:sta)?\.out|\.out\.gff"
SKIP = {"node_modules", "__pycache__", "software", "site-packages", "envs", "TEBoundAudit", "anaconda3"}
LIMITS = dict(depth=9, entries_per_root=40000, entries_per_target=350000, seconds_per_target=40,
              hits_per_target=2500, hash_bytes_per_target=8*1024**3, hash_bytes_per_file=2*1024**3,
              annotation_probe_rows=500, junction_probe_rows=2000000)


def classify(target, path):
    key, name = str(path).lower(), path.name.lower()
    annotation = re.search(r"\.(?:out|gff3?|bed|gtf|tsv|txt)(?:\.gz|\.bgz)?$", name)
    if target in ("Chiifu", "TAIR10"):
        if (annotation and re.search(CHI if target == "Chiifu" else ARAB, key)
                and re.search(TE, key) and not re.fullmatch(r"\d+\.out", name)):
            return "TE_candidate"
    if target == RG:
        if name.endswith(("sj.out.tab", "sj.out.tab.gz")):
            return "STAR_SJ"
        if name.endswith(".bam") and (re.search(RNA, key) or "t2t" in key):
            return "BAM"
        if re.search(r"iso.?seq|flnc|full.?length|全长", key) and re.search(
                r"\.(?:fa|fasta|fq|fastq|gff3?|gtf|bed12?)(?:\.gz)?$", name):
            return "IsoSeq_candidate"
        if re.search(RNA, key) and name in {"source_manifest.json", "sample_manifest.tsv",
                                            "samples.tsv", "sample_sheet.tsv", "sample_info.tsv"}:
            return "sample_metadata"
    if target == "PacBio":
        if name in {"pacbio_archive_status.json", "source_manifest.json"} and re.search(
                r"pacbio|subreads|isoseq|chiifu_13_model_review|prjna783071", key):
            return "archive_metadata"
        if accession(key) != "." or re.search(r"flnc|iso.?seq|prjna783071", key):
            if re.search(r"\.(?:fa|fasta|fq|fastq|bam|sra|xml|gff3?|gtf|part|cram)(?:\.gz|\.part)?$", name):
                return "long_read_candidate"
    return None


def accession(key):
    found = [a for a, movie in MOVIES.items() if movie in key.lower() or a.lower() in key.lower()]
    return found[0] if len(found) == 1 else "."


def subset(key):
    key = str(key).lower()
    if re.search(r"prefix|subsample|subset|preview|\.part\b|partial|truncat", key):
        return "PREFIX_OR_PARTIAL"
    if "5prime" in key or "chr2_g2425" in key:
        return "REVIEW_COPY"
    if re.search(r"[._/-]full[._/-]", key):
        return "FULL_PATH_HINT"
    return "UNSPECIFIED"


def molecule_type(key):
    key = str(key).lower()
    if subset(key) == "PREFIX_OR_PARTIAL":
        return "PARTIAL"
    if "subread" in key or key.endswith(".sra"):
        return "RAW_NOT_FLNC"
    if re.search(r"\.(?:gff3?|gtf|xml)(?:\.gz)?$", key):
        return "DERIVED_OR_METADATA"
    if "flnc" in key:
        return "FLNC_NAME_ONLY"
    return "UNCLASSIFIED"


def roots(target, errors):
    ref = [REF, BT/"data", WORK/"T2T", WORK/"T2T_based_pangenomes", CHANGE,
           HOME/"FrameTrace", WORK/"SVLofAudit", WORK/"formal_work"]
    tv = [BT/"results/transcript_validation", BT/"work/transcript_validation"]
    lead = {
        "Chiifu": [REF/"白菜", BT/"data/brassica_rapa", BT/"data/validation/Chiifu", *tv],
        "TAIR10": [REF/"At", BT/"data/arabidopsis"],
        RG: [CHANGE/"rnaseq_expression_LB", BT/"results/radish_transfer", BT/"work/radish_transfer",
             BT/"data/validation", *tv],
        "PacBio": [tv[0]/"chiifu_13_model_review", *tv, BT/"data/validation", REF/"白菜"],
    }
    extra = []
    for folder in (HOME, WORK, CHANGE, BT/"results", BT/"work"):
        try:
            with os.scandir(folder) as items:
                for item in items:
                    if item.is_dir(follow_symlinks=False) and re.search(
                            CHI+"|"+ARAB+"|"+RNA+"|"+TE+"|pacbio|subread|prjna783071|srr1702343|radish|萝卜",
                            item.name, re.I):
                        extra.append(Path(item.path))
        except OSError as e:
            errors.append((target, folder, str(e)))
    return list(dict.fromkeys([*lead[target], *sorted(extra), *ref, WORK]))


def discover(target, locations, scope, errors, limits=LIMITS):
    """Independent target budgets, breadth-first traversal, no directory symlinks."""
    seen, hits = set(), {}
    remaining = limits["entries_per_target"]
    deadline = time.monotonic() + limits["seconds_per_target"]
    for root in locations:
        queue = deque([(root, 0)])
        status, n, d, excluded, previous = "BOUNDED", 0, 0, 0, len(hits)
        if not root.is_dir() or root.is_symlink() or not root.resolve().is_relative_to(HOME.resolve()):
            queue.clear()
            status = "MISSING_LINK_OR_OUTSIDE"
        while queue:
            folder, depth = queue.popleft()
            if folder in seen:
                continue
            if not remaining or time.monotonic() >= deadline or len(hits) >= limits["hits_per_target"]:
                status = "TARGET_LIMIT"
                break
            seen.add(folder)
            d += 1
            try:
                children = []
                with os.scandir(folder) as entries:
                    for item in entries:
                        if n >= limits["entries_per_root"] or not remaining or len(hits) >= limits["hits_per_target"]:
                            status = "ROOT_LIMIT" if n >= limits["entries_per_root"] else "TARGET_LIMIT"
                            break
                        n += 1
                        remaining -= 1
                        if item.name.startswith(".") or item.name in SKIP:
                            excluded += 1
                        elif item.is_dir(follow_symlinks=False):
                            if depth < limits["depth"]:
                                children.append(Path(item.path))
                            else:
                                excluded += 1
                        elif item.is_file(follow_symlinks=False) or item.is_symlink():
                            path = Path(item.path)
                            role = classify(target, path)
                            if role and path.is_file():
                                hits[path] = role
                if status.endswith("LIMIT"):
                    break
                queue.extend((p, depth+1) for p in sorted(children))
            except OSError as exc:
                errors.append((target, folder, str(exc)))
        scope.append((target, root, d, n, len(hits)-previous, excluded, status, remaining))
    return hits


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def textfile(path):
    return (gzip.open if path.suffix in (".gz", ".bgz") else open)(path, "rt", errors="replace")


def write(path, fields, rows):
    with path.open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


def lengths(path):
    lengths_by_name = {}
    with textfile(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in lengths_by_name:
                    raise ValueError("duplicate reference ID")
                lengths_by_name[name] = 0
            else:
                lengths_by_name[name] += len(line.strip())
    if not lengths_by_name or min(lengths_by_name.values()) <= 0:
        raise ValueError("empty reference")
    return lengths_by_name


def match(observed, refs):
    if not observed:
        return "NO_DICTIONARY"
    found = [v for v, x in refs.items() if observed == x]
    return found[0] if len(found) == 1 else ("AMBIGUOUS" if found else "MISMATCH")


def fingerprint(p):
    a = p.stat()
    return a.st_dev, a.st_ino, a.st_size, a.st_mtime_ns


class Inventory:
    def __init__(self):
        self.manifest, self.cache, self.refs, self.first = {}, {}, {}, {}
        self.errors, self.scope, self.star, self.te, self.long, self.metadata = [], [], [], [], [], []
        self.spent = Counter()

    def record(self, path, group, role):
        if path in self.manifest:
            return self.manifest[path]
        real = path.resolve(strict=True)
        if not real.is_relative_to(HOME.resolve()) or not real.is_file():
            raise ValueError("outside workspace or nonregular file")
        state = fingerprint(real)
        size = state[2]
        if state not in self.cache and size <= LIMITS["hash_bytes_per_file"] and (
                self.spent[group]+size <= LIMITS["hash_bytes_per_target"]):
            self.cache[state] = sha(real)
            self.spent[group] += size
        if fingerprint(path) != state:
            raise ValueError("file changed")
        digest = self.cache.get(state, ".")
        ident = digest if digest != "." else state
        duplicate = self.first.setdefault(ident, path)
        status = "EMPTY" if not size else "HASHED" if digest != "." else "METADATA_ONLY_SIZE_OR_BUDGET"
        row = dict(target=group, role=role, path=path, resolved_path=real, bytes=size, mtime_ns=state[3],
                   sha256=digest, status=status, duplicate_of=duplicate if duplicate != path else ".")
        self.manifest[path] = row
        return row

    def small(self, p, role):
        if p.is_file():
            row = self.record(p, "metadata", role)
            if row["bytes"] <= 8*1024**2 and row["sha256"] != ".":
                return p.read_text(errors="replace")
        return ""

    def star_info(self, path):
        prefix = re.sub(r"(?i)SJ\.out\.tab(?:\.gz)?$", "", path.name)
        choices = [path.with_name(prefix+"Log.out"), path.with_name("Log.out"),
                   path.resolve().with_name("Log.out")]
        for log in dict.fromkeys(choices):
            text = self.small(log, "star_log")
            # STAR logs may contain a quoted absolute path with spaces. Don't
            # resolve a relative index against the inventory process's cwd.
            indexes = re.finditer(
                r"""(?:^|\s)(?:--)?genomeDir[ \t]+(?:"([^"\r\n]+)"|'([^'\r\n]+)'|([^"'\s]+))(?=\s|$)""",
                text,
            )
            for index in indexes:
                folder = Path(index[1] or index[2] or index[3])
                if folder.is_absolute() and not folder.drive.startswith("\\\\"):
                    break
            else:
                continue
            fastqs = re.search(r"(?:^|\s)(?:--)?readFilesIn\s+([^\n]+?)(?:\s+--|\n|$)", text)
            sq = {}
            for line in self.small(folder/"chrNameLength.txt", "star_lengths").splitlines():
                k, n = line.split()[:2]
                if k in sq:
                    raise ValueError("duplicate STAR sequence")
                sq[k] = int(n)
            params = self.small(folder/"genomeParameters.txt", "star_params")
            fa = re.findall(r"(?:^|\s)(?:--)?genomeFastaFiles\s+(\S+)", params)
            return match(sq, self.refs), log, folder, fa[-1] if fa else ".", fastqs[1][:600] if fastqs else "."
        return "NO_STAR_LOG", ".", ".", ".", "."

    def transcript(self, path, role, row):
        sample = path.parent.name
        status, src, idx, ref, reads, header = "UNVERIFIED", ".", ".", ".", ".", "."
        records, bad = 0, 0
        if role == "BAM":
            import pysam
            indices = [x for ext in (".bai", ".csi") for x in (path.with_suffix(ext), Path(str(path)+ext))]
            idx = next((x for x in indices if x.is_file()), None)
            if idx:
                self.record(idx, "metadata", "bam_index")
            with pysam.AlignmentFile(str(path), "rb", check_sq=False, require_index=False) as bam:
                status = match(dict(zip(bam.references, bam.lengths)), self.refs)
                info = bam.header.to_dict()
                header = hashlib.sha256(str(bam.header).encode()).hexdigest()
                names = sorted({r["SM"] for r in info.get("RG", []) if "SM" in r})
                sample = ",".join(names) or path.name
                src = ",".join(sorted({r.get("PN", r.get("ID", ".")) for r in info.get("PG", [])})) or "."
                commands = [r.get("CL", "") for r in info.get("PG", [])]
                reads = ",".join(re.findall(r"[^\s]+?\.f(?:ast)?q(?:\.gz)?", " ".join(commands)))[:600] or "."
                idx = str(idx) if idx and bam.has_index() else "NO_USABLE_INDEX"
        elif role == "STAR_SJ":
            status, src, idx, ref, reads = self.star_info(path)
            with textfile(path) as f:
                for line in f:
                    records += 1
                    if records > LIMITS["junction_probe_rows"]:
                        status = "ROW_LIMIT"
                        break
                    r = line.split()
                    if (len(r) != 9 or not all(x.isdigit() for x in r[1:]) or
                            not 1 <= int(r[1]) <= int(r[2]) <= self.refs.get(RG, {}).get(r[0], 0)):
                        bad += 1
        candidate = (status == RG and row["bytes"] > 0 and
                     (role == "BAM" or (records > 0 and not bad)))
        self.star.append([role, path, sample, subset(str(path)+" "+reads), status, src, idx, ref,
                          reads, header, records if role == "STAR_SJ" else ".",
                          bad if role == "STAR_SJ" else ".", row["duplicate_of"],
                          "RG_DICTIONARY_CANDIDATE" if candidate else "WITHHOLD"])

    def annotation(self, path, group):
        valid = {a for a in ((V3, V4) if group == "Chiifu" else (AT,)) if a in self.refs}
        rows = bad = signal = 0
        with textfile(path) as f:
            for i, line in enumerate(f):
                if rows >= LIMITS["annotation_probe_rows"] or i >= 2000:
                    break
                if line.startswith("#") or not line.strip():
                    continue
                r = line.split()
                try:
                    if path.name.lower().removesuffix(".gz").endswith(".out"):
                        if not r[0].isdigit():
                            continue
                        seq, a, b = r[4], int(r[5]), int(r[6])
                    elif ".bed" in path.name.lower():
                        seq, a, b = r[0], int(r[1])+1, int(r[2])
                    else:
                        seq, a, b = r[0], int(r[3]), int(r[4])
                except (ValueError, IndexError):
                    bad += 1
                    continue
                rows += 1
                valid = {v for v in valid if 1 <= a <= b <= self.refs[v].get(seq, 0)}
                signal += bool(re.search(r"transposable_element|retrotransposon|RepeatMasker|EDTA|"
                                         r"dispersed_repeat|(?:LTR|SINE|LINE|DNA|RC)/", line, re.I))
        name = str(path).lower()
        hint = (V3 if re.search(r"v?3[._]?1(?!\d)", name) else V4 if re.search(r"v?4[._]?1(?!\d)", name)
                else AT if "tair10" in name else ".")
        self.te.append((group, path, hint, rows, bad, signal, ",".join(sorted(valid)) if rows and valid else ".",
                        "CANDIDATE_ONLY" if rows and not bad and valid and signal else "WITHHOLD"))

    def run(self):
        for version, (p, expected) in REFERENCES.items():
            try:
                row = self.record(p, "reference", version)
                if expected and row["sha256"] != expected:
                    raise ValueError("Phase 0 digest mismatch")
                self.refs[version] = lengths(p)
            except (OSError, ValueError, EOFError) as exc:
                self.errors.append((version, p, str(exc)))
        for target in ("Chiifu", RG, "TAIR10", "PacBio"):
            print("Discovering", target, flush=True)
            found = discover(target, roots(target, self.errors), self.scope, self.errors)
            for path, role in sorted(found.items(), key=lambda x: (x[1] == "BAM", x[0])):
                try:
                    row = self.record(path, target, role)
                    if role.endswith("_metadata"):
                        data = self.small(path, role)
                        detail = re.findall(r'(?i)SRR1702343[45]|CRR\d+|RG[-_][a-z0-9_-]+|PRJNA\d+|'
                                            r'"(?:flnc_status|complete_raw_subreads|compressed_source_prefix_bytes)"'
                                            r'\s*:\s*["\w]+', data)
                        self.metadata.append((path, role, ",".join(dict.fromkeys(detail))[:1500] or "."))
                    elif role == "TE_candidate":
                        self.annotation(path, target)
                    elif role == "long_read_candidate":
                        self.long.append((path, accession(str(path)), molecule_type(path), subset(path), row["sha256"]))
                    else:
                        self.transcript(path, role, row)
                except (OSError, ValueError, KeyError, IndexError, EOFError, TypeError) as exc:
                    self.errors.append((target, path, str(exc)))

    def save(self, out):
        fields = "target role path resolved_path bytes mtime_ns sha256 status duplicate_of"
        write(out/"INPUT_MANIFEST.tsv", fields, (row.values() for row in self.manifest.values()))
        (out/"INPUT_SHA256SUMS.txt").write_text("".join(
            f"{r['sha256']}  {p}\n" for p, r in self.manifest.items() if r["sha256"] != "."))
        write(out/"SEARCH_SCOPE.tsv", "target root dirs entries hits skipped status remaining", self.scope)
        write(out/"SEARCH_ERRORS.tsv", "target path message", self.errors)
        write(out/"REFERENCE_LENGTHS.tsv", "assembly seqid length",
              ((v, k, n) for v, d in self.refs.items() for k, n in d.items()))
        write(out/"RG_TRANSCRIPTS.tsv", "kind path sample_or_name subset dictionary log_or_programs index "
              "star_fasta read_files header_sha256 sj_rows sj_invalid_vs_RG duplicate_of disposition", self.star)
        write(out/"TE_ANNOTATIONS.tsv", "target path version_hint sampled_rows malformed signals "
              "coordinate_compatible disposition", self.te)
        write(out/"PACBIO.tsv", "path run_hint type subset sha256", self.long)
        write(out/"SAMPLE_METADATA.tsv", "path role source_tokens", self.metadata)
        gaps = []
        for v in (V3, V4, AT):
            n = sum(v in r[6].split(",") and r[-1] == "CANDIDATE_ONLY" for r in self.te)
            gaps.append((v, "TE_GFF3" if v == AT else "RepeatMasker_or_EDTA", n,
                         "NEEDS_VERSION_PROVENANCE" if n else "NOT_CONFIRMED",
                         "Sampled coordinate compatibility cannot establish assembly identity or TE class."))
        for role in ("BAM", "STAR_SJ", "IsoSeq_candidate"):
            n = sum(r[0] == role and r[-1] == "RG_DICTIONARY_CANDIDATE" and r[-2] == "." for r in self.star)
            gaps.append((RG, role, n, "DICTIONARY_MATCH_REVIEW" if n else "NOT_CONFIRMED",
                         "Path counts after known duplicates. Review sample, subset and index. Never pool prefixes."))
        for run in MOVIES:
            n = sum(r[1] == run and r[2] == "FLNC_NAME_ONLY" for r in self.long)
            gaps.append((run, "complete_FLNC", n, "VERIFY_COMPLETENESS" if n else "NOT_CONFIRMED",
                         "Raw subreads, partial downloads and derived models cannot stand in for FLNC."))
        write(out/"GAPS.tsv", "assembly_or_run asset candidate_paths status qualification", gaps)
        return gaps


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    if not os.getenv("LSB_JOBID") or Path(os.getenv("CONDA_PREFIX", "")).name != "liftoff_lb":
        raise SystemExit("Submit via LSF in liftoff_lb")
    import pysam
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    audit = Inventory()
    def now():
        return datetime.datetime.now().astimezone().isoformat()
    p = dict(started=now(), argv=sys.argv, python=sys.version, pysam=pysam.__version__, host=socket.gethostname(),
             phase="2B", cwd=Path.cwd(), job=os.environ["LSB_JOBID"], queue=os.getenv("LSB_QUEUE"),
             slots=os.getenv("LSB_DJOB_NUMPROC"), conda=os.environ["CONDA_PREFIX"], limits=LIMITS,
             skip=sorted(SKIP), references=REFERENCES, movie_aliases=MOVIES,
             script=Path(__file__).resolve(), script_sha256=sha(Path(__file__)),
             policy="Bounded discovery only. No downloads. No index creation. No alignment. "
                    "Directory symlinks and dot files excluded. Digest budgets apply independently. "
                    "NOT_CONFIRMED never proves absence. No candidate authorized for pooling.")
    try:
        shutil.copyfile(__file__, out/"assets2b.py")
        audit.run()
        p.update(status="FINISHED", gaps=audit.save(out), warnings=len(audit.errors),
                 hash_bytes=audit.spent, limits_reached=sum(r[6].endswith("LIMIT") for r in audit.scope))
    except Exception as exc:
        p.update(status="FAILED", error=repr(exc))
        raise
    finally:
        p["ended"] = now()
        (out/"PARAMETERS.json").write_text(json.dumps(p, indent=2, default=str, ensure_ascii=False)+"\n")
        (out/"run.log").write_text(f"{p['started']} started\n{p['ended']} {p['status']}\n")
        (out/"SHA256SUMS.txt").write_text("".join(f"{sha(x)}  {x.name}\n" for x in sorted(out.iterdir())))


if __name__ == "__main__":
    main()
