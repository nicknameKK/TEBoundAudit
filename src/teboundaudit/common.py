"""Shared I/O and coordinate conventions. The independent scorer does not import this."""
import csv
import gzip
import hashlib
import json
import os
import platform
from pathlib import Path
import sys
import time
import tomllib
from urllib.parse import unquote

_package = Path(__file__).resolve().parent
# Keep ordinary file buffers independent of the shared filesystem's block size.
IO_BUFFER = 256 * 1024
# Wheels carry the two resources beside the Python modules. A source checkout
# uses the same files directly, without resolving against the caller's cwd.
DATA = _package
if _package.parent.name == "src" and not (_package / "config/defaults.toml").is_file():
    DATA = _package.parent.parent


def digest(path):
    with open(path, "rb", buffering=IO_BUFFER) as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def key(*values):
    return hashlib.sha256(json.dumps(values, separators=(",", ":")).encode()).hexdigest()


def event_id(refhash, seqid, strand, members):
    return "E" + key(refhash, seqid, strand, members)[:24]


def encoded(v):
    if v is None:
        return "."
    if isinstance(v, (list, dict, bool, tuple)):
        return json.dumps(v, ensure_ascii=False, separators=(",", ":"))
    return str(v)


def dump(path, data):
    # scan.json can contain a whole genome's worth of overlapping windows.
    with open(path, "w", encoding="utf8", buffering=IO_BUFFER) as f:
        json.dump(data, f, indent=2, ensure_ascii=False, default=str)
        f.write("\n")


def load(path):
    with open(path, encoding="utf8", buffering=IO_BUFFER) as f:
        return json.load(f)


def table(path, rows, columns=None):
    if not columns:
        rows = list(rows)
        columns = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", encoding="utf8", newline="", buffering=IO_BUFFER) as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns or ["event_id"])
        for r in rows:
            w.writerow([encoded(r.get(k)) for k in columns])


def readtsv(path):
    with open(path, encoding="utf8", newline="", buffering=IO_BUFFER) as f:
        yield from csv.DictReader(f, delimiter="\t")


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf8")
    return open(path, "rt", encoding="utf8", buffering=IO_BUFFER)


def fasta(path, seqid=None):
    """Read to EOF for duplicate detection, buffering only matching records."""
    with open_text(path) as fh:
        name, parts = None, None
        for line in fh:
            if line.startswith(">"):
                if parts is not None:
                    yield name, "".join(parts).upper()
                name = line[1:].split()[0]
                parts = [] if seqid is None or name == seqid else None
            elif parts is not None:
                if bases := line.strip():
                    parts.append(bases)
            elif name is None and line.strip():
                raise ValueError(f"Missing FASTA header in {path}")
        if parts is not None:
            yield name, "".join(parts).upper()


class Stage:
    def __init__(self, args):
        self.out = Path(args.out).resolve()
        self.cfg_path = Path(args.config).resolve()
        with self.cfg_path.open("rb", buffering=IO_BUFFER) as config:
            self.cfg = tomllib.load(config)
        self.hash = digest(self.cfg_path)
        self.params = dict(argv=sys.argv, options=vars(args), started=time.time(), config=self.cfg,
                           config_sha256=self.hash, commands=[], job_id=os.getenv("LSB_JOBID"),
                           host=platform.node(), source_sha256={x.name: digest(x) for x in
                           sorted(Path(__file__).parent.glob("*.py"))})
        self.files = {}
        self.out.mkdir(parents=True, exist_ok=False)
        self.record(self.cfg_path)
        self.log("started")

    def record(self, *paths):
        for path in paths:
            if not path:
                continue
            p = Path(path).resolve(strict=True)
            if p not in self.files:
                self.files[p] = dict(path=str(p), bytes=p.stat().st_size, sha256=digest(p))

    def previous(self, folder, name):
        folder = Path(folder)
        path = folder / name
        self.record(path, folder / "PARAMETERS.json", folder / "SHA256SUMS.txt")
        prior = load(folder / "PARAMETERS.json")
        if prior["config_sha256"] != self.hash:
            # a6 only changes final review. Require both a pinned upstream hash
            # and full equality of every setting used to obtain the evidence.
            cfg = {**self.cfg, "transcript":dict(self.cfg["transcript"])}
            cfg["transcript"].pop("original_splice_veto",None)
            allowed = ("scan.json","project.json")
            if prior["config_sha256"] == "7d33eeac32ee4a504e0c0ef779507025341167d5d4259ff78fadb65b0d5a77e6":
                allowed += ("evidence.json",)
            elif prior["config_sha256"] == "a7111f238b41f271c8b3e1efeebf787d0958d6fee1df380a256b0d7af7999993":
                cfg["transcript"].pop("min_alt_junction_ratio",None)
                cfg["transcript"].pop("library_strand",None)
            else:
                allowed = ()
            if name not in allowed or cfg != prior.get("config"):
                raise ValueError("Upstream configuration does not match this stage")
            self.params.setdefault("compatible_inputs",{})[str(path)] = prior["config_sha256"]
        for line in (folder / "SHA256SUMS.txt").read_text().splitlines():
            h, rel = line.split("  ", 1)
            if digest(folder / rel) != h:
                raise ValueError(f"Upstream file changed: {rel}")
        return load(path)

    def log(self, state):
        with open(self.out / "run.log", "a", buffering=IO_BUFFER) as f:
            print(time.time(), state, file=f)
        dump(self.out / "PARAMETERS.json", self.params)
        table(self.out / "INPUT_MANIFEST.tsv", self.files.values())

    def finish(self):
        self.params["ended"] = time.time()
        self.log("complete")
        checksums(self.out)


def checksums(out):
    paths = sorted(p for p in out.rglob("*") if p.is_file() and p != out / "SHA256SUMS.txt")
    lines = "".join(f"{digest(p)}  {p.relative_to(out)}\n" for p in paths)
    with (out / "SHA256SUMS.txt").open("w", buffering=IO_BUFFER) as f:
        f.write(lines)


def attrs(s):
    return {k: unquote(v) for attr in s.split(";") if "=" in attr for k, v in [attr.split("=", 1)]}


def union(intervals):
    ans = []
    for a, b in sorted(intervals):
        if b <= a:
            continue
        if ans and a <= ans[-1][1]:
            ans[-1][1] = max(b, ans[-1][1])
        else:
            ans.append([a, b])
    return ans


def length(intervals):
    return sum(b - a for a, b in union(intervals))


def intersect(a, b):
    return union((max(l, x), min(r, y)) for l, r in a for x, y in b if l < y and x < r)


def minus(a, b):
    result = union(a)
    for x, y in union(b):
        result = union(seg for l, r in result for seg in ((l, min(x, r)), (max(l, y), r)))
    return result


def distance(a, b):
    return min((max(0, l-y, x-r) for l, r in a for x, y in b), default=None)


def gaps(blocks):
    return [[a[1], b[0]] for a, b in zip(blocks, blocks[1:]) if a[1] < b[0]]


def rc(s):
    return s.translate(str.maketrans("ATGC", "TACG"))[::-1]


def orient(seq, strand):
    return seq if strand == "+" else rc(seq)


def seqpart(e, l, r):
    return e["dna"][l-e["offset"]:r-e["offset"]]


def orf(e, cds, phases=None):
    strand = e["strand"]
    coding = orient("".join(seqpart(e, a, b) for a, b in cds), strand)
    motifs = []
    for a, b in gaps(cds):
        x = orient(seqpart(e, a, b), strand)
        motifs.append(x[:2] + "-" + x[-2:])
    if strand == "-":
        motifs.reverse()
    valid = True
    total = 0
    for idx in (range(len(cds)) if strand == "+" else reversed(range(len(cds)))):
        if phases is not None and phases[idx] != (-total) % 3:
            valid = False
        total += cds[idx][1] - cds[idx][0]
    stops = {"TAA", "TGA", "TAG"}
    ptc = sum(coding[i:i+3] in stops for i in range(0, len(coding)-3, 3))
    complete = (valid and not ptc and total % 3 == 0 and coding.startswith("ATG")
                and coding[-3:] in stops and not set(coding) - set("ATGC"))
    return dict(complete=complete, phase_ok=valid, ptc=ptc, motifs=motifs,
                aa=total // 3 - int(coding[-3:] in stops and total % 3 == 0))
