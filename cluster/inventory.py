"""Read-only Phase 0 inventory. No index generation, mapping or annotation."""
from __future__ import annotations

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
import subprocess
import sys
import time
import tomllib
from collections import Counter

HOME = Path("/gss1/home/radishlab6014")
WORK = HOME / "workstation"
ROOT = WORK / "TEBoundAudit"
BT = HOME / "BrassiTrace"
REF = HOME / "reference_genome"
ENV = HOME / "anaconda3/envs/liftoff_lb"
if not os.getenv("LSB_JOBID") or Path.cwd().parent != ROOT / "runs" or Path(sys.prefix) != ENV:
    raise SystemExit("Use the dedicated LSF job in liftoff_lb")
cfg = tomllib.loads(Path("defaults.toml").read_text())
p0 = cfg["phase0"]
mp = cfg["miniprot"]
now = lambda: datetime.datetime.now().astimezone().isoformat(timespec="seconds")
params = dict(phase=0, phase1_executed=False, job_id=os.environ["LSB_JOBID"], queue=os.getenv("LSB_QUEUE"),
              started=now(), slots=os.getenv("LSB_DJOB_NUMPROC"), host=socket.gethostname(),
              cwd=Path.cwd(), conda_prefix=ENV, config=cfg, commands=[], selected_tools={},
              tool_sha256={}, python=sys.executable, inventory_script="inventory.py",
              checksum_scope="All run files except checksum list and LSF spool files. Inputs separately hashed.")
errors = []


def save():
    Path("PARAMETERS.json").write_text(json.dumps(params, indent=2, sort_keys=True, default=str,
                                                  ensure_ascii=False) + "\n")


def table(name, cols, rows):
    with open(name, "x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(rows)


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def call(argv, purpose, timeout=None):
    cmd = [str(x) for x in argv]
    record = dict(purpose=purpose, argv=cmd, timeout_s=timeout or p0["version_timeout_s"])
    params["commands"].append(record)
    try:
        p = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=record["timeout_s"], text=True, errors="replace")
        rc, msg = p.returncode, p.stdout.strip()
    except (OSError, subprocess.TimeoutExpired) as e:
        rc, msg = -1, str(e)
    record["exit_code"] = rc
    return rc, msg


def disk():
    with open("DISK_QUOTA.txt", "x") as f:
        for args in (["df", "-Pk", "."], ["df", "-Pi", "."],
                     ["/usr/lpp/mmfs/bin/mmlsquota", "-u", HOME.name, "gss1"],
                     ["/usr/lpp/mmfs/bin/mmlsquota", "-g", "radishlab", "gss1"],
                     ["quota", "-s"]):
            rc, msg = call(args, "quota", p0["quota_timeout_s"])
            print("$", *args, "\nexit_code", rc, "\n", msg, file=f)


def environment():
    base = HOME / "anaconda3"
    shared = Path("/gss1/App_dir/anaconda3")
    dirs = [ENV / "bin", BT / "tools/miniprot-0.18", base / "envs/cutadapt/bin"]
    dirs += [Path(x) for x in os.environ["PATH"].split(":") if x.startswith("/")]
    for d in (base, HOME / ".conda", shared, HOME / "miniconda3"):
        dirs += [d / "bin", *sorted(d.glob("envs/*/bin"))]
    for d in (HOME / "software", BT / "tools", Path("/gss1/App_dir"), WORK / "changeT2Tgenome/software"):
        for entry in sorted(d.glob("*")):
            if re.search("miniprot|minimap2|samtools|edta|repeatmask|tesorter|hmmer|star|bedtools|gffread|agat|chimerate|teprof", entry.name, re.I):
                dirs += [entry, entry / "bin", entry / "source"]
    dirs = list(dict.fromkeys(dirs))
    params["search_bins"] = dirs
    mp_flags = ["-p", str(mp["p"]), "-G", str(mp["G"]), "-N", str(mp["N"]), "-T", str(mp["genetic_code"]),
                "-j", str(mp["splice_model"]), "-e", str(mp["extension_bp"]),
                *(["-u"] if mp["unmapped_queries"] else []),
                *[f"--{k}={mp[k]}" for k in ("outn", "outs", "outc")],
                *(["--gff"] if mp["gff"] else []), "-t", str(min(int(params["slots"] or 1), mp["threads"]))]
    params["miniprot_probe_flags"] = mp_flags
    tools = {
        "python": ("python", ["--version"]),
        "pysam": ("python", ["-c", "import pysam;print(pysam.__version__)"]),
        "miniprot": ("miniprot", mp_flags + ["--version"]),
        "minimap2": ("minimap2", ["--version"]),
        "samtools": ("samtools", ["--version"]),
        "EDTA": ("EDTA.pl EDTA edta", None),
        "RepeatMasker": ("RepeatMasker repeatmasker", None),
        "TEsorter": ("TEsorter tesorter", None),
        "hmmsearch": ("hmmsearch", ["-h"]),
        "bedtools": ("bedtools", ["--version"]),
        "gffread": ("gffread", ["--version"]),
        "AGAT": ("agat agat_convert_sp_gff2gff.pl agat_sp_statistics.pl", None),
        "STAR": ("STAR", ["--version"]),
        "ChimeraTE": ("ChimeraTE chimeraTE ChimeraTE.py ChimeraTE.sh chimeraTE.py chimerate", None),
        "TEProf3": ("TEProf3 teprof3 TEProf3.py teprof3.py", None),
    }
    # One directory listing per bin, then exact name matches. No optional workflows run.
    paths = {}
    for d in dirs:
        try:
            paths[d] = set(os.listdir(d))
        except (FileNotFoundError, NotADirectoryError):
            continue
        except OSError as exc:
            errors.append(("tool_bin", d, str(exc)))
    rows = []
    for tool, (names, args) in tools.items():
        found = set()
        for d, items in paths.items():
            if tool in {"python", "pysam"} and d != ENV / "bin":
                continue
            for name in names.split():
                if name not in items:
                    continue
                path = d / name
                if not path.is_file() or path in found:
                    continue
                found.add(path)
                source = "liftoff_lb" if d == ENV / "bin" else (
                    "PATH" if str(path) == shutil.which(name) else "external")
                rc, msg = ".", "."
                status = "PRESENT" if os.access(path, os.X_OK) else "NOT_EXECUTABLE"
                if args is not None and status == "PRESENT" and tool not in params["selected_tools"]:
                    rc, out = call([path, *args], "version_" + tool)
                    lines = [x.strip() for x in out.splitlines() if x.strip()]
                    msg = next((x for x in lines if re.search(r"\d+\.\d+", x)), (lines or ["."])[0])
                    status = "OK" if rc == 0 and lines else "FAILED"
                    if status == "OK":
                        params["selected_tools"][tool] = path
                        params["tool_sha256"][str(path)] = sha(path)
                rows.append((tool, source, status, path, rc, msg[:420]))
        if not found:
            rows.append((tool, ".", "NOT_FOUND_IN_SCOPE", ".", ".", "."))
    table("ENVIRONMENT.tsv", "tool source status executable exit_code detail", rows)
    binary = params["selected_tools"].get("miniprot")
    if binary:
        # Metadata only. Overriding -p before printing usage would hide the actual default.
        rc, usage = call([binary, *p0["miniprot_usage_argv"]], "unmodified_usage_no_inputs")
        Path("MINIPROT_HELP.txt").write_text(usage + "\n")
        flags = ["-p", "-G", "--gff", "--outs", "--outn", "--outc", "-N", "-T", "-t"]
        rows = []
        for flag in flags:
            line = next((s.strip() for s in usage.splitlines() if s.split()[:1] == [flag]
                         or s.strip().startswith(flag + "=")), "")
            m = re.search(r"\[([^\]]+)\]\s*$", line)
            rows.append((flag, m[1] if m else "FLAG" if line else "UNRESOLVED", line))
        table("MINIPROT_DEFAULTS.tsv", "flag help_value literal_usage", rows)
    save()


def pinned_inputs():
    rad = WORK / "changeT2Tgenome/RG_T2T_reference"
    rep = WORK / "T2T/7_Annotation/1_Repeat"
    chi = BT / "data/brassica_rapa/Chiifu"
    v41 = REF / "白菜"
    at = BT / "data/arabidopsis/TAIR10_EnsemblPlants63"
    atname = "Arabidopsis_thaliana.TAIR10"
    return {
        rad / "LB.fa": ("NAU-RG", "genome", "10de92de55f2628374fbdb7519f2faa59fecad7869cdfd4e27b84422d1666326"),
        rad / "LB_final.evm.gff3": ("NAU-RG", "genes", "8c7eeefb6ba11430f48b106e50248b9fbde9cafdbfa4d9559ce9f4c0d51f3a44"),
        rep / "LB.fa.out": ("NAU-RG", "repeatmasker_out", "."),
        rep / "LB.fa.out.gff": ("NAU-RG", "repeatmasker_gff", "."),
        WORK / "T2T_based_pangenomes/LB.TE.out.gff": ("NAU-RG", "te_gff_candidate", "."),
        chi / "Brara_Chiifu_V3.1.fa.gz": ("Chiifu_v3.1", "genome", "."),
        chi / "Brara_Chiifu_V3.1.gff.gz": ("Chiifu_v3.1", "genes", "."),
        BT / "data/validation/Chiifu/Brara_Chiifu_V3.5.gff.gz": ("Chiifu_v3.1", "v3.5_validation_only", "."),
        v41 / "Brapa_chiifu_v41_genome20230413.fasta.gz": ("Chiifu_v4.1", "genome", "."),
        v41 / "Brapa_chiifu_v41_gene20230413.gff3.gz": ("Chiifu_v4.1", "genes", "."),
        at / f"{atname}.dna.toplevel.fa.gz": ("Col-0_63", "genome", "."),
        at / f"{atname}.63.gff3.gz": ("Col-0_63", "genes", "."),
        at / f"{atname}.pep.all.fa.gz": ("Col-0_63", "protein_unfiltered", "."),
        REF / "At" / f"{atname}.dna.toplevel.fa.gz": ("Col-0_62", "genome", "."),
        REF / "At" / f"{atname}.62.gff3.gz": ("Col-0_62", "genes", "."),
        REF / "At" / f"{atname}.pep.all.fa": ("Col-0_62", "protein_unfiltered", "."),
    }


def classify(path):
    s = str(path).lower()
    n = path.name.lower()
    chi = re.search("chiifu|白菜|brapa_ch|brara_ch|cra008542|crr58912", s)
    at = re.search(r"tair10|araport|arabidopsis|thaliana|/at/|col[-_]?0", s)
    rad = re.search(r"/t2t/|nau[-_]?rg|/lb[_.]|rg_t2t", s)
    group = "Chiifu?" if chi else "Col-0?" if at else "NAU-RG?" if rad else "unassigned"
    if re.search("srr1702343[45]|m54168_233151_035444|m54217_180801_081331", s):
        return "Chiifu?", "pacbio_accession_candidate"
    if chi and n in {"source_manifest.json", "pacbio_archive_status.json"}:
        return group, "metadata_only"
    if n.endswith("sj.out.tab"):
        return group, "junctions"
    if chi and re.search(r"(\.bam|\.cram|\.sra|\.f(ast)?q(\.gz)?|\.bed12?(\.gz)?)$", n):
        return group, "rna_or_read_candidate"
    if chi and re.search("flnc|subreads|isoseq|iso-seq|pacbio", s) and re.search(r"\.(fa|fasta|gff3?|gtf|prefix|part|bin)(\.gz)?$", n):
        return group, "long_read_candidate"
    if re.search(r"\.(gff3?|gtf|bed|out|tsv|txt)(\.gz)?$", n) and re.search(
            r"edta|repeatmask|transpos|[._/-]te[._/-]|teanno|\.out\.gff|/1_repeat/|\.fa(sta)?\.out$|\.repeat\.", s):
        if not re.fullmatch(r"\d+\.out", n):
            return group, "repeat_candidate"
    if re.search(r"\.(fa|faa|fasta|pep)(\.gz)?$", n) and (
            re.search("non[-_]?te|no[-_]?te[._]|clean.*(host|prot|pep)|te[-_]?free|host[-_]?(prot|pep)", n)
            or (at and re.search(r"pep|prot|\.faa", n))):
        return group, "protein_provenance_unverified"
    return None


def discover(inputs):
    # Visit known validation trees before large benchmark directories. Give
    # each tree a separate portion of the total metadata and elapsed budgets.
    roots = [BT / "data", BT / "results/transcript_validation", BT / "work/transcript_validation",
             REF, WORK / "T2T/7_Annotation/1_Repeat", WORK / "T2T",
             WORK / "T2T_based_pangenomes", WORK / "changeT2Tgenome",
             WORK / "SVLofAudit/data", HOME / "FrameTrace", WORK, BT]
    stats, visited = [], set()
    params["per_root_file_budget"] = p0["search_entry_limit"] // len(roots)
    params["per_root_time_budget_s"] = p0["search_time_limit_s"] / len(roots)
    params["skipped_dirs"] = [".*", "node_modules", "__pycache__", "software", "envs", str(ROOT)]
    for root in roots:
        start = time.monotonic()
        limit = params["per_root_file_budget"]
        nd, nf, hits = 0, 0, 0
        status = "BOUNDED"
        def warn(exc):
            errors.append(("discovery", exc.filename, str(exc)))
        for base, dirs, names in os.walk(root, onerror=warn, followlinks=False):
            base = Path(base)
            if base in visited or base == ROOT:
                dirs[:] = []
                continue
            if time.monotonic() - start > params["per_root_time_budget_s"]:
                status = "LIMIT_REACHED"
                break
            visited.add(base)
            nd += 1
            dirs[:] = sorted(d for d in dirs if not d.startswith(".") and d not in params["skipped_dirs"]
                             and base / d not in visited and base / d != ROOT)
            if len(base.relative_to(root).parts) >= p0["search_max_depth"]:
                dirs[:] = []
            for n in sorted(names):
                if limit <= 0 or (nf % 256 == 0 and time.monotonic() - start > params["per_root_time_budget_s"]):
                    status = "LIMIT_REACHED"
                    break
                nf += 1
                limit -= 1
                path = base / n
                tags = classify(path)
                if tags and path not in inputs:
                    inputs[path] = (*tags, ".")
                    hits += 1
            if status == "LIMIT_REACHED":
                break
        stats.append((root, nd, nf, hits, status))
    table("SEARCH_SCOPE.tsv", "root dirs files extra_candidates status", stats)


def inventory(inputs, pinned):
    expected = {}
    sources = BT / "data/sources.tsv"
    if sources.is_file():
        with sources.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if re.fullmatch("[0-9a-f]{64}", row.get("sha256") or ""):
                    expected[BT / row["path"]] = row["sha256"]
        inputs[sources] = ("multi", "source_manifest", ".")
    params["known_hash_sources"] = ["FrameTrace phase0_cluster.Hr2MSH/INPUT_MANIFEST.tsv", str(sources)]
    budget = p0["discovery_total_limit_bytes"]
    cache, rows, verified = {}, [], {}
    def priority(path):
        group, role, _ = inputs[path]
        return (path not in pinned, group == "unassigned", role not in {"metadata_only", "junctions",
                "repeat_candidate", "pacbio_accession_candidate"}, str(path))
    for path in sorted(inputs, key=priority):
        group, role, exp = inputs[path]
        exp = expected.get(path, exp)
        digest, size, mt, real = ".", ".", ".", "."
        try:
            real = path.resolve(strict=True)
            st = path.stat()
            size, mt = st.st_size, st.st_mtime_ns
            key = (st.st_dev, st.st_ino, size, mt)
            if not real.is_relative_to(HOME) or not path.is_file():
                status = "PATH_ONLY_OUT_OF_SCOPE"
            elif size == 0:
                status = "EMPTY"
            elif path not in pinned and key not in cache and (size > min(
                    p0["discovery_single_file_limit_bytes"], budget) or group == "unassigned"):
                status = "PATH_ONLY_DISCOVERY"
            else:
                if key not in cache:
                    cache[key] = sha(path)
                    if path not in pinned:
                        budget -= size
                digest = cache[key]
                end = path.stat()
                if (end.st_dev, end.st_ino, end.st_size, end.st_mtime_ns) != key:
                    status = "CHANGED"
                elif exp != "." and digest != exp:
                    status = "HASH_MISMATCH"
                else:
                    status = "MATCH" if exp != "." else "HASHED"
                    verified[path] = digest
        except (OSError, RuntimeError) as exc:
            status = "UNREADABLE"
            errors.append(("input", path, str(exc)))
        rows.append((group, role, path, real, size, mt, digest, exp, status))
    table("INPUT_MANIFEST.tsv", "assembly_hint role path resolved_path bytes mtime_ns sha256 prior_sha256 status", rows)
    with open("INPUT_SHA256SUMS.txt", "x") as f:
        for path, digest in verified.items():
            print(f"{digest}  {path}", file=f)
    params["input_counts"] = Counter(row[-1] for row in rows)
    return verified


def lines(path):
    op = gzip.open if path.suffix == ".gz" else open
    return op(path, "rt", errors="replace")


def checks(inputs, verified):
    # Sanity checks, not a proof of assembly identity or protein cleanliness.
    lengths, rows, types, fasta = {}, [], [], []
    for path, (group, role, _) in inputs.items():
        if path not in verified or role not in {"genome", "protein_unfiltered"}:
            continue
        try:
            sizes = {}
            ident = None
            count = dup = 0
            with lines(path) as f:
                for line in f:
                    if line.startswith(">"):
                        ident = line[1:].split()[0]
                        count += 1
                        dup += ident in sizes
                        sizes[ident] = 0
                    elif ident:
                        sizes[ident] += len(line.strip())
            fasta.append((group, role, path, count, dup, sum(sizes.values()), next(iter(sizes), ".")))
            if role == "genome" and not dup:
                lengths[group] = sizes
        except (OSError, EOFError, IndexError) as exc:
            errors.append(("fasta", path, str(exc)))
    table("FASTA_CHECK.tsv", "assembly role path records duplicate_ids residues first_id", fasta)
    for path, (group, role, _) in inputs.items():
        if path not in verified or group not in lengths or role not in {
                "genes", "v3.5_validation_only", "repeatmasker_out", "repeatmasker_gff", "te_gff_candidate"}:
            continue
        counts, seqs, unknown, bad, oob = Counter(), set(), set(), 0, 0
        try:
            with lines(path) as f:
                for line in f:
                    if line.startswith("##FASTA"):
                        break
                    if line.startswith("#") or not line.strip():
                        continue
                    try:
                        if role == "repeatmasker_out":
                            a = line.split()
                            if not a[0].isdigit():
                                continue
                            seq, left, right, kind = a[4], int(a[5]), int(a[6]), a[10]
                        else:
                            a = line.rstrip("\r\n").split("\t")
                            if len(a) < 8:
                                bad += 1
                                continue
                            seq, left, right, kind = a[0], int(a[3]), int(a[4]), a[2]
                    except (ValueError, IndexError):
                        bad += 1
                        continue
                    counts[kind] += 1
                    seqs.add(seq)
                    if seq not in lengths[group]:
                        unknown.add(seq)
                    elif not 1 <= left <= right <= lengths[group][seq]:
                        oob += 1
            rows.append((group, role, path, sum(counts.values()), counts["CDS"], len(seqs), len(unknown),
                         ",".join(sorted(unknown)[:5]) or ".", oob, bad))
            types.extend((group, role, kind, n) for kind, n in sorted(counts.items()))
        except (OSError, EOFError) as exc:
            errors.append(("coordinates", path, str(exc)))
    table("COORDINATE_CHECK.tsv", "assembly role path rows CDS seqids unknown_ids examples out_of_bounds malformed", rows)
    table("FEATURE_TYPES.tsv", "assembly role type_or_class rows", types)


def main():
    save()
    print(now(), "checking quotas and environment")
    disk()
    environment()
    print(now(), "discovering named data")
    inputs = pinned_inputs()
    pinned = set(inputs)
    discover(inputs)
    print(now(), len(inputs), "paths, hashing core and bounded candidates")
    verified = inventory(inputs, pinned)
    print(now(), "checking reference lengths and feature coordinates")
    checks(inputs, verified)
    table("SEARCH_ERRORS.tsv", "stage path error", errors)
    params["missing_core_tools"] = sorted({"python", "pysam", "minimap2", "miniprot", "samtools"}
                                          - params["selected_tools"].keys())
    params["unverified_pins"] = sorted(pinned - verified.keys())
    params["finished"] = now()
    save()
    print(now(), params["input_counts"], "warnings", len(errors))


if __name__ == "__main__":
    main()
