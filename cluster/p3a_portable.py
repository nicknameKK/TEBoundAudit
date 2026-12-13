"""Collect the read-only Phase 3A review subset, using Python 3.11+.

python p3a_portable.py PILOT_RUN FULL_RUN EDTA_RUN OUT

OUT must be new. No scientific stages are rerun. Original data tables, argv
and source manifests retain their exact bytes. New indexes use relative
paths. The caller supplies the source snapshot, job logs and final checksums.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile


SUMS = "SHA256SUMS.txt"
GFF = "Col-0.EDTA.TEanno.gff3"
RAW_FIELDS = ("stage", "event_id", "kind", "raw_path", "bytes", "sha256", "log_path", "log_sha256")
CONFIG = "f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def records(path):
    with path.open(encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def write(path, fields, rows):
    with path.open("x", encoding="utf8", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def local(root, name):
    path = Path(name)
    check(not path.is_absolute() and ".." not in path.parts and path.parts,
          f"Unsafe source entry {name!r}")
    source = root/path
    check(source.resolve(strict=True).is_relative_to(root) and source.is_file(),
          f"Missing file or link outside {root}: {name}")
    return source


def verify(folder, name=SUMS, *, external=False):
    """Rehash original files, including large intermediates that will be omitted."""
    manifest = local(folder, name)
    hashes = {}
    for line in manifest.read_text(encoding="utf8").splitlines():
        expected, sep, item = line.partition("  ")
        check(sep and re.fullmatch("[0-9a-f]{64}", expected) and item not in hashes,
              f"Invalid or duplicate entry in {manifest}: {line!r}")
        source = Path(item) if external else local(folder, item)
        if external:
            check(source.is_absolute() and source.is_file(), f"Invalid input lock path {item}")
        check(digest(source) == expected, f"Source checksum mismatch {source}")
        hashes[item] = expected
    check(hashes, f"Empty source manifest {manifest}")
    return hashes


RESERVED = {"con", "prn", "aux", "nul", *(f"com{i}" for i in range(1, 10)),
            *(f"lpt{i}" for i in range(1, 10))}


def portable_files(root):
    names = set()
    files = {}
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root).as_posix()
        key = rel.casefold()
        check(not path.is_symlink() and key not in names and not re.search(r'[<>:"\\|?*\x00-\x1f]', rel)
              and all(not s.endswith((" ", ".")) and s.partition(".")[0].casefold() not in RESERVED
                      for s in Path(rel).parts),
              f"Non-portable output or case collision at {rel}")
        names.add(key)
        if path.is_file():
            files[rel] = path
    return files


class Bundle:
    def __init__(self, root):
        self.root = root
        self.entries = {}
        self.summary = {}

    def copy(self, run, rel, dest, expected=None):
        source = local(run, rel)
        path = self.root/dest
        check(not path.exists() and path.is_relative_to(self.root) and ".." not in path.parts,
              f"Duplicate or invalid target {dest}")
        path.parent.mkdir(parents=True, exist_ok=True)
        expected = expected or digest(source)
        shutil.copyfile(source, path)
        check(path.stat().st_size == source.stat().st_size and digest(path) == expected,
              f"Copy changed {source}")
        if path.name == "proposed_fixes.gff3":
            path.chmod(0o444)
        self.entries[dest] = dict(path=dest, run=run.name, source=rel, bytes=path.stat().st_size,
                                  sha256=expected, origin="copied")

    def metadata(self, run, group, names):
        for name in ("REVISION", "INFERENCE_REVISION", "FROZEN.sha256", *names):
            self.copy(run, name, group+"/"+name)

    def stage(self, run, group, stage, *, prefix="work/"):
        src = prefix+stage
        folder = run/src
        check(folder.resolve(strict=True) == folder, "Linked stage directory "+src)
        hashes = verify(folder)
        seen = {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}
        check(seen == set(hashes) | {SUMS}, "Stage inventory differs from source checksums "+src)
        dest = group+"/"+stage+"/"
        self.copy(run, src+"/"+SUMS, dest+"SOURCE_SHA256SUMS.txt")
        for item, expected in sorted(hashes.items()):
            path = Path(item)
            if len(path.parts) != 1 or not (
                path.suffix in {".tsv", ".jsonl", ".domtblout", ".log", ".gff3"}
                or item in {"PARAMETERS.json", "summary.json", "selected_event_ids.txt"}
            ):
                continue
            self.copy(run, src+"/"+item, dest+item, expected)
        if "summary.json" in hashes:
            check(load(folder/"summary.json")["status"] == "PASS", "Unapproved report "+src)
        else:
            meta = load(folder/"PARAMETERS.json")
            check(meta["status"] == "SUCCESS" and meta["config_sha256"] == CONFIG,
                  "Stage failed or configuration mismatch "+src)
        return hashes

    def finish(self):
        files = portable_files(self.root)
        for name, path in files.items():
            if name not in self.entries:
                self.entries[name] = dict(path=name, run=".", source=".", bytes=path.stat().st_size,
                                          sha256=digest(path), origin="derived")
        check(files.keys() == self.entries.keys(), "File inventory incomplete")
        write(self.root/"PORTABLE_MANIFEST.tsv", ("path", "run", "source", "bytes", "sha256", "origin"),
              (self.entries[name] for name in sorted(self.entries)))
        self.summary.update(
            status="PASS", indexed_files=len(files), indexed_bytes=sum(r["bytes"] for r in self.entries.values()),
            inventory="PORTABLE_MANIFEST.tsv covers this collector's payload before outer sealing, "
                      "excluding the inventory and this summary. Sources are relative to the named run.",
            scope="Original tables, commands and source metadata preserve historical paths. "
                  "SOURCE_SHA256SUMS.txt and run locks describe original cluster files. "
                  "Raw projection indexes are relative to each original work directory. Raw files, "
                  "intermediate JSON, window and translation FASTA files are omitted. "
                  "The outer package checksum file covers the distributed files.")
        (self.root/"PORTABLE_SUMMARY.json").write_text(
            json.dumps(self.summary, indent=2, ensure_ascii=False)+"\n", encoding="utf8")
        portable_files(self.root)
        return self.summary


def projections(work, dest, stages):
    """Require a one-to-one correspondence among commands, timings and raw files."""
    commands, raw_files = Counter(), {}
    for stage, hashes in stages.items():
        meta = load(work/stage/"PARAMETERS.json")
        for name, value in hashes.items():
            if name.startswith("raw/") and name.endswith((".gff3.gz", ".log")):
                raw_files[stage+"/"+name] = value
        if "commands_path" not in meta:
            check(stage == "refined", "No commands for "+stage)
            continue
        stream = meta["commands_path"]
        check(hashes[stream] == meta["commands_sha256"], "Command checksum mismatch "+stage)
        with (work/stage/stream).open(encoding="utf8") as f:
            for line in f:
                cmd = json.loads(line)
                if cmd["kind"] == "version":
                    continue
                kind = {"window":"padded", "core":"core"}[cmd["kind"]]
                commands[stage, cmd["event_id"], kind] += 1
    used = set()
    attempts = []
    expected = Counter((stage, row["event_id"], "padded") for stage in stages if stage != "refined"
                       for row in records(work/stage/"windows.tsv"))
    expected.update(("refined", row["event_id"], "padded") for row in records(work/"refined/reprojection.tsv")
                    if row["reprojected"] == "true")
    for row in records(work/"timing/windows.tsv"):
        stage, eid, kind = (row[k] for k in RAW_FIELDS[:3])
        check(stage in stages and kind in ("padded", "core") and re.fullmatch(r"E[0-9a-f]{24}", eid),
              "Unexpected timing entry "+str((stage, eid, kind)))
        prefix = f"{stage}/raw/{eid}" + (".core" if kind == "core" else "")
        raw, log = prefix+".gff3.gz", prefix+".log"
        check(raw not in used and log not in used and Path(row["raw_path"]).resolve(strict=True) == work/raw
              and raw_files[raw] == row["sha256"] and raw_files[log] == row["log_sha256"]
              and (work/raw).stat().st_size == int(row["bytes"]), "Raw/timing mismatch "+raw)
        used.update((raw, log))
        attempts.append({**{k:row[k] for k in RAW_FIELDS if k in row}, "raw_path":raw, "log_path":log})
    keys = Counter((r["stage"], r["event_id"], r["kind"]) for r in attempts)
    parents = Counter(r["event_id"] for r in records(work/"scan/events.tsv"))
    check(commands == keys and keys and set(raw_files) == used and set(keys.values()) == {1},
          "Projection, command and timing file sets differ")
    check(Counter(k for k in keys if k[2] == "padded") == expected and
          all((s, e, "padded") in keys for s, e, _ in keys) and
          Counter(e for s, e, _ in expected.elements() if s != "refined") == parents,
          "Unexpected parent or child window set")
    write(dest/"raw_projections.tsv", RAW_FIELDS, attempts)
    (dest/"raw_projections.sha256").write_text(
        "".join(f"{row['sha256']}  {row['raw_path']}\n" for row in attempts), encoding="utf8")
    return dict(parent_windows=sum(parents.values()), raw_projections=len(attempts),
                raw_bytes=sum(int(row["bytes"]) for row in attempts),
                core_rechecks=sum(row["kind"] == "core" for row in attempts),
                child_windows=sum(row["stage"] == "refined" and row["kind"] == "padded" for row in attempts))


def chromosome(bundle, run, group):
    pilot = group == "pilot"
    pass_files = ("PILOT_PASS.sha256",) if pilot else ("FULL_PASS.sha256", "AUDIT_COMPLETE.sha256")
    for name in pass_files:
        verify(run, name)
    work = run/"work"
    dest = bundle.root/group
    bundle.metadata(run, group, ["SOURCES", "STAGES.tsv", "INPUT_LOCK.sha256", *pass_files])
    bundle.copy(run, "work/project/shards.json", group+"/project/shards.json")
    shards = load(work/"project/shards.json")["shards"]
    check(shards == ["part000", "part001", "part002"], "Unexpected shard roster")
    stages = {}
    for stage in ["scan", "domains", *("project/"+n for n in shards), "refined", "A/evidence",
                  "A/result", "timing", "check" if pilot else "topics"]:
        hashes = bundle.stage(run, group, stage)
        if stage.startswith("project/") or stage == "refined":
            stages[stage] = hashes
    stats = projections(work, dest, stages)
    stats.update(run=run.name, revision=(run/"REVISION").read_text().strip(),
                 audit_sha256=digest(dest/"A/result/audit.tsv"),
                 formal_events=load(dest/"timing/summary.json")["formal_events"])
    bundle.summary[group] = stats


def edta(bundle, run):
    source_hashes = verify(run, "PASS.sha256")
    bundle.metadata(run, "edta", ["PRECHECK", "PASS.sha256"])
    bundle.stage(run, "edta", "review/genome_qc", prefix="")
    qc = run/"review/genome_qc"
    summary = load(qc/"summary.json")
    check(summary["suitable_for_audit"] and not summary["errors"], "EDTA did not pass QC")
    inputs = {r["role"]:r["sha256"] for r in records(qc/"INPUT_MANIFEST.tsv")}
    check(inputs["fasta"] == source_hashes["genome/Col-0.fa"] and inputs["edta_gff3"] == source_hashes[GFF],
          "EDTA validation inputs changed")
    logs = run/"review/genome"
    meta = load(logs/"PARAMETERS.json")
    check(meta["status"] == "OUTPUT_PRESENT" and [x["phase"] for x in meta["commands"]] == ["dependencies", "edta"]
          and all(x["exit_code"] == 0 for x in meta["commands"]), "Incomplete EDTA job")
    for path in sorted(logs.iterdir()):
        if path.suffix in {".tsv", ".log"} or path.name == "PARAMETERS.json":
            rel = path.relative_to(run).as_posix()
            bundle.copy(run, rel, "edta/"+rel)
    bundle.copy(run, "review/genome_qc.log", "edta/review/genome_qc.log")
    native_name = Path(meta["native_output"]).name
    check(native_name in ("Col-0.fa.mod.EDTA.TEanno.gff3", "Col-0.fa.EDTA.TEanno.gff3"),
          "Unknown native EDTA annotation filename "+native_name)
    native = local(run, "genome/"+native_name)
    check(digest(native) == digest(local(run, "review/genome/TEanno.gff3")) == source_hashes[GFF],
          "Native and released EDTA annotations differ")
    bundle.copy(run, GFF, "edta/"+GFF, source_hashes[GFF])
    # Some EDTA versions leave links to the native library in the job tree.
    # Dereference only under this run. Prefer the prefix of the native annotation.
    genome = run/"genome"
    library = genome/native_name.replace("TEanno.gff3", "TElib.fa")
    if not library.is_file():
        choices = [p for p in sorted(genome.glob("*.EDTA.TElib.fa")) if p.is_file()]
        if not choices:
            choices = [p for p in sorted(genome.rglob("*.EDTA.TElib.fa")) if p.is_file()]
        check(len(choices) == 1, f"Cannot uniquely identify native EDTA TElib.fa: {choices}")
        library = choices[0]
    rel = library.relative_to(run).as_posix()
    library = local(run, rel)
    inventory = {r["path"]:int(r["bytes"]) for r in records(logs/"artifacts.tsv")}
    for item in (native, library):
        key = item.resolve(strict=True).relative_to(genome).as_posix()
        check(inventory.get(key) == item.stat().st_size > 0, "EDTA artifact mismatch "+key)
    with library.open("rb") as f:
        check(f.read(1) == b">", "Native EDTA library is not FASTA")
    dest = "edta/genome/"+library.name
    bundle.copy(run, rel, dest)
    bundle.summary["edta"] = dict(run=run.name, job=meta["job"], native_gff3="genome/"+native_name,
                                  annotation="edta/"+GFF, annotation_sha256=source_hashes[GFF],
                                  library=dest, library_sha256=bundle.entries[dest]["sha256"],
                                  library_digest_scope="Computed at collection. Original job recorded artifact sizes.",
                                  fasta_sha256=source_hashes["genome/Col-0.fa"])


def check_sources(pilot, full, tracks):
    for run in (pilot, full, tracks):
        frozen = verify(run, "FROZEN.sha256")
        check(frozen["config/defaults.toml"] == CONFIG, "Not the frozen a6 configuration")
    check(len({digest(r/"FROZEN.sha256") for r in (pilot, full, tracks)}) == 1,
          "Frozen sources differ between runs")
    lock = {Path(p).resolve():v for p, v in verify(full, "INPUT_LOCK.sha256", external=True).items()}
    check(digest(pilot/"INPUT_LOCK.sha256") == digest(full/"INPUT_LOCK.sha256")
          and lock[(tracks/GFF).resolve()] == digest(tracks/GFF)
          and lock[(tracks/"genome/Col-0.fa").resolve()] == digest(tracks/"genome/Col-0.fa"),
          "Mismatched chromosome input locks")
    te, host, prior = (pilot/"SOURCES").read_text().split()
    check(te == tracks.name and prior == "NONE" and
          (full/"SOURCES").read_text().split() == [te, host, pilot.name],
          "Runs are not the recorded pilot and its continuation")
    check(digest(pilot/"full_scan"/SUMS) == digest(full/"work/scan"/SUMS)
          and load(pilot/"work/scan/PARAMETERS.json")["parent_scan_sha256"] == digest(full/"work/scan/scan.json"),
          "Chromosome scan differs from the pilot parent scan")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("pilot_run", "full_run", "edta_run", "out"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    csv.field_size_limit(max(csv.field_size_limit(), 64 << 20))
    pilot, full, tracks = (r.resolve(strict=True) for r in (args.pilot_run, args.full_run, args.edta_run))
    target = args.out.resolve()
    check(not args.out.is_symlink() and not target.exists(), "OUT must be a new directory")
    check_sources(pilot, full, tracks)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".p3a-collect-", dir=target.parent) as tmp:
        bundle = Bundle(Path(tmp)/"payload")
        edta(bundle, tracks)
        chromosome(bundle, pilot, "pilot")
        chromosome(bundle, full, "chr4")
        summary = bundle.finish()
        bundle.root.rename(target)
    print(json.dumps(summary, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
