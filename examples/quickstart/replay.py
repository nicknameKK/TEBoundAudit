#!/usr/bin/env python3
"""Replay only the eight archived SYNTHETIC_DEMO miniprot calls."""
import hashlib
import json
from pathlib import Path
import sys


def digest(filename):
    return hashlib.sha256(Path(filename).read_bytes()).hexdigest()


archive = json.loads(Path(__file__).with_name("replay.json").read_text(encoding="ascii"))
args = sys.argv[1:]
if archive["kind"] != "SYNTHETIC_DEMO":
    raise SystemExit("Unknown replay format")
if args == archive["options"]+["--version"]:
    print("SYNTHETIC_DEMO archived alignment replay. No live alignment.", file=sys.stderr)
    print(archive["version"])
elif args[:-2] == archive["options"] and digest(args[-1]) == archive["library_sha256"]:
    window = digest(args[-2])
    if window not in archive["windows"]:
        raise SystemExit("No synthetic alignment for this window")
    print("SYNTHETIC_DEMO replay, window SHA256 "+window, file=sys.stderr)
    sys.stdout.write(archive["windows"][window])
else:
    raise SystemExit("SYNTHETIC_DEMO replay requires the packaged options, library and windows")
