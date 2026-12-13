"""Release invariants for both the source tree and installed CLI."""
import argparse
from contextlib import redirect_stdout
from io import StringIO
import platform
from pathlib import Path
import re
import tempfile
import tomllib
import unittest
from unittest.mock import patch

import teboundaudit
from teboundaudit.__main__ import main
from teboundaudit.common import DATA, Stage, digest, load, readtsv


ROOT = Path(__file__).resolve().parents[1]


class ReleaseTests(unittest.TestCase):
    def test_versions(self):
        project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf8"))["project"]
        self.assertEqual(teboundaudit.__version__, project["version"])
        with redirect_stdout(StringIO()) as out, self.assertRaises(SystemExit) as exit_status:
            main(["--version"])
        self.assertEqual(exit_status.exception.code, 0)
        self.assertEqual(out.getvalue().strip(), "teboundaudit " + project["version"])

    def test_bundled_resources_match_frozen_inputs(self):
        for row in (ROOT / "config/RC1_FREEZE.sha256").read_text().splitlines():
            checksum, path = row.split("  ")
            self.assertEqual(digest(DATA / path), checksum)
        fields = [r["field"] for r in readtsv(DATA / "docs/AUDIT_SCHEMA.tsv")]
        self.assertEqual(len(fields), 82)
        self.assertEqual(len(set(fields)), 82)
        self.assertIn("draft_review", fields)

    def test_portable_stage_host(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(platform, "node", return_value="node-test"):
            out = Path(tmp) / "stage"
            Stage(argparse.Namespace(config=DATA / "config/defaults.toml", out=out))
            self.assertEqual(load(out / "PARAMETERS.json")["host"], "node-test")

    def test_no_site_specific_paths(self):
        for p in Path(teboundaudit.__file__).parent.glob("*.py"):
            self.assertNotRegex(p.read_text(encoding="utf8"),
                                r"(?i)/(gss\d*|home|scratch|mnt|opt|gpfs|lustre)/|[a-z]:\\\\", p.name)

    def test_public_document_links(self):
        for name in ("README.md", "README_CN.md", "CHANGELOG.md", "docs/CLUSTER_REPLAY.md",
                     "docs/MASTER_EVIDENCE_INDEX.md", "examples/quickstart/README.md"):
            doc = ROOT / name
            for url in re.findall(r"\]\(([^)]+)\)", doc.read_text(encoding="utf8")):
                if url.startswith(("https://", "http://", "#")):
                    continue
                target = (doc.parent / url.split("#")[0]).resolve()
                self.assertTrue(target.is_relative_to(ROOT) and target.is_file(), (name, url))

    def test_demo_fits_offline_budget(self):
        demo = ROOT / "examples/quickstart"
        self.assertEqual(load(demo / "replay.json")["kind"], "SYNTHETIC_DEMO")
        self.assertLess(sum(p.stat().st_size for p in demo.rglob("*")
                            if p.is_file() and "__pycache__" not in p.parts), 500_000)
