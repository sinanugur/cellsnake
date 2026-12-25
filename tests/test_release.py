"""Offline release checks. The publishing test replaces the GitHub CLI with fixtures."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import yaml

from tools.release import recipe


WORKFLOW = Path(".github/workflows/publish-pypi.yml")


class ReleaseTests(unittest.TestCase):
    def test_bioconda_recipe(self):
        version = Path("cellsnake/VERSION").read_text().strip()
        with TemporaryDirectory() as folder:
            source = Path(folder, f"cellsnake-{version}.tar.gz")
            source.write_bytes(b"demo")
            meta = recipe(version, source)
        self.assertTrue(meta["source"]["url"].endswith("/" + source.name))
        self.assertEqual(meta["source"]["sha256"], hashlib.sha256(b"demo").hexdigest())
        self.assertEqual(meta["extra"]["recipe-maintainers"], ["sinanugur"])
        self.assertEqual(meta["build"]["run_exports"], ['{{ pin_subpackage("cellsnake", max_pin="x") }}'])
        self.assertIn("test -s study/results/default/seurat.rds", meta["test"]["commands"])

    @unittest.skipUnless(WORKFLOW.exists(), "Publishing workflow is only in the Git checkout")
    def test_publishing_gate(self):
        workflow = yaml.load(WORKFLOW.read_text(), Loader=yaml.BaseLoader)
        self.assertEqual(list(workflow["on"]), ["workflow_dispatch"])
        jobs = workflow["jobs"]
        self.assertEqual(jobs["publish"]["needs"], "verify")
        self.assertEqual(jobs["publish"]["environment"]["name"], "pypi")
        self.assertEqual(jobs["publish"]["permissions"], {"id-token": "write"})
        self.assertNotIn("id-token", jobs["verify"]["permissions"])
        verify = jobs["verify"]["steps"][0]["run"]
        stub = """
        gh() {
          case "$1:$2" in
            api:*/jobs) echo "$JOBS" ;;
            api:*) echo "$RUN" ;;
            run:download) cp -r fixture checked ;;
            *) return 1 ;;
          esac
        }
        """
        run = dict(event="push", conclusion="success", head_sha="abc", head_branch="v2.0.0",
                   path=".github/workflows/release-checks.yml")
        env = dict(os.environ, GH_REPO="sinanugur/cellsnake", RUN_ID="42", GITHUB_SHA="abc",
                   GITHUB_REF="refs/tags/v2.0.0", GITHUB_REF_NAME="v2.0.0", RUN=json.dumps(run),
                   JOBS=json.dumps({"jobs": [{"name": "draft", "conclusion": "success"}]}))
        for case, overrides in {
            "valid": {}, "branch": {"GITHUB_REF": "refs/heads/main"},
            "prerelease": {"GITHUB_REF": "refs/tags/v2.0.0rc2"},
            "other commit": {"GITHUB_SHA": "def"}, "missing draft": {"JOBS": '{"jobs":[]}'},
            "failed checks": {"RUN": json.dumps(dict(run, conclusion="failure"))},
            "corrupt": {},
        }.items():
            with self.subTest(case=case), TemporaryDirectory() as folder:
                fixture = Path(folder, "fixture")
                fixture.mkdir()
                names = {"cellsnake-2.0.0.tar.gz", "cellsnake-2.0.0-py3-none-any.whl"}
                for name in names:
                    (fixture / name).write_bytes(b"ok")
                    digest = hashlib.sha256(b"ok").hexdigest()
                    (fixture / (name + ".sha256")).write_text(f"{digest}  {name}\n")
                if case == "corrupt":
                    (fixture / "cellsnake-2.0.0.tar.gz").write_bytes(b"changed")
                result = subprocess.run(["bash", "-c", stub + verify], cwd=folder,
                                        env={**env, **overrides}, capture_output=True)
                self.assertEqual(result.returncode == 0, case == "valid", result.stderr)
                if case == "valid":
                    self.assertEqual({p.name for p in Path(folder, "dist").iterdir()}, names)
