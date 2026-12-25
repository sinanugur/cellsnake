"""Offline release checks with fixtures for GitHub and Docker."""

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
DOCKER_WORKFLOW = Path(".github/workflows/publish-docker.yml")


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

    @unittest.skipUnless(DOCKER_WORKFLOW.exists(), "Publishing workflow is only in the Git checkout")
    def test_docker_release(self):
        workflow = yaml.load(DOCKER_WORKFLOW.read_text(), Loader=yaml.BaseLoader)
        self.assertEqual(workflow["on"]["release"], {"types": ["published"]})
        self.assertEqual(workflow["on"]["workflow_dispatch"]["inputs"]["tag"]["required"], "true")
        jobs = workflow["jobs"]
        matrix = jobs["build"]["strategy"]["matrix"]["include"]
        self.assertEqual({item["arch"]: item["runner"] for item in matrix},
                         {"amd64": "ubuntu-24.04", "arm64": "ubuntu-24.04-arm"})
        self.assertEqual(jobs["build"]["needs"], "resolve")
        self.assertEqual(jobs["publish"]["needs"], ["resolve", "build"])
        self.assertEqual(jobs["build"]["steps"][0]["with"]["ref"], "${{ needs.resolve.outputs.sha }}")
        check = jobs["resolve"]["steps"][-1]["run"]
        fixture = """
        gh() { echo "$RELEASE"; }
        git() {
          case "$1" in
            rev-parse) [[ "$3" == "refs/tags/$TAG^{commit}" ]] && echo abc ;;
            show) [[ "$2" == abc:cellsnake/VERSION ]] && echo "$VERSION" ;;
            *) return 1 ;;
          esac
        }
        """
        release = dict(tag_name="v2.0.0", draft=False, id=42, prerelease=False)
        manual = dict(os.environ, GITHUB_EVENT_NAME="workflow_dispatch", GITHUB_REF="refs/heads/main",
                      GITHUB_REPOSITORY="example/cellsnake", TAG="v2.0.0", VERSION="2.0.0",
                      RELEASE=json.dumps(release), GITHUB_SHA="main-commit")
        for case, overrides in {
            "manual": {}, "automatic": {"GITHUB_EVENT_NAME": "release", "GITHUB_SHA": "abc"},
            "moved tag": {"GITHUB_EVENT_NAME": "release"}, "wrong branch": {"GITHUB_REF": "refs/heads/dev"},
            "draft": {"RELEASE": json.dumps(dict(release, draft=True))},
            "wrong release": {"TAG": "v2.0.1"}, "wrong version": {"VERSION": "2.0.1"},
            "invalid tag": {"TAG": "../main"},
        }.items():
            with self.subTest(case=case), TemporaryDirectory() as folder:
                output = Path(folder, "output")
                result = subprocess.run(["bash", "-c", fixture + check], capture_output=True, text=True,
                                        env={**manual, **overrides, "GITHUB_OUTPUT": str(output)})
                self.assertEqual(result.returncode == 0, case in ("manual", "automatic"), result.stderr)
                if result.returncode == 0:
                    self.assertEqual(output.read_text().splitlines(),
                                     ["tag=v2.0.0", "sha=abc", "id=42", "prerelease=false"])

        publish = jobs["publish"]["steps"][-1]["run"]
        stub = """
        gh() { echo 42; }
        docker() {
          case "$3" in
            create) echo "$@" ;;
            inspect) echo "$MANIFEST" ;;
            *) return 1 ;;
          esac
        }
        """
        manifest = {"manifests": [{"platform": {"os": "linux", "architecture": arch}}
                                  for arch in ("arm64", "amd64")]}
        env = dict(os.environ, IMAGE="example/cellsnake", GITHUB_REPOSITORY="example/cellsnake",
                   TAG="v2.0.1", MANIFEST=json.dumps(manifest), RELEASE_ID="42",
                   PRERELEASE="false", AMD64="sha256:aaa", ARM64="sha256:bbb")
        for case, overrides in {
            "current": {}, "older": {"RELEASE_ID": "41"},
            "prerelease": {"PRERELEASE": "true", "TAG": "v2.0.2rc1"},
            "missing digest": {"ARM64": ""}, "incomplete image": {"MANIFEST": '{"manifests":[]}'},
        }.items():
            with self.subTest(case=case):
                settings = {**env, **overrides}
                result = subprocess.run(["bash", "-c", stub + publish], env=settings,
                                        capture_output=True, text=True)
                self.assertEqual(result.returncode == 0, case in ("current", "older", "prerelease"))
                if case == "missing digest":
                    self.assertNotIn("create", result.stdout)
                elif result.returncode == 0:
                    self.assertIn("example/cellsnake:" + settings["TAG"][1:], result.stdout)
                    self.assertEqual("example/cellsnake:latest" in result.stdout, case == "current")
                    for arch in ("AMD64", "ARM64"):
                        self.assertIn("example/cellsnake@" + settings[arch], result.stdout)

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
