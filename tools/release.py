"""Build a wheel, reproducible PyPI sdist and candidate Bioconda recipe.

Run from the repository root with build, setuptools, wheel and PyYAML installed.
"""

import argparse
import gzip
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
import zipfile

import yaml


def normalize_source(source, dest):
    """Make the sdist independent of timestamps, build user and local umask."""
    with tarfile.open(source) as src, dest.open("wb") as raw, \
            gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed, \
            tarfile.open(fileobj=compressed, mode="w") as archive:
        for entry in sorted(src, key=lambda item: item.name):
            entry.uid = entry.gid = entry.mtime = 0
            entry.uname = entry.gname = ""
            entry.pax_headers.clear()
            entry.mode = 0o755 if entry.isdir() or entry.name.endswith("/bin/cellsnake") else 0o644
            archive.addfile(entry, src.extractfile(entry) if entry.isfile() else None)


def recipe(version, source):
    deps = yaml.safe_load(Path("environment.yml").read_text())["dependencies"]
    # A single equals sign in environment.yml is a version prefix.
    runtime = [dep.replace("=", " ", 1) + (".*" if "=" in dep else "") for dep in deps]
    repo = "https://github.com/sinanugur/cellsnake"
    return {
        "package": {"name": "cellsnake", "version": version},
        "source": {
            "url": f"https://pypi.org/packages/source/c/cellsnake/cellsnake-{version}.tar.gz",
            "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        },
        "build": {
            "number": 0,
            "noarch": "python",
            "run_exports": ['{{ pin_subpackage("cellsnake", max_pin="x") }}'],
            "entry_points": ["cellsnake = cellsnake.command_line:main"],
            "script": "{{ PYTHON }} -m pip install . --no-deps --no-build-isolation -v",
        },
        "requirements": {
            "host": ["python >=3.11", "pip", "setuptools >=77", "wheel"],
            "run": ["python >=3.11", *runtime],
        },
        "test": {
            "imports": ["cellsnake"],
            "commands": [
                f"cellsnake --version | grep -Fx '{version}'",
                "cellsnake doctor", "cellsnake example", "cellsnake run demo-input -o study",
                "test -s study/results/default/seurat.rds",
            ],
        },
        "about": {
            "home": repo, "license": "MIT", "license_file": "LICENSE",
            "summary": "Single-cell RNA analysis with Seurat v5 and Snakemake",
        },
        "extra": {"recipe-maintainers": ["sinanugur"]},
    }


def build(dest):
    version = Path("cellsnake/VERSION").read_text().strip()
    name = f"cellsnake-{version}"
    dest.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as stage:
        # The build frontend builds the wheel from the sdist, never the checkout.
        subprocess.run(
            [sys.executable, "-m", "build", "--no-isolation", "--outdir", stage],
            env={**os.environ, "SOURCE_DATE_EPOCH": "315532800"}, check=True,
        )
        source = dest / f"{name}.tar.gz"
        normalize_source(Path(stage) / source.name, source)
        wheel = dest / f"{name}-py3-none-any.whl"
        wheel.write_bytes((Path(stage) / wheel.name).read_bytes())
    with zipfile.ZipFile(wheel) as package:
        for pattern in ("VERSION", "defaults.yaml", "R/*.R", "workflow/Snakefile",
                        "workflow/scripts/*.R", "profiles/*/config.yaml"):
            for path in Path("cellsnake").glob(pattern):
                if package.read(path.as_posix()) != path.read_bytes():
                    raise ValueError(f"Incorrect wheel resource: {path}")
    for artifact in (source, wheel):
        checksum = hashlib.sha256(artifact.read_bytes()).hexdigest()
        line = f"{checksum}  {artifact.name}\n"
        (dest / (artifact.name + ".sha256")).write_text(line)
        print(line, end="")
    folder = dest / "bioconda"
    folder.mkdir(exist_ok=True)
    (folder / "meta.yaml").write_text(yaml.safe_dump(recipe(version, source), sort_keys=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path, nargs="?", default=Path("dist"))
    build(parser.parse_args().dest)
