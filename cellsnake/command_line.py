"""Parse user options and hand off to R. No biological data passes through Python."""

import argparse
import json
import os
from pathlib import Path
import shutil
import sys

from . import __version__


class Parser(argparse.ArgumentParser):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, allow_abbrev=False, **kwargs)


def build_parser():
    parser = Parser(
        prog="cellsnake",
        description="""Single-cell RNA analysis with Seurat v5

  cellsnake run data/ -o study    Check each sample and cluster cells together
  cellsnake run -o study          Resume with saved inputs and settings
  cellsnake run --help            See analysis options
  cellsnake example               Create a small offline dataset in demo-input/

Open study/results/index.html for the report and study/results/default/seurat.rds
for the Seurat object.""",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", title="commands", metavar="COMMAND")

    def command(name, description, project=True):
        sub = commands.add_parser(name, help=description, description=description)
        if project:
            sub.add_argument("-o", "--outdir", metavar="DIR", help="project directory (default: current directory)")
        return sub

    run = command("run", "Analyze samples or resume a project")
    init = command("init", "Prepare a project without running it")
    init.add_argument("--full", action="store_true", help="write all settings")
    for sub in (run, init):
        sub.add_argument("input", nargs="?", metavar="INPUT", help="filtered counts, sample directory, CSV, 10x H5 or Seurat RDS")
        sub.add_argument("-c", "--config", metavar="YAML", help="use a project configuration")

    example = command("example", "Prepare offline demo data or download four PBMC samples", False)
    example.add_argument("input", choices=("demo", "pbmc"), nargs="?", default="demo",
                         help="demo (default, offline) or pbmc (102 MiB download)")
    example.add_argument("-o", "--outdir", metavar="DIR", help="destination (default: demo-input or pbmc-input)")
    command("list", "List analyses and mark the active one")
    command("status", "Check project results").add_argument("--verify", action="store_true")
    command("history", "List previous runs").add_argument("-n", "--name")
    config = command("config", "Show or compare saved settings").add_mutually_exclusive_group()
    config.add_argument("-n", "--name")
    config.add_argument("--diff", nargs=2, metavar=("A", "B"))
    cache = command("cache", "Inspect or clean the shared cache")
    cache.add_argument("action", choices=("info", "clean"))
    cache.add_argument("--dry-run", action="store_true", help="preview cleanup")
    doctor = command("doctor", "Check the R and Snakemake environment", False)
    doctor.add_argument("--verbose", action="store_true", help="list package versions")
    refs = command("refs", "List, download or verify annotation references", False)
    refs.add_argument("action", choices=("list", "download", "verify", "path"), nargs="?", default="list")
    refs.add_argument("reference", nargs="?", help="reference name or species default (human, mouse)")
    command("version", "Show the cellsnake version", False)

    annotate = command("annotate", "Update cell type labels on a saved analysis")
    annotate.add_argument("-n", "--name", help="select one saved analysis")
    annotate.add_argument("--sample", help="sample name for an independent analysis")
    edits = annotate.add_mutually_exclusive_group(required=True)
    edits.add_argument("--labels", metavar="TSV", help="edited annotation template")
    edits.add_argument("--clear", action="store_true", help="remove overrides for this partition")
    annotate.add_argument("--dry-run", action="store_true", help="check labels without writing")

    plot = command("plot", "Plot genes from saved results")
    plot.add_argument("--genes", required=True, metavar="A,B", help="gene names or feature IDs")
    for sub in (run, plot, command("export", "Export a saved Seurat object"),
                command("report", "Rebuild a saved report")):
        selection = sub.add_mutually_exclusive_group()
        selection.add_argument("-n", "--name", help="select one analysis")
        selection.add_argument("--analyses", metavar="A,B", help="select several existing analyses")
        selection.add_argument("--all-analyses", action="store_true", help="select every analysis")
        sub.add_argument("--dry-run", action="store_true", help="preview work without writing")
        sub.add_argument("--verify", action="store_true", help="verify inputs and checkpoints")
    for sub in (run, plot):
        sub.add_argument("--format", choices=("pdf", "png", "svg"))

    run.add_argument("--from", metavar="PARENT", help="copy settings when creating a new analysis")
    run.add_argument("--until", choices=("qc",), metavar="qc", help="stop after quality control")
    run.add_argument("-j", "--cores", metavar="N", help="local CPU budget (default: 1)")
    run.add_argument("--no-export", action="store_true", help="skip Seurat export this time")
    run.add_argument("--no-report", action="store_true", help="skip analysis reports this time")
    run.add_argument("--offline", action="store_true", help="never download reference data")
    run.add_argument("--verbose", action="store_true", help="show the scheduler log")
    analysis = run.add_argument_group("analysis")
    mode = analysis.add_mutually_exclusive_group()
    mode.add_argument("--joint", dest="mode", action="store_const", const="joint")
    mode.add_argument("--independent", dest="mode", action="store_const", const="independent")
    analysis.add_argument("--integrate", choices=("none", "rpca", "cca"))
    analysis.add_argument("--batch", metavar="COLUMN", help="integration group (default: sample)")
    analysis.add_argument("--resolution", metavar="VALUE", help="positive number or auto for graph stability (default: 0.8)")
    analysis.add_argument("--resolutions", metavar="R1,R2", help="extra resolutions, exact candidates for auto, or none to reset")
    analysis.add_argument("--markers", choices=("fast", "wilcox", "none"))
    annotation = analysis.add_mutually_exclusive_group()
    annotation.add_argument("--annotation", choices=("auto", "singler", "markers", "none"), help="cluster annotation (default: auto)")
    annotation.add_argument("--no-annotation", dest="annotation", action="store_const", const="none")
    analysis.add_argument("--marker-panel", metavar="TSV", help="use a TSV for marker-only calls, add --annotation singler to validate predictions, or auto to reset")
    analysis.add_argument("--tissue", choices=("general", "pbmc"), help="select a reference by tissue")
    analysis.add_argument("--reference", metavar="NAME", help="override the reference, see cellsnake refs list")
    for key in ("nfeatures", "npcs", "dims", "seed"):
        analysis.add_argument("--" + key, metavar="N")

    qc = run.add_argument_group("quality control")
    qc.add_argument("--species", choices=("human", "mouse", "custom"))
    qc.add_argument("--qc", choices=("auto", "fixed", "none"))
    for key in ("nmads", "min-features", "max-features", "min-counts", "max-counts", "max-mito"):
        qc.add_argument("--" + key, metavar="VALUE")
    qc.add_argument("--doublets", choices=("none", "scdblfinder"))
    qc.add_argument("--doublet-action", choices=("flag", "remove"))
    qc.add_argument("--doublet-rate", metavar="FRACTION", help="expected rate or auto")
    execution = run.add_argument_group("advanced")
    execution.add_argument("--profile", help="local, slurm or a profile directory")
    execution.add_argument("--jobs", metavar="N", help="maximum simultaneous jobs")
    execution.add_argument("--rds-compression", choices=("gzip", "none"))
    return parser


def parse_args(argv):
    parser = build_parser()
    if not argv:
        parser.print_help()
        parser.exit()
    values = vars(parser.parse_args(argv))
    # Omitted options must not override saved project settings.
    return {key.replace("_", "-"): value for key, value in values.items()
            if value is not None and value is not False}


def main(argv=None):
    options = parse_args(sys.argv[1:] if argv is None else argv)
    if options["command"] == "version":
        print(__version__)
        return 0

    rscript = shutil.which("Rscript")
    if not rscript:
        print("cellsnake: Rscript not found. Activate the cellsnake Bioconda environment "
              "or install R and Seurat v5. See https://cellsnake.readthedocs.io/", file=sys.stderr)
        return 1
    if options["command"] == "run" and "dry-run" not in options and not shutil.which("snakemake"):
        print("cellsnake: Snakemake 9 not found. Activate your Bioconda environment "
              "or install 'cellsnake[snakemake]'.", file=sys.stderr)
        return 1
    engine = Path(__file__).resolve().parent / "R" / "engine.R"
    # Replace the launcher so signals and exit status go directly to the R process.
    os.execv(rscript, [rscript, "--vanilla", str(engine), json.dumps(options)])
