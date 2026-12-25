# Read the Docs builds the manual independently of the analysis environment.
from pathlib import Path

project = "cellsnake"
author = "Sinan Uğur Umu"
release = (Path(__file__).resolve().parents[1] / "cellsnake/VERSION").read_text().strip()
extensions = ["myst_parser"]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
include_patterns = ["index.rst", "v2/*.md"]
myst_heading_anchors = 3
html_favicon = "_static/cellsnake-logo.png"
html_theme = "alabaster"
html_title = f"cellsnake {release}"
html_static_path = ["_static"]
templates_path = ["_templates"]
html_sidebars = {"**": ["guide.html"]}
html_theme_options = {"show_relbar_bottom": True}
html_show_copyright = False
html_use_index = False
