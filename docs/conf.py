# Build locally: pip install -r docs/requirements.txt && sphinx-build -b html docs docs/build
project = "varigraph"
author = "Zezhen Du"
copyright = "2024, Zezhen Du"
extensions = ["myst_parser"]
myst_heading_anchors = 3  # GitHub-style heading anchors, e.g. quickstart.md#choose-ploidy
html_theme = "sphinx_rtd_theme"
exclude_patterns = ["build"]
