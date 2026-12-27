# Sphinx configuration of the HPCCS documentation.
# Local build: pip install -r requirements.txt && sphinx-build -W -b html . _build/html

project = "HPCCS"
author = "Leandro Zanotto and contributors"
copyright = "2017, State University of Campinas"

extensions = ["sphinx.ext.mathjax"]
exclude_patterns = ["_build", "requirements.txt"]

html_theme = "sphinx_rtd_theme"
html_title = "HPCCS documentation"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
