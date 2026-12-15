"""Sphinx configuration for the orchard documentation.

The site is built from Markdown alone: nothing in src/ is imported, because it needs the CASU tools and a Gaia database.
"""

import re

project = "orchard"
author = "Matthew Hooton"

extensions = ["myst_parser", "sphinx_copybutton", "sphinx_design"]
myst_enable_extensions = ["colon_fence"]
myst_heading_anchors = 4        # the same #anchors as GitHub, so that links work in both places

# Notes for whoever runs the servers. They stay in the repository and off the site, and links to them go to GitHub.
REPOSITORY_ONLY = ["job-queue.md", "promotion.md", "rerun-from-stage.md", "future-development.md",
                   "telescope-faults.md", "unrecoverable-nights.md"]
exclude_patterns = ["_build"] + REPOSITORY_ONLY

GITHUB = "https://github.com/mhooton/orchard/blob/main/docs/"


def link_to_github(app, docname, source):
    names = "|".join(re.escape(name) for name in REPOSITORY_ONLY)
    source[0] = re.sub(r"\]\(((?:%s)(?:#[^)]*)?)\)" % names, r"](%s\1)" % GITHUB, source[0])


def setup(app):
    app.connect("source-read", link_to_github)


html_theme = "sphinx_book_theme"     # lists every page in the sidebar
html_title = "orchard"
html_static_path = ["_static"]
html_show_sourcelink = False
html_context = {"default_mode": "auto"}     # follow the reader's own light or dark setting
html_theme_options = {
    "repository_url": "https://github.com/mhooton/orchard",
    "repository_branch": "main",
    "path_to_docs": "docs",
    "use_repository_button": True,
    "use_edit_page_button": True,
    "use_issues_button": True,
    "use_download_button": False,
    "show_toc_level": 2,
    "navigation_with_keys": False,
    "navbar_persistent": [],    # no second search box above the page
}
