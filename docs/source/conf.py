# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

# Configuration file for the Sphinx documentation builder.

import os
import sys
from pathlib import Path

# RTD installs only docs requirements; make the checkout importable from any cwd.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from nanoworks import __version__

# -- Project information

project = 'Nanoworks'
copyright = '2026, S.B. Lisesivdin, B.Sarikavak-Lisesivdin'
author = 'S.B. Lisesivdin'

release = __version__
version = '.'.join(__version__.split('.')[:2])

# -- General configuration

extensions = [
    'sphinx.ext.duration',
    'sphinx.ext.doctest',
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.intersphinx',
    'myst_parser',
]

source_suffix = {
    '.rst': 'restructuredtext',
    '.txt': 'markdown',
    '.md': 'markdown',
}

intersphinx_mapping = {
    'python': ('https://docs.python.org/3/', None),
    'sphinx': ('https://www.sphinx-doc.org/en/master/', None),
}
intersphinx_disabled_domains = ['std']

# Package builds must not fetch external inventories or advertise a local URL.
if os.environ.get('NANOWORKS_OFFLINE_DOCS') == '1':
    intersphinx_mapping = {}
    html_baseurl = ''
else:
    html_baseurl = os.environ.get('READTHEDOCS_CANONICAL_URL', '')

templates_path = ['_templates']

# -- Options for HTML output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_css_files = ['nanoworks-blue.css']
html_copy_source = True

# Publish the same raw agent resources in the web and bundled HTML manuals.
html_extra_path = ['llms.txt', '../../skills']

# -- Options for EPUB output
epub_show_urls = 'footnote'
