# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'pdb_cpp'
copyright = '2025, Samuel Murail'
author = 'Samuel Murail'
release = '0.2.4'

# If extensions (or modules to document with autodoc) are in another
# directory, add these directories to sys.path here. If the directory is
# relative to the documentation root, use os.path.abspath to make it
# absolute, like shown here.
#
import os
import sys

# Since the addition of `.readthedocs.yaml` file, the following line is not needed anymore
# sys.path.insert(0, os.path.abspath('../../src/'))

# This command doesn't get any sense for me (previous one should be enough)
# sys.path.insert(0, os.path.abspath('../../src/pdb_cpp/'))

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration


extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.coverage',
    'sphinx.ext.todo',
    'sphinx.ext.viewcode',
    'sphinx.ext.githubpages',
    'sphinx.ext.todo',
    'sphinxarg.ext',
    'sphinx.ext.mathjax',
    'numpydoc',
    'myst_parser']

templates_path = ['_templates']
exclude_patterns = []

# The suffix(es) of source filenames.
# You can specify multiple suffix as a list of string:
#
# source_suffix = ['.rst', '.md']
source_suffix = ['.rst', '.ipynb', '.md']

myst_enable_extensions = [
    'dollarmath',
    'amsmath',
]
# Generate anchors for h1-h3 so pages can link to sections, e.g. io.md#writing-output
myst_heading_anchors = 3


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme ='sphinx_rtd_theme'
#html_static_path = ['_static']

# -- Options for manual page output ------------------------------------

# One entry per manual page. List of tuples
# (source start file, name, description, authors, manual section).
# The master toctree document.
master_doc = 'index'

man_pages = [
    (master_doc, 'pdb_cpp',
     'pdb_cpp Documentation',
     [author], 1)
]

# autodoc_mock_imports = ["numpy", "scipy", "pytest"]
autodoc_mock_imports = ["pytest"]

# Avoid generating per-method autosummary stub pages for numpydoc class members
# (pybind classes expose many members and trigger "stub file not found" warnings).
numpydoc_class_members_toctree = False
autosummary_generate = True
