import os
import sys
import types
sys.path.insert(0, os.path.abspath('..'))

# Some macOS environments combine an older Matplotlib with a newer NumPy.  A
# broken optional 3-D plotting import should not prevent the textual API
# reference from being built.  The real plotting dependency is still required
# when users execute the visualization functions.
mplot3d = types.ModuleType('mpl_toolkits.mplot3d')
mplot3d.Axes3D = type('Axes3D', (), {})
sys.modules['mpl_toolkits.mplot3d'] = mplot3d

# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'RS-utils'
copyright = '2025, Anders Bergman'
author = 'Anders Bergman'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = ['sphinx.ext.autodoc', 'sphinx.ext.napoleon', 'myst_parser']

# Keep the API reference buildable in a lean documentation environment.  These
# dependencies are optional or platform-specific at import time, so autodoc
# can mock them while retaining public signatures and docstrings.
autodoc_mock_imports = [
    'f90nml', 'pymatgen', 'spglib', 'seekpath', 'matplotlib', 'scipy',
    'ase', 'pyvista', 'yaml',
]


# -- Link checking -----------------------------------------------------------
# Used by ``python -m sphinx -b linkcheck`` (non-blocking CI step).
linkcheck_timeout = 15
linkcheck_retries = 2
linkcheck_workers = 5
linkcheck_ignore = [
    r'https?://localhost(:\d+)?/?.*',
    r'https?://127\.0\.0\.1(:\d+)?/?.*',
    r'https://github\.com/[^/]+/[^/]+/(pull|compare)/new.*',
    r'https://github\.com/[^/]+/[^/]+/issues/new.*',
]


templates_path = ['_templates']
exclude_patterns = [
    '_build',
    'Thumbs.db',
    '.DS_Store',
]


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_theme_options = {
    'collapse_navigation': False,  # Expand the navigation by default
}


# -- Redirect stubs for renamed pages ----------------------------------------
# GitHub Pages cannot serve server-side redirects, so after an HTML build we
# write small meta-refresh pages under the old file names.
# Mapping: old html stem -> new html page (relative to the output root).
OLD_PAGE_REDIRECTS = {
    'HT_QUICKSTART': 'quickstart.html',
    'HT_SETUP': 'setup_safety.html',
    'HT_CIF': 'cif_conversion.html',
    'HT_CAMPAIGNS': 'campaigns.html',
    'HT_EXCHANGE_JOBS': 'exchange_jobs.html',
    'HT_EXCHANGE_RESULTS': 'exchange_results.html',
    'HT_EXCHANGE_SYMMETRY': 'exchange_symmetry.html',
    'HT_TIGHT_BINDING': 'tight_binding_data.html',
    'HT_ASE': 'ase_interop.html',
    'HT_TRANSPORT_DAMPING_FORMATS': 'transport_damping_formats.html',
    'HT_COMPATIBILITY_CONTRACT': 'compatibility.html',
    'HT_TESTING': 'dev/testing.html',
    'HT_READINESS_REPORT': 'support_matrix.html',
    'RELEASE_CHECKLIST': 'index.html',
    'rsutil_module': 'api/rsutil.html',
    'core_submodule': 'api/core.html',
    'setup_submodule': 'api/setup.html',
    'cif_submodule': 'api/cif.html',
    'campaign_submodule': 'api/campaign.html',
    'results_submodule': 'api/results.html',
    'ase_module': 'api/ase.html',
    'bands_submodule': 'api/bands.html',
    'viz_submodule': 'api/viz.html',
    'exchange_map_module': 'api/exchange_map.html',
    'exchange_submodule': 'api/exchange.html',
    'export_submodule': 'api/export.html',
}

_REDIRECT_TEMPLATE = (
    '<!DOCTYPE html>\n<html lang="en">\n<head>\n'
    '<meta charset="utf-8">\n'
    '<title>Redirecting...</title>\n'
    '<link rel="canonical" href="{target}">\n'
    '<meta http-equiv="refresh" content="0; url={target}">\n'
    '</head>\n<body>\n'
    '<p>This page has moved to <a href="{target}">{target}</a>.</p>\n'
    '</body>\n</html>\n'
)


def _write_redirect_stubs(app, exception):
    if exception is not None or app.builder.name != 'html':
        return
    for old, target in OLD_PAGE_REDIRECTS.items():
        path = os.path.join(app.outdir, old + '.html')
        with open(path, 'w', encoding='utf-8') as handle:
            handle.write(_REDIRECT_TEMPLATE.format(target=target))


def setup(app):
    app.connect('build-finished', _write_redirect_stubs)
