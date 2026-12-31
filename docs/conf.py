"""Settings of Sphinx, see ``development.rst``."""

from postalign.version import VERSION

project = 'post-align'
copyright = '2026, HIVDB Team, Stanford University'
author = 'HIVDB Team'
release = version = VERSION

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.viewcode',
    'sphinx_click',
]
exclude_patterns = ['_build']
default_role = 'code'  # the docstrings of the Rust module have single backquotes
smartquotes = False  # they would change options like --pairwise

autodoc_member_order = 'bysource'
autodoc_typehints = 'description'
autodoc_typehints_description_target = 'documented'
autodoc_default_options = {'members': True, 'undoc-members': True, 'show-inheritance': True}

html_theme = 'furo'
html_title = f'post-align {VERSION}'
html_theme_options = {
    'source_repository': 'https://github.com/hivdb/post-align/',
    'source_branch': 'master',
    'source_directory': 'docs/',
}
