"""Entry point of the ``postalign`` program. Importing it registers all commands."""

from postalign import processors
from postalign.cli import cli

__all__ = ['cli', 'processors']


if __name__ == '__main__':
    cli()
