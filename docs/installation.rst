Installation
============

.. code-block:: bash

   pip install post-align

post-align needs Python 3.11 or later. There are packages for Linux (glibc and Alpine), macOS and
Windows, for x86-64 and ARM. Elsewhere, ``pip`` compiles the Rust module, which needs a
`Rust toolchain <https://rustup.rs/>`_.

minimap2
--------

Only the input format ``MINIMAP2``, for sequences that are not aligned yet, needs
`minimap2 <https://github.com/lh3/minimap2>`_ on the ``PATH``.

minimap2 publishes no Windows program, but its source compiles on Windows with MinGW-w64
(``make CC=gcc``) and gives the same alignments as on Linux.
