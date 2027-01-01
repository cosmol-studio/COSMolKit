ConfSeq
=======

.. meta::
   :description: Check ConfSeq support in the Python package and find the available APIs for generating and optimizing 3D conformers.

The Python module does not expose ConfSeq record decoding.
For 3D conformer generation, use ``Molecule.with_3d_conformer()`` or
``Molecule.with_3d_conformers()`` with ``EmbedParams``. See
:doc:`forcefields` for coordinate preparation and optimization, and
:doc:`api` for the exported interfaces.
