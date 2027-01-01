File IO and Arrays
==================

.. meta::
   :description: Read and write molecular structures, stream large SDF files, look up CCD entries and exchange coordinates with NumPy.

For a single file, use the `molecular format converter <https://tools.cosmol.org/format-converter>`__
to preview the output before processing a collection in Python.

Chemical Component Dictionary
-----------------------------

Read a text CCD file once and look up entries by their exact block names.
The original columns remain available even if a conversion fails.

.. code-block:: python

   from pathlib import Path
   import cosmolkit as ck

   dictionary = ck.CcdDictionary.from_cif(Path("HEM.cif").read_text())
   entry = dictionary.get("HEM")
   if entry is not None:
       print(entry.raw_column("_chem_comp_bond.value_order"))
       result = entry.to_molecule()
       print(result.molecule, result.sanitized, result.warnings, result.errors)

Use ``column(tag)`` for decoded strings and ``None`` cells. Use
``raw_column(tag)`` to distinguish ``.``, ``?`` and quoted literals.
Both return ``None`` for an absent column.

``entry.component_atoms()`` follows Biotite and returns one set of
float32 coordinates in atom order. Pass ``use_ideal_coord=False`` to prefer
Model coordinates. A fallback replaces the entire coordinate set.

``entry.to_molecule()`` follows PDBe CCDUtils. It keeps both conformers and
assigns stereo from the first usable one, Ideal before Model. It does not
check the result against ``_chem_comp_atom.pdbx_stereo_config``.

Use ``CoordinatesChecked`` to keep the same molecule and report opposite
R/S assignments in ``warnings``. Only pairs with an explicit R or S on
both sides are compared. A missing label or unassigned center is skipped.

.. code-block:: python

   checked = entry.to_molecule(stereo_source=ck.CcdStereoSource.CoordinatesChecked)
   print(checked.warnings)  # e.g. CCD atom C: declared R, coordinate-derived S

To use the declared atom configurations instead, request a coordinate-free
graph. This also works when the six coordinate columns are absent.

.. code-block:: python

   labels = entry.raw_column("_chem_comp_atom.pdbx_stereo_config")
   result = entry.to_molecule(stereo_source=ck.CcdStereoSource.Declared)
   print(result.sanitized, result.errors)

``Declared`` uses atom R/S declarations only. N and CIF nulls leave the
atom unspecified. It neither infers stereo from coordinates nor assigns
double-bond E/Z declarations. Inspect ``errors`` for missing or invalid
declarations, unverified centers and omitted bonds even when ``sanitized``
is true. In all modes, ``sanitize=False`` skips stereo assignment and checking.

SDF Files
---------

COSMolKit exposes multiple SDF reading styles because small files, large
seekable files, and stream inputs have different memory and access patterns.

To inspect a record before writing a batch script, try the
`SDF to SMILES converter <https://tools.cosmol.org/sdf-to-smiles>`__.
For the reverse direction, the `SMILES to SDF converter <https://tools.cosmol.org/smiles-to-sdf>`__
shows how to write a record with 2D coordinates.

Use ``Molecule.read_sdf()`` when you only need the first record:

.. code-block:: python

   import cosmolkit as ck

   mol = ck.Molecule.read_sdf_with_params(
       "input.sdf", ck.SdfReadParams(coordinate_mode="preserve"),
   )

Use ``MoleculeBatch.read_sdf()`` when you intentionally want the entire file as
one in-memory batch:

.. code-block:: python

   import cosmolkit as ck

   batch = ck.MoleculeBatch.read_sdf_with_params(
       "input.sdf",
       ck.SdfReadParams(coordinate_mode="preserve"),
       errors="keep",
       progress_bar=True,
   )

``progress_bar=True`` first builds a lightweight record index so the progress
bar has an accurate total. For very large files this is still an all-in-memory
batch; use ``SdfDataset.batches()`` when bounded memory matters.

Use ``SdfDataset`` for large seekable files when you want cheap ``len()``,
random access, metadata inspection, or chunked processing:

.. code-block:: python

   import cosmolkit as ck

   dataset = ck.SdfDataset.open("large.sdf")

   print(len(dataset))
   print(dataset.metadata(0).title)

   record = dataset[0]
   print(record.title, record.data_field("supplier_id"))

   head = dataset[:1024]
   print(head.valid_mask)

   for batch in dataset.batches(size=1024, errors="keep", progress_bar=True):
       fingerprints = batch.fingerprint_morgan()

``dataset[i]`` returns one ``SdfRecord`` with SDF metadata and data fields.
Slices, integer index lists, and boolean masks return ``MoleculeBatch`` objects.

Use ``SdfReader`` for one-pass stream-style processing where random access is
not needed:

.. code-block:: python

   import cosmolkit as ck

   for batch in ck.SdfReader.open("large.sdf").batches(size=1024, errors="keep"):
       smiles = batch.to_smiles(canonical=True)

``SdfReader`` does not know the final record count without pre-indexing the
file, so accurate record-count progress belongs to ``SdfDataset``.

``SdfRecordStream.batches(size)`` transfers the remaining stream on success;
the original stream then becomes unusable. Invalid ``size`` or ``n_jobs``
raises before transfer, leaving the cursor at its current position.

``SdfReadParams`` exposes the RDKit-source-backed finalization parameters
``sanitize``, ``remove_hs``, and ``strict_parsing``. Pass this object directly
to ``ck.mol_from_sdf()`` or ``ck.mols_from_sdf_records()``. File readers expose
``Molecule.read_sdf_with_params()`` and ``MoleculeBatch.read_sdf_with_params()``.

``sanitize=True`` runs the RDKit-aligned post-parse sanitization and final
stereochemistry assignment during read. ``sanitize=False`` preserves the parsed
CTAB state so sanitization can be requested later with ``mol.sanitize()``.
``remove_hs=True`` applies the RDKit molfile/SDF hydrogen-removal path after
parse finalization; ``remove_hs=False`` preserves explicit hydrogens so they can
be removed later with ``mol.without_hydrogens()``. ``strict_parsing`` controls
whether strict molfile and SDF parse failures are raised or non-strict recovery
is allowed for source-modeled cases.

Read a single-record MDL molfile with the same CTAB parser:

.. code-block:: python

   mol = ck.Molecule.read_mol_with_params(
       "input.mol", ck.SdfReadParams(coordinate_mode="preserve"),
   )
   mol = ck.mol_from_mol(
       mol_text, ck.SdfReadParams(coordinate_mode="require_2d"),
   )

``Molecule.read_mol()`` and ``ck.mol_from_mol()`` expose the same
``sanitize``, ``remove_hs``, and ``strict_parsing`` controls as RDKit
``MolFromMolFile`` and ``MolFromMolBlock``.

``Molecule.read_mol()`` and ``ck.mol_from_mol()`` follow RDKit
``MolFromMolBlock`` boundaries: they parse the molfile CTAB through the first
``M  END`` line and ignore unread trailing text, including SDF data fields and
``$$$$`` record separators. Use ``Molecule.read_sdf()``, ``SdfDataset``, or
``SdfReader`` when those SDF data fields are part of the requested input.

SDF record readers parse data fields after ``M  END`` and attach them to the
record metadata/molecule properties according to the source-backed SDF supplier
behavior. Molfile readers intentionally do not parse those fields because RDKit
``MolFromMolBlock`` stops at the molfile boundary.

Write a molecule to SDF. SDF writing is explicit about the coordinate source:
``write_sdf()`` and ``to_sdf_2d()`` export 2D coordinates, generating
them when needed; ``to_sdf_3d()`` exports an existing 3D conformer and
raises if the molecule has no 3D coordinates.

.. code-block:: python

   mol = ck.mol_from_smiles("CCO").with_2d_coordinates()
   mol.write_sdf_with_params(
       "ethanol.sdf",
       ck.MolBlockWriteParams(format="v2000", include_stereo=True, kekulize=True),
   )

SDF Strings
-----------

.. code-block:: python

   text = mol.to_sdf_2d_with_params(
       ck.MolBlockWriteParams(format="v2000", include_stereo=True, kekulize=True),
   )
   restored = ck.mol_from_sdf(
       text, ck.SdfReadParams(coordinate_mode="require_2d"),
   )

``ck.mol_from_sdf()`` uses the SDF record parser and therefore
validates and parses data fields after ``M  END``. For molfile-only string input
where trailing SDF text should be ignored, use ``ck.mol_from_mol()``.

Use ``to_sdf_3d()`` when you explicitly want to export an existing 3D
conformer. The molecule must already have 3D coordinates.

The ``format`` argument accepts ``"v2000"``, ``"v3000"``, or ``None`` for
automatic selection. ``include_stereo`` controls stereochemical output and
``kekulize`` controls Kekulé conversion before writing. Invalid input or
unsupported output raises a typed error.

For multi-record strings, use the batch API:

.. code-block:: python

   batch = ck.mols_from_sdf_records(
       sdf_text, ck.SdfReadParams(coordinate_mode="preserve"),
       errors="keep", n_jobs=4, progress_bar=True,
   )

Alternatively, pass reading options directly, such as
``ck.mols_from_sdf_records(sdf_text, coordinate_mode="preserve", sanitize=True)``.
An explicit ``read=`` configuration and reading-option keywords are mutually
exclusive, including explicitly supplied ``None``. ``errors``, ``n_jobs`` and
``progress_bar`` are independent of that choice. ``MoleculeBatch.read_sdf()``
accepts the same options for a filesystem path.

MOL2 Files
----------

Read Tripos MOL2 input with the source-ported RDKit ``Mol2FileToMol`` and
``Mol2BlockToMol`` profile:

.. code-block:: python

   mol = ck.Molecule.read_mol2("input.mol2")
   mol = ck.mol_from_mol2(
       mol2_text,
       ck.Mol2ReadParams(
           sanitize=True, remove_hs=True, variant="corina", cleanup_substructures=True,
       ),
   )

The MOL2 reader exposes RDKit's ``Mol2ParserParams`` controls. ``variant`` is
currently limited to ``"corina"``, the only variant present in RDKit's public
MOL2 enum for this parser.

PDB and mmCIF Structures
------------------------

Use ``BioStructure`` for complete modeled structural data. This path retains
all modeled residue kinds and the model/chain/residue/atom/entity hierarchy:

.. code-block:: python

   import cosmolkit as ck

   structure = ck.BioStructure.read("input.pdb")
   structure = ck.BioStructure.from_pdb(pdb_text)
   structure = ck.BioStructure.read("input.cif")
   structure = ck.BioStructure.from_mmcif(cif_text)

Use ``structure.protein()`` when an amino-acid-only projection is intentionally
required. Use ``structure.to_molecule()`` when an explicit conversion to a
cheminformatics graph is required.

Use ``Protein.read()`` or ``Protein.from_pdb()`` when you want to read
PDB data directly as a protein-only structural view:

.. code-block:: python

   import cosmolkit as ck

   protein = ck.Protein.read("input.pdb")
   protein = ck.Protein.from_pdb(pdb_text)

For mmCIF, use ``Protein.read(path)`` or ``Protein.from_mmcif(text)``:

.. code-block:: python

   protein = ck.Protein.read("input.cif")
   protein = ck.Protein.from_mmcif(cif_text)

Use ``BioStructure.to_molecule()`` when you want a molecule state comparable to
RDKit ``Chem.MolFromPDBBlock`` for the modeled conversion profile:

.. code-block:: python

   import cosmolkit as ck

   pdb_mol = ck.BioStructure.from_pdb(pdb_text).to_molecule(
       sanitize=True,
       remove_hs=True,
       proximity_bonding=True,
   )

Use ``BioStructure.from_mmcif()`` for mmCIF structural text. COSMolKit reads
the mmCIF structure and then applies the same molecule-conversion profile used
by the PDB structure conversion:

.. code-block:: python

   cif_mol = ck.BioStructure.from_mmcif(cif_text).to_molecule(
       sanitize=True,
       remove_hs=True,
       proximity_bonding=True,
   )

PDB and mmCIF element parsing uses the shared RDKit/Gemmi-aligned periodic
table coverage, including metal elements such as ``Hg`` and ``Cd``. The
high-level ``Protein`` projection keeps protein residues for traversal while
still accepting supported non-protein HETATM element records in the input
structure.

Gemmi-aligned ``BioStructure.to_mmcif()`` and ``write_mmcif()`` serialize the
complete structural value without mutation. ``BioMmcifWriteParams`` exposes the
source-defined category switches and CIF formatting controls. Structural
writing remains on ``BioStructure`` only; it is not aliased onto ``Protein`` or
``Molecule`` because those values do not preserve the complete hierarchy.

.. code-block:: python

   structure = ck.BioStructure.read("input.pdb")
   cif_text = structure.to_mmcif()
   structure.write_mmcif("output.cif")

XYZ Blocks
----------

Use ``ck.mol_from_xyz_block()`` when you want to read atom identities and
Cartesian coordinates from XYZ text:

.. code-block:: python

   xyz_mol = ck.mol_from_xyz_block(xyz_text)

XYZ input contains coordinates but no bond table, so the returned molecule has
atoms and one 3D conformer without inferred bonds. This matches COSMolKit's
RDKit-aligned ``MolFromXYZBlock`` profile. Because the molecule is
coordinate-only, topology-dependent operations such as adding hydrogens or
ETKDG conformer generation require constructing a trusted bond graph first.

Coordinate Arrays
-----------------

``coordinates_2d``, ``coordinates_3d()``, and ``dg_bounds_matrix()`` return NumPy
arrays. ``coordinates_2d`` has shape ``(num_atoms, 2)`` with x and y columns;
``coordinates_3d()`` and ``Conformer3D.coordinates`` have shape
``(num_atoms, 3)`` with x, y and z columns. Coordinate arrays are independent
float64 snapshots: editing them does not modify the molecule or conformer.

For example:

.. code-block:: python

   mol = ck.mol_from_smiles("c1ccccc1O").with_2d_coordinates()

   coords = mol.coordinates_2d
   bounds = mol.dg_bounds_matrix()

   print(coords.shape)
   print(bounds.shape)

Depiction Files
---------------

.. code-block:: python

   mol = ck.mol_from_smiles("c1ccccc1O").with_2d_coordinates()

   mol.write_svg("phenol.svg", width=400, height=300)
   mol.write_png("phenol.png", width=400, height=300)
