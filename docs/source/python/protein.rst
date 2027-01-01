Protein Structures
==================

.. meta::
   :description: Load PDB and mmCIF files, inspect chains and residues, expand biological assemblies and extract protein coordinates.

Use ``BioStructure`` when a workflow must retain the complete modeled PDB or
mmCIF hierarchy, including nucleic acids, ligands, waters, and entities. Use
``Protein`` when the workflow intentionally needs only amino-acid chains,
residues, and atoms.

Open the structure in the `protein viewer <https://tools.cosmol.org/protein-viewer>`__
to locate the chains and residues you want to inspect in Python.

Complete Structures
-------------------

Read the complete structural value before selecting a projection:

.. code-block:: python

   import cosmolkit as ck

   structure = ck.BioStructure.read("complex.pdb")
   print(structure.num_models, structure.num_entities)

   for model in structure.models:
       for chain in model.chains:
           for residue in chain.residues:
               print(residue.name, residue.kind)

``structure.protein()`` returns an amino-acid-only projection without changing
``structure``. Structural child objects share the parent storage; traversal
does not copy the complete structure for every model, chain, residue, or atom.

Serialize the complete structural value as Gemmi-aligned mmCIF without
mutating it. Writer options control category groups and CIF formatting:

.. code-block:: python

   mmcif_text = structure.to_mmcif()
   structure.write_mmcif("roundtrip.cif")

These writers belong only to ``BioStructure``. ``Protein`` and ``Molecule`` do
not expose structural mmCIF writer aliases because they intentionally preserve
different state boundaries. The writer emits the state represented by
``BioStructure``; arbitrary source categories not modeled by that value are
not claimed to round-trip.

Biological assemblies
---------------------

Inspect the assembly IDs on the deposited structure. Expand the selected
assembly before taking the protein projection. For example, the original
1FHA mmCIF contains one protein chain and assembly ``"1"`` produces 24.

.. code-block:: python

   import cosmolkit as ck

   structure = ck.BioStructure.read("1FHA.cif")
   for definition in structure.assemblies:
       print(definition.name, definition.oligomeric_count)

   assembly = structure.with_assembly("1")
   protein = assembly.protein()
   print(protein.num_chains, protein.num_atoms)  # 24, 32112

``with_assembly`` applies each generator to its specified chains or subchains,
numbers copied chains and merges equivalent atoms closer than 0.2 Å.
It clears the assembly definitions on the result. ``assemble_`` updates the
receiver in place. The special ID ``"unit_cell"`` expands the unit cell when
there is no deposited assembly of that name.

When expanding a PDB structure, CK updates explicit ``CONECT`` records to
refer to the new atom serials. If different models require incompatible
connection tables, expansion raises ``BioOperationError``.

To apply one operator to a whole protein, first check its generator's chain
and subchain selection. In 1FHA each operator covers the protein.

.. code-block:: python

   generator = structure.assemblies[0].generators[0]
   print(generator.chains, generator.subchains)
   transform = generator.operators[1].transform
   copy = structure.protein().with_transform(transform)

``with_transform`` and ``transform_`` apply a single Cartesian transform to all
atom positions and anisotropic displacement tensors on either object. One
operator can move several chains. The number of operators can therefore
differ from the number of subunits.

Methods such as ``with_transform`` leave the original object unchanged.
In-place methods such as ``transform_`` can reuse storage and preserve
previously obtained snapshots. If an in-place operation raises an exception,
the receiver may retain completed changes. Use the value-returning method
when you need the original on failure.

The reader follows Gemmi 0.7.5 for operator expressions. It expands lists and
ranges but only reads the first group of a product such as ``(1-3)(4-6)``.
Copied chain names must fit the four-byte ASCII chain ID representation.

Protein Projections
-------------------

Read a PDB file directly:

.. code-block:: python

   import cosmolkit as ck

   protein = ck.Protein.read("1crn.pdb")

   print(protein.num_models)
   print(protein.num_chains)
   print(protein.num_residues)
   print(protein.num_atoms)

Read PDB text that is already in memory:

.. code-block:: python

   protein = ck.Protein.from_pdb(pdb_text)

Read mmCIF input with the same high-level protein projection:

.. code-block:: python

   protein = ck.Protein.read("1crn.cif")
   protein = ck.Protein.from_mmcif(cif_text)

``Protein`` keeps amino-acid residues and excludes ligands, nucleic acids, and
waters. Use it for protein-focused traversal rather than mixed structural
data. When those removed rows matter, start from ``BioStructure`` instead.

Chains, Residues, And Atoms
---------------------------

``Protein`` behaves like a chain collection. ``len(protein)`` returns the
number of protein chains, and ``protein[i]`` returns a ``ProteinChainRef``.

.. code-block:: python

   first_chain = protein[0]
   print(first_chain.id, first_chain.kind, len(first_chain.residues))

   for chain in protein.chains:
       for residue in chain.residues:
           if residue.code == ck.ResidueCode.MET:
               print("methionine", residue.id, residue.fasta_code)
           print(residue.id, residue.name, residue.code, len(residue.atoms))

           for atom in residue.atoms:
               print(atom.id, atom.name, atom.element, atom.position)

``atom.position`` returns ``None`` when the atom has no Cartesian coordinate
in the selected structure data; otherwise it returns a list ``[x, y, z]``.

Residue Information
-------------------

``ProteinResidueRef.name`` returns the raw residue name from the structure.
Use ``ProteinResidueRef.code`` for enum matching against Gemmi's tabulated
residue vocabulary, and ``ProteinResidueRef.info`` when you need the
source-derived classification fields. Sequence expansion follows Gemmi's
``expand_one_letter`` and ``expand_one_letter_sequence`` residue tables.

.. code-block:: python

   import cosmolkit as ck

   info = ck.find_residue_info("MSE")
   assert info.code == ck.ResidueCode.MSE
   assert info.kind == ck.ResidueInfoKind.AA
   assert info.fasta_code == "X"
   assert info.canonical_one_letter_code == "M"
   assert info.parent_standard_code == ck.ResidueCode.MET
   assert info.is_modified_amino_acid
   assert ck.expand_one_letter_sequence("ACD(MSE)", ck.ResidueInfoKind.AA) == [
       "ALA",
       "CYS",
       "ASP",
       "MSE",
   ]

``fasta_code`` deliberately follows Gemmi and emits ``"X"`` for modified
residues. For rendering, secondary-structure logic, or residue-family tests,
use ``canonical_one_letter_code`` or ``parent_standard_code`` instead. For
example, ``HYP`` maps to ``PRO`` and ``SEP`` maps to ``SER`` without changing
the raw residue name returned by ``ProteinResidueRef.name``.

BioStructure vs Protein vs Molecule
-----------------------------------

Use ``BioStructure.from_pdb(text)`` or ``BioStructure.from_mmcif(text)`` when the
complete modeled structural hierarchy must remain available.

Use ``Protein.read(path)`` or ``Protein.from_pdb(text)`` when the desired
object is intentionally a protein-only structural view:

.. code-block:: python

   protein = ck.Protein.read("input.pdb")

Read PDB text into a ``BioStructure`` and call ``to_molecule()`` when the
desired object is an RDKit-compatible molecular graph:

.. code-block:: python

   import cosmolkit as ck

   structure = ck.BioStructure.from_pdb(pdb_text)
   mol = structure.to_molecule(
       sanitize=True,
       remove_hs=True,
       proximity_bonding=True,
   )

The molecule conversion path is useful for cheminformatics-style molecule
operations. The ``Protein`` path is the ergonomic path for protein chain,
residue, and atom access.
