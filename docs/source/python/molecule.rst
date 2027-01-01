Molecule Values
===============

.. meta::
   :description: Read and edit atoms and bonds, write canonical SMILES, match SMARTS queries and work with stereochemistry and coordinates.

``Molecule`` objects behave as value-style molecule values. Transformation
methods return new molecule objects and leave the original object unchanged.
Internally COSMolKit uses copy-on-write (COW) storage to share unchanged data
efficiently.

.. code-block:: python

   import cosmolkit as ck

   mol = ck.mol_from_smiles("CCO")
   mol_h = mol.with_hydrogens()

   assert mol is not mol_h
   print(mol.to_smiles())
   print(mol_h.to_smiles())

Do not write code that assumes ``mol.with_hydrogens()`` changes ``mol``. Keep
the returned value and pass that value to later operations.

Common transformations include:

- ``with_hydrogens()``
- ``without_hydrogens()``
- ``with_kekulized_bonds()``
- ``with_2d_coordinates()``
- ``with_chiral_tags_from_structure()``

Importing an RDKit Molecule
---------------------------

``ck.mol_from_rdkit()`` copies the graph fields and 3D conformers supported
by COSMolKit. It constructs independent storage without a SMILES
round trip and does not modify the RDKit object:

.. code-block:: python

   from rdkit import Chem
   import cosmolkit as ck

   source = Chem.MolFromSmiles("[13CH3:7][C@H](F)Cl")
   molecule = ck.mol_from_rdkit(source)
   raw = ck.mol_from_rdkit(source, sanitize=False)
   sanitized = ck.mol_from_rdkit(source, sanitize=True)

The default ``sanitize=None`` prepares valence only, preserving the copied
aromaticity, hybridization and stereochemical fields. ``True`` runs full
sanitization; ``False`` leaves the valence cache unprepared. To inspect that
cache without recalculating it, use ``raw.atom_metadata(recalculate=False)``.
Only 3D conformers are imported, in iteration order with new contiguous IDs;
2D conformers are skipped. This adapter does not import arbitrary RDKit
properties, query trees, SGroups or enhanced stereo groups.

Elements and Periodic-Table Metadata
------------------------------------

``Element`` identifies chemical elements, including the dummy atom and
H through Og. Use ``element_info(element).atomic_number`` for the numeric
atomic number. Symbol lookup is case-sensitive and metadata comes from the same source-aligned periodic table
used by the chemistry core:

.. code-block:: python

   import cosmolkit as ck

   assert ck.element_info(ck.Element.C).atomic_number == 6
   assert ck.Element.from_symbol("Cl") == ck.Element.CL

   chlorine = ck.element_info(ck.Element.CL)
   assert chlorine.symbol == "Cl"
   assert chlorine.atomic_number == 17

``ELEMENT_MAP`` maps canonical symbols, the dummy symbol ``"*"``, and retained
source aliases to ``Element`` values. Molecule atoms expose the same identity
through ``atom.element``.

Read Finalization
-----------------

Molfile and SDF molecule readers use the RDKit-source-backed finalization path
for modeled parser behavior. With the default ``sanitize=True`` and
``remove_hs=True``, readers parse the CTAB, process molfile/SDF properties,
assign modeled stereochemistry, remove hydrogens through the RDKit-aligned
hydrogen-removal path, sanitize, and assign final stereochemistry.

Passing ``sanitize=False`` preserves the parsed molecule state for a later
value-style sanitize operation:

.. code-block:: python

   raw = ck.Molecule.read_mol_with_params("input.mol", ck.SdfReadParams(sanitize=False))
   sanitized = raw.sanitize()

   assert raw is not sanitized

Passing ``remove_hs=False`` preserves explicit hydrogens for later value-style
hydrogen removal:

.. code-block:: python

   with_h = ck.Molecule.read_sdf_with_params("input.sdf", ck.SdfReadParams(remove_hs=False))
   heavy = with_h.without_hydrogens()

   assert with_h is not heavy

The same delayed-operation pattern applies to ``ck.mol_from_mol()`` and
``ck.mol_from_sdf()`` for strings already in memory.

In-Place Operations
-------------------

Methods ending in ``_`` update the same Python object on success.

.. code-block:: python

   mol = ck.mol_from_smiles("CCO")
   mol.add_hydrogens_()
   mol.add_2d_coordinates_()

If the native edit fails, it raises its original exception and invalidates
the receiver. Further access raises ``ReferenceError``. Use a value method
such as ``mol.with_hydrogens()`` when you need the input after a failure.

Reionize or neutralize charged sites
------------------------------------

``with_reionized_sites()`` applies the built-in charge corrections, then
redistributes protons according to the ordered acid/base rules. It can move a
proton between disconnected components. ``with_uncharged_sites()`` instead
neutralizes eligible sites. With one sodium ion and one acetate, the default
policy leaves acetate charged; ``force=True`` protonates it. With two sodium
ions and one acetate, even the default policy protonates acetate: the number
of eligible anions minus the reserved positive charge is negative, and the
Uncharger acts whenever this difference is nonzero. All components remain.

.. code-block:: python

   source = ck.Molecule.from_smiles("[Na].CC(=O)O")
   salt = source.with_reionized_sites()
   assert salt.to_smiles() == "CC(=O)[O-].[Na+]"
   assert salt.with_uncharged_sites().to_smiles() == salt.to_smiles()
   assert salt.with_uncharged_sites(force=True).to_smiles() == "CC(=O)O.[Na+]"

Pass an ``UnchargerParams`` instance instead of field keywords to reuse a
policy. Set ``protonation_only=True`` to exclude hydride exchange, or
``canonical_order=False`` to use match order within each anion group.
Non-acidic anions are considered before acidic ones in either ordering.
The initial site searches in both operations collect at most 1,000 matches
per rule.

Both operations retain existing CIP labels. For example, neutralizing
``[O-]C[C@H](O)CO`` gives the central carbon two identical substituents,
but its stored S label remains. Reassess stereochemistry before using these
labels as descriptors of the product.

Use ``reionize_()`` or ``uncharge_()`` to edit the receiver. Use
``with_reionized_sites()`` or ``with_uncharged_sites()`` to keep the input.

Order atoms and extract a graph by index
----------------------------------------

``canonical_atom_ranks()`` returns one rank per source atom. Sort the atom
indices by rank to obtain the permutation expected by ``with_atoms_renumbered``:
entry ``i`` names the source atom to put at row ``i``. Bond rows keep their
order; their endpoints, stereo references and the rows of every conformer follow
the atoms. ``renumber_atoms_`` applies the same change to the receiver. Both
forms reject an invalid permutation before editing. Like RDKit's
``RenumberAtoms``, even an identity permutation drops molecule-level user
properties and substance groups.

.. code-block:: python

   from cosmolkit import Molecule, SubgraphSelection

   source = Molecule.from_smiles("OCC")
   ranks = source.canonical_atom_ranks()                         # [1, 2, 0]
   ordered = source.with_atoms_renumbered(sorted(range(3), key=ranks.__getitem__))
   path = ordered.shortest_path(0, 2)                           # [0, 2]
   bonds = []
   for a, b in zip(path, path[1:]):
       bond = ordered.bond_between_atoms(a, b)
       assert bond is not None  # consecutive path atoms share a bond
       bonds.append(bond)
   part = ordered.extract_subgraph(SubgraphSelection.bonds(bonds))
   assert list(part.mapping.source_atom_indices) == [0, 2]      # rows of ordered
   assert list(part.mapping.source_bond_indices) == [1]

Use ``break_ties=False`` for symmetry classes. ``canonical_atom_ranks_in_fragment``
takes explicit atom and bond indices: omitting the bonds selects no bonds,
and unselected atoms have rank ``-1``. Ranking uses temporary valence or ring
data when needed, including after a topology edit.

``paths_of_length(n)`` returns paths of ``n`` bonds; ``use_atom_indices=True``
instead returns paths of ``n`` atoms. ``subgraphs_of_length``, ``subgraphs_in_range``
and ``unique_subgraphs_of_length`` return bond indices and include branches.
The range is inclusive, with one group per length. ``atom_environment(radius, root)``
reports both bond indices and atom distances. ``shortest_path`` returns an empty
sequence between components; ``bond_between_atoms`` returns ``None`` for a missing bond.

``SubgraphSelection.atoms`` includes bonds between selected atoms. Use ``bonds``
for bonds and their endpoints, or ``atoms_and_bonds`` to specify both sets. An
explicit empty bond set keeps the selected atoms disconnected. Extraction copies
all conformers by default, without sanitization or SGroups. Set
``preserve_sgroups=True`` to retain groups selected by RDKit's subset membership
rule. A selected group whose parent or auxiliary references cannot be represented
in the extracted graph raises an error instead of being silently discarded.
The detached mapping points to the molecule at call entry. ``retain_subgraph_`` edits that molecule and returns
the mapping directly.

``without_atom`` removes one atom and its incident bonds. ``with_atom_replaced``
and ``with_bond_replaced`` replace the specified row with an ``AtomSpec`` or
``BondSpec``. The bond keeps its original endpoints. Replacement uses the new
row's properties unless ``preserve_props=True`` selects the old dictionary.
The in-place forms are ``remove_atom_``, ``replace_atom_`` and ``replace_bond_``.
``with_molecule_appended`` and ``insert_molecule_`` append a second graph without
connecting it. They pair conformers by dimension and ID and reject missing or
ambiguous pairs. A coordinate-free empty molecule contributes no rows.

.. _python-bond-fragmentation:

Cut bonds or enumerate decomposition products
---------------------------------------------

Use ``with_bonds_cut()`` and ``fragments()`` when you want one molecule per
connected component, including repeated fragments. For example, cutting both
BRICS sites in dipropyl ether gives two identical propyl fragments. Recursive
BRICS decomposition returns each terminal product just once, as a canonical
SMILES string. Its output order is unspecified.

.. code-block:: python

   import cosmolkit as ck

   ether = ck.mol_from_smiles("CCCOCCC")
   cuts = [site.to_bond_cut() for site in ether.find_brics_bonds()]
   cut = ether.with_bonds_cut(cuts)
   print([part.to_smiles() for part in cut.fragments()])
   # ['[4*]CCC', '[3*]O[3*]', '[4*]CCC']
   print(sorted(ether.decompose_brics()))
   # ['[3*]O[3*]', '[4*]CCC']

``with_bonds_cut()`` leaves the source unchanged; ``cut_bonds_()`` applies
the cuts in place. Both take a nonempty selection. ``fragments()`` sanitizes
the components it returns. Before running another BRICS, r-BRICS or RECAP
query on the cut molecule itself, call ``cut.sanitize_()``. A cut that leaves
an aromatic atom outside a ring can cause sanitization to fail.

To carry atom names or other per-atom data into each component, use
``fragments_with_atom_mapping()``. Entry ``i`` of ``part.source_atom_indices``
is the index of atom ``i`` of ``part.molecule`` in the molecule you split.
Here both components are ethane, but their atom names differ:

.. code-block:: python

   source = ck.Molecule.from_smiles("C1.CC.C1")
   names = ("A", "B", "C", "D")
   parts = source.fragments_with_atom_mapping()
   print([tuple(names[i] for i in part.source_atom_indices) for part in parts])
   # [('A', 'D'), ('B', 'C')]

If you split a cut molecule, the indices refer to that molecule, including its
dummy atoms. To extract components before sanitizing them, pass ``sanitize=False``.

For regular r-BRICS, use ``find_r_brics_bonds()`` to choose cuts or
``decompose_r_brics()`` to apply the rules recursively, without the separate
``reBRICS`` post-processing step. Because the rules act on intermediate
products, cutting all sites on the input can give different products: on
n-decane the five cut fragments have three distinct SMILES, while recursive
r-BRICS returns four distinct SMILES.

For RECAP, use
``graph = mol.decompose_recap()``: ``graph.children(graph.root)`` gives the
direct products across all first disconnections, and ``graph.leaves()``
gives the products with no further disconnections. An uncut root has no leaves.

SMILES Output
-------------

To compare your input with a canonical representation, try the
`SMILES canonicalizer <https://tools.cosmol.org/smiles-canonicalizer>`__.

``to_smiles()`` returns a SMILES string:

.. code-block:: python

   mol = ck.mol_from_smiles("F[C@H](Cl)Br")

   print(mol.to_smiles())
   print(mol.to_smiles(isomeric_smiles=False))

SMILES writer options are available on both single molecules and batches:

.. code-block:: python

   benzene = ck.mol_from_smiles("c1ccccc1")
   ethanol = ck.mol_from_smiles("CCO")

   print(benzene.to_smiles(kekule=True))
   print(ethanol.to_smiles(all_bonds_explicit=True))
   print(ethanol.to_smiles(canonical=False, rooted_at_atom=2))

Serialization
-------------

``Molecule`` supports Python ``pickle`` for in-process persistence and
inter-process transfer. The pickle state carries a COSMolKit pickle schema and
the versioned core molecule archive payload, so future incompatible payload
changes can be rejected explicitly instead of being decoded as the wrong
structure.

.. code-block:: python

   import pickle

   mol = ck.mol_from_smiles("F[C@H](Cl)[13CH3:7]").with_2d_coordinates()
   restored = pickle.loads(pickle.dumps(mol, protocol=pickle.HIGHEST_PROTOCOL))

   print(restored.to_smiles(canonical=False))

Advanced callers can use ``mol.to_binary()`` and ``ck.mol_from_binary()`` to
inspect or persist the COSMolKit molecule archive directly. Python
applications should prefer ``pickle`` unless they specifically need the raw
archive payload. The versioned archive preserves graph, coordinate, property,
and materialized derived chemistry state so supported operations retain the
same behavior after restoration:

.. code-block:: python

   payload = mol.to_binary()
   restored = ck.mol_from_binary(payload)

   assert restored.to_smiles(canonical=False) == mol.to_smiles(canonical=False)

Readers must support molecule block schema 2 to open newly written archives
or pickles. Older readers reject them rather than dropping atom valence
that can affect later chemistry. Current readers still open earlier archives.
They retain stored valence where recoverable and leave missing atom fields
uninitialized rather than recalculating them on load.

Depictions
----------

Molecules can be exported as SVG or PNG. Images default to 300 × 300 pixels;
missing 2D coordinates are generated for drawing without changing the molecule.

.. code-block:: python

   mol = ck.mol_from_smiles("c1ccccc1O").with_2d_coordinates()

   print(mol)  # Molecule(num_atoms=7, num_bonds=7, num_3d_conformers=0)
   svg = mol.to_svg()
   mol.write_svg("phenol.svg", width=400, height=300)
   mol.write_png("phenol.png", width=400, height=300)

Coordinate generation defaults to the RDKit layout. Select CoordGen explicitly
with the same value-returning or in-place coordinate operation:

.. code-block:: python

   options = ck.Coordinate2DParams(
       backend=ck.Coordinate2DBackend.CoordGen,
       coordgen=ck.CoordGenParams(minimizer_precision=0.01),
   )
   drawn = mol.with_2d_coordinates(options)

``force_rdkit=True`` takes priority over the selected backend. Atom constraints
use the existing outer ``coordinate_map``; CoordGen options do not contain a
second map. Existing 3D conformers are preserved.

CoordGen stops at the first valid macrocycle shape with zero penalty.
To reproduce the CoordGen 3.0.2 search for an existing drawing, set
``options.coordgen.legacy_macrocycle_search = True``. The legacy search
can be very slow on large rings. It can also fall back to opening a ring
when a later batch fails its constraints, producing different coordinates.

Capture an immutable in-memory template from a molecule with stored coordinates:

.. code-block:: python

   reference = ck.mol_from_smiles("c1ccccc1").with_2d_coordinates()
   template = reference.coordgen_template()
   options.coordgen.template = template

Automatic template selection requires exactly one coordinate set across both
dimensions. Use ``ck.CoordGenTemplateSelection.TwoD(id)`` or
``ck.CoordGenTemplateSelection.ThreeD(id)`` to select an existing conformer ID.
A 3D template supplies x/y to the CoordGen adapter. Template extraction is
read-only and does not generate coordinates. For a query graph with stored
coordinates, ``ck.CoordGenTemplate.from_query_graph(query, selection)`` preserves
its explicit atom and bond predicates.

Stereo
------

COSMolKit keeps the atom-level CW/CCW chiral tag path available. This is the
closest representation to the explicit chiral information carried by SMILES or
RDKit atoms:

.. code-block:: python

   import cosmolkit as ck

   mol = ck.mol_from_smiles("F[C@H](Cl)Br")

   for atom in mol.atoms:
       if atom.chiral_tag != ck.ChiralTag.CHI_UNSPECIFIED:
           print(atom.id, atom.chiral_tag.name)

   print(mol.find_chiral_centers(include_unassigned=False))

``find_chiral_centers()`` follows the pinned RDKit modern perception path
(CIP labels enabled). It returns only
potential tetrahedral centers, with ``R``/``S`` or lowercase ``r``/``s`` labels.
The default ``include_unassigned=False`` omits unspecified centers; pass
``True`` to include their ``?`` labels. Unknown stereo without a CIP label uses
the source descriptor ``NoValue``. Existing ``_CIPCode`` values use the source
property-to-string conversion, including empty strings. Invalid UTF-8 label
text raises a structured error rather than losing bytes. Non-tetrahedral and double-bond stereo do
not appear in this list. This query leaves molecule state unchanged and raises
``StereoReadError`` if perception, CIP assignment, or label conversion fails.
The API remains experimental and exposes perception with CIP enabled.

Read ``atom.chiral_tag`` directly when raw tags are needed.

Atom and bond enum-valued fields return COSMolKit enum members, so callers
can compare or match against ``ChiralTag``, ``BondOrder``, ``BondDirection``,
and ``BondStereo`` instead of spelling chemistry states as strings. Read-only
maps such as ``BOND_ORDER_MAP`` and ``CHIRAL_TAG_MAP`` are available when a
string name from an external source needs to be converted to the enum member.

When code needs COSMolKit's ordered-ligand tetrahedral representation, use
``tetrahedral_stereo()``. The returned ligand order is the stereochemical
value, not just the atom adjacency order. This makes it useful both for
finding the four ligands around a center and for comparing whether two records
represent the same tetrahedral configuration. Equivalent even permutations are
canonicalized to one numeric representative. The precise contract is in
`dev/tetrahedral_stereo.md <https://github.com/cosmol-studio/COSMolKit/blob/main/dev/tetrahedral_stereo.md>`__.

.. code-block:: python

   mol = ck.mol_from_smiles("F[C@H](Cl)Br")

   print(mol.tetrahedral_stereo())
   print(ck.mol_from_smiles("F[C@@H](Cl)Br").tetrahedral_stereo())
   print(mol.with_hydrogens().tetrahedral_stereo())
   print(ck.mol_from_smiles("F[C@](Cl)(Br)I").tetrahedral_stereo())
   print(ck.mol_from_smiles("F[C@@](Cl)(Br)I").tetrahedral_stereo())

``None`` in the ligand list represents an implicit hydrogen or lone pair. It does
not mean the ligand slot is empty. If hydrogens are materialized with
``with_hydrogens()``, that hydrogen ligand is returned as an atom index.

An undetermined configuration is returned as ``(center, None)``.
Use ``tetrahedral_stereo(include_unassigned=False)`` to return only specified
centers; the default includes potential unassigned centers.

Potential Stereo And Stereoisomer Enumeration
----------------------------------------------

``potential_stereo()`` returns an isolated molecule state and ordered,
typed potential-stereo records without mutating the source. Each record reports
its stereo type, specified state, atom or bond center, descriptor, permutation,
and ordered controlling atoms.

``enumerate_stereoisomers()`` returns a lazy iterator. The default options enumerate only
unassigned atom and double-bond stereo, include enhanced stereo-group flippers,
deduplicate by canonical isomeric SMILES, and yield at most 1,024 outputs. A
molecule with no selected center yields one isolated molecule value.

.. code-block:: python

   import cosmolkit as ck

   source = ck.mol_from_smiles("CC(F)C(Cl)Br")
   analysis = source.potential_stereo()

   print([(item.stereo_type, item.centered_on) for item in analysis.stereo])
   print(source.stereoisomer_count())

   options = ck.StereoisomerOptions(
       max_isomers=4, random_source=ck.StereoisomerRandomSource.from_integer_seed(0xF00D),
   )
   for isomer in source.enumerate_stereoisomers(options):
       print(isomer.to_smiles())

   assert source.to_smiles() == "CC(F)C(Cl)Br"

``max_isomers`` bounds successful outputs. When it is smaller than the
configuration space, ``random_source`` controls sampling.
``StereoisomerRandomSource.from_integer_seed(seed)`` provides reproducible
sampling; ``from_random_bits(callback)`` accepts a ``getrandbits`` callback.
``try_embedding=True`` applies the source-defined one-conformer geometry
filter, and embedding failures do not consume the successful-output limit.
``only_unassigned=False`` also enumerates assigned centers,
``only_stereo_groups=True`` restricts selection to enhanced stereo groups, and
``unique=False`` retains source configurations that canonicalize to the same
isomeric SMILES.

Iterator errors are raised when the corresponding output is requested. The
source molecule remains unchanged, including when candidate discovery,
custom random generation, finalization, or embedding fails. This API matches
the pinned RDKit Python ``EnumerateStereoisomers`` boundary; the separate newer
C++ enumerator and atropisomer enumeration are not part of this surface.

Atom Chiral Tags From 3D Coordinates
------------------------------------

``with_chiral_tags_from_structure()`` assigns atom chiral tags from one stored
3D conformer and returns a new molecule. ``conf_id=-1`` selects the first
conformer; pass a nonnegative conformer id to select a specific conformer.
Existing tags are replaced by default and can be preserved with
``replace_existing_tags=False``. Coordinates, atom and bond ordering, and
unrelated properties are preserved.

.. code-block:: python

   import numpy as np
   import cosmolkit as ck

   mol = ck.mol_from_smiles("C(F)(Cl)Br").with_only_3d_conformer(
       np.array(
           [
               [0.0, 0.0, 0.0],
               [1.0, 0.0, 0.0],
               [0.0, 1.0, 0.0],
               [0.0, 0.0, 1.0],
           ]
       )
   )
   assigned = mol.with_chiral_tags_from_structure()

   print(assigned.atoms[0].chiral_tag)

The in-place form is ``assign_chiral_tags_from_structure_()``. Missing
conformers and invalid source state raise structured Python exceptions. Use
the value-returning form to preserve the input on failure. A selected non-3D conformer is a
source-defined no-op. The boundary includes tetrahedral C/S/Se centers,
environment-enabled square-planar, trigonal-bipyramidal, and octahedral
centers, property updates, no-op paths, and defined errors. It does not include the
broader ``assignStereochemistryFrom3D`` workflow, 3D double-bond direction or
E/Z assignment, CIP orchestration, or distinct-substituent validation.

Modern CIP Labels
-----------------

``with_cip_labels()`` assigns molecular-context CIP descriptors and returns a
new molecule. ``assign_cip_labels_()`` is the explicit in-place form. After
assignment, atom and bond records expose ``cip_descriptor`` and
``cip_neighbor_order``; ``cip_computed`` reports the molecule-level
completion state.

.. code-block:: python

   import cosmolkit as ck

   mol = ck.mol_from_smiles("C[C@H](F)Cl")
   labeled = mol.with_cip_labels()
   print(labeled.atoms[1].cip_descriptor)

   alkene = ck.mol_from_smiles("F/C=C/F")
   alkene.assign_cip_labels_()
   print(alkene.bonds[1].cip_descriptor)

Pass ``atoms=[...]`` or ``bonds=[...]`` for selected assignment. Priorities
remain molecular-context dependent; selection controls which configurations
are labeled, not how their priorities are calculated. The source-backed
boundary includes tetrahedral ``R/S/r/s``, double-bond ``E/Z``, and
atropisomeric ``M/P/m/p`` descriptors constructed by the pinned RDKit
``findConfigs`` dispatcher. See `VALIDATION.md <https://github.com/cosmol-studio/COSMolKit/blob/main/VALIDATION.md>`__
for measured comparison coverage.

Conformer Generation And Force-Field Optimization
-------------------------------------------------

Conformer generation APIs create native 3D conformers through the source-ported
distance-geometry path. The default value-style operation uses ETKDGv3 and
returns a new molecule value.

``EmbedParams.timeout`` limits embedding. ``pruning_timeout`` separately limits
symmetry matching and RMS pruning after embedding, in seconds. Both default to
zero (disabled); disabled pruning timing does not read a clock. Result-returning
methods report expiration as ``EmbedTermination.TimedOut`` and retain only
conformers whose pruning decisions completed. No alternate pruning or retry is
selected automatically. The same monotonic timing works on native and WASM.

.. code-block:: python

   import cosmolkit as ck

   mol = ck.mol_from_smiles("CC(=O)NC").with_hydrogens()

   params = ck.EmbedParams.etkdg_v3()
   params.random_seed = 0xF00D
   params.num_threads = 1
   params.track_failures = True

   result = mol.with_3d_conformer_result(params)
   embedded = result.molecule

   print(embedded.num_3d_conformers)
   print(embedded.coordinates_3d())
   print(result.failure_counts)
   print(result.failure_count(ck.EmbedFailureCause.InitialCoords))

Diagnostics belong to this result; the input parameters remain reusable.
``failure_counts`` is an immutable tuple, or ``None`` when tracking is disabled.
The counters describe intermediate failure events, not the number of missing
conformers. ``EndOfEnum`` is a sentinel and is not a valid failure-count query.

Manual Coordinate Assignment
----------------------------

Coordinate setters take a complete coordinate block and validate it before the
molecule value is updated. This avoids exposing partially edited conformer
state through Python.

.. code-block:: python

   import numpy as np
   import cosmolkit as ck

   mol = ck.mol_from_smiles("CCO")

   coords_2d = np.array(
       [
           [0.0, 0.0],
           [1.5, 0.0],
           [2.1, 1.2],
       ]
   )
   drawn = mol.with_2d_coordinate_block(coords_2d)

   coords_3d = np.array(
       [
           [0.0, 0.0, 0.0],
           [1.5, 0.0, 0.0],
           [2.1, 1.2, 0.4],
       ]
   )
   placed = mol.with_added_3d_conformer(coords_3d)

   shifted = placed.with_3d_coordinates(coords_3d + [0.0, 0.0, 1.0])
   single = placed.with_only_3d_conformer(coords_3d + [0.0, 0.0, 2.0])
   cleared = placed.with_cleared_3d_conformers()

   print(drawn.coordinates_2d)
   print(placed.num_3d_conformers)
   print(shifted.coordinates_3d())
   print(single.num_3d_conformers)
   print(cleared.num_3d_conformers)

The in-place forms follow COSMolKit's trailing-underscore convention:

.. code-block:: python

   mol.set_2d_coordinates_(coords_2d)
   conf_id = mol.add_3d_conformer_(coords_3d)
   mol.set_3d_coordinates_with_params_(
       coords_3d + [0.0, 0.0, 1.0], ck.Replace3DCoordinatesParams(conformer_id=conf_id),
   )
   mol.clear_3d_conformers_()
   conf_id = mol.set_only_3d_conformer_(coords_3d)

2D assignment accepts shape ``(num_atoms, 2)`` or ``(num_atoms, 3)``. For
three-column input, ``z_policy`` controls whether the z column is ignored,
required to be zero, or rejected:

.. code-block:: python

   coords_2d_with_zero_z = np.column_stack([coords_2d, np.zeros(mol.num_atoms)])
   mol.with_2d_coordinate_block_with_params(
       coords_2d_with_zero_z, ck.Coordinate2DInputParams(z_policy="require_zero"),
   )

3D assignment accepts only shape ``(num_atoms, 3)``. All coordinate values must
be finite, and row counts must match ``mol.num_atoms``.
``with_only_3d_conformer(coords)`` is the direct value-style equivalent of
RDKit ``RemoveAllConformers(); AddConformer(conf, assignId=True)`` for manual
coordinate assignment; the in-place form is ``set_only_3d_conformer_(coords)``
and returns conformer id ``0``.

For multi-conformer generation, explicit seeds are deterministic. RMS pruning,
sequential seed expansion, and terminal-group symmetrization for pruning follow
the source-ported RDKit path.

.. code-block:: python

   params = ck.EmbedParams.etkdg()
   params.random_seed = 123
   params.num_threads = 1
   params.prune_rms_thresh = 0.5
   params.enable_sequential_random_seeds = True

   pruned = mol.with_3d_conformers(5, params)
   print(pruned.num_3d_conformers)

Molecular Alignment And RMSD
----------------------------

MolAlign measurement methods do not change either molecule. Use
``alignment_transform_to()`` for an explicit or automatic first-match
transform, ``best_alignment_to()`` or ``best_rmsd_to()`` for symmetry-aware
best-map alignment, and ``coordinate_rmsd_to()`` to measure coordinates in
their existing frames without alignment.

Unlike RDKit's ``GetBestRMS()``, which modifies the probe coordinates,
COSMolKit's ``best_rmsd_to()`` leaves both molecules unchanged.

.. code-block:: python

   import numpy as np
   import cosmolkit as ck

   reference_coords = np.array(
       [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0]]
   )
   probe_coords = reference_coords + np.array([3.0, -2.0, 1.0])
   reference = ck.mol_from_smiles("CCC").with_only_3d_conformer(reference_coords)
   probe = ck.mol_from_smiles("CCC").with_only_3d_conformer(probe_coords)
   params = ck.AlignmentParameters(
       atom_map=[ck.AlignmentAtomMap(index, index) for index in range(3)]
   )

   measured = probe.alignment_transform_to(reference, params)
   aligned, applied = probe.with_alignment_to(reference, params)

   assert np.array_equal(probe.coordinates_3d(), probe_coords)
   assert measured.rmsd < 1.0e-8
   assert applied.rmsd < 1.0e-8
   assert np.allclose(aligned.coordinates_3d(), reference_coords)

``with_alignment_to()`` returns a new molecule and result. ``align_to_()`` is
the explicit in-place form. ``all_conformer_best_rmsds()`` is read-only and
returns RDKit's triangular pair order; ``with_aligned_conformers()`` and
``align_conformers_()`` expose value-style and in-place conformer-set
alignment. Its ``AllConformerRmsdParameters`` exposes exactly the source call's
map, weight, match-limit, terminal-symmetry, hydrogen, and threading controls;
reflection and iteration count are fixed by that RDKit path. Weighted and
reflected pair alignment, stored conformer IDs, match limits, terminal-group
symmetry, and iteration limits are available through the other typed parameter
classes. O3A and MMFF/Crippen alignment scoring are separate capabilities
outside this ordinary MolAlign boundary.

UFF and MMFF optimization APIs operate on existing or generated 3D conformers
and return new molecule values through result objects. They do not mutate the
source molecule.

.. code-block:: python

   import cosmolkit as ck

   mol = ck.mol_from_smiles("CCO").with_hydrogens().with_3d_conformer()

   if mol.uff_has_all_molecule_params():
       result = mol.with_uff_optimized_with_params(ck.UffOptimizationParams(max_iterations=200))
       optimized = result.molecule

       print(not result.needs_more)
       print(result.status_code)
       print(result.energy)
       print(optimized.coordinates_3d())

   if mol.mmff_has_all_molecule_params():
       result = mol.with_mmff_optimized_with_params(
           ck.MmffOptimizationParams(
               mmff_variant=ck.MmffVariant.Mmff94,
               # mmff_variant="MMFF94",
               max_iterations=200,
           ),
       )
       optimized = result.molecule

       print(not result.needs_more)
       print(result.status_code)

Substructure And SMARTS
-----------------------

Substructure matching methods accept a detached ``QueryGraph`` constructed by
the canonical SMARTS parser:

.. code-block:: python

   import cosmolkit as ck

   mol = ck.mol_from_smiles("CCO")
   query = ck.QueryGraph.from_smarts("CO")

   print(mol.has_substruct_match(query))
   print(mol.substruct_match(query).atom_mapping)

``ck.parse_smarts()`` and ``ck.QueryGraph.from_smarts()`` return the same
canonical query value. Both preserve the parser's defaults and typed errors.
There is no ``ck.search`` submodule. Explicit options use
``ck.parse_smarts_with_params(text, params)`` or
``ck.QueryGraph.from_smarts_with_params(text, params)``.

.. code-block:: python

   smarts = ck.parse_smarts("[#6]-O")

   print(smarts.num_atoms)
   print(smarts.num_bonds)
   print(ck.write_smarts(smarts, ck.SmartsWriteParams()))
   print(mol.has_substruct_match(smarts))

The query value can be written as SMARTS or CXSMARTS through the same owner:

.. code-block:: python

   labeled = ck.parse_smarts("[#6] |$site$|")

   print(ck.write_smarts(labeled, ck.SmartsWriteParams()))
   print(ck.write_cx_smarts(labeled, ck.SmartsWriteParams()))

By default, CK rejects an enhanced stereo group (``a:``, ``oN:`` or ``&N:``)
that references a missing atom in CXSMARTS or CXSMILES. For example,
``CC |o99:1|`` places atom 1 in OR group 99, while ``CC |o1:2|`` raises an
error because the only atom indices are 0 and 1. Set ``strict_cxsmiles=False``
to use RDKit's filtering of out-of-range members. CK never wraps an
overflowing integer onto another atom.

Matching callbacks
~~~~~~~~~~~~~~~~~~

Use callbacks to reject candidate sites with application-specific criteria:

.. code-block:: python

   def accept_atom(query, query_atom, target, target_atom):
       return target.atom(target_atom.id).degree <= 2

   mol = ck.mol_from_smiles("CCO")
   query = ck.parse_smarts("[#6]-O")
   matches = mol.substruct_matches(query, atom_match=accept_atom)

``atom_match(query, query_atom, target, target_atom)`` receives the query graph,
query atom, target molecule and target atom. The target is an independent COW
value: retaining or editing it does not change the input or matching process.
``bond_match(query_bond, target_bond)`` receives two readonly bond values;
``final_match(target, atom_indices)`` receives a complete candidate mapping.
Return ``True`` to accept and ``False`` to reject. Callback exceptions propagate
unchanged. These callbacks can also be stored in ``SubstructMatchParams``.
