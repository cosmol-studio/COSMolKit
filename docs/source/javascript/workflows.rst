JavaScript Workflows
====================

.. meta::
   :description: Read molecular files, match substructures, calculate fingerprints, draw SVGs and generate 3D conformers using JavaScript and WebAssembly.

The examples below use the full package, which initializes automatically on
import; see :doc:`index` for installation and feature combinations.

.. code-block:: javascript

   import * as ck from "@cosmol-studio/cosmolkit";

Read and write molecular text
-----------------------------

MOL/SDF parsing and writing belong to ``core``. Automatic generation of missing
2D coordinates requires ``layout`` or ``depict``. This example uses ``full``.
For an existing coordinate-bearing MOL/SDF, parse the string with
``Molecule.fromMol(text)`` or ``Molecule.fromSdf(text)``.

.. code-block:: javascript

   const mol = ck.Molecule.fromSmiles("CCO");
   const positioned = mol.with2dCoordinates();
   try {
     const sdf = positioned.toSdf(); // String, not a filesystem write
     const restored = ck.Molecule.fromSdf(sdf);
     try {
       console.log(restored.toSmiles()); // CCO
     } finally {
       restored.free();
     }
   } finally {
     positioned.free();
     mol.free();
   }

In a browser, obtain input with ``await file.text()`` or
``await (await fetch(url)).text()``, and pass the resulting string to a parser. Download output
using a ``Blob`` and your application's download UI. Native filesystem methods
are not a browser file picker. Binary archives (``toBinary``/``fromBinary``) are
not compiled into WebAssembly, including ``full``.

SMARTS and substructure matching
--------------------------------

Requires ``search``. Pass a plain options object, or use an explicit
``SubstructMatchParams`` instance. Results map query atoms to molecule atoms.

.. code-block:: javascript

   const mol = ck.Molecule.fromSmiles("CCO");
   const query = ck.QueryGraph.fromSmarts("[#6]-[#8]");
   try {
     console.log(mol.hasSubstructMatch(query)); // true
     const matches = mol.substructMatches(query, {
       useChirality: true,
       uniquify: true,
       maxMatches: 100,
     });
     try {
       console.log(matches.map((match) => Array.from(match.atomMapping))); // [[1, 2]]
     } finally {
       for (const match of matches) match.free();
     }
   } finally {
     query.free();
     mol.free();
   }

CXSMARTS and CXSMILES reject missing atoms in enhanced stereo groups by
default. For example, ``CC |o1:2|`` references atom 2 in a two-atom graph.
Pass ``{ strictCxsmiles: false }`` to ignore out-of-range members as RDKit
does. An overflowing integer never wraps onto another atom.

Fingerprints and similarity
---------------------------

Requires ``fingerprints``. A ``Fingerprint`` is an owned object, not a dense
array. ``onBits`` returns the set-bit indices; ``nBits`` is its full length.

.. code-block:: javascript

   const ethanol = ck.Molecule.fromSmiles("CCO");
   const propanol = ck.Molecule.fromSmiles("CCCO");
   const left = ethanol.fingerprintMorgan();
   const right = propanol.fingerprintMorgan();
   try {
     console.log(left.tanimoto(right));
     const dense = new Uint8Array(left.nBits);
     for (const bit of left.onBits) dense[bit] = 1;
     console.log(dense); // One 0/1 entry per fingerprint bit
   } finally {
     right.free();
     left.free();
     propanol.free();
     ethanol.free();
   }

Descriptors
-----------

Requires ``descriptors``; choose ``core-analysis`` for descriptors, search and
fingerprints together.

.. code-block:: javascript

   const mol = ck.Molecule.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
   const crippen = mol.crippenDescriptors();
   try {
     console.table({
       formula: mol.molecularFormula(),
       molecularWeight: mol.molecularWeight(),
       exactMass: mol.exactMolecularWeight(),
       logP: crippen.logp,
       tpsa: mol.tpsa(),
       donors: mol.numHbd(),
       acceptors: mol.numHba(),
     });
   } finally {
     crippen.free();
     mol.free();
   }

Use ``frArN()`` (RDKit ``fr_Ar_N``) to count aromatic nitrogen atoms, as in
pyridine. The similarly named ``frArn()`` (RDKit ``fr_ArN``) counts nitrogen
functional groups attached to aromatic atoms, as in aniline.

``bertzCt()`` defaults to ``BertzMethod.NormalizeSignedZero``. To retain the
pinned RDKit signed-zero behavior, pass ``ck.BertzMethod.RdkitCompatible``
as its fourth argument, for example
``mol.bertzCt(undefined, distances, false, ck.BertzMethod.RdkitCompatible)``.
For default distances and cutoff, use
``mol.bertzCtWithMethod(ck.BertzMethod.RdkitCompatible)``.
Both methods calculate fresh distances, independent of earlier descriptor calls.

``qed()`` uses RDKit's mean weights. Use ``qedProperties()`` to obtain the
eight inputs once and reuse them with different weights:

.. code-block:: javascript

   const aspirin = ck.Molecule.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
   const properties = aspirin.qedProperties();
   const maxWeights = ck.QedWeights.max();
   try {
     console.table({
       meanQED: aspirin.qed(),
       maxWeightQED: properties.score(maxWeights),
       coreSA: aspirin.saScoreCore(),
     });
   } finally {
     maxWeights.free();
     properties.free();
     aspirin.free();
   }

The ``QedWeights.mean()``, ``max()`` and ``unit()`` presets correspond to
RDKit's ``WEIGHT_MEAN``, ``WEIGHT_MAX`` and ``WEIGHT_NONE``. For custom
weights, give the ``ck.QedWeights`` constructor an object with all eight fields.
Preset fields are writable too: ``maxWeights.mw = 0.8`` changes the weights
used by the next ``properties.score(maxWeights)`` call.

``desirabilities()`` retains the standalone ADS helper's checked arithmetic:
overflow throws ``QedScoreError`` with the component in ``error.details.field``.
``score()`` and ``qed()`` follow RDKit 2026.09.3's native C++ scoring instead;
their arithmetic can return infinity or NaN, including for zero-sum custom
weights, without throwing overflow or zero-weight errors.

Use ``saScoreLegacy()`` to match RDKit 2026.09.3's Contrib score with
legacy stereo perception enabled. Use ``saScoreCore()`` to match the
native C++ score at revision ``9fe653b8``. On an empty molecule, the legacy
method returns ``undefined`` and the core method throws ``SaScoreReadError``.

``gasteigerCharges()`` and ``estateIndices()`` return results in atom order.
For ethanol, index 2 is the oxygen. The charge row separates the oxygen's own
charge from the charge on its attached hydrogen:

.. code-block:: javascript

   const ethanol = ck.Molecule.fromSmiles("CCO");
   let charges = [];
   try {
     charges = ethanol.gasteigerChargesWithInputs(
       {throwOnParamFailure: true},
       [null, null, [14.18, 12.92, 1.39]],
     );
     const oxygen = charges[2];
     console.log(oxygen.atomCharge.toFixed(3));             // -0.397
     console.log(oxygen.attachedHydrogenCharge.toFixed(3)); // 0.210
     console.log(ethanol.estateIndices()[2].toFixed(3)); // 7.569
   } finally {
     for (const row of charges) row.free();
     ethanol.free();
   }

Both methods accept a ``GasteigerChargeParams`` instance or plain settings.
Use ``gasteigerChargesWithInputs(params, atomCoefficients, initialCharges)``
for per-atom data. Each optional array follows graph order, including explicit
hydrogens. Pass ``undefined`` for the second argument to supply only initial charges.

* In ``atomCoefficients``, use ``null`` for the usual table lookup. A finite
  ``[a, b, c]`` triple replaces the table entry even in strict mode. At
  charge ``q``, the atom's electronegativity is ``a + q * (b + c * q)``.
  Hydrogen keeps its fixed ionization parameter. Even finite coefficients
  can produce ``NaN`` if a charge transfer involves division by zero.
* ``initialCharges`` replaces the default distribution of formal charges.
  COSMolKit uses the supplied finite values without rescaling them.
  Attached hydrogens without their own rows start at zero.

``gasteigerChargesWithInputs`` throws ``GasteigerChargeInputError`` for invalid
counts, non-finite values and calculation failures. The ``Calculation``
variant retains the original ``GasteigerChargeError`` as ``cause``.
Ordinary ``gasteigerCharges`` calls still throw ``DescriptorReadError``
on calculation failure.

``partialChargeExtrema()`` uses the default parameters and the graph atoms'
own charges. It returns the signed ``minimum`` and ``maximum`` together with
the smaller and larger of their magnitudes, ``minimumAbsolute`` and
``maximumAbsolute``. For acetic acid (``CC(=O)O``), the signed extrema round
to -0.481 and 0.300. This gives a ``minimumAbsolute`` of about 0.300, even
though the charge closest to zero has a magnitude of just 0.034. Call
``free()`` on the result when you finish reading it.

``bcut2d()`` returns eight numbers: the high and low eigenvalues for atomic
mass, Gasteiger charge, Crippen logP and molar refractivity, in that order.
``avgIpc()`` reports the entropy of the graph's characteristic-polynomial
coefficient magnitudes; ``ipc()`` scales it by their sum. See the
:doc:`descriptor guide </python/descriptors>` for the surface bins, matrix input
convention and numerical behavior. Explicit exact-polynomial selection uses
the same Rust algorithm:

.. code-block:: javascript

   const chain = ck.Molecule.fromSmiles("C".repeat(120));
   try {
     console.log(chain.avgIpcWithMethod(ck.IpcMethod.ExactPolynomial));
     // 3.7592685780108055; chain.avgIpc() uses the pinned RDKit 2026.09.3 algorithm.
   } finally {
     chain.free();
   }


Draw SVG and retain 2D coordinates
----------------------------------

Preview a molecule in the `SMILES to SVG tool <https://tools.cosmol.org/smiles-to-svg>`__
before embedding its drawing in your application.

Requires ``depict``. ``toSvg()`` returns markup without storing drawing
coordinates back into the original molecule. Use ``with2dCoordinates()`` if
you also need a molecule containing those coordinates.

When using the CoordGen backend, the search stops at the first valid
zero-penalty macrocycle shape. Set ``legacyMacrocycleSearch: true`` in
``CoordGenParams`` to reproduce the older search and its fallback behavior.
This can be very slow on large rings.

.. code-block:: javascript

   const mol = ck.Molecule.fromSmiles("c1ccccc1O");
   const positioned = mol.with2dCoordinates();
   try {
     const svg = positioned.toSvg(320, 240);
     console.log(svg); // Insert into your application's molecule container
     console.log(positioned.coordinates2d); // Readonly [x, y] pairs
     console.log(mol.coordinates2d); // undefined: original unchanged
   } finally {
     positioned.free();
     mol.free();
   }

3D conformers, forcefields and RMSD
-----------------------------------

Try the `ETKDG conformer generator <https://tools.cosmol.org/conformer-generator>`__
to see a 3D structure before running the JavaScript example.

Requires ``conformer``; install ``core-3d`` or ``full``. Add explicit hydrogens,
generate a conformer, then optimize it. MMFF requires its own parameterization;
do not silently substitute UFF when MMFF parameters are unavailable.

.. code-block:: javascript

   const mol = ck.Molecule.fromSmiles("CCO");
   const hydrogenated = mol.withHydrogens();
   const params = ck.EmbedParams.etkdgV3();
   // Optional separate budget for symmetry search and RMS pruning, in seconds.
   params.pruningTimeout = 2; // Default 0 disables this timer.
   params.randomSeed = 42;
   const conformer = hydrogenated.with3dConformerWithParams(params);
   try {
     console.log(conformer.num3dConformers); // 1
     console.log(conformer.coordinates3d(0)); // Readonly [x, y, z] triples
     const uff = conformer.withUffOptimized();
     const optimized = uff.molecule;
     try {
       console.log(uff.energy, uff.needsMore);
       console.log(optimized.bestRmsdTo(conformer));
     } finally {
       optimized.free();
       uff.free();
     }
     if (conformer.mmffHasAllMoleculeParams()) {
       const mmff = conformer.withMmffOptimized();
       const mmffMol = mmff.molecule;
       try {
         console.log(mmff.statusCode, mmff.needsMore);
       } finally {
         mmffMol.free();
         mmff.free();
       }
     }
   } finally {
     conformer.free();
     params.free();
     hydrogenated.free();
     mol.free();
   }

``needsMore`` reports that the optimizer has not converged within its limit;
it is not a reason to label the returned coordinates converged. For multiple
conformers use ``with3dConformersWithParams(count, params)`` and the corresponding
``withUffOptimizedConformers()`` or ``withMmffOptimizedConformers()`` operation.

To collect embedding diagnostics, enable tracking and request a result:

.. code-block:: javascript

   const input = ck.molFromSmiles("CCO");
   try {
     const mol = input.withHydrogens();
     try {
       const params = ck.EmbedParams.etkdgV3();
       try {
         params.trackFailures = true;
         params.randomSeed = 42;
         const result = mol.with3dConformersResultWithParams(8, params);
         try {
           console.log(result.failureCounts());
           console.log(result.failureCount(ck.EmbedFailureCause.InitialCoords));
         } finally {
           result.free();
         }
       } finally {
         params.free();
       }
     } finally {
       mol.free();
     }
   } finally {
     input.free();
   }

``failureCounts()`` returns an array, or ``undefined`` when tracking is disabled.
Counters describe intermediate failure events, not missing conformers. The
input parameters remain unchanged. ``EndOfEnum`` is not a valid query cause.

Persistent force fields and constraints
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Requires ``conformer``; use ``core-3d`` or ``full``. A persistent
``MolecularForceField`` owns its coordinates independently of the source
molecule. Create it with ``uffForceField()`` or
``mmffForceField({ mmffVariant: ck.MmffVariant.Mmff94 })``;
``ck.MmffVariant.Mmff94s`` selects the other MMFF model.
UFF, MMFF94 and MMFF94s support the same four soft constraints.

Methods accept either a parameter instance or a plain options object. All
constraint fields are required; the numerical values below are explicit example
choices, not implicit defaults. Parameter fields are writable.

.. code-block:: javascript

   const input = ck.molFromSmiles("CCCC");
   const hydrogenated = input.withHydrogens();
   const mol = hydrogenated.with3dConformer({ randomSeed: 42 });
   const field = mol.uffForceField();
   const anchor = new ck.ForceFieldPositionConstraintParams({maxDisplacement: 0.2, forceConstant: 100});
   let outcome;
   try {
     field.addDistanceConstraint_(0, 1, {
       relative: false, minDistance: 1.3, maxDistance: 1.6, forceConstant: 100,
     });
     field.addAngleConstraint_(0, 1, 2, {
       relative: true, minAngleDeg: -5, maxAngleDeg: 5, forceConstant: 1,
     });
     field.addTorsionConstraint_(0, 1, 2, 3, {
       relative: true, minDihedralDeg: -10, maxDihedralDeg: 10, forceConstant: 1,
     });
     anchor.forceConstant = 200;
     field.addPositionConstraint_(0, anchor);
     outcome = field.minimize_({ maxIterations: 20 });
     console.log(outcome.energy, outcome.converged);
     console.log(field.positions); // Owned coordinate snapshot, not a mutable view
   } finally {
     outcome?.free();
     anchor.free();
     field.free();
     mol.free();
     hydrogenated.free();
     input.free();
   }

The four methods are ``addDistanceConstraint_``, ``addAngleConstraint_``,
``addTorsionConstraint_`` and ``addPositionConstraint_``. Distances and
displacements use angstroms; angle and torsion bounds use degrees. Force
constants use the corresponding RDKit contribution's native convention,
without unit conversion. Constraints add energy penalties rather than clamping
coordinates; use ``setFixedAtoms_([atomIndex])`` to prevent an atom from moving.

``relative: true`` captures the current distance, angle or signed dihedral when
the constraint is added. Position anchors are captured at addition as well;
later ``setPosition_()``, ``setPositions_()`` and ``minimize_()`` calls do not
recapture either baseline. Torsion bounds preserve wrapped interval semantics.
Invalid indices, bounds or angle ranges throw typed ``ForceFieldError`` values
without appending a contribution. The source molecule remains unchanged;
explicitly use ``mol.with3dCoordinates(field.positions)`` to create a new
molecule with the resulting coordinates.

The :download:`complete JavaScript example <../../../wasm/examples/vanilla/forcefield_optimization.js>`
demonstrates all three models, fixed atoms and explicit coordinate installation.

Run a reaction
--------------

Requires ``reaction``, which also includes ``search``. Supply reactants in the
template order. The outer array contains alternative product sets; each inner
array contains the products from one execution. An empty outer array means no
products, not a parse error.

.. code-block:: javascript

   const rxn = ck.Reaction.fromSmirks("[C:1][O:2]>>[C:1]=[O:2]");
   const reactant = ck.Molecule.fromSmiles("CCO");
   const params = new ck.ReactionRunParams();
   params.maxProducts = 100;
   params.copyAtomProperties = true;
   try {
     const products = rxn.run([reactant], params);
     try {
       console.log(products.map((set) => set.map((mol) => mol.toSmiles())));
       console.log(reactant.toSmiles()); // CCO: input unchanged
     } finally {
       for (const set of products) for (const product of set) product.free();
     }
   } finally {
     params.free();
     reactant.free();
     rxn.free();
   }

Process a batch
---------------

Batch construction and SMILES output require ``core``; the fingerprint step
also requires ``fingerprints``. Results retain input order. Queries reject batches
containing failed records before computing any rows. Inspect ``batch.errors()``,
then query ``batch.withValidRecords()`` to explicitly exclude them. Filtering
preserves survivor order and renumbers the rows without changing the source.
New calculation errors still throw; queries do not return partial results.
Retained errors keep their source indices after selection or reordering;
new calculation errors on a filtered batch use its new row indices.

An empty computed fingerprint batch retains its requested ``nBits``. For example,
``empty.fingerprintMorgan({fpSize: 128})`` has ``len === 0`` and ``nBits === 128``;
``toUint8Array()`` returns zero elements, representing a 0-by-128 matrix.

.. code-block:: javascript

   const batch = ck.MoleculeBatch.fromSmilesList(["CCO", "CCCO", "c1ccccc1"]);
   try {
     console.log(batch.toSmiles());
     console.log(batch.validCount, batch.invalidCount); // 3, 0
     const fingerprints = batch.fingerprintMorgan();
     try {
       console.log(fingerprints.len, fingerprints.nBits);
       console.log(fingerprints.toUint8Array()); // Dense row-major bit matrix
     } finally {
       fingerprints.free();
     }
   } finally {
     batch.free();
   }

Extract a path by atom and bond index
-------------------------------------

``shortestPath`` reports atom indices. Resolve consecutive atoms to bond
indices before using ``SubgraphSelection.bonds``. The extracted molecule and
its mapping have independent lifetimes; each mapping entry identifies a row
in the molecule you queried.

.. code-block:: javascript

   import { Molecule, SubgraphSelection } from '@cosmol-studio/cosmolkit';

   const mol = Molecule.fromSmiles('OCC');
   const path = mol.shortestPath(0, 2);
   const bonds = path.slice(1).map((end, i) => mol.bondBetweenAtoms(path[i], end));
   const selection = SubgraphSelection.bonds(bonds);
   const part = mol.extractSubgraph(selection);
   const map = part.mapping;
   console.log(map.sourceAtomIndices, map.sourceBondIndices); // [0, 1, 2], [0, 1]
   map.free(); part.free(); selection.free(); mol.free();

``withAtomsRenumbered(order)`` returns a molecule; ``renumberAtoms_(order)``
applies the same new-to-old permutation in place. ``retainSubgraph_`` edits the
receiver and returns just its mapping. SGroups are omitted by default. Use
``mol.extractSubgraph(selection, {preserveSgroups: true})`` to preserve source-selected
groups; references outside the extracted graph cause an error rather than silent
group removal. ``insertMolecule_`` appends a disjoint graph, matching conformers
by dimension and ID as ``withMoleculeAppended`` does.

Fragments and scaffolds
-----------------------

``fragments()`` returns one owned molecule per connected component;
``largestFragment()`` selects just one. Both are available in ``core``.
The scaffold call below also needs ``fingerprints``: use ``core-fingerprints``,
``core-analysis`` or ``full`` to run the whole example.

.. code-block:: javascript

   const mol = ck.Molecule.fromSmiles("CCc1ccccc1.[Na+]");
   let fragments = [], largest, scaffold;
   try {
     fragments = mol.fragments();
     largest = mol.largestFragment();
     scaffold = largest.murckoScaffold();
     console.log(fragments.map((fragment) => fragment.toSmiles()));
     console.log(largest.toSmiles(), scaffold.toSmiles());
   } finally {
     scaffold?.free();
     largest?.free();
     for (const fragment of fragments) fragment.free();
     mol.free();
   }

Choose one component or remove known salts
------------------------------------------

With the ``standardization`` feature (included in ``full``), use
``withLargestFragmentChosen()`` for RDKit MolStandardize's chemical ranking,
or ``withoutMatchedFragments()`` to remove whole components matching the
built-in salt and solvent rules. Both return a new molecule. To edit the
source instead, call ``chooseLargestFragment_()`` or ``removeMatchedFragments_()``.
Only the value-returning chooser sanitizes its result.

Both chooser methods accept a ``LargestFragmentChooser``, an options object or
no argument. The defaults are ``preferOrganic: false``, ``useAtomCount: true``
and ``countHeavyAtomsOnly: false``. To replace the built-in catalog, pass ordered
``[name, SMARTS]`` pairs to ``FragmentRemover.fromRules()``. If a rule fails to
compile, the thrown ``FragmentPolicyError`` identifies it by zero-based
``error.details.index`` and ``error.details.name``; ``error.details.source``
exposes the typed cause. If a rule fails during removal, the policy error is
the ``cause`` of the thrown ``FragmentStandardizationError``.

.. code-block:: javascript

   const mixture = ck.Molecule.fromSmiles("CCC.CCCC.[Na+]");
   let chosen, desalted;
   try {
     chosen = mixture.withLargestFragmentChosen({preferOrganic: true});
     desalted = mixture.withoutMatchedFragments();
     console.log(chosen.toSmiles());  // CCCC
     console.log(desalted.numAtoms);  // 7: both hydrocarbons remain
   } finally {
     desalted?.free();
     chosen?.free();
     mixture.free();
   }

By default the remover matches components without
preparing their ring information, as in RDKit 2026.09.2. A rule can match in
one orientation and still raise an error when another orientation tests ring
membership. Pass ``{prepareRingInfo: true}`` as the second argument to
``fromRules()`` to prepare ring information without sanitizing the molecule.

Reionize or neutralize charged sites
------------------------------------

``withReionizedSites()`` applies charge corrections and redistributes protons
using ordered acid/base rules across the whole molecule. To neutralize eligible
sites instead, use ``withUnchargedSites()``. With one sodium ion and one acetate,
the default policy leaves acetate charged; ``withUnchargedSites({force: true})``
protonates it. With two sodium ions and one acetate, the default policy also
protonates acetate: it acts when the number of eligible anions minus the
reserved positive charge is nonzero, even if negative. Both methods return
new molecules and retain every component.

Pass an options object or a reusable ``UnchargerParams``. Set
``protonationOnly: true`` to exclude hydride exchange, or
``canonicalOrder: false`` to use match order within each anion group. Non-acidic
anions are considered before acidic ones in either ordering. The initial site
searches in both operations collect at most 1,000 matches per rule.

Both operations retain existing CIP labels. For example, neutralizing
``[O-]C[C@H](O)CO`` gives the central carbon two identical substituents, but
its stored S label remains. Reassess stereochemistry before using these labels
as descriptors of the product.

Use ``reionize_()`` or ``uncharge_()`` to edit the receiver. A native edit
failure throws the original error and invalidates the wrapper. Further access
throws ``ReferenceError``. Use the value-returning methods to keep the input.

BRICS and RECAP decomposition
-----------------------------

Use the full npm package to find BRICS sites or run a recursive decomposition.
In dipropyl ether, cutting both BRICS sites produces two identical propyl
fragments. ``decomposeBrics()`` returns each terminal product only once:

.. code-block:: javascript

   const ether = ck.Molecule.fromSmiles("CCCOCCC");
   let sites = [], cuts = [], cut, parts = [];
   try {
     sites = ether.findBricsBonds();
     for (const site of sites) cuts.push(site.toBondCut());
     cut = ether.withBondsCut(cuts);
     parts = cut.fragments();
     console.log(parts.map(part => part.toSmiles())); // ["[4*]CCC", "[3*]O[3*]", "[4*]CCC"]
     console.log(ether.decomposeBrics().sort()); // ["[3*]O[3*]", "[4*]CCC"]
   } finally {
     for (const value of [...parts, cut, ...cuts, ...sites]) value?.free();
     ether.free();
   }

For regular r-BRICS, use ``findRBricsBonds()`` or ``decomposeRBrics()``.
If you know the bond indices already, ``BondCut.atBond()`` and both cut
methods are available in ``core``. Pass a nonempty selection to ``withBondsCut()``
for a new molecule or to ``cutBonds_()`` to edit the source. ``fragments()``
returns sanitized components. Before running another BRICS, r-BRICS or RECAP
query on the cut molecule itself, call ``sanitize_()`` on it.

All npm packages include ``fragmentsWithAtomMapping()``. To look up data for
atom ``i`` of ``part.molecule``, use ``part.sourceAtomIndices[i]`` as the index
in the molecule you split. Here the two ethane components have different atom names:

.. code-block:: javascript

   const source = ck.Molecule.fromSmiles("C1.CC.C1");
   const names = ["A", "B", "C", "D"];
   let parts = [];
   try {
     parts = source.fragmentsWithAtomMapping();
     console.log(parts.map(p => p.sourceAtomIndices.map(i => names[i]))); // [["A", "D"], ["B", "C"]]
   } finally {
     for (const part of parts) part.free();
     source.free();
   }

Pass ``{ sanitize: false }`` to extract unsanitized components. The indices
are ordinary read-only arrays. Each read of ``part.molecule`` returns a new
``Molecule`` handle. Keep the handle for repeated use and call ``free()`` on
each handle you obtain.

For RECAP, ``mol.decomposeRecap()`` returns a hierarchy keyed by canonical
SMILES. Use ``graph.children(graph.root)`` for the direct products of the
input and ``graph.parents(product)`` to trace a product back to its immediate
parents. Free the hierarchy when done; the SMILES strings are JS values.

InChI conversion
----------------

Requires ``inchi``; install ``core-inchi`` or ``full``.

.. code-block:: javascript

   const mol = ck.Molecule.fromSmiles("CCO");
   try {
     const inchi = mol.toInchi();
     console.log(inchi, mol.toInchiKey());
     const restored = ck.Molecule.fromInchi(inchi);
     try {
       console.log(restored.toSmiles()); // CCO
     } finally {
       restored.free();
     }
   } finally {
     mol.free();
   }

Biological structures and selections
------------------------------------

Requires ``bio``; install ``core-bio`` or ``full``. Read PDB/mmCIF text and select
using a Gemmi-style CID (model / chain / residue / atom). This small PDB example
contains one residue in chain A:

.. code-block:: javascript

   const pdb = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C  \nEND\n";
   const structure = ck.BioStructure.fromPdb(pdb);
   const selection = ck.BioSelection.fromCid("/1/A/1");
   const selected = structure.withSelection(selection);
   try {
     console.log(structure.numModels, structure.numChains, structure.numResidues);
     console.log(Array.from(structure.selectedAtomIds(selection))); // [0]
     console.log(selected.toPdb()); // New structure; original unchanged
   } finally {
     selected.free();
     selection.free();
     structure.free();
   }

For mmCIF use ``BioStructure.fromMmcif(text)`` and ``structure.toMmcif()``.

Given the original 1FHA mmCIF text, expand its biological assembly before
projecting the protein.

.. code-block:: javascript

   const source = ck.BioStructure.fromMmcif(cifText);
   const assembly = source.withAssembly("1");
   const protein = assembly.protein();
   try {
       console.log(protein.numChains); // 24
   } finally {
       protein.free();
       assembly.free();
       source.free();
   }

``withAssembly`` selects the chains and subchains named by the generators.
``withTransform`` takes a single ``BioTransform`` and moves the entire
structure or protein. The in-place forms are ``assemble_`` and ``transform_``.

Read a chemical component
-------------------------

Given the text of a CCD file in ``cifText``, compare the original bond
orders with the reader diagnostics. An omitted bond can produce an error
even when the resulting molecule passes sanitization.

.. code-block:: javascript

   const dictionary = ck.CcdDictionary.fromCif(cifText);
   const entry = dictionary.get("HEM");
   dictionary.free();
   if (entry) {
       try {
           console.log(entry.rawColumn("_chem_comp_bond.value_order"));
           const result = entry.toMolecule();
           try {
               console.log(result.sanitized, result.warnings, result.errors);
           } finally {
               result.free();
           }
       } finally {
           entry.free();
       }
   }

``entry.column(tag)`` returns ``undefined`` for an absent column and
``null`` for individual CIF nulls. For a structural view with one coordinate
set, use ``entry.componentAtoms()``. By default, conversion retains both
conformers and uses Ideal before Model without checking declared R/S labels.
Use ``entry.toMolecule({stereoSource: ck.CcdStereoSource.CoordinatesChecked})``
to report opposite R/S labels in ``warnings`` while retaining the coordinates.
Use ``entry.toMolecule({stereoSource: ck.CcdStereoSource.Declared})`` for a
coordinate-free graph based on atom R/S declarations only. Check
``result.errors`` for unresolved centers. In all modes,
``{sanitize: false}`` skips stereo assignment and checking.

Ownership and API reference
---------------------------

Release owned WebAssembly objects with ``free()`` when finished, including
objects returned inside arrays and result wrappers. Do not use a handle after
freeing it. Use ``try/finally`` around long-lived application work; ordinary
strings, numbers and detached JavaScript arrays do not need ``free()``. The
short examples above explicitly release their successfully created handles.

JavaScript and TypeScript use the same runtime API; TypeScript additionally
checks the package's generated declarations. Methods use camelCase. Consult the
reference for exact overloads, configuration types and which operations mutate
their receiver; do not infer that a Python signature is a JavaScript signature.

See :doc:`api` for complete generated signatures.

PAINS screening
---------------

.. code-block:: javascript

   console.log(mol.hasPains()); // All 480 RDKit 2026.09.3 rules.
   const hits = mol.painsMatches({families: [ck.PainsFamily.A, ck.PainsFamily.B]});
   for (const hit of hits) {
       console.log(hit.family, hit.name, hit.atomMapping);
       hit.free();
   }

``firstPainsMatch()`` returns the first rule or ``undefined``. Pass a reusable
``PainsParams`` or an options object. Family order and repetitions are preserved;
an empty family list searches no rules. Each rule returns its first mapping in
merged-query atom order. Screening neither sanitizes nor adds hydrogens; failures
retain the rule and concrete cause in ``PainsError``. Alerts are not quality scores.
