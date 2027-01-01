<!-- release-header:start -->
![COSMolKit — Rust-native cheminformatics for Rust, Python and JavaScript](https://obj.cosmol.net/cosmol/readme/cosmolkit.png)
<!-- release-header:end -->

# Changelog

<!-- release-footer:start -->
---

<p align="center">
  <a href="https://kit.cosmol.org/">Documentation</a> ·
  <a href="https://tools.cosmol.org/">Web tools</a> ·
  <a href="https://crates.io/crates/cosmolkit">Rust</a> ·
  <a href="https://pypi.org/project/cosmolkit/">Python</a> ·
  <a href="https://www.npmjs.com/package/@cosmol-studio/cosmolkit">JavaScript</a> ·
  <a href="https://github.com/cosmol-studio/COSMolKit">Source</a>
</p>
<!-- release-footer:end -->

All notable changes to COSMolKit are recorded in this file.

The text between the `release-header` markers is prepended to every GitHub
Release, and the text between the `release-footer` markers is appended. For
each release, move the completed entries from `Unreleased` into a section named
`## [x.y.z] - YYYY-MM-DD`. The release workflow extracts the section whose
version matches the existing unreleased `v*` tag on the manually selected
commit. Creating a tag does not publish a GitHub Release. The manual workflow
fails when that tag's changelog section is missing or empty.

## [Unreleased]

## [0.7.0] - 2027-01-01

### Breaking changes since 0.6.6

- **Python and JavaScript:** Pass the Gasteiger parameter object to the
  main method. Replace `mol.gasteiger_charges_with_params(params)` with
  `mol.gasteiger_charges(params)` in Python and
  `mol.gasteigerChargesWithParams(params)` with `mol.gasteigerCharges(params)`
  in JavaScript. Rust keeps `gasteiger_charges_with_params(&params)`.
- **JavaScript:** Replace `fp.toUint8Array()` with `fp.toVec()` for a single
  fingerprint. Both return one byte per bit in a `Uint8Array`.
  `FingerprintBatch.toUint8Array()` is unchanged.
- **Rust:** Update exhaustive struct literals and patterns for
  `CcdMoleculeParams` and `CoordGenParams`. The new fields default to
  `stereo_source: CcdStereoSource::Coordinates` and
  `legacy_macrocycle_search: false`. Use `..Default::default()` in literals
  to accept the defaults. Exhaustive matches on `CcdConversionError` must
  handle the new `Declared` variant.
- **Rust builds with default features disabled:** `full` alone no longer
  enables native SIGINT handling or the InChI browser clock. Add `ctrl-c`
  for native signal handling and `browser-clock` for InChI timeouts in
  browser Wasm builds. Freestanding Wasm hosts must enforce their own time
  limits. Default Rust builds, Python and the npm InChI packages retain
  their previous behavior.

### Added

- Enumerate resonance structures in Rust, Python and JavaScript. The supplier
  supports indexed access and iteration over a snapshot of a sanitized
  molecule. `RdkitCompatible` preserves RDKit supplier order by default.
  `RdkitLike` and `RmgLike` offer alternative selection rules.
- Supply per-atom coefficient triples and initial charges for a single
  Gasteiger calculation with `gasteiger_charges_with_inputs`. Omit a
  coefficient row to use the standard lookup for that atom.
  `partial_charge_extrema` computes all four charge extrema in one pass.
- Choose the source of CCD atom stereochemistry with `CcdStereoSource`.
  `Coordinates` keeps the existing behavior. `CoordinatesChecked` also warns
  when calculated and declared R/S labels disagree. `Declared` builds a
  coordinate-free molecule from explicit R/S labels and reports unresolved
  centers in the conversion result.
- Rust applications with their own renderer can enable `layout` to generate
  2D coordinates without the SVG and PNG rendering dependencies. The existing
  `depict` feature includes both layout and rendering.
- Native Rust and Python applications can call `disable_ctrl_c()` before
  starting workers to keep their own SIGINT handler. Call `enable_ctrl_c()`
  to restore COSMolKit's policy for future operations.

### Changed

- CoordGen now stops at the first perfect macrocycle fit. This can change
  coordinates on constrained rings and avoids discarding a valid fit when
  a later search fails. Set `legacy_macrocycle_search` to `true` to restore
  the CoordGen 3.0.2 search behavior.
- Python 2D layout methods on molecules and query graphs now accept the
  same backend strings as `Coordinate2DParams`, including `"coord_gen"`.

### Performance

- Reuse ring decomposition across sanitization attempts when the filtered
  graph is unchanged. Rebuild ring membership for each molecule.
- Avoid constructing unused hydrogen charge rows when descriptors need
  only the Gasteiger charges of graph atoms.

### Acknowledgments

Thanks to [@isty2e](https://github.com/isty2e) for contributing
[resonance enumeration and ring reuse](https://github.com/cosmol-studio/COSMolKit/pull/35)
and [Gasteiger inputs and charge extrema](https://github.com/cosmol-studio/COSMolKit/pull/37),
and for raising the [SIGINT](https://github.com/cosmol-studio/COSMolKit/issues/33)
and [CCD stereochemistry](https://github.com/cosmol-studio/COSMolKit/issues/36) issues.

Thanks to [@Ameyanagi](https://github.com/Ameyanagi) for the ReShiki changes
we adapted for [CoordGen macrocycles](https://github.com/Ameyanagi/COSMolKit/commit/c753835e5bef582bb737c7a19819633df32dff76),
[standalone 2D layout](https://github.com/Ameyanagi/COSMolKit/commit/9e6e7f5467f617a8670961ad4782e741c9bdc5f7)
and [InChI on freestanding Wasm](https://github.com/Ameyanagi/COSMolKit/commit/fdd3b8e68cc6b2fb0868ff94c5923c453bb1d93f).

Full comparison: [v0.6.6...v0.7.0](https://github.com/cosmol-studio/COSMolKit/compare/v0.6.6...v0.7.0)

## [0.6.6] - 2026-12-20

### Changed

- Rust `Molecule` edits ending in `_` now consume `self` and return the edited
  molecule on success, along with any report. In Python and JavaScript, a
  failed native in-place edit invalidates the receiver.
- Rust atom and bond selections and match mappings now use `AtomId` and
  `BondId`. Python and JavaScript continue to use integer indices.
- Updated the RDKit reference to 2026.09.3. Default Ipc and AvgIpc calculations
  now use its symmetric eigensolver. `IpcMethod::ExactPolynomial` remains available.
- Molecule archives now preserve stored atom valence. Current readers accept
  earlier archives. Older readers reject molecule schema 2. Transfers require
  matching layouts.
- Python enum pickles now store canonical member names. Older numeric pickles
  can resolve to different members after reordering. To migrate saved enums,
  read them with the original version and export their type and member names.
- CoordGen uses stable atom indices to break ordering ties. Layouts that
  previously depended on memory addresses may change.

### Added

- Molecule standardization in Rust, Python and JavaScript. Choose the largest
  fragment, remove matching fragments, disconnect metals, normalize functional
  groups, reionize or uncharge sites. Run cleanup or generate fragment and
  charge parents with typed errors identifying the failed stage.
- Chemical Component Dictionary (CCD) readers in all three languages. Look up
  components, inspect CIF columns and convert entries to molecules with
  coordinates, stereochemistry and sanitization diagnostics.
- Expand biological assemblies with `BioStructure::with_assembly` and apply
  Cartesian transforms to structures and proteins.
- Generate 2D layouts and assign wedged bonds directly on query graphs while
  preserving predicates and 3D conformers. Molecules and query graphs can
  select an existing 2D conformer for wedging without a MOL file round trip.
- Most-common-isotope lookup on elements in Rust, Python and JavaScript.
- Rust fingerprints support bit iteration, dense vectors, bit strings and
  packed words. `DenseMatrix` supports row slices, row iteration, tuple
  indexing and moving out the underlying values.
- Rust callers can borrow or consume `PropertyText` as checked UTF-8, take
  ownership of molecules from results and SDF records, and pass native paths
  to file APIs without converting them to UTF-8.
- Unsigned 32-bit vector properties in Rust, Python and JavaScript. Rust code
  that matches every `PropertyValue` or `PropertyValueKind` variant must handle
  `UIntVector`.

### Fixed

- MOL and SDF writers place the dimension marker in columns 21–22, including
  for flat 3D conformers. Automatic format selection switches to V3000 when
  atom maps or rounded coordinates overflow. Forced V2000 and PDB output
  reject fields that cannot fit.
- Preserved long mmCIF residue names when reading and transferring structures.
- Corrected tetrahedral ligand orientation when topology ranks differ from
  neighbor order. Stereo perception now accepts sparse ring membership tables.
- CXSMILES honors atom maps during canonical ranking and writing. Strict
  parsing rejects out-of-range enhanced stereo group members. Fragment and
  reaction SMILES writers retain traversal order for indexed annotations.
- Graph edits remap surviving SGroup bond references and remove the whole
  `XBCORR` pair when either bond is deleted. Scaffold extraction and reactions
  keep SDF property rows aligned even when a new bond replaces an old one.
- Aligned calculated valence, bond contributions and sanitization error
  messages with RDKit. Avalon ring fingerprints follow the platform's random
  number sequence on Linux, macOS and Windows.
- Corrected feature gates for custom Rust and WASM builds, including binding
  methods, batch operations and nested errors.

### Performance

- Molecule edits reuse uniquely owned blocks and avoid copying blocks that
  will be replaced. Protein projections share unchanged structure data.
- Reduced temporary allocations during ETKDG torsion matching by skipping
  unused match outputs and query copies.

Thanks to [@isty2e](https://github.com/isty2e) for contributing fragment
selection, charge standardization and cleanup operations!

Full comparison: [v0.6.5...v0.6.6](https://github.com/cosmol-studio/COSMolKit/compare/v0.6.5...v0.6.6)

## [0.6.5] - 2026-12-02

### Added

- BalabanJ, BertzCT, Morgan fingerprint densities, spacial score, and
  valence and radical electron counts to Rust, Python, and JavaScript.
- Per-atom Gasteiger charges, PEOE-VSA, EState indices and surface-area bins,
  BCUT2D eigenvalues, and Ipc/AvgIpc. Explicit `IpcMethod::ExactPolynomial`
  queries offer integer-coefficient IPC alongside the default RDKit algorithm.
- Functional-group counts, reusable QED components and desirabilities, and
  rescoring with named weights. RDKit's Contrib and native SA Scores are
  available as separate methods.
- PAINS screening with rule-family selection and matched atom indices.
- CoordGen 3.0.2 as an optional 2D layout backend, with template support and
  Rust, Python and JavaScript bindings. Upstream address-dependent layouts
  can differ between executions.
- ETKDG refinement of existing conformers.

### Changed

- Updated the pinned RDKit source and reference to 2026.09.2, including
  chemistry, stereo, SMARTS, drawing, IO and default IPC behavior. Numerical
  references use the fixed Haswell backend.
- BertzCT defaults to signed-zero normalization; explicit
  `BertzMethod::RdkitCompatible` retains pinned RDKit behavior.
- Python releases now contain 14 wheels: `cp39-abi3` and `cp312-abi3` for
  Windows x86-64/ARM64, Linux glibc and musl x86-64/ARM64, and macOS universal2.

### Fixed

- Preserve potential-stereo bond candidates during ranking.
- QED reports structured overflow errors instead of silently returning
  non-finite scores, matching the pinned Python reference.
- Python's `Molecule.from_rdkit()` and `mol_from_rdkit()` accept atom and bond
  enums from nanobind-based RDKit builds as well as Boost.Python builds.

Thanks to [@isty2e](https://github.com/isty2e) for the descriptor contributions
and [@khmyznikov](https://github.com/khmyznikov) for RDKit enum compatibility
and Windows ARM64 packaging improvements!

Full comparison: [v0.6.4...v0.6.5](https://github.com/cosmol-studio/COSMolKit/compare/v0.6.4...v0.6.5)

## [0.6.4] - 2026-11-27

### Added

- Indexed graph queries in Rust, Python and JavaScript: canonical atom ranks,
  shortest paths, path and subgraph enumeration, and atom environments.
- Subgraph extraction with source atom/bond mappings, atom renumbering,
  atom/bond replacement and molecule insertion, with explicit in-place forms.
  Extraction can optionally preserve SGroups with validated reference remapping.
- `fragments_with_atom_mapping()` returns connected components together with
  their source atom indices.
- Optional `EmbedParams.pruning_timeout` limits symmetry matching and RMS
  pruning after conformer embedding. It defaults to zero (disabled, without
  clock reads); native and WASM execution return the timeout status and retain
  conformers already accepted before expiration.

### Fixed

- Recognize bracketed aromatic silicon in SMILES and align legacy CIP assignment
  for non-tetrahedral tags with RDKit, including source neighbor ordering during
  canonical ranking.
- Enforce block-level copy-on-write and failure atomicity for indexed graph
  edits, preserving sharing of unchanged blocks.
- Validate fragment caches when the rings capability is disabled, and correct
  WASM borrow cleanup after rejected calls.

Thanks to [@isty2e](https://github.com/isty2e) for source atom mappings and indexed
graph APIs in [#15](https://github.com/cosmol-studio/COSMolKit/pull/15) and
[#16](https://github.com/cosmol-studio/COSMolKit/pull/16)!

Full comparison: [v0.6.3...v0.6.4](https://github.com/cosmol-studio/COSMolKit/compare/v0.6.3...v0.6.4)

## [0.6.3] - 2026-11-21

### Added

- `core` supports cutting selected bonds with labeled attachment points, either
  on a new molecule or in place.
- The `fragmentation` feature adds BRICS and regular r-BRICS cut-site discovery
  and recursive decomposition, plus RECAP hierarchies with direct parent and
  child lookups. These APIs are available in Rust, Python and JavaScript.

### Changed

- Batch bond deletion indexes incident stereo references and compacts bond rows
  once, avoiding repeated whole-table scans and shifts while preserving ordered
  effects, partial-error behavior and copy-on-write semantics.
- Updated `musli` to 0.2.1 and `resvg`/`usvg` to 0.50.0, together with their font
  dependencies.
- Clarified that RMSD queries preserve molecule coordinates, including
  `best_rmsd_to()`, unlike RDKit's coordinate-modifying `GetBestRMS()`.

### Fixed

- Python source distributions include the README and license at the paths used
  by their package metadata. Bundled upstream code retains its license notices.

Thanks to [@isty2e](https://github.com/isty2e) for contributing molecular
fragmentation in [#14](https://github.com/cosmol-studio/COSMolKit/pull/14)!

Full comparison: [v0.6.2...v0.6.3](https://github.com/cosmol-studio/COSMolKit/compare/v0.6.2...v0.6.3)

## [0.6.2] - 2026-11-09

### Added

- Toolkit-free InChI reading through `cosmolkit_inchi::engine::read`, returning
  raw atom and Stereo0D records together with status, warnings and diagnostics.
  Added engine-only examples for stereochemical salts, isotopes and allenes.

### Changed

- The npm entry initializes WebAssembly automatically on import, using the same
  ES module package in browsers and Node.js; no explicit initialization call is
  needed when importing the package root.
- Replaced the WASM build wrapper with explicit `wasm-pack` commands and aligned
  package publication, examples and documentation builds with the shared entry.
- JavaScript API documentation now reads the npm entry's declarations, excluding
  the raw module's default initialization function from the public reference.
- Updated the archived documentation links for 0.6.0 and 0.6.1.
- Centralized `num-bigint` at workspace level, retaining version 0.4.8 for PyO3
  compatibility. Updated `glam` to 0.34.3 and `hashify` to 0.3.2.

### Fixed

- Tetrahedral stereo queries no longer reject perceived centers that retain a
  permutation but have no CW/CCW tetrahedral direction, including states produced
  by PDB residue chirality cleanup. With `include_unassigned=True`, these return
  `(center, None)`; with false, they are excluded. The molecule is not modified.

Full comparison: [v0.6.1...v0.6.2](https://github.com/cosmol-studio/COSMolKit/compare/v0.6.1...v0.6.2)

## [0.6.1] - 2026-11-02

### Changed

- Added concise Python representations for molecules, batches, fingerprints,
  configuration objects and other bound values, showing useful summaries rather
  than opaque object addresses and bounding large containers.
- Python and JavaScript SVG/PNG drawing calls now default to 300 × 300 pixels
  when dimensions are omitted. Python file-writing counterparts use the same
  defaults.
- Registered display and drawing-default contracts in the shared binding
  metadata. Python distributions retain ABI3 compatibility with Python 3.9+.

Full comparison: [v0.6.0...v0.6.1](https://github.com/cosmol-studio/COSMolKit/compare/v0.6.0...v0.6.1)

## [0.6.0] - 2026-11-01

COSMolKit 0.6.0 updates the chemistry reference to RDKit 2026.09.1,
rebuilds the Python and JavaScript bindings around the public Rust API,
and improves molecular inspection, batch processing and persistence.
The chemistry upgrade follows the
[upstream source diff](dev/source_provenance/rdkit_2026_03_6_to_2026_09_1.md),
not corpus-output fitting. The changes below are relative to 0.5.0.

### Added

- Context-owning molecular atom access through `mol.atom(...)` and atom
  collections, including degree and neighboring-atom queries. Retained atoms
  keep their molecular version through copy-on-write rather than becoming
  invalid when the original molecule is edited.
- Context-owning BIO hierarchy access from models to chains, residues and
  atoms, including atom positions without a separate structure-level lookup.
- Public `symmetrized_sssr()` ring-set queries and bulk `atomic_numbers()`
  extraction, with corresponding Python and JavaScript projections.
- Molecular PDB/mmCIF block readers and PDB output with explicit conformer
  selection, separate from complete `BioStructure` structural IO.
- Typed atom-property getters and value/in-place setters for strings,
  integers, doubles, booleans and supported vectors.
- Explicit conformer termination information, successful conformer IDs and
  direct failure-count access on embedding results.
- Distance, angle, torsion and position constraints on persistent UFF/MMFF
  force fields, with typed parameters and explicit coordinate installation.
- Shared tautomer progress snapshots for retaining callback results, and
  copy-on-write molecule values for search and reaction callbacks.
- Python `__version__`, typed fingerprint-batch NumPy matrices, and common
  collection indexing for scalar indices, slices, index sequences and
  boolean masks, including one-dimensional NumPy arrays.

### Changed

- Updated the RDKit reference from 2026.03.6 to 2026.09.1, including reviewed
  ring-family/RDL handling, CIP assignment and limits, sanitization,
  stereochemistry, canonicalization, SMILES/CX handling, tautomer selection,
  conformer bounds and 2D layout changes within the supported scope.
- Python bindings use PyO3 introspection for generated annotations; JavaScript
  bindings use wasm-bindgen and Tsify for generated TypeScript declarations.
  Both project the registered Rust API, including properties, defaults,
  configuration types and structured error causes.
- Removed the retired `wasm_old` bindings; `wasm/` is the JavaScript/WASM
  implementation used by builds, documentation and publication.
- Unified configuration handling: parameter instances and keyword/options
  forms are mutually exclusive. Python accepts declared enum members or
  their canonical string spelling; JavaScript validates primitive and
  wrapped-object inputs without permissive numeric coercion.
- Standardized value-style `with_*` coordinate operations and explicit
  trailing-underscore in-place operations. Python `copy()` retains native
  copy-on-write semantics.
- Batch fingerprint methods follow the corresponding molecule method names
  and return native fingerprint collections. Python batch execution accepts
  direct `errors`, `n_jobs` and `progress_bar` keywords; constructing an
  execution parameter object is optional.
- Batch queries reject existing failed records before computation, retaining
  indexed error details and guidance to filter valid records. Construction,
  transforms and exports retain their documented `errors="keep"` behavior.
- Tetrahedral stereo queries report actual centers, including unspecified
  centers by default, with an explicit `include_unassigned` switch and
  documented ligand ordering.
- Native archive 2.0 writes codec 3 / `ck-wire-v1`, retaining codec-2 and
  legacy readers. Ring-family and RDL state are preserved in the archive.
- Replaced the corpus runner with `parity-tests`: reusable references,
  selectable task groups, bounded-memory processing and parallel execution
  within sequential tasks.
- Refreshed Python and JavaScript tutorials and generated API references,
  including return types, overloads, defaults and language-specific indexes.

### Fixed and optimized

- Corrected reverse InChI property-cache initialization and preserved the
  standalone InChI crate boundary. Reduced conversion, allocation and
  canonicalization overhead without substituting chemistry algorithms.
- Removed avoidable allocations and repeated work in SMILES, ring,
  descriptor and fingerprint paths; reused batch worker pools and counted
  fingerprint intersections directly without intermediate fingerprints.
- Aligned Python Avalon and 2D coordinate defaults with the corresponding
  RDKit entrypoints.
- Restored Python molecule pickle entrypoints and consistent enum equality
  and serialization; retained typed nested error details and causes.
- Corrected configuration getters that previously exposed detached mutable
  copies, and preserved strict rejection of mixed configuration call forms.
- Kept NumPy coordinate conversion on its typed array path while using
  fixed-width coordinate rows in Rust.
- Preserved SDF stream position after rejected batch arguments. Successful
  transfer to a batch iterator remains consuming.
- Preserved configured fingerprint widths for empty computed batches:
  Python matrices retain shape `(0, n_bits)`, and JavaScript retains `nBits`.
- Corrected shared Python indexing for large slice steps and NumPy boolean
  masks, including agreement between runtime selection and type inference.

### Upgrade notes

- Use the current generated API for property access and parameter names;
  Python/JavaScript read-only properties are no longer called as methods.
- Batch fingerprint calls use names such as `fingerprint_morgan(...)` in
  Python and `fingerprintMorgan(...)` in JavaScript, without a `list` suffix.
  Convert the returned fingerprint collection explicitly to NumPy or a typed
  array when a dense matrix is required.
- Use `errors="raise"` or `errors="keep"` for Python batch error policy.
  Before querying a batch with failed records, call `with_valid_records()`
  or select its valid mask; queries do not return partial results on error.
- Replace collection-valued configuration fields through assignment instead
  of mutating a detached list. Configure a call with either a parameter
  instance or individual fields, not both, including explicit `None` fields.
- Conformer result IDs contain successful IDs only; inspect termination and
  diagnostics rather than interpreting `-1` as a conformer or counting it.
- Readers predating codec 3 cannot read newly written `ck-wire-v1` archives;
  0.6.0 retains readers for earlier supported archive formats.

Measured chemistry coverage and comparison rules are recorded in
[VALIDATION.md](VALIDATION.md).

Full comparison: [v0.5.0...v0.6.0](https://github.com/cosmol-studio/COSMolKit/compare/v0.5.0...v0.6.0)

## [0.5.0] - 2026-10-10

COSMolKit 0.5.0 unifies its Rust, Python and JavaScript surfaces around one
public molecular runtime, adds browser distributions and persistent force
fields, and updates the chemistry reference to RDKit 2026.03.6. Source changes
follow the pinned [**upstream implementation diffs, not corpus-output fitting**](dev/source_provenance/rdkit_2026_03_1_to_2026_03_6.md#source-change-inventory).

### Added

- JavaScript/TypeScript bindings backed by the Rust WebAssembly engine, with
  prebuilt feature-combination packages and a default full distribution.
- Public `Reaction` construction and multi-reactant execution through
  `Reaction::run`, Python `rxn.run(...)` and JavaScript `rxn.run(...)`.
- Typed atom-property access and value/in-place updates, with opt-in reaction
  propagation through `ReactionRunParams.copy_atom_properties`.
- Owned persistent `MolecularForceField` objects for UFF and MMFF: reusable
  positions, fixed atoms, energy, gradients and iterative minimization, with
  independently configurable force and energy tolerances and typed errors.
- Connected-fragment and largest-fragment operations, Murcko scaffold
  decomposition, and Avalon fingerprints through the public facade.
- Top-level construction conveniences such as `mol_from_smiles` and
  `mols_from_smiles_list`, delegating to the corresponding class constructors.
- NumPy conversion for individual fingerprints and batch fingerprint matrices.
- CK-native archive 2.0 with Müsli encoding, independent block schemas and
  automatic dispatch to retained legacy binary readers.
- Shared Python and JavaScript API documentation, generated from the actual
  bindings and declarations, with a documentation-version selector.

### Changed

- Split model values and domain algorithms into workspace crates, with
  `cosmolkit` owning the public molecule API and operation runtime.
- Public Cargo feature bundles include their public prerequisites:
  `reaction` includes `search`, which includes `core`. Internal `cap-*`
  switches are implementation details, not the user-facing selection model.
- `core` includes molecular text/file IO, native binary archives and batch
  processing. `conformer` includes alignment and UFF/MMFF force fields;
  WebAssembly excludes native binary archives and their dependencies.
- Unified registered Rust, Python and JavaScript API projections, with
  explicit value-style and trailing-underscore in-place molecule operations,
  writable configuration fields and consistent configuration call forms.
- Standardized fingerprint names around the `fingerprint_*` prefix and file
  output names around `write_*`; `to_*` methods return converted values.
- Strengthened generated binding contracts for configuration fields,
  constructors, Python typing, path inputs and representations.
- Standardized corpus and special-regression preparation and Cargo comparison
  in `parity-tests_fixed`; ordinary regressions remain in owning crates.
- Updated the reference dependency, source identity and standard parity runner
  to RDKit `2026.03.6` (Python distribution `2026.3.6`), revision
  `0e0d85f4ca34aeae15dfc0f7cf5503bdb0a8e985`. The source-change inventory is in
  [the upgrade record](dev/source_provenance/rdkit_2026_03_1_to_2026_03_6.md).
- Separated daily optimized `dev-test` builds from distribution `release`
  builds with fat LTO and one codegen unit.
- Made GitHub Release creation manual and independent of distribution
  publishing, requiring an existing tag without an existing Release.

### Fixed

- Source-backed corrections across sanitization, stereo, query matching,
  reaction execution, molecular file formats, depiction and numerical
  chemistry, with focused regressions at the implementation boundary.
- Preserved MOL/SDF stereochemistry without stored coordinates, rejected
  malformed SMILES consistently, and aligned empty-molecule QED behavior.
- Corrected dative-bond sanitization for reversed endpoint order without
  treating a source-defined bond transition as an operation-contract failure.
- Adapted conformer timing and interrupt handling for WebAssembly and aligned
  optional-domain binding gates with the Rust public feature selections.
- Preserved ordered batch errors and counts across Python and JavaScript
  projections without an ambiguous skipped-result state.

### Validation

- Completed 18,000 ChEMBL 37 source records and 20,505,775 parameterized
  comparisons against RDKit 2026.03.6, with zero mismatches. Reference timeouts
  (216 observations) and upstream crashes (27 observations) are recorded
  separately, not counted as matches.
- Discrete outputs and fingerprints compare exactly; descriptor floating-point
  values, persistent MMFF/UFF evaluators and ordinary UFF optimization compare
  bit-exactly. Ordinary MMFF optimization uses absolute `1e-6` tolerance;
  MolAlign/RMSD and direct 2D coordinates use absolute `1e-8` tolerance.
- Million-scale validation remains pending. See [VALIDATION.md](VALIDATION.md)
  for completed functional/profile coverage and comparison boundaries.

## [0.3.0] - 2026-08-28

This release adds the public modern RDKit CIPLabeler, ordinary molecular
alignment and RMSD, source-backed Pattern and Layered fingerprints, and the
Rust tautomer-enumeration surface; adds typed potential-stereo and lazy
stereoisomer enumeration; expands the molecular descriptor API with
connectivity, shape, Lipinski/ring/stereo, MQN, Labute, and VSA families; and
completes the ordinary-molecule SMARTS parser, query, writer, and substructure-
matching path through source-backed Rust implementations with explicit state
lifecycle and pinned parity validation.

### Added

- Added registered Rust and Python CIP-label assignment for complete molecules
  and selected atoms or bonds, including source-width recursion limits and
  typed `R/S/r/s`, `E/Z`, and `M/P/m/p` descriptor queries on atoms and bonds.
  Value-style and explicit trailing-underscore in-place forms share the same
  molecular-context implementation; neither delegates to the legacy CIP-rank
  helper.
- Added focused RDKit oracle fixtures, Rust and Python examples, generated
  expected-data support, a maintained exhaustive 5,000-row CI gate, and a
  reproducible ChEMBL 37 parity phase for the complete observable CIP state.
- Added source-backed Rust SMILES parser options so sanitization and hydrogen
  removal can be selected independently when constructing exact intermediate
  states.
- Added the canonical query-bearing `Molecule` SMARTS parser/compiler and
  source-backed atom, bond, molecule, fragment, and CXSMARTS writers in Rust
  and Python.
- Added ordinary-molecule substructure matching with recursive queries,
  query-query and generic matching, callbacks, source ordering, uniqueness and
  match limits, and typed matching parameters.
- Added the source-backed RDKit Layered fingerprint 0.7.0 to Rust and Python,
  including all six active layers, linear and branched rooted paths, masks,
  seeded atom counts, structured errors, complete result state, and ordered
  batch execution through the sole shared fingerprint core.
- Added source-backed ordinary-molecule Pattern fingerprints in Rust and
  Python with the 13 pinned built-in SMARTS patterns, ordinary and
  tautomer-aware hashing, query-bearing molecule behavior, configurable
  nonzero widths, and ordered parallel batch execution through one
  compile-once table and one shared core.
- Added deterministic Pattern oracle generation, focused/small/5,000-row exact
  regression gates, screening and architecture guards, composition tests, a
  reproducible ChEMBL 37 phase, and representative cross-engine benchmarks.
- Added source-backed Rust tautomer catalogs, enumeration options, ordered
  multi-molecule results, canonical selection and scoring, callbacks, current
  and V1 transform sets, structured errors, and focused, PCS, 5,000-row, and
  ChEMBL 37 validation workflows.
- Added source-backed ordinary RDKit MolAlign in Rust and Python with typed
  explicit/automatic atom maps, weighted and reflected transforms, read-only
  best and coordinate-frame RMSD, all-conformer pair output, and explicit
  value-style or trailing-underscore coordinate mutation. O3A remains a
  separately scoped future capability.
- Added project-native Rust and Python potential-stereo analysis with ordered,
  typed atom/bond centers, specified state, descriptors, permutations, and
  controlling atoms, returning an isolated analyzed molecule without mutating
  the source.
- Added a single lazy Rust and Python stereoisomer iterator over the pinned
  RDKit Python behavior, including exact option defaults, arbitrary-width
  counts, atom, double-bond, and enhanced-group flippers, exhaustive and finite
  unique-random configurations, Python-compatible integer and custom random
  sources, canonical uniqueness, optional embedding, and structured lazy
  errors.
- Added focused source fixtures, committed 152-row and 5,000-row exact parity
  profiles, a complete reproducible ChEMBL 37 phase, architecture guards,
  composition tests, public examples, and deterministic stage benchmarks for
  potential stereo and stereoisomer enumeration.
- Added source-backed Rust and Python descriptor APIs for connectivity Chi,
  Hall-Kier alpha, Kappa/Phi, direct Lipinski and ring/stereo counts, the
  fixed 42-component MQN vector, Labute ASA and atom/H contributions, and
  default or custom-bin SlogP/SMR VSA vectors and scalar projections.

### Changed

- Modeled RDKit computed-property membership explicitly for molecule, atom,
  and bond properties. Sanitization and hydrogen operations now reproduce
  `clearComputedProps()` by membership, preserving same-named user properties
  that were not registered as computed.
- Added a generated CIP-state policy to every molecule operation. Modern CIP
  assignment is the only assignment owner; other operations explicitly
  preserve or clear computed CIP state according to their source transition.
- Advanced molecule binary state encoding while retaining reads of earlier
  archive and legacy payloads, so CIP values and computed-property
  classification survive clone and serialization roundtrips.
- Consolidated every descriptor, fingerprint, force-field, coordinate, SDF,
  and public SMARTS consumer onto one typed query model, parser, writer, and
  matcher, removing the parallel `SmartsMolecule` representation and
  consumer-local conversion paths.
- Extended the operation-contract system with validated ordered multi-molecule
  output while retaining the existing value-style and in-place separation for
  single-molecule operations.
- Preserved RDKit's experimental classification for Layered fingerprints.
  COSMolKit returns the source-documented bond-path result for unrooted linear
  calls instead of reproducing the pinned implementation's input-dependent
  process crash.
- Consolidated depiction, distance geometry, MolAlign, and molecular
  coordinate transforms onto one private pure-Rust quaternion/Jacobi alignment
  and 4x4 transform implementation; pinned source behavior required no
  numerical FFI backend.
- Consolidated the new descriptor families onto one neutral source-order path
  enumerator, one authoritative periodic-table Rb0 table, one ring-state
  provider, shared SMARTS/stereo/Crippen cores, and typed topology-invalidated
  computed caches. Python descriptor calls now borrow the retained molecule so
  warm-cache state survives repeated and mixed calls without changing the
  public signatures.

### Fixed

- Corrected the shared SMILES stereo dispatcher so writer-side reassignment
  with stereo cleanup disabled stops before RDKit's `cleanIt`-only ring and
  terminal cleanup, preserving canonical disconnected-fragment, bridgehead,
  and directional double-bond stereochemistry.
- Corrected MMFF force-field construction for sparse or explicitly named
  conformer IDs by resolving the source conformer ID exactly once and reading
  coordinates from that selected storage row.
- Completed the modern CIP digraph, configuration, auxiliary-label, and
  sequence-rule call paths, including source-prefix sorter ownership in Rule4b
  and Rule5New, exact selected-call dispatch, shared recursion budgeting,
  atropisomer carrier ordering, and source-observable partial state on errors.
- Removed duplicate atropisomer carrier extraction from the CIP path and made
  it reuse the source-backed shared topology helper.

### Validation

- The complete modern CIPLabeler audit processed all 2,897,819 ChEMBL 37
  source records over 128 shards. Fifteen records were rejected by both
  parsers and 43,442 accepted records exceeded the configured 80-atom phase
  boundary. Every one of the remaining 2,854,362 records matched pinned RDKit
  after full, selected-atom, selected-bond, and empty-selection assignment,
  totaling 11,417,448 exact complete-state comparisons with zero mismatch or
  retained finding.
- Comparisons include success and exact error state, `_CIPComputed`, atom and
  bond `_CIPCode` and `_CIPNeighborOrder`, atom `_CIPRank`, computed-property
  membership, chiral tags, bond stereo, and stereo atoms. Focused fixtures also
  cover all ten emitted descriptor spellings, repeated calls, recursion
  limits, malformed state, and the declared dispatcher boundary.
- Source-equivalent process-global cancellation and non-tetrahedral
  configuration construction outside pinned `findConfigs` remain separately
  identified capabilities; no mismatch inside the supported dispatcher is
  classified as unsupported.
- The pinned RDKit 2026.03.1 SMARTS corpus covers 162 source rows: 91 accepted
  parser inputs, nine expected rejects, and 62 ordered matcher inputs. Exact
  parse acceptance, SMARTS output, graph size, and atom mappings match the
  reference; strict Rust, Python, consumer-composition, and architecture tests
  cover parameters, callbacks, recursive queries, fragments, and CXSMARTS.
- Reaction SMARTS and database/container SMARTS are separate source closures
  and remain outside the ordinary-molecule boundary. The Bison diagnostic
  stream requested by `debug_parse` is explicitly unsupported rather than
  silently ignored.
- The complete Layered audit processed all 2,897,819 ChEMBL 37 source records
  over 128 shards. All 2,897,804 mutually parseable records matched pinned
  RDKit across 18 profiles and 52,160,472 exact complete-result comparisons,
  with zero mismatch, invalid profile, failed task, or retained finding.
- The committed focused, 152-row, and 5,000-row Layered gates cover 5,168 input
  rows, 92,808 branch executions, and 278,424 exact output-field comparisons.
  They cover every active layer, path/root mode, mask, seeded-count state,
  query branch, structured error, scalar/batch form, and composition path.
- The complete Pattern audit processed all 2,897,819 ChEMBL 37 records over
  128/128 deterministic shards. All 2,897,804 mutually parseable records
  matched RDKit `2026.03.1` revision
  `351f8f378f8ad6bbd517980c38896e66bf907af8` across ten complete profiles,
  totaling 28,978,040 exact vectors with zero mismatch; 15 records were
  rejected by both parsers.
- Pattern validation covers default and tautomeric output, query-bearing
  graphs, boundary and collision-heavy widths, source-inert count/mask
  arguments, exact errors, screening containment, immutability, ordering,
  concurrency, and interleaving with every implemented fingerprint family.
  RDKit's separate `MolBundle` intersection overload remains outside the
  ordinary molecule and ordered batch model. The behavioral parity claim does
  not include performance parity: representative warm benchmarks retain a
  measured `1.508-3.104x` constant-factor runtime gap.
- The complete ChEMBL 37 tautomer validation processed all 2,897,819 inputs
  across 128 shards and covered 211,539,707 exact output and molecular-state
  observations with zero mismatch. The matrix covers parse behavior plus
  default, V1, one-tautomer, one-transform, retained atom stereo, retained bond
  stereo, retained isotopic hydrogen, and disabled stereo-reassignment
  profiles.
- Every row identified during source alignment was exhaustively replayed after
  correction, and a deterministic 524,288-record regression drawn across all
  128 ChEMBL shards re-executed the complete branch matrix. Focused fixtures
  permanently lock the distinct legacy/modern stereo-center predicates, ring
  stereo cleanup, canonical traversal, and fragment computed-state lifecycle.
- The complete ordinary MolAlign audit processed 2,854,362 eligible ChEMBL 37
  records across 128/128 shards and performed 11,417,207 comparisons of RMSD,
  complete transforms, selected maps, conformer-pair order, changed
  coordinates, and source/reference immutability with zero mismatch or
  retained finding. Fifteen rows were rejected by both parsers and 43,442
  accepted rows exceeded the configured 80-atom boundary.
- The complete potential-stereo and stereoisomer-enumeration audit processed
  all 2,897,819 ChEMBL 37 records over 128/128 deterministic shards. It fully
  compared 2,897,804 rows accepted by both parsers across four potential-stereo
  and four bounded enumeration profiles. The remaining 15 rows were rejected
  by both parsers at parse entry. It completed 89,831,939 exact parse, state,
  output, and source-preservation observations with zero blocking,
  informational, or other mismatch.
- The committed 152-row and 5,000-row profiles contribute 89,047 and 4,680,490
  exact leaf comparisons. Focused tests additionally lock option defaults,
  source-record order, cleanup state, enhanced stereo groups, arbitrary-width
  counts, exact exhaustive and random sequences, uniqueness, lazy errors,
  embedding outcomes, repeated calls, parallel isolation, and mixed hydrogen,
  conformer, descriptor, and serialization calls.
- Exact-output benchmark preflights passed for candidate discovery, count and
  setup, one-configuration finalization, lazy-prefix, exhaustive, bounded
  random, embedding, and parallel profiles. No enumerator-specific complexity
  regression was found; the measured optional-embedding path retains the
  existing distance-geometry composition cost. The parity boundary is RDKit's
  Python enumerator and does not claim the separate newer C++ enumerator or
  atropisomer enumeration.
- Descriptor validation covers focused branch fixtures, 152 project-small
  rows, the complete maintained 5,000-row matrix, and all 2,897,819 ChEMBL 37
  source records. All 2,897,804 mutually parseable ChEMBL records match pinned
  RDKit across 903,237,331 exact scalar, vector, contribution, custom-bin, and
  cache-sequence observations; finite floating-point values compare by exact
  IEEE-754 bits, with zero mismatch.

Full comparison: [v0.2.13...v0.3.0](https://github.com/cosmol-studio/COSMolKit/compare/v0.2.13...v0.3.0)

## [0.2.13] - 2026-08-24

This release completes source-backed AtomPair and Topological Torsion
fingerprints, expands complete structural input into `BioStructure`, and adds
Gemmi-aligned mmCIF serialization through consistent Rust and Python APIs.

### Added

- Added source-backed AtomPair sparse-count, folded-count, sparse-bit, and
  explicit-bit fingerprints in Rust and Python, including 2D and 3D distances,
  chirality, count simulation, selectors, custom atom invariants, complete
  provenance, metadata/JSON restoration, and ordered batch execution through
  one generator core.
- Added source-backed Topological Torsion sparse-count, folded-count,
  sparse-bit, and explicit-bit fingerprints in Rust and Python, including
  modern and legacy APIs, live options and JSON restoration, chirality,
  selectors, custom atom invariants, complete provenance, and ordered batch
  execution through the shared fingerprint generator core.
- Added Gemmi-aligned mmCIF serialization and file writing to the complete
  `BioStructure` model in Rust and Python. The single writer path covers all 34
  source `MmcifOutputGroups`, canonical CIF document construction and quoting,
  structural hierarchy, entities, crystallographic metadata, assemblies,
  secondary structure, connections, cis-peptides, modified residues, TLS, NCS,
  and the other categories represented by the typed model.
- Added public `MmcifOutputGroups` and `MmcifWriteOptions` controls in Rust and
  Python, together with Rust's structured `BioWriteError`; Python maps writer
  state and IO failures to `ValueError` and `OSError`, respectively. Structural
  format conversion now composes explicitly through `BioStructure`, including
  PDB-to-mmCIF workflows, without adding parallel writers to the lossy
  `Protein` projection or the chemical-graph `Molecule` model.

### Changed

- Updated all Rust crates and the Python package to version 0.2.13.
- Reproduced RDKit's logically read-only 2D and resolved-conformer 3D distance
  matrix caching in shared molecule computed state, with topology/coordinate
  invalidation and clone-local synchronization. AtomPair and distance-geometry
  consumers reuse this single matrix implementation.
- Reproduced the source-defined AddHs explicit-valence cache transition through
  the operation contract so molecules returned by `with_hydrogens()` can be
  consumed directly by modern and legacy Topological Torsion APIs.
- Completed the remaining Gemmi-backed PDB, mmCIF, and mmJSON reader paths for
  state representable by `BioStructure`, including hybrid-36 identifiers,
  modified-residue identity, all source connection kinds, entity and sequence
  metadata, crystallographic transforms, assemblies, secondary structure,
  anisotropic displacement values, and indexed chain/residue construction.
- Clarified the structural ownership boundary throughout the public
  documentation and examples: `BioStructure` owns complete modeled structural
  IO, `Protein` is an explicit amino-acid projection, and `Molecule` retains the
  separate RDKit-compatible chemical-graph and PDB-block boundary.
- Renamed the canonical structural-read support constants to
  `BIO_PDB_READ_FEATURE` and `BIO_MMCIF_READ_FEATURE`; the former subset-named
  constants remain deprecated compatibility aliases and are not separate
  registry entries.

### Fixed

- Corrected `Molecule.from_rdkit()` so its default preserves the imported RDKit
  graph while copying hybridization and computing the explicit-valence cache.
  `sanitize=True` remains the explicit full-sanitize path and `sanitize=False`
  remains the raw unprepared path.
- Corrected BioStructure source fidelity across optional sequence identifiers,
  residue-qualified structural addresses, connection and cis-peptide numeric
  precision, TLS residue ranges, space-group transforms, PDB fixed-field
  parsing, and full model/chain/residue/atom metadata propagation.

### Validation

- The complete AtomPair audit processed all 2,897,819 ChEMBL 37 source records
  over 128 shards. All 2,897,804 mutually parseable records matched pinned
  RDKit across ten profiles, four result forms, and one complete provenance
  output, totaling 118,809,964 exact comparisons with zero mismatch or failed
  task.
- After the source-defined distance-cache port, all 24 deterministic scalar
  AtomPair benchmarks and all eight 3,072-molecule batch benchmarks were faster
  than the pinned RDKit build. The former 80-atom 2D long tail fell from
  3.224–4.768 times RDKit to 0.458–0.493 times without changing output.
- The maintained 5,000-molecule gate runs ten AtomPair profiles as a committed
  exhaustive regression. Neither the full-corpus audit nor the maintained gate
  uses sampling, tolerance, similarity thresholds, or fallback fingerprints.
- The complete Topological Torsion audit processed all 2,897,819 ChEMBL 37
  source records over 128 shards. All 2,897,804 mutually parseable records
  matched pinned RDKit across nine profiles, four vector forms, and complete
  requested provenance, totaling 127,503,376 exact comparisons with zero
  mismatch, invalid profile task, or retained finding.
- The maintained 5,000-molecule Topological Torsion gate runs all nine profiles
  as an exhaustive CI regression; focused source, public-API, atom-invariant,
  batch, and Python tests cover live states, edge graphs, errors, deterministic
  parallel execution, and source immutability.
- Pinned Gemmi exact-output tests compare canonical mmCIF bytes and reparsed
  semantic state for complete PDB and mmCIF fixtures. Focused Rust and Python
  integration tests additionally cover non-mutating conversion, hierarchy and
  metadata preservation, multi-model coordinates, output-group suppression,
  file output, structured IO errors, and the public runtime/stub surface.
- The completed Bio reader/writer line passes the release strict workspace test
  gate, Python static and runtime API checks, and the Sphinx documentation
  build. The declared boundary is the state represented by `BioStructure`;
  arbitrary private CIF categories and source-document layout are not claimed
  as byte-preserving round trips.

Full comparison: [v0.2.12...v0.2.13](https://github.com/cosmol-studio/COSMolKit/compare/v0.2.12...v0.2.13)

## [0.2.12] - 2026-08-19

This release adds source-backed RDKit topological and Avalon fingerprints,
moves Python InChI conversion onto `Molecule`, strengthens operation contracts,
and incorporates the source-level fixes found by the complete ChEMBL 37 parity
profile.

### Added

- Added source-backed RDKit topological fingerprints to Rust and Python,
  including path-length limits, branched-path enumeration, hydrogen and bond
  controls, custom atom invariants, source-compatible random-bit expansion,
  density folding, and from-atoms selection.
- Added `topological_fingerprint_with_output()` and the typed
  `TopologicalFingerprintResult`, exposing the source `atomBits` and `bitInfo`
  provenance branches without changing the ordinary fingerprint return type.
- Added source-backed Avalon/REACCS explicit-bit fingerprints with configurable
  vector length, query preprocessing, typed feature flags, aromaticity passes,
  and source-compatible byte rounding.
- Added the repeatable ChEMBL 37 parity and composition profile: 2,897,819
  source records across 22 sharded phases, exhaustive option matrices,
  operation-order permutations, scalar/batch comparisons, and shared-object
  concurrent reads.

### Changed

- Replaced the RDKit-shaped Python InChI namespace with the object-oriented
  `Molecule.to_inchi()`, `Molecule.to_inchi_key()`, and
  `Molecule.from_inchi()` methods plus the top-level `inchi_to_key()` function.
  The former `Chem.Mol*` entry points and `InchiToInchiKey()` were removed.
- Removed self-reported operation `NoOp` outcomes and `allows_noop` metadata.
  Operation obligations now follow actual block lifecycle, mappings, writes,
  and derived-state traces.
- Narrowed operation read views to their declared capabilities and added scoped
  mutation helpers that always return checked-out blocks on success or error.
  In-place operations retain their efficient basic failure guarantee: they do
  not roll back partial source-defined changes, but internal molecule storage
  remains complete after a returned error.
- Made source-compatible computed descriptor caching independent from
  user-visible molecule state and preserved the correct cache lifecycle across
  clones, operation invalidation, and repeated Crippen calls.
- Updated all Rust crates and the Python package to version 0.2.12. GitHub
  Release notes are now assembled from the matching version section in this
  changelog.

### Fixed

- Corrected Morgan `num_bits_per_feature` propagation and its interaction with
  every requested `AdditionalOutput` branch.
- Aligned reverse InChI conversion with the source's final stereochemistry
  cleanup, double-bond reconstruction, tautomer endpoint allocation, and
  sanitize/remove-H property-cache behavior.
- Corrected explicit-hydrogen state, distance-geometry bounds, canonical and
  parameterized SMILES writing, SVG output, and MolBlock/SDF atom, bond,
  coordinate, and stereo-direction behavior found by the large-corpus profile.
- Aligned conformer outcomes, UFF/MMFF preparation, aromatic-ring atom typing,
  parameter-unavailable classification, optimizer rejection, energy, and final
  coordinate paths with pinned RDKit.
- Hardened operation-contract enforcement for uncommitted writable blocks,
  undeclared reads, cache effects, topology mappings, and in-place error paths.

### Validation

- The complete ChEMBL 37 audit uses pinned RDKit 2026.03.1 and evaluates
  2,897,804 mutually parseable records across 22 sharded chemistry,
  composition, batch, and concurrency phases.
- Ten InChI option profiles produce 28,543,620 matching InChI strings and
  28,543,620 matching InChIKeys. Each complete 768-profile SMILES writer matrix
  performs 2,192,150,016 comparisons; three complete matrices were executed.
- Descriptor coverage performs 84,036,316 comparisons over 29 branches;
  distance-geometry coverage compares 2,757,910,995 matrix entries.
- Scalar-versus-batch validation covers 1,027,660 records at both one and eight
  jobs, totaling 12,331,920 output comparisons. Repeated concurrent-read runs
  each compare 1,032,384 values and 1,032,384 graph states.
- Every retained ChEMBL finding was replayed after its source-aligned fix across
  the complete affected branch set, with no unexplained mismatch. This includes
  descriptor, Morgan, explicit-H, bounds, InChI, SMILES, SVG, MolBlock/SDF,
  conformer, and force-field regressions; it is not represented as a post-fix
  rerun of the entire ChEMBL corpus.
- The complete ChEMBL 37 fingerprint audit processed all 2,897,819 source
  records across 128 shards: 2,897,804 were mutually parseable and 15 were
  rejected by both libraries. RDKit topological fingerprints matched exactly
  across 14 vector profiles (40,569,256 comparisons) and two complete
  `atomBits`/`bitInfo` provenance profiles (5,795,608 comparisons); Avalon
  matched exactly across 23 explicit-bit profiles (66,649,492 comparisons).
  All 113,014,356 comparisons completed with zero mismatch or failed task.
- The maintained 5,000-molecule gates continue to run the same 14 topological
  profiles (70,000 comparisons) and 23 Avalon profiles (115,000 comparisons)
  as committed exhaustive regressions. Neither the full-corpus audit nor the
  maintained gates use sampling, tolerance, similarity thresholds, or fallback
  fingerprints.
- The 3,480 archived ChEMBL InChIs and 3,480 archived InChIKeys that differ from
  current output are reference-corpus version differences: COSMolKit matches
  the current pinned RDKit output on those records.

### Upgrade notes

- Python callers must replace `Chem.MolToInchi(mol)` with `mol.to_inchi()`,
  `Chem.MolToInchiKey(mol)` with `mol.to_inchi_key()`,
  `Chem.MolFromInchi(text)` with `Molecule.from_inchi(text)`, and
  `InchiToInchiKey(text)` with `inchi_to_key(text)`.
- The former placeholder fingerprint signatures have been replaced by their
  source APIs. `topological_fingerprint()` now uses `min_path`, `max_path`,
  `fp_size`, `num_bits_per_feature`, `use_hs`, `target_density`, `min_size`,
  `branched_paths`, `use_bond_order`, `atom_invariants`, and `from_atoms`;
  `avalon_fingerprint()` uses `n_bits`, `is_query`, and `bit_flags`.
- Code that requires rollback on an in-place failure should use the value-style
  operation instead. In-place methods may retain valid partial changes after an
  error, while guaranteeing complete internal storage.

Full comparison: [v0.2.11...v0.2.12](https://github.com/cosmol-studio/COSMolKit/compare/v0.2.11...v0.2.12)

## [0.2.11] - 2026-08-11

This release substantially strengthens source-level and behavioral parity with
the pinned RDKit and official InChI implementations. It also establishes
explicit support boundaries for fingerprint APIs that are not yet complete.

### Added

- Added source-backed InChI canonicalization, stereochemistry, normalization,
  reverse conversion, and supporting source types, with line-level provenance
  markers and parity coverage.
- Added direct `cosmolkit-inchi` examples for InChIKey generation, conversion
  from InChI to the supported neutral-graph representation, and conversion from
  that representation back to InChI.
- Added broader MMFF and UFF parity fixtures, parameter coverage, coordinate and
  minimization comparisons, golden-data generators, and regression reports.
- Added a source-port plan for RDKit topological and Avalon fingerprints.

### Changed

- Aligned MMFF and UFF atom typing, parameter lookup, force-field construction,
  torsion handling, minimization behavior, and topology-operation contracts
  more closely with RDKit.
- Improved source-aligned InChI hot paths while preserving the official
  algorithm and output behavior.
- Updated Rust crates and the Python package to version 0.2.11.
- Hardened the 5000-row InChI coverage job for the larger stack requirement of
  the intentionally unoptimized coverage build.

### Fixed

- Registered the existing borrowed optional-block read operation as an allowed
  sanitize capability, restoring the strict operation-capability test without
  weakening access validation.
- Corrected smaller stereochemistry, SMARTS documentation, oracle-script, and
  source-marker issues found during the release audit.

### Upgrade notes and known limitations

- `Molecule.topological_fingerprint()` and
  `Molecule.avalon_fingerprint()` remain unsupported. They fail explicitly
  instead of returning approximate or substituted fingerprints; their
  source-exact ports are planned for a later release.
- The standalone neutral-graph InChI examples intentionally expose only their
  documented supported boundary. Unsupported graph chemistry returns a
  structured error rather than a heuristic conversion.
- Existing Morgan and MACCS fingerprint users do not need to migrate for this
  release.

Full comparison: [v0.2.10...v0.2.11](https://github.com/cosmol-studio/COSMolKit/compare/v0.2.10...v0.2.11)
