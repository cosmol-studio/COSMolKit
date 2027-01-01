# ![COSMolKit — Rust-native cheminformatics for Rust, Python and JavaScript](https://obj.cosmol.net/cosmol/readme/cosmolkit.png)

`cosmolkit` is the public Rust API and runtime owner for COSMolKit, a Rust-native cheminformatics and structural biology toolkit. It is the sole supported Rust entrypoint for `Molecule`, operation contracts, and domain APIs. Dedicated workspace crates own detached model values and source-backed algorithms behind this facade.

The current chemistry reference is RDKit **2026.09.3** (Python distribution
`2026.9.3`), revision `2b54009e0b381fa12447402412dd0701d16f8138`.

## Feature dependency tree

Public feature relationships.
Each edge means that enabling the parent also exposes the child's public APIs.
Default: `full`, `ctrl-c` and `browser-clock`.

```text
full
├── core
├── search
│   └── core
├── reaction
│   └── search
│       └── core
├── depict
│   └── layout
│       └── core
├── fragmentation
│   └── core
├── resonance
│   └── core
├── standardization
│   └── core
├── fingerprints
│   └── core
├── descriptors
│   └── core
├── conformer
│   └── core
├── stereoisomers
│   └── core
├── tautomer
│   └── search
│       └── core
├── inchi
│   └── core
└── bio
```

Top-level nodes are public feature bundles. `core` includes ordinary molecular
IO, serialization and batch processing; `serialization` and `batch` are included
capabilities, not separate user selections. There is no public `io` feature.
Batch operations for optional domains still require those domains to be enabled.

`conformer` includes 3D conformer generation, coordinate alignment, and UFF/MMFF
parameterization, energy, gradients, optimization and persistent force-field
objects. There is no separate public `forcefields` selection;
the internal conformer, force-field and alignment crates retain their
existing ownership boundaries.

Binary encoding is permitted on WASM. The existing persistent archive/pickle
entrypoints remain native-only.
Other `core` capabilities, including batch processing, remain available in WASM.

Internal reuse of search or depiction helpers
does not expose those domains. IO functionality requiring query/search support
needs `search`; generating missing 2D coordinates needs `layout` or `depict`. Dedicated APIs
are feature-gated; shared entrypoints return an explicit capability error when
the selected input or option requires a disabled domain.

For a concise Rust-native cheminformatics overview, see <https://tools.cosmol.org/rust-cheminformatics>.

## Cargo features

Default features enable `full`, `ctrl-c` and `browser-clock`. Most users can keep the default or select
plain-name bundles such as `core`, `bio`, or `fingerprints`:

<!-- rust-install-version:start -->
```toml
cosmolkit = { version = "0.7.0", default-features = false, features = ["core", "bio"] }
```
<!-- rust-install-version:end -->

| Bundle | Area |
|---|---|
| `core` | Molecular text/file IO, native binary archives, batch processing, SMILES, valence, hydrogens, aromaticity, kekulization, sanitization, rings, basic stereo, matrices and transforms |
| `bio` | Structural biology readers, values, selection and operations |
| `descriptors` | Molecular descriptors |
| `tautomer` | Tautomer capability |
| `conformer` | 3D conformers, ConfSeq, alignment, UFF/MMFF energy, gradients and optimization |
| `fingerprints` | Fingerprints and molecular hashing |
| `search` | SMARTS and substructure search |
| `fragmentation` | BRICS, regular r-BRICS and RECAP decomposition |
| `resonance` | Indexed resonance structures with fixed atom connectivity |
| `standardization` | Representative fragment selection and removal of whole components by SMARTS |
| `reaction` | SMIRKS, reaction templates and execution, including search and SMILES |
| `layout` | 2D coordinates for molecules and queries using RDKit or CoordGen |
| `depict` | All layout capabilities plus SVG and PNG rendering |
| `inchi` | InChI and InChIKey conversion |
| `stereoisomers` | Stereoisomer enumeration |
| `full` | All features above |

`core` includes molecular text/file parsing and writing; there is no separate
`io` bundle. It does **not** include descriptors, search, layout, rendering, tautomers or
stereoisomer enumeration. Select `descriptors`, `search`, `layout`, `depict`, `tautomer`, or
`stereoisomers` explicitly when needed. Basic stereo assignment remains in
`core`; enumeration is a separate capability. Bundle names select the
documented public APIs; internal helper reuse does not expose another domain.

For a custom renderer, use `default-features = false, features = ["layout"]`.
This includes `with_2d_coordinates()`, CoordGen templates and the existing
`core` stereo operation `with_wedged_bonds()`. The SVG, PNG and font dependencies
are only needed when rendering is enabled. Cargo combines features across
dependencies, so another dependency enabling `depict` can still pull them in.

With defaults disabled, `features = ["bio", "core"]` does not pull in
`cosmolkit-descriptors` or `cosmolkit-tautomer` through these selections.
BIO alone activates only the structural-biology branch of IO.
With `bio` and `core`, `Molecule::from_pdb` and `Molecule::from_mmcif`
parse in-memory structural text through the shared BIO-to-molecule conversion;
their `_with_params` variants use `BioMoleculeParams` for sanitization, hydrogen
removal, proximity bonding and reader flavor.
`Molecule::to_pdb` requires only `core` and returns text without modifying the
molecule. Zero or one stored coordinate set is automatic; with several sets,
use `PdbWriteParams.coordinate_selection` with `MolCoordinateSelection::TwoD`
or `ThreeD` and its stored ID, or set `all_conformers: true`. All-set output
writes 2D then 3D storage order as models, without generating coordinates;
PDB cannot preserve CK coordinate dimensions or arbitrary conformer IDs.
Query IO requires `search`; automatic 2D coordinate generation requires `layout` or `depict`.
Ordinary molecular IO does not expose either domain. Another dependency's additive features
can still enable these packages; inspect the resolved build graph, not just
package entries in `Cargo.lock`.

For example, to enable reaction processing and its prerequisites:

```sh
cargo add cosmolkit --no-default-features --features reaction
```

With defaults disabled, neither `full` nor `core` is implicit. Features can be
combined; adding features without disabling
defaults keeps `full` enabled. Cargo features are additive across dependencies.

Each feature enables its APIs and their prerequisites. Sharing an implementation
crate does not expose unrelated functionality or promise per-function compilation.
Chemical feature selection does not change an enabled operation's behavior or status.
`op-contracts-strict` separately enables runtime and operation-contract checks.

### InChI timing on WebAssembly

For a freestanding `wasm32-unknown-unknown` module that converts SMILES to
InChI without JavaScript, use `default-features = false` and
`features = ["cap-smiles", "cap-inchi"]`. The host must enforce time limits
because the InChI clock is unavailable. Other features can independently
require JavaScript. Build browser and freestanding modules separately to
avoid Cargo unifying their features.

Rust browser clients that disable defaults should explicitly enable
`browser-clock` to retain elapsed-time limits, even with `full` or `inchi`.
This option only forwards to InChI when that dependency is selected.
The npm packages with InChI already enable it. Native builds always use
process CPU time.

### Native SIGINT handling

If your application manages SIGINT, use `default-features = false, features = ["full"]`
to keep all chemistry without enabling `ctrl-c`. Check that other dependencies
do not enable it through Cargo feature unification.

With `ctrl-c` enabled, call `cosmolkit::disable_ctrl_c()` before starting workers
to leave SIGINT handling to the host. Call `cosmolkit::enable_ctrl_c()` while
workers are idle to restore the default policy for future calls. These functions
only set library-wide policy. They do not install handlers or cancel running work.
This applies to VF2 searches (including nested searches), CIP and conformer
generation. The default policy still uses a shared previous-handler slot, so
overlapping handlers can interfere with restoration.

For exact bundle membership and registry rules, see
[Cargo feature selection](https://github.com/cosmol-studio/COSMolKit/blob/main/dev/public_api_design.md#cargo-feature-selection).

## Documentation

- [Rust API documentation](https://docs.rs/cosmolkit/latest/cosmolkit/) — types, methods, and module reference.
- [Python documentation](https://kit.cosmol.org/) — installation, API reference, and Python workflow examples.
- [Python package on PyPI](https://pypi.org/project/cosmolkit/) — package releases and installation downloads.
- [COSMolKit Web Tools](https://tools.cosmol.org/tools) — browser-based SMILES-to-SVG depiction, molecular format conversion, 3D conformer generation, InChI/InChIKey conversion, molecular property calculation, and SMILES canonicalization.
- [Validation scope and evidence](https://github.com/cosmol-studio/COSMolKit/blob/main/VALIDATION.md) — reference versions, test corpora, and documented parity boundaries.

## Rust Crates

The COSMolKit packages below are published on crates.io. Start with
`cosmolkit` for the public molecule API; the other crates separate shared values,
algorithms, and code generation. The descriptions identify each package's area;
publication does not imply that every capability in that area is implemented.
Consult the package API and support status for the selected version.

| Crate | Area |
|---|---|
| [cosmolkit](https://crates.io/crates/cosmolkit) | Public Molecule API, operation contracts, and runtime |
| [cosmolkit-types](https://crates.io/crates/cosmolkit-types) | Element, bond, and stereochemistry vocabulary |
| [cosmolkit-model](https://crates.io/crates/cosmolkit-model) | Detached atoms, bonds, topology, coordinates, properties, and query values |
| [cosmolkit-core](https://crates.io/crates/cosmolkit-core) | Foundational chemistry, ring perception, valence, and shared graph algorithms |
| [cosmolkit-macros](https://crates.io/crates/cosmolkit-macros) | Operation and binding-contract code generation |
| [cosmolkit-ringdecomposer](https://crates.io/crates/cosmolkit-ringdecomposer) | Graph cycle decomposition and Unique Ring Families |
| [cosmolkit-cx](https://crates.io/crates/cosmolkit-cx) | CX extension syntax and records |
| [cosmolkit-smiles](https://crates.io/crates/cosmolkit-smiles) | SMILES parsing, writing, canonical ranking, and CXSMILES |
| [cosmolkit-search](https://crates.io/crates/cosmolkit-search) | SMARTS queries and substructure matching |
| [cosmolkit-io](https://crates.io/crates/cosmolkit-io) | Molecular file formats and detached structure IO |
| [cosmolkit-inchi](https://crates.io/crates/cosmolkit-inchi) | InChI and InChIKey generation and conversion |
| [cosmolkit-descriptors](https://crates.io/crates/cosmolkit-descriptors) | Molecular properties and descriptors |
| [cosmolkit-fingerprints](https://crates.io/crates/cosmolkit-fingerprints) | Molecular fingerprints and similarity primitives |
| [cosmolkit-stereo](https://crates.io/crates/cosmolkit-stereo) | Stereochemistry and stereoisomer operations |
| `cosmolkit-standardize` | Fragment selection and removal policies |
| [cosmolkit-tautomer](https://crates.io/crates/cosmolkit-tautomer) | Tautomer transformations and enumeration |
| [cosmolkit-conformer](https://crates.io/crates/cosmolkit-conformer) | 3D conformer generation and selection |
| [cosmolkit-forcefields](https://crates.io/crates/cosmolkit-forcefields) | Molecular force fields, energy, and optimization |
| [cosmolkit-alignment](https://crates.io/crates/cosmolkit-alignment) | Coordinate alignment and RMSD |
| [cosmolkit-depict](https://crates.io/crates/cosmolkit-depict) | 2D molecular layout and depiction |
| [cosmolkit-batch](https://crates.io/crates/cosmolkit-batch) | Detached batch processing and ordered results |
| [cosmolkit-bio](https://crates.io/crates/cosmolkit-bio) | Structural-biology values and hierarchy operations |

## Validation

[VALIDATION.md](https://github.com/cosmol-studio/COSMolKit/blob/main/VALIDATION.md)
records tested versions, functional coverage, comparison rules and completed
results. The [parity runner](../../parity-tests/README.md) documents preparation
and comparison commands.

## Installation

```toml
cargo add cosmolkit
```

## Quick Start

```rust
use cosmolkit::{Molecule, SmilesWriteParams};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mol = Molecule::from_smiles("CCO")?;
    let mol = mol.with_2d_coordinates()?;

    let smiles = mol.to_smiles_with_params(&SmilesWriteParams::default())?;
    let svg = mol.to_svg(300, 300)?;

    println!("{smiles:?}");
    println!("{}", svg.len());
    Ok(())
}
```

## Molecule Operations

Normal `Molecule` operations return new values and leave the receiver
unchanged:

```rust
let mol = Molecule::from_smiles("CCO")?;
let with_h = mol.with_hydrogens()?;
assert_ne!(mol.num_atoms(), with_h.num_atoms());
```

In-place operations are explicit and always end with `_`:

```rust
let mut mol = Molecule::from_smiles("CCO")?;
mol.add_hydrogens_()?;
mol.sanitize_()?;
```

The trailing underscore is reserved for in-place mutation on public `Molecule`
methods; it has no other meaning. In-place operations prioritize avoiding the
operation-system working-copy clone when molecule blocks are uniquely owned. If
an in-place operation returns an error, the receiver is not guaranteed to equal
its pre-call value and may retain partial changes, while its internal storage
remains complete. Use the non-mutating operation when failure-preserving value
semantics are required.

Stable molecule operations include assigning atom chiral tags from a selected
3D conformer through `with_chiral_tags_from_structure()` and its explicit
in-place counterpart `assign_chiral_tags_from_structure_()`.

With `standardization`, use `with_largest_fragment_chosen` to select one
representative component. Use `without_matched_fragments` to remove catalog
matches and retain all unmatched components. Both return a new molecule.
Only the value-returning chooser sanitizes its result; `choose_largest_fragment_`
and `remove_matched_fragments_` edit the receiver without final sanitization.
Under RDKit's default matching behavior a ring predicate can fail on an
unsanitized component. Enable `prepare_ring_info` when constructing a remover
from custom rules to supply ring information for matching without sanitization.

`with_disconnected_metals()` and `disconnect_metals_()` cut the default
metal–ligand bonds and adjust charges. For whole-molecule normalization,
`with_normalized_functional_groups()` and `normalize_functional_groups_()`
follow RDKit's `NormalizeInPlace` and retain atom order. Use
`with_functional_groups_normalized_by_fragment()` for RDKit's standalone
`Normalize`: it selects a reaction product per fragment and recombines them.
The result can have different atom indices, properties and conformers.

```rust
use cosmolkit::{Molecule, StandardizationParentParams};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let molecule = Molecule::from_smiles("C[S:3](C)=[O:4]")?;
    let normalized = molecule.with_normalized_functional_groups()?;
    assert_eq!(normalized.atoms()[1].formal_charge(), 1);
    assert_eq!(molecule.atoms()[1].formal_charge(), 0);

    let mut in_place = molecule.clone();
    in_place.normalize_functional_groups_()?;
    assert_eq!(in_place, normalized);

    let by_fragment = molecule.with_functional_groups_normalized_by_fragment()?;
    assert_eq!(normalized.atoms()[3].atom_map(), Some(4)); // source oxygen
    assert_eq!(by_fragment.atoms()[2].atomic_number(), 8); // product oxygen
    assert_eq!(by_fragment.atoms()[2].atom_map(), None);

    let salt = Molecule::from_smiles("CO[Na]")?;
    let cleaned = salt.with_cleaned_structure()?;
    assert_eq!(cleaned.num_atoms(), 3); // methoxide and sodium
    assert_eq!(cleaned.num_bonds(), 1);
    let fragment = salt.with_fragment_parent()?;
    assert_eq!(fragment.atoms()[1].formal_charge(), -1); // methoxide
    let charge_parent = salt.with_charge_parent()?;
    assert_eq!(charge_parent.atoms()[1].formal_charge(), 0); // methanol

    // Without preliminary cleanup, fragment selection sees the carbon–oxygen–sodium chain.
    // Final cleanup still disconnects sodium, after the uncharging step.
    let skip = StandardizationParentParams::new(true);
    let late_cut = salt.with_charge_parent_with_params(&skip)?;
    assert_eq!(late_cut.num_atoms(), 3);
    assert_eq!(late_cut.num_bonds(), 1);
    assert_eq!(late_cut.atoms()[1].formal_charge(), -1);
    Ok(())
}
```

With the `fragmentation` bundle, `mol.find_brics_bonds()?` reports the source
bond and `(atom, environment)` labels in RDKit `FindBRICSBonds` order. The first
matching rule wins, unlike the reversed rule order of `FragmentOnBRICSBonds`.
Convert matches with `site.to_bond_cut()` and pass a nonempty selection to
`with_bonds_cut()` or `cut_bonds_()`. Calling `fragments()` on the result retains
repeated fragments. Matches belong to the searched topology; rediscover them
after edits. Sanitize a cut molecule before searching or decomposing it again.

`decompose_brics()` and `decompose_r_brics()` leave the source unchanged and
return unique terminal canonical SMILES in unspecified order, or the input's
SMILES when no reaction applies. `find_r_brics_bonds()` uses the regular
[r-BRICS](https://github.com/BiomedSciAI/r-BRICS) rules; neither r-BRICS method
includes the separate `reBRICS` post-processing step.

`mol.decompose_recap()?` returns a product graph with `root()`, `parents(key)`,
`children(key)` and `leaves()`. Shared products retain all direct parents.
Unknown keys return `RecapLookupError`; a root without products has no leaves.

With the `resonance` bundle, `mol.enumerate_resonance()?` takes a snapshot
of a sanitized, non-query molecule and builds each structure on access.
If parsing skipped sanitization, sanitize first. Enumeration reads existing
conjugation flags and can miss contributors when those flags are absent.
The default method, `ResonanceMethod::RdkitCompatible`, follows
RDKit supplier order, which can depend on atom numbering. `supplier.get(i)?`
returns `None` for a failed RDKit slot. With `RdkitLike` or `RmgLike`, a
drawing that cannot be built returns an error with its index. In either case,
you can still read later slots.

Use `mol.enumerate_resonance_with_params(&params)?` to choose a method, keep
distinct Kekulé placements with `kekule_all`, or change the default limit of
1000 slots. For `RdkitLike` and `RmgLike`, `supplier.truncated()` tells you
whether the limit omitted drawings. Renumbering atoms can change which ones
you get. The RDKit-compatible method applies the limit during search, so
`truncated()` returns `None`. The slot limit alone does not bound search memory.
`timeout` sets a cooperative search deadline in seconds (zero disables it).

Rust iteration resumes at the current slot. Call `reset()` to start over.
In Python, `iter(supplier)` rewinds the shared cursor. JavaScript iterator
handles share the current cursor. Use `reset()` to start over.

## Chemical Component Dictionary

Look up a component by block name and inspect the deposited bond orders
alongside the conversion diagnostics. Check errors even when sanitization
succeeds, since the reader reports and omits unsupported bond orders.

```rust,no_run
use cosmolkit::CcdDictionary;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let text = std::fs::read_to_string("HEM.cif")?;
    let dictionary = CcdDictionary::from_cif(&text)?;
    if let Some(entry) = dictionary.get("HEM") {
        println!("{:?}", entry.raw_column("_chem_comp_bond.value_order"));
        let result = entry.to_molecule()?;
        println!("{:?} {:?}", result.warnings(), result.errors());
        let molecule = result.into_molecule();
        println!("{} atoms", molecule.num_atoms());
    }
    Ok(())
}
```

Dictionary access and `component_atoms()` require `cap-bio`. The
`to_molecule()` conversion also needs `cap-io` and `cap-stereo`.
By default stereo comes from Ideal then Model coordinates without checking
the CCD declaration. Select `CcdStereoSource::CoordinatesChecked` to retain the
same molecule and report opposite R/S assignments in `result.warnings()`.
For a coordinate-free graph, use
`entry.to_molecule_with_params(&CcdMoleculeParams { stereo_source: CcdStereoSource::Declared, ..Default::default() })`.
This uses atom R/S declarations only. Check `result.errors()` for unresolved
centers even if sanitization succeeded.

Run the built-in examples to compare conflicting coordinates and declarations
and recover stereo from coordinate-free alanine, or supply a CIF file and component ID.

```sh
cargo run -p cosmolkit --example ccd_stereo
cargo run -p cosmolkit --example ccd_stereo -- ATP.cif ATP
```

## Protein Structures

```rust
use cosmolkit::Protein;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let text = std::fs::read_to_string("1crn.pdb")?;
    let protein = Protein::from_pdb(&text)?;
    let summary = protein.selection_summary();

    println!("chains: {}", summary.chains);
    println!("residues: {}", summary.residues);
    println!("atoms: {}", summary.atoms);
    Ok(())
}
```

Expand a named biological assembly before projecting its amino-acid chains.
The source retains its original coordinates and assembly definitions.

```rust,no_run
use cosmolkit::BioStructure;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let source = BioStructure::read("1FHA.cif")?;
    let assembly = source.with_assembly("1")?;
    let protein = assembly.protein()?;
    println!("{} chains", protein.num_chains());
    Ok(())
}
```

## Batch Workflows

```rust
use cosmolkit::MoleculeBatch;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let smiles = vec![
        "CCO".to_string(),
        "c1ccccc1".to_string(),
        "CC(=O)O".to_string(),
    ];

    let batch = MoleculeBatch::from_smiles_list(&smiles)?
        .with_parallel_jobs(Some(8))?
        .with_2d_coordinates()?;

    let out = batch.to_smiles()?;
    println!("{out:?}");
    Ok(())
}
```

## InChI

Enable `inchi` alongside `core` (or use `full`) for molecule conversion and
direct InChIKey generation:

```rust
use cosmolkit::{Molecule, inchi_to_key};

let molecule = Molecule::from_smiles("C")?;
let identifier = molecule.to_inchi()?;
assert_eq!(identifier, "InChI=1S/CH4/h1H4");

let key = inchi_to_key(&identifier)?;
assert_eq!(key, "VNWKTOKETHGBQD-UHFFFAOYSA-N");

let parsed = Molecule::from_inchi(&identifier)?;
assert_eq!(parsed.to_inchi()?, identifier);
```

`InchiReadParams` controls sanitization and hydrogen removal (both default to
true). `InchiWriteParams` carries the engine option string. The corresponding
`*_with_params` methods accept these values. Queries leave the molecule
unchanged; failures return typed `InchiError` values. The implementation uses
the official InChI v1.07.5 engine and RDKit 2026.09.1 adapter source. IXA, AuxInfo
reconstruction, INCHIGEN, version-query, and extended-polymer entry points are
not exposed by this facade.

## Molecular Descriptors

Enable `descriptors` (or use `full`). Public molecule queries delegate to the
detached `cosmolkit-descriptors` algorithms:

```rust
use cosmolkit::Molecule;

let molecule = Molecule::from_smiles("c1ccccc1O")?;
assert_eq!(molecule.molecular_formula()?, "C6H6O");
assert!(molecule.molecular_weight()? > 94.0);
assert_eq!(molecule.num_aromatic_rings()?, 1);
assert!(molecule.chi_0()? > 0.0);
assert_eq!(molecule.mqns(false)?.len(), 42);
```

The descriptor surface includes molecular properties, connectivity and shape
indices, Lipinski and ring/stereo counts, MQN, Labute ASA, and SlogP/SMR VSA.
Queries use their declared prepared-state requirements and return typed
`DescriptorReadError` values; they do not silently install missing caches.

```rust
let mol = Molecule::from_smiles("CCO")?;
assert_eq!(mol.num_heavy_atoms()?, 3);
assert_eq!(mol.total_atom_count()?, 9);
assert_eq!(mol.lipinski_hba()?, 1);
assert_eq!(mol.lipinski_hbd()?, 1);
assert_eq!(mol.fraction_csp3()?.to_bits(), 1.0_f64.to_bits());
```

`num_atoms()` counts explicit atom rows; `total_atom_count()` also includes
implicit and explicit-property hydrogens. `lipinski_hba()` is the N/O count,
and `lipinski_hbd()` is the donor-hydrogen sum on N/O, not the general
acceptor/donor-atom SMARTS counts.

## Fingerprints

Enable `fingerprints` (or use `full`). The public `fingerprint_*` family
covers Morgan, MACCS, AtomPair, Topological Torsion, RDKit topological, Pattern,
Layered and Avalon fingerprints. Topological Torsion is the ordered atom-path
family, distinct from the path/subgraph Topological fingerprint.

```rust
use cosmolkit::{FingerprintAdditionalOutput, Molecule, TopologicalTorsionFingerprintParams};

let molecule = Molecule::from_smiles("c1ccccc1O")?;
let morgan = molecule.fingerprint_morgan()?;
let avalon = molecule.fingerprint_avalon()?;
let layered = molecule.fingerprint_layered()?;
let params = TopologicalTorsionFingerprintParams::default();
let mut output = FingerprintAdditionalOutput::default();
output.allocate_atom_to_bits();
output.allocate_bit_paths();
let torsion = molecule.fingerprint_topological_torsion_with_params(
    &params, Some(&mut output),
)?;
assert_eq!(morgan.n_bits(), 2048);
assert_eq!(avalon.n_bits(), 512);
assert_eq!(layered.n_bits(), 2048);
assert_eq!(torsion.n_bits(), 2048);
```

Use `*_with_params` for explicit settings and the family's supported output
collector for atom/bit/path provenance. Batch APIs preserve input order and
record positions for failures. Recorded large-corpus results used RDKit 2026.09.1;
completed coverage is recorded in [VALIDATION.md](../../VALIDATION.md).

Layered retains the upstream algorithm's `0.7.0` metadata; this is not the
COSMolKit package version. Unspecified roots enumerate the whole molecule,
whereas an explicitly empty root list enumerates no paths. Invalid parameters
return typed errors. Native reference crashes are reported separately, not
counted as matches.

## Conformer Generation And Force Field Applications

Enable `conformer` (or use `full`) for embedding, alignment and UFF/MMFF.
Embedding returns new molecule values and supports fixed seeds, RMS pruning
and sequential seed expansion.

```rust
use cosmolkit::{EmbedParams, Molecule};

let molecule = Molecule::from_smiles("CC(=O)NC")?.with_hydrogens()?;
let mut params = EmbedParams::etkdg_v3();
params.random_seed = 123;
params.num_threads = 1;
let embedded = molecule.with_3d_conformer_with_params(&params)?;
let multiple = molecule.with_3d_conformers_with_params(5, &params)?;
assert_eq!(embedded.conformers_3d().len(), 1);
assert!(!multiple.conformers_3d().is_empty());
```

Force-field calls require existing coordinates and do not add hydrogens or
embed automatically. Value-style optimization leaves the input unchanged:

```rust
use cosmolkit::{MmffOptimizationParams, UffOptimizationParams};

if embedded.uff_has_all_molecule_params()? {
    let result = embedded.with_uff_optimized_with_params(&UffOptimizationParams::default())?;
    println!("UFF energy: {}", result.energy);
}
if embedded.mmff_has_all_molecule_params()? {
    let result = embedded.with_mmff_optimized_with_params(&MmffOptimizationParams::default())?;
    println!("MMFF needs_more: {}", result.needs_more());
}
```

For repeated interactive evaluation, use an owned persistent handle:

```rust
use cosmolkit::ForceFieldMinimizeParams;

let mut field = embedded.uff_force_field()?;
let initial_energy = field.energy()?;
let gradient = field.gradient()?;
let outcome = field.minimize_with_params_(&ForceFieldMinimizeParams::new(20, 1e-4, 1e-6))?;
println!("{initial_energy} {gradient:?} {outcome:?}");
```

`mmff_force_field()` provides the corresponding MMFF handle.
`set_positions_()` and `set_fixed_atoms_()` update the detached evaluator;
they do not implicitly write coordinates back to the source molecule.

The same UFF/MMFF handle supports distance, angle, torsion and position
penalties. Constraint parameters are explicit and have no invented defaults:

```rust
use cosmolkit::{AtomId, ForceFieldDistanceConstraintParams};

field.add_distance_constraint_(
    AtomId::new(0), AtomId::new(1),
    &ForceFieldDistanceConstraintParams::new(false, 1.3, 1.6, 100.0),
)?;
```

The other methods are `add_angle_constraint_`, `add_torsion_constraint_`, and
`add_position_constraint_`. Distances are angstroms and angular bounds are
degrees. Relative bounds and position anchors capture the handle's coordinates
at addition time, not later evaluations; failed additions leave it unchanged.

Complete examples cover all four restraints with UFF, MMFF94 and MMFF94s,
fixed atoms, interactive coordinate updates, and explicit installation in a new
molecule: [Rust](examples/forcefield_optimization.rs),
[Python](../../python/examples/forcefield_optimization.py), and
[JavaScript](../../wasm/examples/vanilla/forcefield_optimization.js).

## Molecular Alignment And RMSD

Ordinary molecular alignment uses the source-backed RDKit MolAlign boundary.
Transform queries, best RMSD, coordinate-frame RMSD, and all-conformer pair
measurements are read-only. Coordinate changes are exposed only through a
value-style method or an explicit trailing-underscore method.

Unlike RDKit's `GetBestRMS()`, which modifies the probe coordinates,
COSMolKit's `best_rmsd_to()` leaves both molecules unchanged.

```rust
use cosmolkit::{AlignmentAtomMap, AlignmentParameters, Molecule};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let reference = Molecule::from_smiles("CCC")?.with_only_3d_conformer(
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0]],
    )?;
    let probe = Molecule::from_smiles("CCC")?.with_only_3d_conformer(
        vec![[3.0, -2.0, 1.0], [4.0, -2.0, 1.0], [3.0, 0.0, 1.0]],
    )?;
    let params = AlignmentParameters {
        atom_map: Some(
            (0..3)
                .map(|index| AlignmentAtomMap {
                    probe_atom: index,
                    reference_atom: index,
                })
                .collect(),
        ),
        ..Default::default()
    };

    let measured = probe.alignment_transform_to_with_params(&reference, &params)?;
    let (aligned, applied) = probe.with_alignment_to_with_params(&reference, &params)?;
    assert_eq!(probe.conformers_3d()[0].coordinates()[0], [3.0, -2.0, 1.0]);
    assert!(measured.rmsd < 1.0e-8 && applied.rmsd < 1.0e-8);
    assert_eq!(aligned.conformers_3d()[0].coordinates()[0], [0.0, 0.0, 0.0]);
    Ok(())
}
```

Weighted and reflected alignment, automatic or explicit atom maps, conformer
IDs, iteration limits, best-map selection, and conformer-set alignment use
typed parameter objects. O3A and MMFF/Crippen scoring are separate capabilities
and are not implied by this ordinary MolAlign API.

## Examples

```bash
cargo run -p cosmolkit --example smiles_write_options
cargo run -p cosmolkit --example draw_svg
cargo run -p cosmolkit --example draw_png
cargo run -p cosmolkit --example sdf_to_smiles
cargo run -p cosmolkit --example protein_from_pdb
cargo run -p cosmolkit --example read_xyz
cargo run -p cosmolkit --example molalign_rmsd
cargo run -p cosmolkit --example conformer_generation
cargo run -p cosmolkit --example forcefield_optimization
```

## Development

Follow the [development manual](../../dev/README.md) for the canonical local
and pre-commit checks. [Python development](../../python/dev.md) and
[WASM development](../../wasm/dev.md) describe binding builds and checks.
Release optimization and runtime strict checks are independent options.

COSMolKit uses the split-crate architecture: `cosmolkit` owns the public
`Molecule` API and operation runtime; model and domain crates own detached
values and algorithms. Users import the public chemistry API from `cosmolkit`,
not implementation crates. See the repository architecture and public API
design documents for ownership, contracts and feature selection.

## COSMol Ecosystem

Explore [COSMol Viewer](https://github.com/cosmol-studio/COSMol-viewer) for 3D molecular visualization,
[COSMol](https://github.com/cosmol-studio/COSMol) for protein–ligand docking and virtual screening,
and [COSMol Platform](https://platform.cosmol.net/) for online docking powered by COSMolKit.
