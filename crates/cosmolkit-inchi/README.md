![COSMolKit — Rust-native cheminformatics for Rust, Python and JavaScript](https://obj.cosmol.net/cosmol/readme/cosmolkit.png)

# cosmolkit-inchi

## Documentation

- [Rust API documentation](https://docs.rs/cosmolkit-inchi/) — the neutral InChI engine API.
- [Python documentation](https://kit.cosmol.org/) — Python API reference and workflow examples.
- [Python package on PyPI](https://pypi.org/project/cosmolkit/) — releases and installation downloads.
- [COSMolKit Web Tools](https://tools.cosmol.org/tools) — browser-based InChI/InChIKey conversion, molecular format conversion, depiction, conformer generation, and molecular property calculation.
- [cosmolkit-inchi on crates.io](https://crates.io/crates/cosmolkit-inchi) — Rust package releases.
- [COSMolKit Rust crate directory](https://crates.io/crates/cosmolkit#rust-crates) — the public molecule API and related algorithm packages.

`cosmolkit-inchi` contains the pure Rust official IUPAC InChI engine and a
separate RDKit-compatible molecular adapter.

On WebAssembly the default `browser-clock` feature uses elapsed time. For a
host without JavaScript, set `default-features = false` on `cosmolkit-inchi`.
InChI then follows its unavailable-clock path, so the host must enforce time
limits. Native builds use process CPU time with either setting.

`engine::generate(engine::Input { atoms, stereo0d, options })` accepts borrowed
official atom/stereo records and optional `CStr` options. It performs basic
GetINCHI generation without toolkit callbacks, sanitization or Kekulé
preprocessing. It returns the native status and independently optional InChI,
AuxInfo, message and log byte strings. Polymer/V3000 extension inputs are not
part of this basic entry point.

`engine::read(engine::ReadInput { inchi, options })` is the corresponding
GetStructFromINCHI entry. Both inputs use `CStr`; its owned output retains
official atom and Stereo0D arrays (including allene stereo), native return
code, warning flags and optional message/log bytes. It does not sanitize,
remove hydrogens or invoke a toolkit. Native error statuses remain in the
output; Rust engine/transport failures return `Err`. Polymer/V3000 Ex records
are outside this basic entry point.

```rust
use cosmolkit_inchi::engine::{self, Input, ReadInput};

let structure = engine::read(ReadInput {
    inchi: c"InChI=1S/CH4/h1H4",
    options: None,
})?;
assert_eq!(structure.return_code, 0);
let generated = engine::generate(Input {
    atoms: &structure.atoms,
    stereo0d: &structure.stereo0d,
    options: None,
})?;
# Ok::<(), cosmolkit_inchi::InchiError>(())
```

The existing graph-based APIs retain their signatures and behavior:

- `mol_to_inchi`
- `mol_to_inchi_key`
- `inchi_to_inchi_key`
- `mol_from_inchi`

The crate owns neutral atom, bond, coordinate, isotope, charge, hydrogen, and
stereo representations. It does not depend on `cosmolkit-core`; the caller's
`InchiToMolToolkit` provides borrowed valence lists and default valences.
For generation, COSMolKit runs its existing valence and Kekulé owners directly
on native detached topology, then supplies `rdkit::PreparedGraph` access to the
shared reverse-cleanup and input encoder. Coordinates are borrowed; no neutral
graph is constructed. Direct crate users may continue using `InchiMolecule`
and `MolToInchiToolkit` unchanged. Their callback order and arguments are retained.
The graph-based `mol_from_inchi` retains its neutral graph and caller-owned
cleanup; `engine::read` exposes the official records without that conversion.

## Examples

These examples use only the official `engine` boundary, without a toolkit:

```bash
cargo run -p cosmolkit-inchi --example engine_read_stereochemical_salt
cargo run -p cosmolkit-inchi --example engine_isotopic_salt
cargo run -p cosmolkit-inchi --example engine_allene_stereo
```

- `engine_read_stereochemical_salt`: inspect a polycyclic alkaloid salt's raw
  atoms, seven stereocenters and diagnostics, then regenerate the exact InChI.
- `engine_isotopic_salt`: construct carbon-13 sodium acetate from raw atom and
  bond records, then preserve isotope, charge and disconnected components.
- `engine_allene_stereo`: construct both coordinate-free allene configurations
  using official neighbor order/parity and read/regenerate both distinctly.

The direct InChIKey operation needs no toolkit adapter:

```bash
cargo run -p cosmolkit-inchi --example inchi_to_key
cargo run -p cosmolkit-inchi --example inchi_to_key -- 'InChI=1S/H2O/h1H2'
```

The neutral graph operations use downstream toolkit traits for element,
valence tables, sanitization, hydrogen, and stereochemistry behavior. These examples
include an explicitly methane-only adapter that rejects every operation outside
that narrow boundary:

```bash
cargo run -p cosmolkit-inchi --example neutral_graph_to_inchi
cargo run -p cosmolkit-inchi --example inchi_to_neutral_graph
```

## Behavior Boundary

The four public operations target pinned official InChI v1.07.5 and RDKit
2026.09.1 behavior where the official C source defines behavior. The
audited `NormalizeAndCompare` initial-buffer allocation-failure path executes
undefined C behavior; the Rust API returns a deterministic structured
allocation error for that path.

Generation and parsing return the source-defined status, diagnostics, message,
log, AuxInfo, graph, and key fields represented by their public output types.
Nonfatal diagnostics remain explicit and source failures are not converted into
empty or chemically plausible fallback results.

## Production Constraints

Production code uses only owned Rust data and the Rust allocator. It does not:

- link or dynamically load an official/system InChI library;
- invoke external executables or subprocesses;
- route through SMILES, MolBlock, or SDF as an implementation substitute;
- use RDKit, Open Babel, Python, or PyO3 at runtime;
- silently fall back when source behavior is unavailable.

Official C is compiled only by independent test-oracle fixtures and never enters
the production dependency graph.

The live official-InChI and RDKit C/C++ oracle tests are explicitly ignored by
ordinary `cargo test` runs because their pinned upstream source trees are
development inputs, not repository test dependencies. When those source trees
are present, run a named oracle test with `--ignored --exact`; the test still
performs the complete byte/field comparison and fails on any mismatch. For
example:

```bash
cargo test -p cosmolkit-inchi --release \
  official_c_oracle__getinchikeyfrominchi__exact -- --ignored --exact

cargo test -p cosmolkit-inchi --release \
  rdkit_cpp_oracle__inchitoinchikey__exact -- --ignored --exact
```

## Validation Status

[VALIDATION.md](../../VALIDATION.md) records measured coverage and comparison
rules for each tested version. The commands above run focused source-port and
opt-in upstream-oracle checks; they do not invoke an oracle in production.

## Source Alignment

The official engine source is pinned to IUPAC InChI `v1.07.5`:

- upstream repository: <https://github.com/IUPAC-InChI/InChI>
- peeled commit: `11a87982bb518f57ac013f0b258c283655e1ea1d`
- commit tree: `214d60b92a94b03508a6b262590262bb4f89e275`
- source archive SHA-256:
  `88532b3f599d125940e91af5d3135b31b0392b4c5a6e3f25e6418d9b56c5d5e3`
- local source path: `third_party/InChI`
- approved production target:
  `INCHI-1-SRC/INCHI_API/libinchi/src/CMakeLists.txt`

The COSMolKit adapter targets RDKit `2026.09.1`, revision
`fece8caa860bdf6c9c82bdb9253f22a0cf87150c`, independently
traceable to `third_party/rdkit/External/INCHI-API/inchi.cpp` and `inchi.h`.
Both adapter files are unchanged from RDKit `2026.03.6`; existing source
anchors retain that original attribution.
Official engine and RDKit adapter source frames remain separately attributed.

Every source-backed Rust function retains its complete C/C++ source frame and
two-axis reproduction marker according to
[`../../dev/source_reproduction_protocol.md`](../../dev/source_reproduction_protocol.md).

## COSMol Ecosystem

Explore [COSMol Viewer](https://github.com/cosmol-studio/COSMol-viewer) for 3D molecular visualization,
[COSMol](https://github.com/cosmol-studio/COSMol) for protein–ligand docking and virtual screening,
and [COSMol Platform](https://platform.cosmol.net/) for online docking powered by COSMolKit.
