# Native Molecule Archive 2.0

Status: implemented by `src/molecule_binary/archive_v2.rs`. The filename is
retained from the approved draft. Archive 2.0 is a CK-native format, not RDKit
pickle compatibility; its version is independent of the CK package version.

Archive 2.0 was introduced in COSMolKit 0.5.0 with codec 2 / `ck-storage-v1`.
COSMolKit 0.6.0 introduced codec 3 / `ck-wire-v1` at molecule schema 1.
New archives use codec 3 and molecule schema 2 to preserve atom valence
across graph edits. Readers that support only schema 1 reject them. The
current reader accepts schema 1 with either codec and still reads legacy
raw and archive 1.x inputs.

## 1. Goals and public API

Keep `Molecule::to_binary()` and `Molecule::from_binary()` unchanged. The writer
emits archive 2.0; the reader automatically selects the new or legacy format
from the file header. Users do not rename APIs, pass a format version, or
manually convert their existing files.

Use `musli::wire` for new block payloads. CK owns the envelope, schema, field
identities, migration rules, resource limits, and validation. Müsli is the
encoding implementation, not the compatibility policy.

Store complete molecule state once. Do not carry forward the proposed
`raw 4 + canonical 3` duplicate complete payloads.

## 2. File hierarchy and version ownership

Implemented hierarchy:

```text
CK file header: magic + archive major/minor + block count
|
+-- metadata block header: id + schema version + codec + flags + length
|   +-- Müsli payload: producer/schema metadata
|
+-- molecule block header: id + schema version + codec + flags + length
|   +-- Müsli payload: complete detached molecule wire record
|
+-- derived block header: id + schema version + codec + flags + length
    +-- Müsli payload: cache payloads and their authoritative validity state
```

The fixed envelope reuses the existing section-header layout. Integers in the
envelope are little-endian, independent of the Müsli payload encoding:

```text
file: 8 bytes b"COSMOL\0\0" + u16 major(2) + u16 minor(0) + u16 block count
block: u16 id + u16 schema + u8 flags + u8 codec + u32 payload length + payload
```

IDs 1 (metadata), 2 (molecule), and 3 (derived) occur exactly once and are all
required (`flags = 1`). New writes use schemas 1, 2 and 1 respectively, all
with codec 3. Codec-2 files remain readable. All three required blocks must
use the same codec and agree with
the metadata's codec contract. No raw or canonical companion is
written. Unknown optional blocks are skipped by length without decoding their
payloads. Unknown required blocks, duplicate IDs, missing required blocks,
unknown flag bits, and trailing bytes are errors.

The new magic selects the archive 2 reader. The old `CSMOLPKL` magic selects
only the legacy archive 1.x reader; legacy raw inputs retain their own branch.
Neither archive reader falls back to the other after an error.

Codec 3 is CK's `ck-wire-v1`: Müsli wire-compatible encoding, numeric
field/variant IDs and default Binary-mode options. Codec 2 retains its original
`ck-storage-v1` encoding for reading existing 0.5.0 files. The implementation
is pinned to `musli = "=0.2.1"` (`default-features = false`, features `std`,
`alloc`, `storage`, `wire`); the lockfile resolves `musli`, `musli-core`, and
`musli-macros` to 0.2.1 together. The library version is an implementation
dependency, not a permanent on-disk identity. Metadata records
`codec_contract = "ck-wire-v1"` for new files (`"ck-storage-v1"` for codec 2)
and molecule/derived schema versions, which
must agree with their respective block headers. The producer package version
is informational.

Metadata, molecule and derived blocks have independent schema constants and
dispatch on `(block ID, block schema)`. Molecule schema 2 requires codec 3;
it changes neither the metadata nor the derived schema.

| Version or identifier | Controls | Does not control |
|---|---|---|
| Archive version `2.0` | Envelope layout, required blocks, allowed combinations and dispatch | CK package release number |
| Block schema version | That block's field types, meanings and interpretation | Other blocks' schemas |
| Block codec identifier | Encoding implementation and frozen configuration | Chemical meaning or migration rules |
| Stable field/variant identifier | Identity inside a Müsli record or enum | Source declaration position |

There is no new raw version and no canonical block in archive 2.0. Legacy
raw/canonical version numbers belong only to legacy decoding. A new block
schema version does not automatically require an archive-version bump.
Changing envelope layout, required-block rules, or an incompatible block
combination does require an archive-version decision.

Verify the frozen codec bytes and decoding behavior before upgrading the
library or its configuration. An implementation upgrade that preserves a CK
encoding contract retains that codec ID and contract. An incompatible encoding
requires a distinct codec ID/contract and explicit decoder dispatch, retaining
the old reader. The storage-to-wire change is exactly such a transition:
codec 2 remains read-only, codec 3 is the new write target. Decoding follows the
declared codec; a failure never triggers a retry with another codec.
A package-version change or different producer string alone does not imply
a new archive schema. Programs that only support codec 2 cannot read codec 3;
wire forward compatibility starts with programs that support codec 3.

## 3. Complete state, without duplicate payloads

The molecule wire record owns topology, ordered typed properties and their
source-defined computed representation, conformers and IDs/order, SGroups,
stereo groups, names, SDF fields/lists, and other represented molecule state.
Property keys/values that admit raw bytes must use byte-preserving wire types,
not lossy UTF-8 conversions. Preserve scalar/vector distinctions, presence
versus absence, sparse records, and floating-point bits where required.

The current model admits UTF-8 `String` values, including embedded NUL, not
arbitrary invalid UTF-8. Atom/bond wire keys and string values are byte vectors;
conversion rejects invalid UTF-8 rather than replacing bytes. This implementation
does not introduce a new runtime text/property model. Molecule properties remain
the current model's string values; atom/bond/SDF-list values retain the modeled
`String`, `Int(i32)`, `UInt(u32)`, `IntVector(Vec<i32>)`, `Double(f64)`, and
`Bool` variants. Floating-point payloads are stored as integer bit patterns.
An extension of the model's admitted value types needs explicit wire conversion
and tests; changing this format alone does not implement those model types.

The derived record owns cache payloads, cache extents, initialization/quality,
and validity metadata. Put each authoritative datum in exactly one block;
cross-block references and dimensions are checked, not duplicated as a second
complete molecule copy. Preserve absent, stale and valid cache states as
distinct states; reading must not silently sanitize or recompute them.

For a molecule consisting of carbon atom 0 and oxygen atom 1:

```text
molecule block:
    atoms: atomic numbers 6 and 8
    bonds: one single bond from 0 to 1
    atom 0 properties: x = Int(123)

derived block:
    existing ring/valence cache payloads and validity, if present
```

Atomic numbers and `x` are not written again into a canonical companion.

Do not derive the archive codec directly on runtime `Molecule`, Arc-backed
blocks, locks, or mutable runtime implementation types. IO owns explicit wire
records and conversion to validated detached values. `cosmolkit` retains the
existing checked runtime construction and cache-restoration boundary.

## 4. Changes Müsli can handle without a new schema reader

Use explicit stable numeric field and enum-variant identifiers. Never infer
persistent identity from declaration order or reuse a retired identifier.

| Change | Conditions for using the existing schema reader |
|---|---|
| Reorder Rust field declarations | Explicit field IDs, types and meanings remain unchanged |
| Add an optional field | Explicit decoding default; absence has the defined meaning `None` |
| Add a list | Explicit decoding default; historical absence genuinely means an empty list |
| Add another defaultable field | Its exact default is a faithful interpretation of historical absence |
| Change runtime storage layout | Explicit conversion preserves the same wire record and semantics |

Example: adding a new optional annotation does not require a special old
reader solely because old files lack that field:

```rust
// Illustrative wire field, not a production type declaration.
#[musli(Binary, name = 99)]
#[musli(default)]
annotation: Option<String>,
```

The new reader interprets a missing field as `None`. Existing fields still
decode by their fixed IDs. Add compatibility tests even when no migration
branch is needed. Never choose a default merely to make decoding succeed:
missing information is not proof of zero, false, valid cache state, or an
inferred conformer order.

Production records use `#[derive(Encode, Decode)]`, explicit numeric
`#[musli(Binary, name = ...)]` identities, and `#[musli(default)]` for faithful
missing-field defaults. Müsli owns field dispatch, order, missing-field handling,
sequence/string decoding, and enum tags. CK does not maintain a parallel map
decoder or add a repeated-field rejection policy. Private wire enums carry
their own fixed variant IDs; explicit model/wire conversions do not encode or
decode numeric tags. The regression suite checks defaults and field reordering
independently of round-trip encoding.

`wire` skips unknown fields inside recognized records, including nested values.
Readers supporting codec 3 can therefore read a future record with added
nonessential fields without understanding those fields. Compatible additive
fields retain the existing block schema; bumping it would cause envelope
dispatch to reject the record before Müsli can skip the field. Missing fields
still require explicit, faithful defaults. Required existing fields and
structural validation are unchanged.

Unknown fields are skipped, not preserved: reserializing with an older reader
loses those fields. Do not promise a lossless forward roundtrip or use an
unknown-field extension for indispensable chemistry semantics; those changes
require an explicit schema/compatibility decision. Unknown enum variants in
recognized fields and incompatible field types are not made safe by field
skipping. Codec 2 retains its original inability to skip unknown fields.
Optional envelope blocks remain skippable by length independently of codec.

## 5. Changes requiring explicit versioned decoding/migration

### Atom valence in molecule schema 2

Every atom stores its signed explicit and implicit valence fields as a pair
in field 20, even when one or both have never been calculated. These fields
affect subsequent chemistry, so a reader that cannot preserve them must
reject the molecule block. The derived valence table and its validity bit
remain independent: reading schema 2 never uses the table to fill in or
replace an atom field.

A schema-1 atom that carries field 20 retains the stored pair. For an atom
without it, the reader recovers the signed bytes from a stored valence table
marked valid. Archives 1.0–1.2 use table presence for validity. This is the
projection used by the historical getters
[`cached_explicit_valence`](../cosmolkit-core/src/valence.rs) and
[`implicit_hydrogen_count_from_cache`](../cosmolkit-core/src/hcount.rs):
for example, an explicit row of 300 yields the atom field 44. The table
retains 300, including when it represents a newer calculation than field 20.

One legacy getter value is ambiguous: when an atom forbids implicit H, its
reported count is zero whether or not implicit valence was calculated. For a
valid table with that zero, the reader restores the atom's separately stored
implicit field into the live row, or uses −1 (uninitialized) if the atom had
no stored pair. The getter still reports zero, but a later graph edit no
longer treats the getter's zero as a calculation. Invalid tables are not used
or altered. If neither a stored pair nor a valid table exists, the atom stays
uninitialized. Raw 4 and archive 1.3 already carry independent fields and do
not use this migration.

The same-version molecule transfer uses the current molecule schema but does
not carry the derived block. After the complete package version, its header
contains a little-endian 32-bit layout tag (`0x80000002` for molecule schema
2), then the payload length. The old layout puts the length where the tag now
sits. No valid length can equal the tag under the 256 MiB limit. Both readers
therefore reject the other layout, even when the package versions match.
A different package version still returns `VersionMismatch` before checking
the layout or decoding molecular state. Transfer bytes are not a persistent
archive and have no migration path.

### RDL state in COSMolKit 0.6.0

The derived block remains schema 1. Ring records add defaultable fields 11
(`decomposition`), 12 (`atom_members`) and 13 (`bond_members`). Müsli derive
handles their absence; the existing fields retain their IDs and types.

The decomposition stores the ordered source graph, URF node/edge rows, exact
relevant-cycle count bits, and every cyclic component's local graph and
original node/edge mappings. Each component retains predecessor/distance/
reachability matrices, directed shortest-path DAGs, cycle-family prototypes
and eligibility, prototype counts, relation matrices and URF memberships.
Explicit membership rows preserve their source ordering and sparse extents.
The ring-decomposer owner supplies a borrowed view and validated detached
restoration; Müsli remains solely responsible for encoding and field decoding.

New archives restore this state directly: no shortest-path calculation, cycle
enumeration or ring finding runs while reading. Structural equality and
subsequent basis/relevant-cycle queries retain the original state and order.

Older storage/wire records lacking these fields remain readable. Their
materialized ring/family rows, relevant-cycle counts and valid cache claims
remain intact; only the absent RDL decomposition remains absent. The source
algorithm's existing ring-finding entrypoint calculates RDL when it is actually
needed and replaces, rather than duplicates, retained family rows. Reading
does not clear valid results or trigger that calculation. An old wire reader
can skip the additive fields; old storage readers retain their original
unknown-field limitation. No global equality rule is relaxed.

### Versioned changes

These rules govern changes to field types and meanings, separately from codec
dispatch.

| Change | Required handling |
|---|---|
| Field type changes, e.g. `String` to `Vec<String>` | New block schema version; decode the old schema using its old type, then explicitly convert |
| Integer width or signedness changes | Versioned decoding and checked conversion; preserve or explicitly handle the old range |
| Existing field meaning or unit changes | Versioned interpretation even if the Rust type stays identical |
| New mandatory field with no faithful default | Explicit migration deriving it from preserved information, or a documented unresolved compatibility requirement |
| Remove a stored field | Wire can skip it, but retire its ID permanently and explicitly decide whether dropping its information is acceptable; storage readers still cannot skip unknown fields |
| Change an existing enum variant ID, payload type, or meaning | Versioned decoding; never reinterpret old bytes under the new meaning |
| Add an enum variant with a new stable ID | Extend the new reader; no old-schema branch solely for the additive variant if all old IDs/payloads remain unchanged |
| Change computed-property representation | Explicit state conversion and collision policy, not a generic default |
| Incompatible codec/configuration change | A distinct codec contract and decoder dispatch; preserve the old decoder |

A schema reader need not be a separate complete file-reader implementation.
Use one envelope reader and version-specific block decoding/conversion only
where necessary. Decode old layouts into old wire records rather than making
the current record interpret old fields as their new types.

Example, only if the approved migration says an old string is one list item:

```text
block schema v1: decode String("ABC")
    -> explicit v1-to-current conversion
    -> current Vec<String>(["ABC"])

block schema v2: decode Vec<String>(["ABC", "DEF"])
    -> current Vec<String>(["ABC", "DEF"])
```

Do not split `"ABC,DEF"` on commas unless the old field's contract defines
that delimiter. Müsli does not perform this semantic conversion automatically.

An additive enum variant can keep the same schema when the old meaning is
unchanged, because new software still recognizes every old tag. Old software
may reject the new tag; that is allowed. Archive/block version numbers are
not counters incremented for every source-code edit.

## 6. Legacy read policy

Version dispatch is outside the archive-2 Müsli schema. The existing 1.x/raw
branch retains its own reader; archive-2 records do not decode legacy payloads,
emulate legacy layouts, or add fields for legacy encoding compatibility.

Retain reading of previously supported, valid standalone raw 1/2/3/4 and
sectioned archive 1.0/1.1/1.2/1.3, including the supported canonical section
versions. They are legacy inputs, not new-write targets. Preserve their actual
wire definitions, version-specific interpretation, integrity checks and
validation; use the actual legacy version when checking a legacy companion.

```text
from_binary(bytes)
    -> recognize standalone legacy raw or archive header
    -> legacy: old block decoding + explicit conversion
    -> archive 2.0: Müsli block decoding + explicit versioned model conversion
    -> validated detached values
    -> checked Molecule construction
```

Do not reject an otherwise valid file simply because it is legacy. Do not
require users to rewrite it first. Corrupt files, unsupported future versions,
invalid indices/counts, or failed integrity checks still return structured
errors; "legacy reads without errors" is not permission to accept corruption.
Do not try multiple decoders after a recognized format fails validation.

### Legacy computed-property collision: compatibility requirement

Old CK files can represent an ordinary `__computedProps = "opaque"` entry
and a separate nonempty computed-name set at the same time. A sole new store
using `__computedProps` as the computed-name vector cannot simply overwrite
one with the other.

The user-approved legacy import policy is to read this conflicting slot as an
empty computed-name vector, without reporting an error. The old ordinary value
and independent computed flags are discarded for that property store; all other
property values and molecule data remain intact. This is an explicit lossy
legacy normalization, not a claim of lossless preservation of the conflict.
Nonconflicting legacy properties keep their existing conversion behavior.

The decoder retains the original conflicting value temporarily when validating
legacy raw/canonical companion bytes, so normalization does not create a false
integrity failure. That provenance is not molecule state and is not written to
archive 2.0. The normalized empty vector survives archive-2 round trips. The
archive-2 Müsli codec needs no legacy-specific decoding branch or compatibility
field; format dispatch and normalization stay in the legacy decoder.

### Read limits and failure behavior

Archive-2 input is limited to 256 MiB and at most 1,024 envelope blocks.
Atom/bond counts and ring-cache tables have a 1,000,000-row boundary, checked
on both writing and reading. On reads these row checks run after Müsli has
decoded the DTO, not before its vectors allocate. Other sequences and strings
are framed and decoded by Müsli. The archive byte limit bounds encoded input,
not total decoded heap allocation. Müsli owns allocation and sequence framing;
there are no CK sequence decoders or a second generic validation framework.
These are archive-2 limits, not new limits imposed on legacy readers.

All indices, topology/group references, coordinate dimensions/order, ring-cache
extents, and valence row counts are validated during detached conversion. The
existing runtime constructor validates cache validity/payload relationships.
No sanitation or cache recalculation runs merely because an archive is read.
Switching codecs does not add missing cache payloads, change cache validity or
authorize silently rebuilding RDL state.
Errors are returned through the existing `PickleError` API.

#### Tracked hardening: decode-time allocation budgets

Status: follow-up, not implemented in 0.6.0. Investigate
Müsli's allocator/context/decoder controls for per-sequence admission before
allocation and an aggregate allocation budget for nested data. Keep derive-based
decoding rather than adding a CK sequence decoder. Cover the exact limit,
limit-plus-one, and truncated payloads claiming huge sequence lengths. Until
then, do not claim that the post-decode row limit bounds allocations when
reading untrusted uploads or internet data. This does not change legacy readers.

## 7. Validation required before delivery

- Decode frozen codec-2 archive-2 examples and rewrite them as codec 3 without
  changing their represented state. Reject mislabeled codecs and inconsistent
  metadata; never fall back between codecs.
- Decode fixed valid legacy examples for every supported raw/archive/section
  version into the current model, including typed-property conversion and the
  computed-property collision obligation above.
- Round-trip archive 2.0 complete state, including ordered raw-byte properties,
  every supported value/enum variant, computed records, sparse SGroup roles,
  conformer IDs/order, floating-point bits, cache payloads/extents/validity.
- Exercise wire unknown-field skipping in every block, including nested values,
  loss of skipped fields on reserialization, and malformed unknown values.
- Exercise defaultable fields absent from schema-1 payloads, recovery from
  eligible legacy valence rows, and rejection of new data by schema-1 readers.
- Reject malformed/truncated payloads, duplicate blocks,
  unknown required blocks, invalid cross-block references and resource-limit
  violations; check trailing-byte handling explicitly.
- Freeze codec byte examples separately from semantic compatibility tests.
  Producer metadata may change without a schema change. A byte difference
  alone is neither proof of incompatibility nor permission to rewrite goldens.
- Keep focused owner tests in their owner; shared fixtures in repository
  `testdata/`; corpus preparation/comparison in `parity-tests/`. Tests must not
  generate their own expectations or invoke reference implementations.

## 8. References and limits

- [Müsli wire documentation](https://docs.rs/musli/latest/musli/wire/):
  missing defaulted fields are tolerated and unknown record fields are skipped.
- [Müsli storage documentation](https://docs.rs/musli/latest/musli/storage/):
  the retained codec-2 reader tolerates defaulted missing fields but not unknown fields.
- [Müsli format and field-identity guidance](https://github.com/udoprog/musli).
- [Current CK implementation](src/molecule_binary.rs): legacy wire dispatch,
  section validation, canonical reconstruction and checked detached records.
- [RDKit pickle field inventory](rdkit_molecule_pickle_fields.md): a reference
  inventory, not the schema or wire format of this CK-native archive.

No performance improvement or cross-release byte stability is claimed. The
codec regressions freeze both `ck-storage-v1` and `ck-wire-v1` molecule-schema-1
byte examples with Müsli 0.1.9. Future implementation upgrades must verify
both contracts; a library version change alone does not change the protocol or
authorize regenerating goldens.

Owner validation commands:

```bash
cargo test -p cosmolkit-io --locked --release
cargo test -p cosmolkit-model --locked --release --lib
cargo test -p cosmolkit --locked --release --features op-contracts-strict --test native_archive_v2
cargo test -p cosmolkit --locked --release --features op-contracts-strict --lib original_binary_live_tests
```

Fixed legacy byte fixtures cover raw 1/2/3, archives 1.0/1.1, and archive 1.2
canonical schemas 1/2. Rich legacy-upgrade tests additionally retain typed
properties, computed collisions, PDB metadata, coordinates and companion
checks against each actual raw version. New-format tests cover full modeled
state, sparse SGroup roles, float bits, schema defaults, field ordering,
malformed payloads and resource limits. Public tests verify unchanged APIs and
input sharing. These local regressions are not a claim of a full corpus or
workspace acceptance.
