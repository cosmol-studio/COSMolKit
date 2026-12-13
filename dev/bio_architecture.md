# BIO public objects and lightweight operations

`cosmolkit` owns the public `BioStructure` and `Protein` objects. Both expose
associated PDB/mmCIF text constructors. `Protein` is an explicit amino-acid
projection, not a lossless substitute for a mixed structural hierarchy.

`cosmolkit-bio` owns detached structure data, row/identifier types, local
validation and structural algorithms. `cosmolkit-io` owns the sole
Gemmi-aligned structural readers and writers; it returns detached data, never
public objects. Neither lower crate depends on `cosmolkit`. Public adapters
only call these owners and wrap validated results. Molecule conversion remains
a separate explicitly named IO algorithm plus the molecule runtime commit.

The public `bio` feature enables `cosmolkit-io/bio`. IO's BIO dependency,
structural PDB/mmCIF readers and CIF parser are optional behind that feature;
ordinary `io` and `serialization` do not enable them. The default public `full`
bundle includes `bio`. BIO-specific IO tests explicitly require `bio`.

## Data and sharing

The detached structure stores independent shared blocks for models, chains,
residues, atoms, entities, coordinates, connections, cis-peptides, modified
residues, helices, sheets, metadata, source state, crystal data, NCS operators
and assemblies. Input format is a copied value. There is one representation,
not a second chemistry model in the public crate. Local structure validation
checks hierarchy spans, references and coordinate alignment. Detached data may
be edited by algorithms; public objects never expose mutable data or DerefMut.

Cloning either public object shares all 16 blocks. A retained hierarchy view
continues to observe its original version after an edit. The runtime owns
copy-on-write (COW) and block installation. A single operation should
materialize each changed block at most once. Document any additional copies
required by the source algorithm or its memory bound.

| Permission | Access in the body | Storage behavior |
|---|---|---|
| `read` | Shared borrow | Keep the original block |
| `write` | Read or edit fixed-length row slices | Borrow for inspection. On first mutable access reuse unique storage or detach a shared block |
| `replace` | Borrow the original Arc and return an Arc for each declared field | Reuse the original Arc or build the final block directly |
| Omitted | No field | Keep the original block |

Direct writes must preserve row identities, parent references, lengths and
the amino-acid constraint on every exit. Use replacement for coordinated
changes to the hierarchy. For example, translation writes positions only.
A Cartesian transform also inspects atoms and requests mutable atom rows
only when an anisotropic tensor needs transformation. Selection and assembly
construct replacement sets.

Protein projection shares preserved metadata, source state, annotations,
crystal and NCS data. It drops assembly definitions, filters the hierarchy,
renumbers retained rows and assigns protein chain kinds. An already matching
hierarchy can share its rows and coordinates. When a residue ID changes,
the atom copy retains its original PDB coordinate columns and serial.

## One declaration and one implementation

The `bio_structure_ops!` declaration generates operations for both public
types. An entry names its target types, value
method, trailing-underscore in-place method, implementation, arguments and
read/write/replace fields. It generates the scoped access and replacement
types, both methods and metadata. Algorithms receive only the declared
fields. The public object's storage and installation authority stay private.

The value method clones the shared wrapper and calls the in-place method on
that snapshot. The original is unchanged on success, error or unwind.
In-place execution follows the [Molecule basic failure guarantee](operation_system_standard.md#in-place-execution-and-failure-semantics).
It edits the receiver directly. A returned error or unwinding panic can leave
completed writes visible. The receiver must remain usable and other snapshots
must remain isolated. Never retain a backup solely for rollback.

The runtime installs a complete replacement set only after the body succeeds.
With `runtime-invariants` enabled it checks the resulting structure, including
the amino-acid constraint for Protein. For replacements this check uses a
shallow candidate after direct writes and before installation. The default
build keeps compile-time permissions and COW without this extra validation.
BIO has no Molecule mapping, derived-cache or runtime access tracing duties.

Text constructors belong only in the public binding registry. Public callables
and supporting types have compiler-checked binding entries. New entries remain
experimental until explicitly reviewed. Python and JavaScript delegate edits
to the same Rust methods. When a binding retains a shared Protein owner for
existing views, it detaches the wrapper before mutation. Rust still owns
block-level COW.

## Source and format contracts

Selection copying follows pinned Gemmi `Selection::copy_selection` and
`Structure::empty_copy`. Retain source-assigned assembly and other metadata,
including chain/subchain names absent from the selected hierarchy. These names
are source metadata, not local row references; construction must not reject,
prune or rewrite them merely because selection omitted rows. A consumer needing
actual targets must resolve names and explicitly handle absence. Local row IDs,
parent/spans, entity-row references and coordinate alignment remain validated.
Accepted parents remain present even when no children match. Fields not assigned
by `empty_copy` follow its defaults; this is not whole-object cloning or the
separate Protein projection contract. This rule does not authorize assembly
expansion, symmetry calculations or an alternate validation-bypass constructor.

Preserve the pinned reader's order, options, errors, source identifiers,
metadata, coordinates, altlocs, crystal/NCS and assemblies across its declared
scope. Existing representational limits return structured errors, never
padding, truncation, aliases or guessed values. Author and label identities
remain distinct. Do not expose competing RDKit and Gemmi structural readers.
RDKit molecule compatibility follows explicit conversion after structural IO.
Structural writers cannot claim preservation of unmodeled categories; Protein
serialization must not claim lossless structural conversion. Source/performance
debts remain open independently of public API plumbing.

## Assembly and Cartesian transforms

The assembly operation targets `BioStructure` and uses Gemmi's
`transform_to_assembly` path with AddNumber, merge distance 0.2 Å and
keep_spacegroup false. It resolves generator targets on each model and
uses the first model's correspondence for annotations. The special
`unit_cell` name follows Gemmi's fallback. Named assembly expansion does
not independently expand NCS. The mmCIF operator parser retains Gemmi
0.7.5's first-group behavior on products of operator expressions.

After merging, the first surviving residue supplies the chain label. The
expanded entity table resolves the chain's entity using that label, as in
mmCIF materialization. The operation replaces only the affected blocks.

Gemmi leaves the input CONECT table unchanged when it reassigns serials.
CK consumes that table in molecule conversion, so assembly expansion projects
each edge through the operator's atom correspondence and the merge survivors.
Repeated targets within a copy retain bond order. Copies that converge on the
same directed pair contribute it once. Serial numbers are local to each
model. Ambiguous endpoints or incompatible per-model tables fail explicitly.
Metadata, modified residues and NCS remain outside the operation's access.

Individual generator operators already expose `BioTransform`. The shared
transform operation on `BioStructure` and `Protein` applies one matrix and
translation to every position, and rotates the anisotropic tensors. Generator
selection and copy creation stay with the assembly operation.

## Validation

Fixed local regressions cover both objects' constructor/projection behavior,
registry signatures, options and error sources. Runtime tests cover lazy
detachment, unique storage reuse, snapshot isolation on success and failure,
and rejection of invalid replacement sets. Compile-fail cases use real operation modules
to reject undeclared fields and direct object storage access. No corpus runner
is introduced into domain crates. Corpus comparison belongs in parity-tests.
