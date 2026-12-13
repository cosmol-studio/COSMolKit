# Parity tests

Prepare references once, then compare COSMolKit through Cargo. Run from the
repository root with the development `.venv` installed (RDKit **2026.09.3**
and Gemmi **0.7.5** for BIO). CCD comparisons additionally use Biotite
**2.0.0** and PDBe CCDUtils **2.0.1** on the pinned Python 3.13 environment.
All descriptor references come from this same
RDKit Python environment.

All reference generation uses the NumPy/OpenBLAS binary identity recorded in
[`testdata/reference/rdkit.json`](../testdata/reference/rdkit.json): Haswell,
one numerical thread, and NumPy `X86_V3` dispatch (AVX-512 paths disabled).
Preparation verifies the loaded implementation in the parent and workers;
a different backend or incompatible host fails explicitly. Generation needs
the locked reference wheel and an AVX2/FMA-capable host. No extra CLI flags
are required. Old generations remain historical; their identities do not
match this fixed backend.

```bash
cargo run -p cosmolkit-parity-tests --profile dev-test --features cosmolkit/op-contracts-strict -- prepare --corpus smiles_small --threads 32
cargo test -p cosmolkit-parity-tests --profile dev-test --features cosmolkit/op-contracts-strict --test corpus -- --corpus smiles_small --threads 32
```

Both commands default to `full`. `dev-test` is optimized; `--release` also works.
Comparison never generates references. Repeating `prepare` reuses matching
references without starting Python. Use the same selection and parameters in
both commands; changing the worker count does not invalidate references.

## Select work

Append these options to **both** commands:

| Selection | Arguments |
|---|---|
| One task | `--task fingerprint_morgan` |
| Several tasks | `--task cip,valence` |
| A family | `--suite fingerprints` |
| InChI on 5,000 bundled inputs | `--suite inchi --corpus smiles_5000` |
| Full wwPDB CCD annual snapshot | `--corpus ccd_20260101` |
| Several families | `--suite cip,valence,rings` |
| Fixed special regressions | `--suite special` |
| First 5,000 records of a file | `--corpus /data/chembl37.smi --limit 5000` |
| Next 5,000 records | `--corpus /data/chembl37.smi --offset 5000 --limit 5000` |
| Additional deterministic parameter samples | `--random-profiles 4 --seed 20260306` |
| Explicit complete profiles | `--profiles /path/to/profiles.json` |

List exact task and family names:

```bash
cargo run -p cosmolkit-parity-tests --profile dev-test -- list
```

A positional task name also works: `cargo test ... --test corpus -- cip`.
This target has a custom harness: options after `--` belong to the runner, not
to Cargo/libtest. Unknown names, empty selections and zero workers fail.

Profile JSON maps task names to nonempty arrays of complete parameter objects,
for example `{"valence":[{"recalculate":true}]}`. Default matrices remain
explicit in the corresponding Rust task module. Random sampling adds profiles
to those matrices; fixed special-regression recipes are not randomized.

## Inputs and results

The `r_brics` suite uses the regular rules from [BiomedSciAI/r-BRICS at
03938c2](https://github.com/BiomedSciAI/r-BRICS/tree/03938c2fd0f16abfcb7c197d4544a23c86a4b530)
with the pinned RDKit wheel. The upstream `rBRICS_public.py` in `tools/upstream/r_brics/`
(SHA-256 `cdf46dc3652702b12eb7910e5a47c2ee4c0605d67291bd8f672cad54e4ca6617`)
is used only during reference preparation. Compare ordered sites, the cut graph
(original atom indices and dummy isotope labels, independent of dummy insertion
order), and unique terminal SMILES. `BreakrBRICSBonds` receives the explicit
match iterator even for an empty selection. The separate `reBRICS` post-pass
is not part of this suite.

InChI generation rejections compare the generation stage and exact engine
return code (2: error, 3: fatal), only with an empty identifier. They count as
matching source errors, not successful identifiers. Unknown failures remain
failures; successful identifiers, keys and readback state stay bit-exact.
The InChI-only `inchi-generation-status-v1` reference contract requires its
three references to be prepared once; other tasks retain their cache keys.

`testdata/corpora/*.smi` contains SMILES inputs. A bare corpus name selects that
directory; an explicit path accepts any SMILES file. Blank/comment lines are
ignored; the first whitespace-delimited field is the SMILES. Offsets and limits
count input records, not physical lines.

Molecular JSONL inputs may use explicit records such as `{"smiles":""}` to
retain an empty molecule. The bundled `testdata/corpora/descriptor_foundations.jsonl`
retains the descriptor boundary inputs. Select the ordinary descriptor tasks
with the same prepare and Cargo comparison commands as other molecular inputs.

The `bertz_ct` task explicitly selects `BertzMethod::RdkitCompatible` on CK.
The public default, `NormalizeSignedZero`, is the separately approved improved
mode. Reference results are not normalized: signed zero and every non-NaN
result continue to use the existing exact comparison.

Use `--task fragment_counts` with `--corpus smiles_small` and then with
`--corpus fragment_descriptors`. The latter contains 15 hand-written SMILES
for patterns with no positive example in the small corpus. Together they
exercise all 85 RDKit fragment descriptors in both uniqueness modes. The
reference calls the named functions in `rdkit.Chem.Fragments`.

`--suite standardization` compares atom and bond state after RDKit's default
LargestFragmentChooser and FragmentRemover on each corpus molecule. The fixed
`--task fragment_policy_cases` also records the surviving source atom indices
as ordinary atom properties (atom-map labels would affect ranking). Its recipes
select explicit hydrogen handling, value or in-place calls, ordered SMARTS rules,
and all-match behavior. For unsanitized inputs, `update_property_cache: true`
requests a non-strict valence update before the call. Omit it to test the
unprepared input. Only the value-returning chooser sanitizes the product.
Custom rules with the default remover flags use RDKit's ordered `fragmentData`
vector; an explicit empty custom list remains distinct from the built-in
catalog. The pinned Python binding exposes non-default custom flags only through
the stream reader. RDKit uses rule names only in removal logs, so the adapter
uses safe labels, including for unnamed rules that the JSON reader would skip.
The stream path accepts printable ASCII patterns with no whitespace that fit
in one 511-byte record. Neither adapter can pass an empty SMARTS unchanged.
An unrepresentable fixture is an adapter failure; it does not count as an
expected chemical rejection or restrict COSMolKit inputs.

The standardization suite also compares the built-in Reionizer and default
Uncharger over the selected corpus. `--task charge_policy_cases` covers
ordered acid competition, charge corrections, force/protonation-only and
canonical-order options, graph hydrogens, and SMILES/MOL inputs with differing
preparation. Its atom-indexed output includes cached explicit valence, implicit
hydrogens, total hydrogens and valence, and stored CIP labels where present.
Strict valence failures count as matched errors only when the exception kind,
message and atom-indexed receiver state agree. The value-returning call leaves
the receiver unchanged; the in-place call can leave partial edits. Malformed
MOL inputs are compared as parse rejections, before either policy runs.

The same suite compares metal disconnection, functional-group normalization,
cleanup, fragment parent and charge parent in both value and in-place forms.
Both whole-molecule normalization calls use RDKit's `NormalizeInPlace` as
their reference; `normalize_by_fragment` compares the value-only operation to
`Normalize`. Both parent tasks run with and without preliminary standardization.

Use `--task disconnect_metals --corpus standardization_metal_valence` to
exercise dative bond cuts that fail the subsequent valence check. For these
failures, the exception class, atom index and message must match. The runner
also compares the value call's source and the in-place receiver after failure:
atom and bond rows, cached valence and CIP labels, ring count or its absence,
and the stored stereo-completion and SMILES output-order properties.

`--task pains --corpus smiles_5000` compares all 480 PAINS rules, their exact
family/name/order and first atom mappings, with ordinary/explicit hydrogen inputs
and empty, reversed and repeated family selections. `--task pains_upstream` uses
[930 upstream witness recipes](testdata/special/pains_upstream.md) through the same
prepare/Cargo flow. Reference generation uses RDKit Python's FilterCatalog.

BIO and the special groups use their complete bundled JSONL construction
recipes under `testdata/bio/` and `testdata/special/`. They run independently of
the selected SMILES range. For a custom fixed-input selection, use exactly one
`--task` with `--corpus /path/to/cases.jsonl`; offset/limit then apply to that file.
Recipes specify molecular inputs, coordinates and options; the reference
implementations provide the expected chemical outputs.

`--task bio_assembly` expands four synthetic mmCIF inputs with
Gemmi's `transform_to_assembly` and `HowToNameCopiedChain.AddNumber`.
They exercise multiple models, subchain selection, special-position merging,
tensor rotation and unit-cell expansion. Comparisons include coordinates
before writer rounding, entity assignments and complete atom addresses.
Each JSONL row provides `case`, `assembly` and `text`. The Rust BIO conversion
tests cover CK's serial remapping for PDB CONECT records.

`--task ccd_cases` covers 55 fixed selections of synthetic CCD text. Each row
selects an original block and one projection. The two inputs missing coordinate
columns are run both with and without sanitization using the existing process
isolation. A native crash supplies no reference value and cannot count as a
match. Structural warnings, conversion diagnostics and sanitization status are
part of the compared output even when the reader returns a molecule.

The `bio` suite runs `ccd_entry`, `ccd_component`, `ccd_molecule`
and `ccd_molecule_sanitized` on AL, ATP and MSE by default. These three
unaltered text blocks in `testdata/bio/ccd.jsonl` are from the
[wwPDB CCD](https://www.wwpdb.org/data/ccd), 2026-12-05 snapshot (CC0).
The source `components.cif` SHA-256 is
`b41217d67c33edb564b432a252f7d45e4e1af4c96bc7c2aac52eca5fa6d6a89b`.

### Full CCD audit

Select the [wwPDB annual snapshot](https://www.wwpdb.org/ftp/pdb-ftp-sites)
of 2026-01-01 explicitly. The following commands run all four dictionary
tasks on 48,965 components using the reference versions above.

```bash
cargo run -p cosmolkit-parity-tests --profile dev-test --features cosmolkit/op-contracts-strict -- prepare --corpus ccd_20260101 --threads 32
cargo test -p cosmolkit-parity-tests --profile dev-test --features cosmolkit/op-contracts-strict --test corpus -- --corpus ccd_20260101 --threads 32
```

Use the same `--task`, `--offset` and `--limit` in both commands to restrict
the selection. The first `prepare` downloads `components.cif.gz` from PDBj
or RCSB using the URLs and SHA-256 pins in `testdata/bio/ccd_20260101.json`.
It verifies the archive, decompressed bytes, record count and JSONL checksum
before publishing the input. Both files stay in the Git-ignored directory
`parity-tests/cache/ccd_20260101/` across Cargo cleans.

The single JSONL shard retains all blocks in file order. Each row contains
`id`, the exact `block` name and `text` with the complete original block,
including its header. Both stages check the entire JSONL checksum before
selecting rows. Only `prepare` can repair the input, reusing the compressed
archive when valid. Comparison runs offline with the standard exact-value
and error rules. Each run's `reports/run-*/manifest.json` records the
snapshot, selection, Git revision and tracked diff digest when available,
executable, preparation tool and dependency lock digests, reference identities
and checksums of the reference manifests, summaries and difference reports.

For an independent local JSONL file, select one task and pass
`--corpus path/to/components.jsonl` to both commands.

For `ccd_component`, `--random-profiles` samples without replacement from
the seven additional combinations of `use_ideal_coord`, `allow_missing_coord`
and `filter_by_block`. The last switch supplies the selected block name as
Biotite's `res_name` on both sides. Entry lookup and the two fixed sanitization
modes run once per row regardless of the sampling count.

`--task tetrahedral_geometry` restores the historical ordered-ligand
geometry check. Prepare uses RDKit ETKDGv3 with seed 42; comparison checks CK
center indices and `det(ligand0-center, ligand1-center, ligand2-center) > 1e-8`
against those independent coordinates, through scalar and batch APIs. Its 30
inputs exclude `historical_23`, whose reference embedding failed. This is
a handedness predicate, not a tolerance on coordinate equality. Failed reference
embedding remains a reported unavailable comparison, never a pass.

Generated references live in ignored `expected/v1/<identity>/`; streamed reports
live in ignored `reports/run-*/`. Summaries distinguish matching values,
matching source-defined errors, differences, native crashes, undefined outcomes
and timeouts. Worker timeouts and embedding's explicit `EXCEEDED_TIMEOUT` counts
on either side are recorded separately: neither failures nor matches, even when
both sides time out. They do not cause a failing exit; a timeout-only task is
marked `no_comparable_results`, not a parity pass. Other exceptional native
outcomes are also not parity passes. Reports retain the input, full profile and
first differing byte; large payloads retain hashes and bounded byte windows.
The reference file retains the complete expected result for reproduction.

Numeric fields are compared by their exact encoded IEEE bits, including
coordinates, energies, gradients, alignment matrices and BCUT2D eigenvalues.
Corresponding NaNs match regardless of sign, payload or quiet/signaling bits.
All other values remain bit-exact, including signed zero and infinities;
a NaN never matches a non-NaN. Stored reference bits are unchanged.
Exception wrapping may differ only
for explicitly paired native diagnostics and concrete Rust error kinds.
Declared representation projections (such as MACCS's unused zero bit and
typed property slots) are explicit in adapters/profiles, not chemical fitting.

`coordgen_2d` and `coordgen_upstream` are exempt from reference preparation
and comparison by maintainer decision. Upstream CoordGen uses atom-address
ordering that can change final coordinates. Both tasks remain listed; selecting
either emits `status: exempt` with its reason before accessing inputs or
references. An exempt-only command exits successfully without claiming a match
or parity pass. Other tasks retain the comparisons above, and local Rust
regressions still run. See [source evidence and scope](../dev/source_provenance/coordgen_3_0_2_known_differences.md).

The `inchi` suite compares exact InChI strings and both molecule-to-key and
identifier-to-key calls with default, `/FixedH` and `/SNon` options. Its
roundtrip task compares the generated identifier and every atom/bond field
used by the core state adapter after reading it with all four
`sanitize`/`remove_hs` combinations. This is a SMILES → InChI → molecule chain,
not an independent parser test using a shared external InChI input. Native
InChI calls use the existing crash/timeout isolation.
RDKit's Python reader turns sanitization exceptions into `None`; this recorded
read rejection matches CK's typed `mol_from_inchi` `SanitizeFailed` outcome.
Both diagnostics remain in the report. Internal exception fields are not
compared when the reference API does not expose them; unrelated errors do not match.

MMFF optimizers run directly on the current state. Native MMFF property
construction mutates its molecule, so energy observations prepare a temporary
copy and cannot precondition the next optimization. The optimizer profiles
record this as `optimizer_observation: isolated_queries_v1`.
UFF single optimization obtains status and energy from the same native force
field, as `FFConvenience.h::OptimizeMolecule` does; rebuilding it after minimize
is a different observation. Its profile records
`optimizer_observation: retained_optimizer_v1`.

## Execution and cache

Tasks run **serially**. `--threads N` selects N persistent native **processes**
for preparation, avoiding Python's GIL, and N Rayon workers for comparison.
Equivalent public batch APIs receive the same N: the first ten corpus inputs
use scalar APIs, and the remainder use batch. Tasks without equivalent batch
APIs run inside the selected Rayon pool. Numerical calls avoid multiplying the
outer width with uncontrolled inner pools. The 77 environment-sensitive stereo
recipes isolate each Rust call in the already-built executable; no nested Cargo.

The cache key contains the pinned reference version and numerical backend,
task, complete parameter
profiles and a checksum/count of the actual selected inputs. BIO profiles also
include Gemmi's version. It does not hash unrelated source files or depend on
thread count, timestamps or environment variables. An incompatible adapter
output change requires a new explicit result/profile identity.

Warm preflight hashes inputs once per distinct selection and reads only small
manifests and reference headers. Compressed frame checksums and the final file
checksum are verified during the one streaming comparison pass, not by loading
or rehashing the full reference first. Outputs use compact typed binary records
and fast zlib compression. Frame/record allocation limits are 128 MiB; windows
and pending jobs are bounded independently of corpus length. Native workers
compress to temporary files instead of accumulating expanded results in IPC
queues. Inputs/profiles are not expanded into millions of JSON objects.

## Framework regressions

```bash
cargo test -p cosmolkit-parity-tests --profile dev-test --features cosmolkit/op-contracts-strict --lib
.venv/bin/python -m unittest discover -s parity-tests/tools -p 'test_*.py'
```

These check selection, reproducibility, exact encoding, streaming checksums,
allocation limits, fixed-case censuses and native adapter entrypoints. Ordinary
chemistry regressions remain in their owning crates.
