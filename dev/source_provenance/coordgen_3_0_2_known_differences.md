# CoordGen 3.0.2 known layout differences

## Macrocycle search (2026-12-31)

CK intentionally accepts the first valid zero-penalty shape by default.
See [CoordGen 3.0.2, CoordgenMacrocycleBuilder.cpp](https://github.com/schrodinger/coordgenlibs/blob/v3.0.2/CoordgenMacrocycleBuilder.cpp#L667-L697)
and [Ameyanagi's ReShiki change](https://github.com/Ameyanagi/COSMolKit/commit/c753835e5bef582bb737c7a19819633df32dff76).
The score starts at zero and only subtracts penalties. A tie cannot replace
the chosen shape. Upstream returns from `matchPolyominoes` on zero before
incrementing the candidate counter, while the outer loop requires a score
strictly above a nonnegative threshold. Repeated perfect matches can therefore
keep generating equivalent shapes without advancing the budget.

The final coordinates can differ. A later batch with no valid shape sets
`found` to false even after an earlier perfect match. The original search
then opens the ring. The 13-membered Z/E/E regression in
`crates/cosmolkit-depict/src/coordgen/adapter.rs` exercises this case.
Set `CoordGenParams::legacy_macrocycle_search` to `true` for the old search.
This preserves the existing CK atom ordering and does not reinstate pointer
ordering. The parity adapter selects this mode for upstream comparisons.
The existing comparison exemption below is unchanged.

Local engine comparison on Linux x86-64 used 6,608 synthetic carbon rings
of sizes 10 through 22. With edges numbered from zero, place double bonds
at 0 and i (2 through floor(n/2)), optionally adding j (i+2 through n-2).
Enumerate all E/Z assignments for these edges. Legacy mode reproduced the
pre-change CK coordinate bits in all cases. Early exit changed 728 layouts,
all of which previously lost a perfect match on a later batch. Both layouts
preserved the requested double-bond sides in those 728 cases. These are
engine-level comparisons, not a full RDKit or fused-ring parity claim.

## Approved comparison boundary

On 2026-12-01 the maintainer approved exempting the parity tasks
`coordgen_2d` and `coordgen_upstream`, including reference preparation.
The existing runner reports `exempt` with this reason and does not count a
match or parity pass. Other algorithms remain subject to their existing exact
comparisons. Ordinary Rust owner regressions remain enabled.

This is a backend-wide comparison exemption. It does not claim that every
historical mismatch was individually diagnosed, or that untested behavior has
passed. Historical references and failed reports retain their original results.
No tolerance, coordinate alignment or output selection was introduced by
that exemption. The source evidence below records the original address-order
implementation and its historical comparisons.

On 2026-12-08 the maintainer approved replacing the identified address-dependent
orders with stable working-graph atom indices: atom map/set keys, clockwise
neighbor angle ties, ring-neighbor angle ties and equal-atomic-number CIP
group ties (retaining null-ghost ordering and the source reverse step). These
now use index order by default, including peptide constraints and coordinate-map
consumers. Atom maps/sets directly use AtomIndex; the address-key wrapper is
removed. Atom storage is Vec<Atom>, with index-based relationships preserved
across vector growth, rather than one Box allocation per atom. No new
parameter, layout algorithm or binding adaptation is introduced. The existing
comparison exemption is unchanged; historical results below are not results of
this ordering adjustment.

## Source and first divergent state

The source baseline is RDKit 2026.09.2 at
`f86b7dc9b31e2531200bbd1f54589bcbd968bb05` and
`schrodinger/coordgenlibs` v3.0.2, archive SHA-256
`f67697434f7fec03bca150a6d84ea0e8409f6ec49d5aab43badc5833098ff4e3`.
The observed wheel library is `libRDKitcoordgen-cd7158a6.so.1`, SHA-256
`e54bc1080a7df41e06eb3a3ce80387ce7350718657acd0ec61473e6216c3becf`.

Two upstream ordering rules expose real heap addresses:

- `sketcherMinimizerAtom.cpp::clockwiseOrderedNeighbors` sorts
  `pair<float, Atom*>`; equal angles fall through to pointer order. Ring-neighbor
  sorting has the same kind of tie. An earlier diagnostic excluded only actual
  equal-angle events; it was not a formal test exemption.
- `CoordgenMinimizer.cpp::getFourConsecutiveAtomsThatMatchSequence` traverses
  `std::set<Atom*>`. Its order determines the peptide EZ constraint sequence.
  `scoreClashes` scores these constraints repeatedly, accumulating atom forces.
  A one-bit force difference can survive into `run()` and change final geometry.

The latter effect also occurs without equal-angle events. It is not a random
seed difference. Replaying identical ordered inputs through Rust and the
original C++ scorers gives identical bits.

## Located counterexamples

After excluding equal-angle events in one diagnostic capture, 62,770 of 62,780
retained profile cells matched; ten differences remained across these inputs:

| Original 5k index | Profiles | Located cause |
|---|---|---|
| 1523 | 0, 5, 9, 12 | Peptide constraint order; first changed root force at atom 31, clash call 25. |
| 2190 | 1, 2, 4, 6, 9 | Peptide constraint order and carried force; profile 6 additionally follows the adapter rule below. |
| 2966 | 2 | Peptide constraint order; first changed root force at atom 52, clash call 137. |

Indices and clash-call numbers in the text are respectively zero-based and
one-based. The original full 5k run remains 63,369 matching cells and 1,631
differences out of 65,000; the conditional experiment does not replace it.

Nine profile pairs have capture of both original reference and CK payloads,
followed by exact original-ELF scorer and unchanged Rust optimizer replay.
Both trajectories share search state, clash-input coordinates, initial optimizer
coordinates and ordered optimizer interactions. Changing only the carried force
computed from the two observed EZ orders reproduces both final vectors.
For example, 1523/default first differs at atom 31 Y force
`c30700a3` versus `c30700a4`; 2966/profile 2 at atom 52 X force
`45007044` versus `45007043`.

For 2190/profile 6, all eight observed native calls produced the old CK payload;
the old reference execution was not directly observed. Its effective engine
input equals profile 4. The map key 47 does not refer to any of its 40 atoms,
so RDKit `External/CoordGen/CoordGen.h:103–118` changes no atom. The nonempty map
still disables centering at lines 188–198. Applying the source adapter's
binary32 promotion and division by 50, without centering, to both validated
profile-4 source trajectories reproduces all 40 old expected/actual coordinate
pairs bit-for-bit; discrete molecular state and metadata also match.

The source inputs are:

```text
1523 NC[C@H](O)C[C@@H]1NC(=O)[C@@H](N)Cc2cc(ccc2O)-c2ccc(O)c(c2)[C@@H](O)[C@@H](C(=O)NC(CCCN=C(N)N)C(=O)N[C@@H](CO)C(=O)O)NC1=O
2190 C=CC(C)(C)N1c2ccccc2[C@@]2(O)C[C@H]3C(=O)N4/C=C\C(C)(C)c5[nH]c6ccccc6c5[C@H](O)[C@H]4C(=O)N3[C@@H]12
2966 C/C=C\c1cccnc1/C=C/C(=O)N[C@@H]1C(=O)N[C@@H](C)C(=O)N[C@@H](C(C)C(=O)O)C(=O)NCC(=O)N[C@@H]([C@@H](O)c2ccccc2)C(=O)N2CCC[C@H]2C(=O)N[C@@H]([C@@H](O)c2ccc(OC)cc2)C(=O)N[C@H](Cc2c[nH]c3ccccc23)C(=O)N[C@@H](O)C(=O)N[C@H](CC(C)C)C(=O)N[C@H]([C@@H](O)C(C)C)C(=O)N[C@@H]1C
```

Detailed diagnostic receipts are under
`target/coordgen-port-validation/remaining-trace/`, summarized by
`remaining-ten-causal-summary.json` (SHA-256 `f2c7d0d847487a478cdd2c5860c41e06454eff3aaed7774fffacb266505edb80`).
The execution record is `dev/plans/coordgen_3_0_2.md`. These diagnostics do not
establish acceptance of other full-corpus differences.
