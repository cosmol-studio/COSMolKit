# Synthetic accessibility fragment scores

`fpscores.bin` is the unmodified RDKit model from
`Data/SA_Score/fpscores.bin` at `9fe653b88140e8474d1779a712e45ceeaaf00ce7`.
It contains the sorted fragment IDs and a score index for each ID.
The native score reads the original float32 entries.

`fpscores-legacy-f64.bin` stores the original float64 scores in the same
index order. Recover them from `Contrib/SA_Score/fpscores.pkl.gz` at
`f86b7dc9b31e2531200bbd1f54589bcbd968bb05` by applying the grouping from
`Data/SA_Score/build_fpscores_bin.py`: map each ID to its score, sort
the distinct float64 scores, and write them consecutively as little-endian
float64. At generation, each of the 705,292 ID-to-index lookups in the native
table was checked against the pickle. All 3,549 float64 slots round to the
corresponding float32 slots.

| File | SHA-256 |
| --- | --- |
| Upstream `fpscores.pkl.gz` | `10dcef9340c873e7b987924461b0af5365eb8dd96be607203debe8ddf80c1e73` |
| `fpscores.bin` | `3b93a39fc6a1902974e48046a196117169798726b8cb09032d849b89b9ec130b` |
| `fpscores-legacy-f64.bin` | `cf9520d927438f99a5f2d16fcd3d37e8978462b7bec599c300fbb496b50aa26f` |

The Contrib score follows the implementation by Peter Ertl and Greg Landrum
and the method described in [Ertl and Schuffenhauer, 2009](https://doi.org/10.1186/1758-2946-1-8).
The repository's `LICENSE` includes the notices for both variants.
