# Multiple-axis CIP inputs with sparse ring membership suffixes

The 28 CXSMILES inputs derive from the exposed synthetic two-axis cases
70, 2636, 2670, 2678, 2842, 2869 and 2870 in [CheMatic v1.3.2](https://github.com/kent-tokyo/chematic/tree/v1.3.2/benchmarks/2026-12-06-cip-multiaxis).
Each has all four CW/CCW combinations. RDKit 2026.09.3 generated the CXSMILES;
reparsing preserves both axis senses and assigned bond labels. These are
source-behavior regressions, not claims that the axes are physically stable.
The existing `cip` task compares them through its normal prepare/compare flow.
No generated reference values are stored in this fixture.
