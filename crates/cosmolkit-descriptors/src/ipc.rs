//! GraphDescriptors.cpp information content, RDKit 2026.09.3.
//! Copyright (C) 2001-2022 Greg Landrum and other RDKit contributors (BSD).
use crate::reference_math;
use cosmolkit_model::TopologyBlock;
use std::fmt;
mod exact;

/// Characteristic-polynomial algorithm used for molecular information content.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum IpcMethod {
    /// Preserve the pinned RDKit 2026.09.3 native Eigen expansion.
    #[default]
    RdkitCompatible,
    /// RDKit PR #9884 exact integer coefficients followed by binary64 entropy.
    ExactPolynomial,
}

/// Total information content using an explicitly selected polynomial algorithm.
pub fn ipc_with_method(topology: &TopologyBlock, method: IpcMethod) -> Result<f64, IpcError> {
    match method {
        IpcMethod::RdkitCompatible => ipc(topology),
        IpcMethod::ExactPolynomial => exact::calculate(topology, false),
    }
}

/// Average information content using an explicitly selected polynomial algorithm.
pub fn avg_ipc_with_method(topology: &TopologyBlock, method: IpcMethod) -> Result<f64, IpcError> {
    match method {
        IpcMethod::RdkitCompatible => avg_ipc(topology),
        IpcMethod::ExactPolynomial => exact::calculate(topology, true),
    }
}

/// A supplied square matrix is borrowed; entries equal to one form adjacency.
/// The native symmetric solver reads only the lower triangle, including the diagonal.
#[derive(Debug, Clone, Copy)]
pub enum IpcMatrixInput<'a> {
    /// Checked square row storage.
    Rows(&'a [Vec<f64>]),
    /// A dense square matrix in its native storage.
    Dense(&'a cosmolkit_core::DenseMatrix),
}

/// Input shape failure for an Ipc distance-matrix override.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IpcError {
    /// A matrix row count or row width did not match the molecule's atom count.
    InvalidDistanceMatrixShape {
        /// Row with the wrong width, or `None` for the overall row count/dense dimension.
        row: Option<usize>,
        /// Observed row count, width, or dense dimension.
        actual: usize,
        /// Required atom count.
        expected: usize,
    },
    /// A default topology bond referred to an atom outside the stored atom rows.
    InvalidBondEndpoint {
        /// Bond row.
        bond: usize,
        /// Endpoint name.
        endpoint: &'static str,
        /// Stored atom index.
        atom: usize,
        /// Number of stored atoms.
        atom_count: usize,
    },
    /// LAPACK returned positive INFO instead of a complete eigenvalue result.
    EigenvaluesDidNotConverge {
        /// The source routine reporting incomplete convergence.
        routine: &'static str,
        /// Original positive LAPACK INFO, with that routine's meaning.
        info: usize,
    },
    /// A numerical routine rejected its argument at the source boundary.
    InvalidNumericalArgument {
        /// Original source routine.
        routine: &'static str,
        /// One-based source argument position.
        argument: u8,
    },
    /// A checked numerical view exceeded its supplied backing storage.
    InsufficientNumericalStorage {
        /// Original source routine.
        routine: &'static str,
        /// Source matrix or vector name.
        matrix: &'static str,
        /// Minimum required number of backing elements.
        required: usize,
        /// Number of supplied backing elements.
        actual: usize,
    },
    /// Numerical dimensions exceeded the machine index range.
    NumericalDimensionOverflow,
    /// The source DLASRT fixed sorting stack could not hold another interval.
    NumericalSortingStackExhausted,
}

impl fmt::Display for IpcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDistanceMatrixShape {
                row: Some(row),
                actual,
                expected,
            } => write!(
                f,
                "Ipc distance matrix row {row} has {actual} columns; expected {expected}"
            ),
            Self::InvalidDistanceMatrixShape {
                row: None,
                actual,
                expected,
            } => write!(
                f,
                "Ipc distance matrix has dimension {actual}; expected {expected}"
            ),
            Self::InvalidBondEndpoint {
                bond,
                endpoint,
                atom,
                atom_count,
            } => write!(
                f,
                "Ipc topology bond {bond} {endpoint} endpoint {atom} is outside {atom_count} atoms"
            ),
            Self::EigenvaluesDidNotConverge { routine, info } => write!(
                f,
                "Ipc eigenvalues did not converge in {routine} (INFO={info})"
            ),
            Self::InvalidNumericalArgument { routine, argument } => {
                write!(f, "Ipc {routine} argument {argument} is invalid")
            }
            Self::InsufficientNumericalStorage {
                routine,
                matrix,
                required,
                actual,
            } => write!(
                f,
                "Ipc {routine} {matrix} requires {required} elements, got {actual}"
            ),
            Self::NumericalDimensionOverflow => {
                f.write_str("Ipc numerical dimensions overflow the index range")
            }
            Self::NumericalSortingStackExhausted => {
                f.write_str("Ipc DLASRT fixed sorting stack exhausted")
            }
        }
    }
}

impl std::error::Error for IpcError {}

/// Computes total information content from the supplied graph.
pub fn ipc(topology: &TopologyBlock) -> Result<f64, IpcError> {
    let graph = graph_from_topology(topology)?;
    information_content(&graph, false)
}

/// Computes total information content using a checked, borrowed matrix override.
pub fn ipc_with_distance_matrix(
    topology: &TopologyBlock,
    matrix: IpcMatrixInput<'_>,
) -> Result<f64, IpcError> {
    let graph = graph_from_matrix(topology.atoms.len(), matrix)?;
    information_content(&graph, false)
}

/// Computes average information content from the supplied graph.
pub fn avg_ipc(topology: &TopologyBlock) -> Result<f64, IpcError> {
    let graph = graph_from_topology(topology)?;
    information_content(&graph, true)
}

/// Computes average information content using a checked, borrowed matrix override.
pub fn avg_ipc_with_distance_matrix(
    topology: &TopologyBlock,
    matrix: IpcMatrixInput<'_>,
) -> Result<f64, IpcError> {
    let graph = graph_from_matrix(topology.atoms.len(), matrix)?;
    information_content(&graph, true)
}

struct BinaryGraph {
    dimension: usize,
    adjacency: Vec<f64>,
}

fn graph_from_topology(topology: &TopologyBlock) -> Result<BinaryGraph, IpcError> {
    // RDKit✔️🔝: dMat = Chem.GetDistanceMatrix(mol, False)
    // RDKit✔️🔝: adjMat = numpy.equal(dMat, 1)
    // Matrices.cpp, the useBO=false path:
    // RDKit✔️🔝:   } else {
    // RDKit✔️🔝:     contrib = 1.0;
    // RDKit✔️🔝:   }
    // RDKit✔️🔝:   dMat[i * nAts + j] = contrib;
    // RDKit✔️🔝:   dMat[j * nAts + i] = contrib;
    // Unit-length edges are exactly the entries at distance one: no
    // Floyd-Warshall work is needed to recover these entries. Duplicate
    // bonds assign the same entry instead of accumulating their weights.
    let dimension = topology.atoms.len();
    let mut adjacency = vec![0.0; dimension * dimension];
    for (bond_index, bond) in topology.bonds.iter().enumerate() {
        let begin = bond.begin().index();
        let end = bond.end().index();
        for (endpoint, atom) in [("begin", begin), ("end", end)] {
            if atom >= dimension {
                return Err(IpcError::InvalidBondEndpoint {
                    bond: bond_index,
                    endpoint,
                    atom,
                    atom_count: dimension,
                });
            }
        }
        adjacency[begin * dimension + end] = 1.0;
        adjacency[end * dimension + begin] = 1.0;
    }
    Ok(BinaryGraph {
        dimension,
        adjacency,
    })
}

fn graph_from_matrix(
    dimension: usize,
    matrix: IpcMatrixInput<'_>,
) -> Result<BinaryGraph, IpcError> {
    match matrix {
        IpcMatrixInput::Rows(rows) => graph_from_rows(dimension, rows.iter().map(Vec::as_slice)),
        IpcMatrixInput::Dense(matrix) => {
            graph_from_rows(dimension, matrix.values().chunks(matrix.dimension().max(1)))
        }
    }
}

fn graph_from_rows<'a>(
    dimension: usize,
    rows: impl ExactSizeIterator<Item = &'a [f64]>,
) -> Result<BinaryGraph, IpcError> {
    if rows.len() != dimension {
        return Err(IpcError::InvalidDistanceMatrixShape {
            row: None,
            actual: rows.len(),
            expected: dimension,
        });
    }
    let mut adjacency = Vec::with_capacity(dimension * dimension);
    for (row, values) in rows.enumerate() {
        if values.len() != dimension {
            return Err(IpcError::InvalidDistanceMatrixShape {
                row: Some(row),
                actual: values.len(),
                expected: dimension,
            });
        }
        // RDKit✔️✔️: adjMat = numpy.equal(dMat, 1)
        adjacency.extend(values.iter().map(|&value| f64::from(value == 1.0)));
    }
    Ok(BinaryGraph {
        dimension,
        adjacency,
    })
}

fn information_content(graph: &BinaryGraph, average: bool) -> Result<f64, IpcError> {
    // RDKit✔️✔️: double calcIpc(const ROMol &mol, bool avg, const double *distMat) {
    // RDKit✔️✔️:   const unsigned int nAts = mol.getNumAtoms();
    // RDKit✔️✔️:   // adjacency matrix from the topological distance matrix (distance == 1)
    // RDKit✔️✔️:   std::vector<double> adj(nAts * nAts, 0.0);
    // RDKit✔️✔️:   if (nAts) {
    // RDKit✔️✔️:     const double *dMat =
    // RDKit✔️✔️:         distMat ? distMat : MolOps::getDistanceMat(mol, false, false, true);
    // RDKit✔️✔️:     for (unsigned int i = 0; i < nAts * nAts; ++i) {
    // RDKit✔️✔️:       if (dMat[i] == 1.0) {
    // RDKit✔️✔️:         adj[i] = 1.0;
    // RDKit✔️✔️:       }
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   // The characteristic polynomial is expanded from the eigenvalues, with the
    // RDKit✔️✔️:   // roots multiplied in order of increasing magnitude, as in
    // RDKit✔️✔️:   // rdkit.Chem.Graphs.CharacteristicPolynomial. The Le Verrier-Faddeev-Frame
    // RDKit✔️✔️:   // recursion used before loses all precision beyond about 80 atoms.
    // RDKit✔️✔️:   auto roots = symmetricEigenvalues(std::move(adj), nAts);
    // RDKit✔️✔️:   std::sort(roots.begin(), roots.end(), [](double x, double y) {
    // RDKit✔️✔️:     return std::fabs(x) < std::fabs(y);
    // RDKit✔️✔️:   });
    // RDKit✔️✔️:   std::vector<double> cPoly{1.0};
    // RDKit✔️✔️:   cPoly.reserve(nAts + 1);
    // RDKit✔️✔️:   for (auto r : roots) {
    // RDKit✔️✔️:     cPoly.push_back(0.0);
    // RDKit✔️✔️:     for (size_t i = cPoly.size() - 1; i > 0; --i) {
    // RDKit✔️✔️:       cPoly[i] -= r * cPoly[i - 1];
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   for (auto &v : cPoly) {
    // RDKit✔️✔️:     v = std::fabs(v);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   if (avg) {
    // RDKit✔️✔️:     return RDInfoTheory::InfoEntropy(cPoly);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   double sum = 0.0;
    // RDKit✔️✔️:   for (auto v : cPoly) {
    // RDKit✔️✔️:     sum += v;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   return sum * RDInfoTheory::InfoEntropy(cPoly);
    // RDKit✔️✔️: }
    let mut coefficients = characteristic_polynomial(graph)?;
    for value in &mut coefficients {
        *value = value.abs();
    }
    let entropy = info_entropy(&coefficients);
    Ok(if average {
        entropy
    } else {
        coefficients.iter().sum::<f64>() * entropy
    })
}

fn characteristic_polynomial(graph: &BinaryGraph) -> Result<Vec<f64>, IpcError> {
    // RDKit✔️✔️:   auto roots = symmetricEigenvalues(std::move(adj), nAts);
    // RDKit✔️✔️:   std::sort(roots.begin(), roots.end(), [](double x, double y) {
    // RDKit✔️✔️:     return std::fabs(x) < std::fabs(y);
    // RDKit✔️✔️:   });
    // RDKit✔️✔️:   std::vector<double> cPoly{1.0};
    // RDKit✔️✔️:   cPoly.reserve(nAts + 1);
    // RDKit✔️✔️:   for (auto r : roots) {
    // RDKit✔️✔️:     cPoly.push_back(0.0);
    // RDKit✔️✔️:     for (size_t i = cPoly.size() - 1; i > 0; --i) {
    // RDKit✔️✔️:       cPoly[i] -= r * cPoly[i - 1];
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // The source driver always reads the lower triangle, including asymmetric
    // custom distance overrides. No symmetry guess or general solver dispatch.
    let mut roots = crate::bcut2d::eigen::eigenvalues(&graph.adjacency, graph.dimension);
    cosmolkit_core::source_sort_by(&mut roots, |left, right| left.abs() < right.abs());
    let mut polynomial = Vec::with_capacity(graph.dimension + 1);
    polynomial.push(1.0);
    for root in roots {
        polynomial.push(0.0);
        for i in (1..polynomial.len()).rev() {
            polynomial[i] -= root * polynomial[i - 1];
        }
    }
    Ok(polynomial)
}

fn info_entropy(values: &[f64]) -> f64 {
    // RDKit❗✔️: template <class T>
    // RDKit❗✔️: double InfoEntropy(const T *tPtr, long int dim) {
    // RDKit❗✔️:   int i;
    // RDKit❗✔️:   T nInstances = 0;
    // RDKit❗✔️:   double accum = 0.0, d;
    // RDKit❗✔️:   for (i = 0; i < dim; i++) {
    // RDKit❗✔️:     nInstances += tPtr[i];
    // RDKit❗✔️:   }
    // RDKit❗✔️:   if (nInstances != 0) {
    // RDKit❗✔️:     for (i = 0; i < dim; i++) {
    // RDKit❗✔️:       d = (double)tPtr[i] / nInstances;
    // RDKit❗✔️:       if (d != 0) {
    // RDKit❗✔️:         accum += -d * log(d);
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return accum / log(2.0);
    // RDKit❗✔️: }
    let mut total = 0.0;
    for &value in values {
        total += value;
    }
    if total == 0.0 {
        return 0.0;
    }

    let mut accum = 0.0;
    for &value in values {
        let probability = value / total;
        if probability != 0.0 {
            accum += -probability * reference_math::ln(probability);
        }
    }
    accum / std::f64::consts::LN_2
}

#[cfg(test)]
mod tests {
    use super::*;
    fn graph(n: usize, edges: &[(usize, usize)]) -> BinaryGraph {
        let mut adjacency = vec![0.0; n * n];
        for &(i, j) in edges {
            adjacency[i * n + j] = 1.0;
            adjacency[j * n + i] = 1.0;
        }
        BinaryGraph {
            dimension: n,
            adjacency,
        }
    }
    #[test]
    fn coefficients_follow_the_released_eigenvalue_expansion() {
        // Pinned 09.3 GraphDescriptors.cpp, Eigen 3.3.4 dynamic/lower driver.
        // Scalar source polynomial expansion retains its rounding residues.
        let triangle = characteristic_polynomial(&graph(3, &[(0, 1), (1, 2), (0, 2)])).unwrap();
        assert_eq!(
            triangle.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            [
                0x3ff0000000000000_u64,
                0x0_u64,
                0xc008000000000004_u64,
                0xc000000000000002_u64
            ]
        );
        assert_eq!(
            characteristic_polynomial(&graph(4, &[(0, 1), (2, 3)]))
                .unwrap()
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>(),
            [
                0x3ff0000000000000_u64,
                0x0_u64,
                0xbffffffffffffffc_u64,
                0x0_u64,
                0x3feffffffffffff8_u64
            ]
        );
        assert_eq!(information_content(&graph(0, &[]), false).unwrap(), 0.0);
        assert_eq!(information_content(&graph(4, &[]), true).unwrap(), 0.0);
        let edges: Vec<_> = (0..119).map(|i| (i, i + 1)).collect();
        // The target eigenvalue expansion fixes the former long-chain
        // Faddeev instability without substituting ExactPolynomial.
        assert_eq!(
            information_content(&graph(120, &edges), true)
                .unwrap()
                .to_bits(),
            0x400e12fb677b7f22_u64
        );
    }
    #[test]
    fn asymmetric_overrides_follow_the_source_lower_triangle() {
        let directed = graph_from_rows(
            2,
            [vec![0.0, 0.0], vec![1.0, 0.0]].iter().map(Vec::as_slice),
        )
        .unwrap();
        assert_eq!(
            information_content(&directed, false).unwrap().to_bits(),
            0x3ffffffffffffffe
        );
        let looped = graph_from_rows(1, [vec![1.0]].iter().map(Vec::as_slice)).unwrap();
        assert_eq!(information_content(&looped, false).unwrap(), 2.0);
        assert_eq!(information_content(&looped, true).unwrap(), 1.0);
        // Only the lower (2,0) entry survives in the symmetric solver.
        // It is an undirected pair plus an isolated vertex, not a directed cycle.
        let cycle = graph_from_rows(
            3,
            [vec![0., 1., 0.], vec![0., 0., 1.], vec![1., 0., 0.]]
                .iter()
                .map(Vec::as_slice),
        )
        .unwrap();
        assert_eq!(
            characteristic_polynomial(&cycle)
                .unwrap()
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>(),
            [
                0x3ff0000000000000_u64,
                0x0_u64,
                0xbfeffffffffffffc_u64,
                0x0_u64
            ]
        );
    }
}
