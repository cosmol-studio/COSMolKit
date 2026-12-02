//! GraphDescriptors.py at RDKit f86b7dc9b31e2531200bbd1f54589bcbd968bb05.

use std::{collections::HashMap, fmt::Write, hash::Hash};

use cosmolkit_core::{DenseMatrix, MatrixError, TopologicalDistanceMatrixParams};
use cosmolkit_model::{Bond, TopologyBlock};

use crate::reference_math;

mod numpy_sort;

/// Choice of signed-zero semantics for Bertz distance symmetry classes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum BertzMethod {
    /// Preserve the pinned RDKit/NumPy sorting and signed-zero formatting.
    RdkitCompatible,
    /// Treat both signs of exact zero as the same distance (the default).
    #[default]
    NormalizeSignedZero,
}

/// Failure computing a graph complexity descriptor.
#[derive(Debug, thiserror::Error)]
pub enum GraphComplexityError {
    /// The matrix has the wrong number of rows, or a row has the wrong width.
    #[error("distance matrix {row:?}: length {actual} does not match atom count {expected}")]
    InvalidDistanceMatrixShape {
        /// Index of the invalid row, or None when the overall row count differs.
        row: Option<usize>,
        actual: usize,
        expected: usize,
    },
    /// BalabanJ requires a nonempty graph.
    #[error("BalabanJ cannot sum the distance matrix of an empty graph")]
    EmptyBalabanGraph,
    /// BertzCT's connection weights sum to zero, outside the domain of log.
    #[error("BertzCT connection weights sum to zero")]
    ZeroBertzConnections,
    /// A detached bond points outside the atom rows.
    #[error("bond {bond} points to atom {atom}, outside {atom_count} atoms")]
    InvalidBondEndpoint {
        bond: usize,
        atom: usize,
        atom_count: usize,
    },
    #[error("{0}")]
    Matrix(#[from] MatrixError),
}

enum Distances<'a> {
    Supplied(&'a [Vec<f64>]),
    Computed(DenseMatrix),
}

impl Distances<'_> {
    fn row(&self, index: usize) -> &[f64] {
        match self {
            Self::Supplied(rows) => &rows[index],
            Self::Computed(matrix) => {
                let size = matrix.dimension();
                &matrix.values()[index * size..(index + 1) * size]
            }
        }
    }
}

fn validate_shape(rows: Option<&[Vec<f64>]>, expected: usize) -> Result<(), GraphComplexityError> {
    let Some(rows) = rows else { return Ok(()) };
    if rows.len() != expected {
        return Err(GraphComplexityError::InvalidDistanceMatrixShape {
            row: None,
            actual: rows.len(),
            expected,
        });
    }
    if let Some((row, values)) = rows
        .iter()
        .enumerate()
        .find(|(_, row)| row.len() != expected)
    {
        return Err(GraphComplexityError::InvalidDistanceMatrixShape {
            row: Some(row),
            actual: values.len(),
            expected,
        });
    }
    Ok(())
}

fn resolve_distances<'a>(
    graph: &TopologyBlock,
    rows: Option<&'a [Vec<f64>]>,
    use_bond_order: bool,
) -> Result<Distances<'a>, MatrixError> {
    if let Some(rows) = rows {
        return Ok(Distances::Supplied(rows));
    }
    let params = TopologicalDistanceMatrixParams {
        use_bond_order,
        ..Default::default()
    };
    cosmolkit_core::topological_distance_matrix(graph, &params).map(Distances::Computed)
}

fn validate_endpoints(graph: &TopologyBlock) -> Result<(), GraphComplexityError> {
    let atom_count = graph.atoms.len();
    for bond in &graph.bonds {
        for atom in [bond.begin().index(), bond.end().index()] {
            if atom >= atom_count {
                return Err(GraphComplexityError::InvalidBondEndpoint {
                    bond: bond.id().index(),
                    atom,
                    atom_count,
                });
            }
        }
    }
    Ok(())
}

/// Balaban's J using bond-order distances or a caller-supplied matrix.
/// With force enabled, ignore the supplied matrix.
pub fn balaban_j(
    graph: &TopologyBlock,
    distance_matrix: Option<&[Vec<f64>]>,
    force: bool,
) -> Result<f64, GraphComplexityError> {
    let atoms = graph.atoms.len();
    let distance_matrix = distance_matrix.filter(|_| !force);
    validate_shape(distance_matrix, atoms)?;
    if atoms == 0 {
        return Err(GraphComplexityError::EmptyBalabanGraph);
    }
    validate_endpoints(graph)?;

    let distances = resolve_distances(graph, distance_matrix, true)?;
    // RDKit❗✔️: def _VertexDegrees(mat, onlyOnes=0):
    // RDKit❗✔️:     res = sum(mat)
    // Python's built-in sum adds successive arrays, producing column sums.
    let mut degrees = vec![0.0; atoms];
    for i in 0..atoms {
        for (degree, &distance) in degrees.iter_mut().zip(distances.row(i)) {
            *degree += distance;
        }
    }

    // RDKit❗🔝: s = _VertexDegrees(dMat)
    // RDKit❗🔝: q = _NumAdjacencies(mol, dMat)
    // RDKit❗🔝: n = mol.GetNumAtoms()
    // RDKit❗🔝: mu = q - n + 1
    // RDKit❗🔝: for i in range(nS):
    // RDKit❗🔝:   si = s[i]
    // RDKit❗🔝:   for j in range(i, nS):
    // RDKit❗🔝:     if adjMat[i, j] == 1:
    // RDKit❗🔝:       sum_ += 1. / numpy.sqrt(si * s[j])
    // Visit the same upper-triangular entries in atom order without allocating
    // another dense matrix. The calculation depends on the bond graph, not on
    // whether an entry in the supplied distance matrix happens to be one.
    let mut edges: Vec<_> = graph
        .bonds
        .iter()
        .map(|bond| {
            let (i, j) = (bond.begin().index(), bond.end().index());
            (i.min(j), i.max(j))
        })
        .collect();
    edges.sort_unstable();
    edges.dedup();
    let sum = edges.into_iter().fold(0.0, |sum, (i, j)| {
        sum + 1.0 / (degrees[i] * degrees[j]).sqrt()
    });
    let bonds = graph.bonds.len() as f64;
    let denominator = bonds - atoms as f64 + 2.0;

    // RDKit❗✔️: if mu + 1 != 0:
    // RDKit❗✔️:   J = float(q) / float(mu + 1) * sum_
    // RDKit❗✔️: else:
    // RDKit❗✔️:   J = 0
    Ok(if denominator != 0.0 {
        bonds / denominator * sum
    } else {
        0.0
    })
}

/// Bertz complexity using bond-order distances when forced, ordinary
/// distances otherwise, or an explicitly supplied unforced matrix.
/// Exact zeros share a symmetry key regardless of sign.
pub fn bertz_ct(
    graph: &TopologyBlock,
    cutoff: isize,
    distance_matrix: Option<&[Vec<f64>]>,
    force: bool,
) -> Result<f64, GraphComplexityError> {
    bertz_ct_with_method(
        graph,
        cutoff,
        distance_matrix,
        force,
        BertzMethod::default(),
    )
}

/// Bertz complexity with explicit symmetry-key semantics.
/// The compatible path follows the fixed NumPy X86_V3 value sort rather than
/// substituting a stable sort for its equivalent-key behavior.
pub fn bertz_ct_with_method(
    graph: &TopologyBlock,
    cutoff: isize,
    distance_matrix: Option<&[Vec<f64>]>,
    force: bool,
    method: BertzMethod,
) -> Result<f64, GraphComplexityError> {
    let atoms = graph.atoms.len();
    let distance_matrix = distance_matrix.filter(|_| !force);
    validate_shape(distance_matrix, atoms)?;
    if atoms < 2 {
        return Ok(0.0);
    }
    validate_endpoints(graph)?;

    // RDKit❗✔️: dMat = Chem.GetDistanceMatrix(mol, useBO=False, useAtomWts=False, force=True)
    // RDKit❗✔️: bdMat = Chem.GetDistanceMatrix(mol, useBO=True, useAtomWts=False, force=True, prefix="Balaban")
    // Derive the distance kind from this call, without sharing BalabanJ's
    // adjacency matrix as RDKit does through mol._adjMat.
    let distances = resolve_distances(graph, distance_matrix, force)?;
    let classes = symmetry_classes(&distances, atoms, cutoff, method);
    let neighbors = ordered_neighbors(graph)?;

    let mut atom_counts = OrderedCounts::default();
    let mut connections = OrderedCounts::default();
    for (i, atom) in graph.atoms.iter().enumerate() {
        atom_counts.add(atom.atomic_number(), 1.0);
        let class = classes[i];
        for (position, &(j, order)) in neighbors[i].iter().enumerate() {
            let neighbor = classes[j];
            // RDKit❗✔️: if (bond_i_order > 1) and (neighbor_iIdx > atomIdx):
            // RDKit❗✔️:   numConnections = bond_i_order * (bond_i_order - 1) / 2
            // RDKit❗✔️:   connectionKey = (min(hingeAtomClass, NiClass), max(hingeAtomClass, NiClass))
            if order > 1.0 && j > i {
                connections.add(
                    Connection::Multiple(class.min(neighbor), class.max(neighbor)),
                    order * (order - 1.0) / 2.0,
                );
            }

            // RDKit❗✔️: for j in range(i + 1, numNeighbors):
            // RDKit❗✔️:   numConnections = bond_i_order * bond_j_order
            // RDKit❗✔️:   connectionKey = (min(NiClass, NjClass), hingeAtomClass, max(NiClass, NjClass))
            for &(k, other_order) in &neighbors[i][position + 1..] {
                let other = classes[k];
                connections.add(
                    Connection::Angle(neighbor.min(other), class, neighbor.max(other)),
                    order * other_order,
                );
            }
        }
    }

    // RDKit❗✔️: if not connectionDict:
    // RDKit❗✔️:   connectionDict = {'a': 1}
    let values = if connections.values.is_empty() {
        &[1.0][..]
    } else {
        connections.values.as_slice()
    };
    // A sum of small dyadic weights (multiples of 1/8) is exact for a
    // graph small enough to materialize the distance matrix.
    let total: f64 = values.iter().sum();
    if total == 0.0 {
        return Err(GraphComplexityError::ZeroBertzConnections);
    }

    // RDKit❗✔️: connectionIE = totConnections * (entropy.InfoEntropy(numpy.array(connectionList, float)) +
    // RDKit❗✔️:                                  math.log(totConnections) / _log2val)
    // RDKit❗✔️: atomTypeIE = numAtoms * entropy.InfoEntropy(numpy.array(atomTypeList, float))
    // RDKit❗✔️: return atomTypeIE + connectionIE
    let connection_entropy =
        total * (info_entropy(values) + reference_math::ln(total) / std::f64::consts::LN_2);
    Ok(atoms as f64 * info_entropy(&atom_counts.values) + connection_entropy)
}

#[derive(Debug, PartialEq, Eq, Hash)]
enum Connection {
    Multiple(usize, usize),
    Angle(usize, usize, usize),
}

/// Preserve Python dict insertion order for the floating-point reductions.
struct OrderedCounts<K> {
    indices: HashMap<K, usize>,
    values: Vec<f64>,
}

impl<K: Eq + Hash> Default for OrderedCounts<K> {
    fn default() -> Self {
        Self {
            indices: HashMap::new(),
            values: Vec::new(),
        }
    }
}

impl<K: Eq + Hash> OrderedCounts<K> {
    fn add(&mut self, key: K, amount: f64) {
        let index = *self.indices.entry(key).or_insert(self.values.len());
        if index == self.values.len() {
            self.values.push(amount);
        } else {
            self.values[index] += amount;
        }
    }
}

fn ordered_neighbors(graph: &TopologyBlock) -> Result<Vec<Vec<(usize, f64)>>, MatrixError> {
    let mut neighbors = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let i = bond.begin().index();
        let j = bond.end().index();
        let order = bertz_bond_order(bond)?;
        neighbors[i].push((j, order));
        neighbors[j].push((i, order));
    }
    for row in &mut neighbors {
        // For a repeated endpoint pair, RDKit uses the last bond's order but
        // visits the neighbor once. Stable ordering preserves that last value.
        row.sort_by_key(|&(neighbor, _)| neighbor);
        row.reverse();
        row.dedup_by_key(|entry| entry.0);
        row.reverse();
    }
    Ok(neighbors)
}

fn bertz_bond_order(bond: &Bond) -> Result<f64, MatrixError> {
    // RDKit❗✔️: if not aBond.GetIsAromatic():
    // RDKit❗✔️:   bondDict[(atom1, atom2)] = aBond.GetBondTypeAsDouble()
    // RDKit❗✔️: else:
    // RDKit❗✔️:   # mark Kekulized systems as aromatic
    // RDKit❗✔️:   bondDict[(atom1, atom2)] = 1.5
    if bond.is_aromatic() {
        Ok(1.5)
    } else {
        cosmolkit_core::bond_type_as_double(bond.order()).map_err(|_| {
            MatrixError::UnsupportedBondOrder {
                bond: bond.id(),
                order: bond.order(),
            }
        })
    }
}

fn symmetry_classes(
    distances: &Distances<'_>,
    atoms: usize,
    cutoff: isize,
    method: BertzMethod,
) -> Vec<usize> {
    let columns = if cutoff < 0 {
        atoms.saturating_sub(cutoff.unsigned_abs())
    } else {
        atoms.min(cutoff as usize)
    };

    // RDKit❗✔️: sortedRows = numpy.sort(bdMat, axis=1)[:numAtoms, :cutoff]
    // RDKit❗✔️: rowFmt = '%.4f,' * sortedRows.shape[1]
    // RDKit❗✔️: symList[i] = keysSeen.setdefault(rowFmt % tuple(row), len(keysSeen)) + 1
    let mut keys = HashMap::new();
    let mut sorted = Vec::with_capacity(atoms);
    (0..atoms)
        .map(|i| {
            sorted.clear();
            sorted.extend_from_slice(distances.row(i));
            match method {
                BertzMethod::RdkitCompatible => numpy_sort::sort(&mut sorted),
                BertzMethod::NormalizeSignedZero => {
                    sorted.sort_by(|left, right| match (left.is_nan(), right.is_nan()) {
                        (true, true) => std::cmp::Ordering::Equal,
                        (true, false) => std::cmp::Ordering::Greater,
                        (false, true) => std::cmp::Ordering::Less,
                        (false, false) => left.partial_cmp(right).expect("NaNs handled"),
                    });
                }
            }
            let mut pattern = String::new();
            for &distance in &sorted[..columns] {
                // A zero distance has one key; preserve the sign of nonzero
                // distances even when their formatted value rounds to zero.
                let distance = if method == BertzMethod::NormalizeSignedZero && distance == 0.0 {
                    0.0
                } else {
                    distance
                };
                write!(pattern, "{distance:.4},").expect("formatting to String is infallible");
            }
            let next = keys.len();
            *keys.entry(pattern).or_insert(next)
        })
        .collect()
}

#[cfg(test)]
mod method_tests {
    use super::*;
    use crate::original_condition_fixture::Fixture;

    #[test]
    fn default_normalizes_zero_while_compatible_reproduces_the_reference() {
        let fixture = Fixture::from_smiles("CCCC");
        let mut rows = vec![vec![0.0; 4]; 4];
        rows[0][1] = -0.0;
        rows[1][0] = -0.0;
        assert_eq!(BertzMethod::default(), BertzMethod::NormalizeSignedZero);
        for cutoff in [1, 100] {
            assert_eq!(
                bertz_ct(&fixture.topology, cutoff, Some(&rows), false).unwrap(),
                2.0
            );
            assert_eq!(
                bertz_ct_with_method(
                    &fixture.topology,
                    cutoff,
                    Some(&rows),
                    false,
                    BertzMethod::RdkitCompatible,
                )
                .unwrap(),
                4.0
            );
        }
        // Positive computed distances need no normalization and retain exact parity.
        assert_eq!(
            bertz_ct(&fixture.topology, 100, None, true)
                .unwrap()
                .to_bits(),
            bertz_ct_with_method(
                &fixture.topology,
                100,
                None,
                true,
                BertzMethod::RdkitCompatible
            )
            .unwrap()
            .to_bits()
        );
    }

    #[test]
    fn numpy_value_network_and_constant_partition_keep_the_source_zero_bits() {
        // Fixed NumPy 2.5.3 X86_V3 results. A stable Rust sort would preserve
        // the negative zero for every length, unlike the source SIMD network.
        for (length, negative_index) in [
            (4, Some(1)),
            (8, None),
            (64, None),
            (65, Some(1)),
            (96, Some(1)),
            (128, Some(1)),
        ] {
            let mut row = vec![0.0; length];
            row[1] = -0.0;
            numpy_sort::sort(&mut row);
            for (i, value) in row.into_iter().enumerate() {
                assert_eq!(
                    value.to_bits(),
                    if Some(i) == negative_index {
                        (-0.0_f64).to_bits()
                    } else {
                        0.0_f64.to_bits()
                    },
                    "length {length}, column {i}"
                );
            }
        }
    }
}

fn info_entropy(counts: &[f64]) -> f64 {
    // InfoGainFuncs.h:
    // RDKit❗✔️: template <class T>
    // RDKit❗✔️: double InfoEntropy(T *tPtr, long int dim) {
    // RDKit❗✔️:   int i;
    // RDKit❗✔️:   T nInstances = 0;
    // RDKit❗✔️:   double accum = 0.0, d;
    // RDKit❗✔️:   for (i = 0; i < dim; i++) {
    // RDKit❗✔️:     nInstances += tPtr[i];
    // RDKit❗✔️:   }
    let total: f64 = counts.iter().sum();
    let mut accum = 0.0;
    // RDKit❗✔️:   if (nInstances != 0) {
    // RDKit❗✔️:     for (i = 0; i < dim; i++) {
    // RDKit❗✔️:       d = (double)tPtr[i] / nInstances;
    // RDKit❗✔️:       if (d != 0) {
    // RDKit❗✔️:         accum += -d * log(d);
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return accum / log(2.0);
    if total != 0.0 {
        for &count in counts {
            let p = count / total;
            if p != 0.0 {
                accum += -p * reference_math::ln(p);
            }
        }
    }
    accum / std::f64::consts::LN_2
}
