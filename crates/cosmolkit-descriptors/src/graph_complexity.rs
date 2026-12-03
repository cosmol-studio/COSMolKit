//! GraphDescriptors.cpp and its Python dispatch at RDKit 2026.09.3.

use std::{collections::HashMap, fmt::Write, hash::Hash};

use cosmolkit_core::{DenseMatrix, MatrixError, TopologicalDistanceMatrixParams};
use cosmolkit_model::{Bond, TopologyBlock};

use crate::reference_math;

/// Choice of signed-zero semantics for Bertz distance symmetry classes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum BertzMethod {
    /// Preserve the pinned RDKit C++ sorting and signed-zero formatting.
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
    // RDKit❗✔️: double calcBalabanJ(const ROMol &mol, const double *distMat) {
    // RDKit❗✔️:   const unsigned int nAts = mol.getNumAtoms();
    // RDKit❗✔️:   if (!nAts) {
    // RDKit❗✔️:     return 0.0;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   const double *dMat =
    // RDKit❗✔️:       distMat ? distMat
    // RDKit❗✔️:               : MolOps::getDistanceMat(mol, true, false, true, "Balaban");
    // RDKit❗✔️:
    // RDKit❗✔️:   // column sums, accumulated row by row as the python code does
    // RDKit❗✔️:   std::vector<double> s(nAts, 0.0);
    // RDKit❗✔️:   for (unsigned int i = 0; i < nAts; ++i) {
    // RDKit❗✔️:     for (unsigned int j = 0; j < nAts; ++j) {
    // RDKit❗✔️:       s[j] += dMat[i * nAts + j];
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   std::vector<std::vector<bool>> adj(nAts, std::vector<bool>(nAts, false));
    // RDKit❗✔️:   for (const auto bond : mol.bonds()) {
    // RDKit❗✔️:     auto bi = bond->getBeginAtomIdx();
    // RDKit❗✔️:     auto ei = bond->getEndAtomIdx();
    // RDKit❗✔️:     adj[bi][ei] = true;
    // RDKit❗✔️:     adj[ei][bi] = true;
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // RDKit❗✔️:   const int q = mol.getNumBonds();
    // RDKit❗✔️:   const int mu = q - static_cast<int>(nAts) + 1;
    // RDKit❗✔️:
    // RDKit❗✔️:   double sum = 0.0;
    // RDKit❗✔️:   for (unsigned int i = 0; i < nAts; ++i) {
    // RDKit❗✔️:     for (unsigned int j = i; j < nAts; ++j) {
    // RDKit❗✔️:       if (adj[i][j]) {
    // RDKit❗✔️:         sum += 1. / std::sqrt(s[i] * s[j]);
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   if (mu + 1 != 0) {
    // RDKit❗✔️:     return static_cast<double>(q) / static_cast<double>(mu + 1) * sum;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return 0.0;
    // RDKit❗✔️: }
    let atoms = graph.atoms.len();
    let distance_matrix = distance_matrix.filter(|_| !force);
    validate_shape(distance_matrix, atoms)?;
    if atoms == 0 {
        return Ok(0.0);
    }
    validate_endpoints(graph)?;

    let distances = resolve_distances(graph, distance_matrix, true)?;
    let mut degrees = vec![0.0; atoms];
    for i in 0..atoms {
        for (degree, &distance) in degrees.iter_mut().zip(distances.row(i)) {
            *degree += distance;
        }
    }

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
    cutoff: u32,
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
/// Both paths use the pinned C++ sort; the default normalizes exact signed zero.
pub fn bertz_ct_with_method(
    graph: &TopologyBlock,
    cutoff: u32,
    distance_matrix: Option<&[Vec<f64>]>,
    force: bool,
    method: BertzMethod,
) -> Result<f64, GraphComplexityError> {
    // RDKit❗✔️: double calcBertzCT(const ROMol &mol, unsigned int cutoff,
    // RDKit❗✔️:                    const double *distMat) {
    // RDKit❗✔️:   const unsigned int numAtoms = mol.getNumAtoms();
    // RDKit❗✔️:   if (numAtoms < 2) {
    // RDKit❗✔️:     return 0.0;
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // RDKit❗✔️:   // neighbor lists (sorted) and bond orders
    // RDKit❗✔️:   std::vector<std::vector<unsigned int>> nList(numAtoms);
    // RDKit❗✔️:   std::map<std::pair<unsigned int, unsigned int>, double> bondOrders;
    // RDKit❗✔️:   for (const auto bond : mol.bonds()) {
    // RDKit❗✔️:     auto a1 = bond->getBeginAtomIdx();
    // RDKit❗✔️:     auto a2 = bond->getEndAtomIdx();
    // RDKit❗✔️:     if (a1 > a2) {
    // RDKit❗✔️:       std::swap(a1, a2);
    // RDKit❗✔️:     }
    // RDKit❗✔️:      double order;
    // RDKit❗✔️:     if (bond->getIsAromatic()) {
    // RDKit❗✔️:       order = 1.5;
    // RDKit❗✔️:     } else {
    // RDKit❗✔️:       order = bond->getBondTypeAsDouble();
    // RDKit❗✔️:     }
    // RDKit❗✔️: //double order = bond->getIsAromatic() ? 1.5 : bond->getBondTypeAsDouble();
    // RDKit❗✔️:     bondOrders[std::make_pair(a1, a2)] = order;
    // RDKit❗✔️:     if (std::find(nList[a1].begin(), nList[a1].end(), a2) == nList[a1].end()) {
    // RDKit❗✔️:       nList[a1].push_back(a2);
    // RDKit❗✔️:     }
    // RDKit❗✔️:     if (std::find(nList[a2].begin(), nList[a2].end(), a1) == nList[a2].end()) {
    // RDKit❗✔️:       nList[a2].push_back(a1);
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (auto &nbrs : nList) {
    // RDKit❗✔️:     std::sort(nbrs.begin(), nbrs.end());
    // RDKit❗✔️:   }
    // RDKit❗✔️:   auto lookupBondOrder = [&bondOrders](unsigned int i, unsigned int j) {
    // RDKit❗✔️:     if (i > j) {
    // RDKit❗✔️:       std::swap(i, j);
    // RDKit❗✔️:     }
    // RDKit❗✔️:     return bondOrders.at(std::make_pair(i, j));
    // RDKit❗✔️:   };
    // RDKit❗✔️:
    // RDKit❗✔️:   // symmetry classes from the bond-order weighted distance matrix
    // RDKit❗✔️:   const double *bdMat =
    // RDKit❗✔️:       distMat ? distMat
    // RDKit❗✔️:               : MolOps::getDistanceMat(mol, true, false, true, "Balaban");
    // RDKit❗✔️:   std::vector<std::vector<std::string>> keysSeen;
    // RDKit❗✔️:   std::vector<int> symClasses(numAtoms, 0);
    // RDKit❗✔️:   char buf[64];
    // RDKit❗✔️:   for (unsigned int i = 0; i < numAtoms; ++i) {
    // RDKit❗✔️:     std::vector<double> row(bdMat + i * numAtoms, bdMat + (i + 1) * numAtoms);
    // RDKit❗✔️:     std::sort(row.begin(), row.end());
    // RDKit❗✔️:     if (row.size() > cutoff) {
    // RDKit❗✔️:       row.resize(cutoff);
    // RDKit❗✔️:     }
    // RDKit❗✔️:     std::vector<std::string> key;
    // RDKit❗✔️:     key.reserve(row.size());
    // RDKit❗✔️:     for (auto v : row) {
    // RDKit❗✔️:       snprintf(buf, sizeof(buf), "%.4f", v);
    // RDKit❗✔️:       key.emplace_back(buf);
    // RDKit❗✔️:     }
    // RDKit❗✔️:     auto loc = std::find(keysSeen.begin(), keysSeen.end(), key);
    // RDKit❗✔️:     auto idx = static_cast<int>(loc - keysSeen.begin());
    // RDKit❗✔️:     if (loc == keysSeen.end()) {
    // RDKit❗✔️:       keysSeen.push_back(std::move(key));
    // RDKit❗✔️:     }
    // RDKit❗✔️:     symClasses[i] = idx + 1;
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // RDKit❗✔️:   // dictionaries are kept in insertion order to match the python summation
    // RDKit❗✔️:   // order. Two-element keys are stored with a leading -1.
    // RDKit❗✔️:   using ConnKey = std::tuple<int, int, int>;
    // RDKit❗✔️:   std::map<ConnKey, size_t> connectionIdx;
    // RDKit❗✔️:   std::vector<double> connectionVals;
    // RDKit❗✔️:   auto addConnection = [&](const ConnKey &key, double val) {
    // RDKit❗✔️:     auto it = connectionIdx.find(key);
    // RDKit❗✔️:     if (it == connectionIdx.end()) {
    // RDKit❗✔️:       connectionIdx[key] = connectionVals.size();
    // RDKit❗✔️:       connectionVals.push_back(val);
    // RDKit❗✔️:     } else {
    // RDKit❗✔️:       connectionVals[it->second] += val;
    // RDKit❗✔️:     }
    // RDKit❗✔️:   };
    // RDKit❗✔️:   std::map<int, size_t> atomTypeIdx;
    // RDKit❗✔️:   std::vector<double> atomTypeVals;
    // RDKit❗✔️:
    // RDKit❗✔️:   for (unsigned int atomIdx = 0; atomIdx < numAtoms; ++atomIdx) {
    // RDKit❗✔️:     int hingeAtomNumber = mol.getAtomWithIdx(atomIdx)->getAtomicNum();
    // RDKit❗✔️:     auto ait = atomTypeIdx.find(hingeAtomNumber);
    // RDKit❗✔️:     if (ait == atomTypeIdx.end()) {
    // RDKit❗✔️:       atomTypeIdx[hingeAtomNumber] = atomTypeVals.size();
    // RDKit❗✔️:       atomTypeVals.push_back(1.0);
    // RDKit❗✔️:     } else {
    // RDKit❗✔️:       atomTypeVals[ait->second] += 1.0;
    // RDKit❗✔️:     }
    // RDKit❗✔️:
    // RDKit❗✔️:     int hingeAtomClass = symClasses[atomIdx];
    // RDKit❗✔️:     const auto &nbrs = nList[atomIdx];
    // RDKit❗✔️:     for (size_t i = 0; i < nbrs.size(); ++i) {
    // RDKit❗✔️:       auto nbrI = nbrs[i];
    // RDKit❗✔️:       int niClass = symClasses[nbrI];
    // RDKit❗✔️:       double boI = lookupBondOrder(atomIdx, nbrI);
    // RDKit❗✔️:       if (boI > 1 && nbrI > atomIdx) {
    // RDKit❗✔️:         double numConnections = boI * (boI - 1) / 2;
    // RDKit❗✔️:         addConnection(ConnKey(-1, std::min(hingeAtomClass, niClass),
    // RDKit❗✔️:                               std::max(hingeAtomClass, niClass)),
    // RDKit❗✔️:                       numConnections);
    // RDKit❗✔️:       }
    // RDKit❗✔️:       for (size_t j = i + 1; j < nbrs.size(); ++j) {
    // RDKit❗✔️:         auto nbrJ = nbrs[j];
    // RDKit❗✔️:         int njClass = symClasses[nbrJ];
    // RDKit❗✔️:         double boJ = lookupBondOrder(atomIdx, nbrJ);
    // RDKit❗✔️:         addConnection(ConnKey(std::min(niClass, njClass), hingeAtomClass,
    // RDKit❗✔️:                               std::max(niClass, njClass)),
    // RDKit❗✔️:                       boI * boJ);
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   if (connectionVals.empty()) {
    // RDKit❗✔️:     connectionVals.push_back(1.0);
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // RDKit❗✔️:   double totConnections = 0.0;
    // RDKit❗✔️:   for (auto v : connectionVals) {
    // RDKit❗✔️:     totConnections += v;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   double connectionIE =
    // RDKit❗✔️:       totConnections *
    // RDKit❗✔️:       (RDInfoTheory::InfoEntropy(connectionVals) + std::log(totConnections) / std::log(2.0));
    // RDKit❗✔️:   double atomTypeIE = numAtoms * RDInfoTheory::InfoEntropy(atomTypeVals);
    // RDKit❗✔️:   return atomTypeIE + connectionIE;
    // RDKit❗✔️: }
    let atoms = graph.atoms.len();
    let distance_matrix = distance_matrix.filter(|_| !force);
    validate_shape(distance_matrix, atoms)?;
    if atoms < 2 {
        return Ok(0.0);
    }
    validate_endpoints(graph)?;

    // RDKit✔️✔️:   if forceDMat:
    // RDKit✔️✔️:     return rdMolDescriptors.CalcBertzCT(mol, int(cutoff))
    // RDKit✔️✔️:   if dMat is None:
    // RDKit✔️✔️:     # without forceDMat the symmetry classes have always come from the
    // RDKit✔️✔️:     # topological distance matrix
    // RDKit✔️✔️:     dMat = Chem.GetDistanceMatrix(mol, useBO=False, useAtomWts=False, force=True)
    // RDKit✔️✔️:   return rdMolDescriptors.CalcBertzCT(mol, int(cutoff), dMat=_asDistMat(dMat))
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
    cutoff: u32,
    method: BertzMethod,
) -> Vec<usize> {
    // RDKit 2026.09.3 GraphDescriptors.cpp:
    // RDKit✔️✔️:     std::sort(row.begin(), row.end());
    // RDKit✔️✔️:     if (row.size() > cutoff) {
    // RDKit✔️✔️:       row.resize(cutoff);
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:     std::vector<std::string> key;
    // RDKit✔️✔️:     key.reserve(row.size());
    // RDKit✔️✔️:     for (auto v : row) {
    // RDKit✔️✔️:       snprintf(buf, sizeof(buf), "%.4f", v);
    // RDKit✔️✔️:       key.emplace_back(buf);
    // RDKit✔️✔️:     }
    let columns = atoms.min(cutoff as usize);
    let mut keys = HashMap::new();
    let mut sorted = Vec::with_capacity(atoms);
    let mut formatted = String::with_capacity(320);
    (0..atoms)
        .map(|i| {
            sorted.clear();
            sorted.extend_from_slice(distances.row(i));
            cosmolkit_core::source_sort_by(&mut sorted, |left, right| left < right);
            let mut pattern = String::new();
            for &distance in &sorted[..columns] {
                // A zero distance has one key; preserve the sign of nonzero
                // distances even when their formatted value rounds to zero.
                let distance = if method == BertzMethod::NormalizeSignedZero && distance == 0.0 {
                    0.0
                } else {
                    distance
                };
                formatted.clear();
                if distance.is_nan() {
                    formatted.push_str(if distance.is_sign_negative() {
                        "-nan"
                    } else {
                        "nan"
                    });
                } else {
                    write!(formatted, "{distance:.4}").expect("formatting to String is infallible");
                }
                // C's 64-byte buffer retains at most 63 ASCII bytes and a NUL.
                // Delimited numeric tokens encode the same vector-of-strings key.
                pattern.push_str(&formatted[..formatted.len().min(63)]);
                pattern.push(',');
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
