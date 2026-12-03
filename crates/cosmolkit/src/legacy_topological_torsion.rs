//! Thin canonical transport for the three original legacy torsion algorithms.
use crate::{Fingerprint, Molecule, SparseCountFingerprint, TopologicalTorsionReadError};
use cosmolkit_fingerprints::{
    AtomPairPreparedInput, TopologicalTorsionCall, TopologicalTorsionError,
};

/// Immutable call configuration preserving source optional-vector semantics.
#[derive(Debug, Clone, PartialEq, Eq, cosmolkit_macros::Configuration)]
#[configuration(factory)]
pub struct LegacyTopologicalTorsionParams {
    /// Number of atoms in each torsion path.
    pub torsion_atom_count: u32,
    /// Include atom chirality in torsion codes.
    pub include_chirality: bool,
    /// Number of bins in hashed fingerprints.
    pub fp_size: u32,
    /// Number of bits used for count simulation per torsion.
    pub bits_per_entry: u32,
    /// Optional atom indices restricting torsion endpoints.
    pub from_atoms: Option<Vec<crate::AtomId>>,
    /// Optional atom indices excluded from torsion paths.
    pub ignore_atoms: Option<Vec<crate::AtomId>>,
    /// Optional per-atom invariant values replacing generated invariants.
    pub custom_atom_invariants: Option<Vec<u32>>,
}
impl Default for LegacyTopologicalTorsionParams {
    fn default() -> Self {
        Self::new(4, false, 2048, 4, None, None, None)
    }
}
impl LegacyTopologicalTorsionParams {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        torsion_atom_count: u32,
        include_chirality: bool,
        fp_size: u32,
        bits_per_entry: u32,
        from_atoms: Option<Vec<crate::AtomId>>,
        ignore_atoms: Option<Vec<crate::AtomId>>,
        custom_atom_invariants: Option<Vec<u32>>,
    ) -> Self {
        Self {
            torsion_atom_count,
            include_chirality,
            fp_size,
            bits_per_entry,
            from_atoms,
            ignore_atoms,
            custom_atom_invariants,
        }
    }
    fn owner_params(&self) -> cosmolkit_fingerprints::LegacyTopologicalTorsionParams {
        cosmolkit_fingerprints::LegacyTopologicalTorsionParams {
            torsion_atom_count: self.torsion_atom_count,
            include_chirality: self.include_chirality,
            fp_size: self.fp_size,
            bits_per_entry: self.bits_per_entry,
        }
    }
    fn owner_call(&self) -> TopologicalTorsionCall<'_> {
        TopologicalTorsionCall {
            from_atoms: self.from_atoms.as_deref(),
            ignore_atoms: self.ignore_atoms.as_deref(),
            custom_atom_invariants: self.custom_atom_invariants.as_deref(),
            ..Default::default()
        }
    }
}
fn with_legacy_input<T>(
    molecule: &Molecule,
    params: &LegacyTopologicalTorsionParams,
    consume: impl FnOnce(
        &AtomPairPreparedInput<'_>,
        &cosmolkit_fingerprints::LegacyTopologicalTorsionParams,
        &TopologicalTorsionCall<'_>,
    ) -> Result<T, TopologicalTorsionError>,
) -> Result<T, TopologicalTorsionReadError> {
    let prepared = crate::morgan::prepare_morgan_read_input(molecule)
        .map_err(TopologicalTorsionReadError::Preparation)?;
    let base = prepared.owner_input();
    let input = AtomPairPreparedInput {
        topology: base.topology,
        properties: base.properties,
        coordinates: base.coordinates,
        valence: base.valence,
        rings: base.rings.expect("required ring preparation provides rows"),
        use_legacy_stereo_perception: true,
    };
    consume(&input, &params.owner_params(), &params.owner_call())
        .map_err(TopologicalTorsionReadError::Generator)
}
impl Molecule {
    pub fn fingerprint_topological_torsion_sparse_count_legacy(
        &self,
    ) -> Result<SparseCountFingerprint, TopologicalTorsionReadError> {
        self.fingerprint_topological_torsion_sparse_count_legacy_with_params(&Default::default())
    }
    pub fn fingerprint_topological_torsion_sparse_count_legacy_with_params(
        &self,
        params: &LegacyTopologicalTorsionParams,
    ) -> Result<SparseCountFingerprint, TopologicalTorsionReadError> {
        with_legacy_input(
            self,
            params,
            cosmolkit_fingerprints::legacy_topological_torsion_sparse_count,
        )
    }
    pub fn fingerprint_topological_torsion_count_legacy(
        &self,
    ) -> Result<SparseCountFingerprint, TopologicalTorsionReadError> {
        self.fingerprint_topological_torsion_count_legacy_with_params(&Default::default())
    }
    pub fn fingerprint_topological_torsion_count_legacy_with_params(
        &self,
        params: &LegacyTopologicalTorsionParams,
    ) -> Result<SparseCountFingerprint, TopologicalTorsionReadError> {
        with_legacy_input(
            self,
            params,
            cosmolkit_fingerprints::legacy_topological_torsion_count,
        )
    }
    pub fn fingerprint_topological_torsion_legacy(
        &self,
    ) -> Result<Fingerprint, TopologicalTorsionReadError> {
        self.fingerprint_topological_torsion_legacy_with_params(&Default::default())
    }
    pub fn fingerprint_topological_torsion_legacy_with_params(
        &self,
        params: &LegacyTopologicalTorsionParams,
    ) -> Result<Fingerprint, TopologicalTorsionReadError> {
        with_legacy_input(
            self,
            params,
            cosmolkit_fingerprints::legacy_topological_torsion_bits,
        )
    }
}

impl Molecule {
    pub fn topological_torsion_ids(&self) -> Result<Vec<u64>, TopologicalTorsionReadError> {
        self.topological_torsion_ids_with_params(4)
    }
    pub fn topological_torsion_ids_with_params(
        &self,
        torsion_atom_count: u32,
    ) -> Result<Vec<u64>, TopologicalTorsionReadError> {
        with_legacy_input(
            self,
            &LegacyTopologicalTorsionParams::default(),
            |input, _, _| {
                cosmolkit_fingerprints::topological_torsion_ids(input, torsion_atom_count)
            },
        )
    }
}
