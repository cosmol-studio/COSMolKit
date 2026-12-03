//! Canonical AtomPair call transport; chemistry remains in the fingerprint owner.
use crate::{
    Fingerprint, FingerprintAdditionalOutput, FingerprintPreparationError, Molecule,
    SparseBitFingerprint, SparseCountFingerprint, SparseCountFingerprint32,
};
use cosmolkit_fingerprints::{
    AtomPairAtomInvariantsGenerator, AtomPairCall, AtomPairError, AtomPairGeneratorParams,
    AtomPairPreparedInput, atom_pair_bits, atom_pair_count, atom_pair_sparse_bits,
    atom_pair_sparse_count,
};
use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq, cosmolkit_macros::Configuration)]
/// Complete reusable fingerprint call configuration, including generator settings and atom selections.
pub struct AtomPairFingerprintParams {
    #[configuration(flatten)]
    pub generator: AtomPairGeneratorParams,
    /// Optional zero-based atom indices restricting fingerprint contributions.
    pub from_atoms: Option<Vec<crate::AtomId>>,
    /// Optional zero-based atom indices excluded from fingerprint generation.
    pub ignore_atoms: Option<Vec<crate::AtomId>>,
    /// Optional per-atom invariant overrides in atom-index order.
    pub custom_atom_invariants: Option<Vec<u32>>,
    /// Optional per-bond invariant overrides in bond-index order.
    pub custom_bond_invariants: Option<Vec<u32>>,
    /// Stored conformer ID for 3D distances; None uses the native default selection.
    /// Not used when the generator's use_2d option is true.
    pub conformer_id: Option<usize>,
    /// Optional native atom-invariant provider; None uses the generator default.
    pub atom_invariants_generator: Option<AtomPairAtomInvariantsGenerator>,
    /// Use legacy stereochemistry perception when preparing the fingerprint input.
    pub use_legacy_stereo_perception: bool,
}
impl Default for AtomPairFingerprintParams {
    fn default() -> Self {
        Self::from(AtomPairGeneratorParams::default())
    }
}
impl From<AtomPairGeneratorParams> for AtomPairFingerprintParams {
    fn from(generator: AtomPairGeneratorParams) -> Self {
        Self {
            generator,
            from_atoms: None,
            ignore_atoms: None,
            custom_atom_invariants: None,
            custom_bond_invariants: None,
            conformer_id: None,
            atom_invariants_generator: None,
            use_legacy_stereo_perception: true,
        }
    }
}
crate::fingerprint_params::generator_fields!(AtomPairFingerprintParams, AtomPairGeneratorParams, {
    min_distance, set_min_distance: u32,
    max_distance, set_max_distance: u32,
    include_chirality, set_include_chirality: bool,
    use_2d, set_use_2d: bool,
    count_simulation, set_count_simulation: bool,
    fp_size, set_fp_size: u32,
    bits_per_feature, set_bits_per_feature: u32,
});
#[derive(Debug)]
pub enum AtomPairReadError {
    Preparation(FingerprintPreparationError),
    Generator(AtomPairError),
}
impl fmt::Display for AtomPairReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Preparation(e) => write!(f, "AtomPair preparation failed: {e}"),
            Self::Generator(e) => write!(f, "AtomPair generation failed: {e}"),
        }
    }
}
impl std::error::Error for AtomPairReadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Preparation(e) => Some(e),
            Self::Generator(e) => Some(e),
        }
    }
}
impl Molecule {
    pub(super) fn with_atom_pair_batch_input<T>(
        &self,
        params: &AtomPairFingerprintParams,
        run: impl FnOnce(&AtomPairPreparedInput<'_>, &AtomPairCall<'_>) -> Result<T, AtomPairError>,
    ) -> Result<T, AtomPairReadError> {
        // Extract through the same read-only preparation as scalar calls;
        // keep temporary rings alive for the detached owner invocation.
        let prepared = crate::morgan::prepare_morgan_read_input(self)
            .map_err(AtomPairReadError::Preparation)?;
        let base = prepared.owner_input();
        let input = AtomPairPreparedInput {
            topology: base.topology,
            properties: base.properties,
            coordinates: base.coordinates,
            valence: base.valence,
            rings: base.rings.expect("required ring preparation provides rows"),
            use_legacy_stereo_perception: params.use_legacy_stereo_perception,
        };
        let call = AtomPairCall {
            from_atoms: params.from_atoms.as_deref(),
            ignore_atoms: params.ignore_atoms.as_deref(),
            custom_atom_invariants: params.custom_atom_invariants.as_deref(),
            custom_bond_invariants: params.custom_bond_invariants.as_deref(),
            conformer_id: params.conformer_id,
            atom_invariants_generator: params.atom_invariants_generator,
        };
        run(&input, &call).map_err(AtomPairReadError::Generator)
    }

    pub fn fingerprint_atom_pair(&self) -> Result<Fingerprint, AtomPairReadError> {
        self.fingerprint_atom_pair_with_params(&AtomPairFingerprintParams::default(), None)
    }
    pub fn fingerprint_atom_pair_with_params(
        &self,
        params: &AtomPairFingerprintParams,
        additional_output: Option<&mut FingerprintAdditionalOutput>,
    ) -> Result<Fingerprint, AtomPairReadError> {
        let prepared = crate::morgan::prepare_morgan_read_input(self)
            .map_err(AtomPairReadError::Preparation)?;
        let base = prepared.owner_input();
        let input = AtomPairPreparedInput {
            topology: base.topology,
            properties: base.properties,
            coordinates: base.coordinates,
            valence: base.valence,
            rings: base.rings.expect("required ring preparation provides rows"),
            use_legacy_stereo_perception: params.use_legacy_stereo_perception,
        };
        let call = AtomPairCall {
            from_atoms: params.from_atoms.as_deref(),
            ignore_atoms: params.ignore_atoms.as_deref(),
            custom_atom_invariants: params.custom_atom_invariants.as_deref(),
            custom_bond_invariants: params.custom_bond_invariants.as_deref(),
            conformer_id: params.conformer_id,
            atom_invariants_generator: params.atom_invariants_generator,
        };
        atom_pair_bits(&input, &params.generator, &call, additional_output)
            .map_err(AtomPairReadError::Generator)
    }
    pub fn fingerprint_atom_pair_sparse(&self) -> Result<SparseBitFingerprint, AtomPairReadError> {
        self.fingerprint_atom_pair_sparse_with_params(&AtomPairFingerprintParams::default(), None)
    }
    pub fn fingerprint_atom_pair_sparse_with_params(
        &self,
        params: &AtomPairFingerprintParams,
        additional_output: Option<&mut FingerprintAdditionalOutput>,
    ) -> Result<SparseBitFingerprint, AtomPairReadError> {
        let prepared = crate::morgan::prepare_morgan_read_input(self)
            .map_err(AtomPairReadError::Preparation)?;
        let base = prepared.owner_input();
        let input = AtomPairPreparedInput {
            topology: base.topology,
            properties: base.properties,
            coordinates: base.coordinates,
            valence: base.valence,
            rings: base.rings.expect("required ring preparation provides rows"),
            use_legacy_stereo_perception: params.use_legacy_stereo_perception,
        };
        let call = AtomPairCall {
            from_atoms: params.from_atoms.as_deref(),
            ignore_atoms: params.ignore_atoms.as_deref(),
            custom_atom_invariants: params.custom_atom_invariants.as_deref(),
            custom_bond_invariants: params.custom_bond_invariants.as_deref(),
            conformer_id: params.conformer_id,
            atom_invariants_generator: params.atom_invariants_generator,
        };
        atom_pair_sparse_bits(&input, &params.generator, &call, additional_output)
            .map_err(AtomPairReadError::Generator)
    }
    pub fn fingerprint_atom_pair_count(
        &self,
    ) -> Result<SparseCountFingerprint32, AtomPairReadError> {
        self.fingerprint_atom_pair_count_with_params(&AtomPairFingerprintParams::default(), None)
    }
    pub fn fingerprint_atom_pair_count_with_params(
        &self,
        params: &AtomPairFingerprintParams,
        additional_output: Option<&mut FingerprintAdditionalOutput>,
    ) -> Result<SparseCountFingerprint32, AtomPairReadError> {
        let prepared = crate::morgan::prepare_morgan_read_input(self)
            .map_err(AtomPairReadError::Preparation)?;
        let base = prepared.owner_input();
        let input = AtomPairPreparedInput {
            topology: base.topology,
            properties: base.properties,
            coordinates: base.coordinates,
            valence: base.valence,
            rings: base.rings.expect("required ring preparation provides rows"),
            use_legacy_stereo_perception: params.use_legacy_stereo_perception,
        };
        let call = AtomPairCall {
            from_atoms: params.from_atoms.as_deref(),
            ignore_atoms: params.ignore_atoms.as_deref(),
            custom_atom_invariants: params.custom_atom_invariants.as_deref(),
            custom_bond_invariants: params.custom_bond_invariants.as_deref(),
            conformer_id: params.conformer_id,
            atom_invariants_generator: params.atom_invariants_generator,
        };
        atom_pair_count(&input, &params.generator, &call, additional_output)
            .map_err(AtomPairReadError::Generator)
    }
    pub fn fingerprint_atom_pair_sparse_count(
        &self,
    ) -> Result<SparseCountFingerprint, AtomPairReadError> {
        self.fingerprint_atom_pair_sparse_count_with_params(
            &AtomPairFingerprintParams::default(),
            None,
        )
    }
    pub fn fingerprint_atom_pair_sparse_count_with_params(
        &self,
        params: &AtomPairFingerprintParams,
        additional_output: Option<&mut FingerprintAdditionalOutput>,
    ) -> Result<SparseCountFingerprint, AtomPairReadError> {
        let prepared = crate::morgan::prepare_morgan_read_input(self)
            .map_err(AtomPairReadError::Preparation)?;
        let base = prepared.owner_input();
        let input = AtomPairPreparedInput {
            topology: base.topology,
            properties: base.properties,
            coordinates: base.coordinates,
            valence: base.valence,
            rings: base.rings.expect("required ring preparation provides rows"),
            use_legacy_stereo_perception: params.use_legacy_stereo_perception,
        };
        let call = AtomPairCall {
            from_atoms: params.from_atoms.as_deref(),
            ignore_atoms: params.ignore_atoms.as_deref(),
            custom_atom_invariants: params.custom_atom_invariants.as_deref(),
            custom_bond_invariants: params.custom_bond_invariants.as_deref(),
            conformer_id: params.conformer_id,
            atom_invariants_generator: params.atom_invariants_generator,
        };
        atom_pair_sparse_count(&input, &params.generator, &call, additional_output)
            .map_err(AtomPairReadError::Generator)
    }
}
