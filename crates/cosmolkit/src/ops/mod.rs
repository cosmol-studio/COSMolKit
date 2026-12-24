//! Runtime operation system.

#[cfg(feature = "cap-aromaticity")]
mod aromaticity;
#[cfg(feature = "cap-fingerprints")]
mod atom_pair_atom_code;
#[cfg(feature = "cap-fingerprints")]
pub use atom_pair_atom_code::AtomPairAtomCodeResult;
#[cfg(feature = "cap-fingerprints")]
pub(crate) use runtime::registry::WithAtomPairAtomCodeAccess;
#[cfg(feature = "cap-stereo")]
mod cip_labels;
#[cfg(test)]
mod cow_tests;
#[cfg(all(test, feature = "cap-aromaticity"))]
pub(crate) use cow_tests::ring_aromaticity_probe;
#[cfg(feature = "cap-alignment")]
mod alignment;
#[cfg(feature = "cap-standardization")]
mod charge;
#[cfg(feature = "cap-transforms")]
mod coordinate_input;
#[cfg(feature = "cap-depict")]
mod depict;
mod error;
#[cfg(feature = "cap-transforms")]
mod fragments;
#[cfg(feature = "cap-transforms")]
mod indexed_edits;
#[cfg(feature = "cap-standardization")]
mod standardization;
#[cfg(feature = "cap-stereo")]
mod wedging;
#[cfg(feature = "cap-transforms")]
pub use fragments::{
    __configuration_FragmentExtractionParams, FragmentExtractionParams, MappedFragment,
};
#[cfg(feature = "cap-transforms")]
pub use indexed_edits::{MappedSubgraph, SubgraphMapping};
#[cfg(feature = "cap-standardization")]
pub(crate) use runtime::registry::{
    AssignCleanupStereochemistryReportAccess, ChooseFragmentReportAccess,
    NormalizeFunctionalGroupsReportAccess, PrepareNormalizationReportAccess,
    RemoveCleanupHydrogensReportAccess, WithDisconnectedMetalsAccess,
    WithFunctionalGroupsNormalizedByFragmentAccess, WithReionizedSitesAccess,
    WithRetainedFragmentAtomsAccess, WithUnchargedSitesAccess,
};
#[cfg(feature = "cap-transforms")]
pub(crate) use runtime::registry::{
    ExtractSubgraphWithParamsAccess, WithAtomReplacedAccess, WithAtomsRenumberedAccess,
    WithBondReplacedAccess, WithMoleculeAppendedAccess, WithoutAtomAccess,
};
#[cfg(feature = "cap-transforms")]
pub(crate) use runtime::registry::{
    FragmentsAccess, FragmentsWithAtomMappingWithParamsAccess, LargestFragmentAccess,
    WithBondsCutAccess,
};
#[cfg(feature = "cap-standardization")]
#[doc(hidden)]
pub use standardization::__configuration_StandardizationParentParams;
#[cfg(feature = "cap-standardization")]
pub use standardization::{
    FragmentStandardizationError, MoleculeStandardizationError, StandardizationParentParams,
};
#[cfg(feature = "cap-hashing")]
mod scaffolds;
#[cfg(feature = "cap-hashing")]
pub(crate) use runtime::registry::{
    MurckoDecomposeAccess, MurckoScaffoldAccess, NetScaffoldAccess,
};
mod atom_properties;
#[cfg(feature = "cap-transforms")]
pub(crate) use runtime::registry::WithAtomPropertyAccess;
#[cfg(feature = "cap-hydrogens")]
mod hydrogens;
#[cfg(feature = "cap-kekulize")]
mod kekulize;
mod metadata;
#[cfg(feature = "cap-stereo")]
mod potential_stereo;
#[cfg(feature = "cap-radicals")]
mod radicals;
#[cfg(feature = "cap-reaction")]
mod reaction;
#[cfg(feature = "cap-reaction")]
pub(crate) use runtime::registry::{
    ApplyReactionAccess, ReactionProductsAccess, ReactionProductsFromInputsAccess, RunAccess,
};
#[cfg(feature = "cap-rings")]
mod rings;
mod runtime;
#[allow(unexpected_cfgs)]
#[cfg(cosmolkit_runtime_privacy_probe)]
mod runtime_privacy_probe;
#[cfg(feature = "cap-sanitize")]
mod sanitize;
#[cfg(feature = "cap-stereo")]
mod structure_tags;
#[cfg(feature = "cap-transforms")]
mod transforms;
#[cfg(feature = "cap-forcefields")]
mod uff_optimization;
#[cfg(feature = "cap-valence")]
mod valence;

pub use error::OperationError;
pub use metadata::{
    BlockAccess, BlockSet, CipStatePolicy, DerivedEffects, DerivedState, FeatureSpec,
    FeatureSpecIter, MappingRequirement, MoleculeOpKind, MoleculeOpOutput, MoleculeOpSpec,
    OperationDomain, OperationInvariantEntry, ParityMatrixEntry, ParityPolicy,
    SemanticPreconditionSet, SupportMatrixEntry, UnsupportedFeatureError, feature_spec,
    feature_specs, operation_invariant, operation_invariant_matrix, operation_parity,
    operation_spec, operation_specs, parity_matrix, support_matrix,
};
#[cfg(feature = "cap-stereo")]
pub use potential_stereo::PotentialStereoResult;
#[cfg(feature = "cap-forcefields")]
pub(crate) use runtime::registry::WithUffOptimizedAccess;
#[cfg(feature = "cap-forcefields")]
pub(crate) use runtime::registry::WithUffOptimizedConformersAccess;
pub use runtime::registry::{
    MOLECULE_OPS, OPERATION_INVARIANT_MATRIX, PARITY_MATRIX, SUPPORT_MATRIX,
};
#[cfg(feature = "cap-forcefields")]
pub use uff_optimization::{
    UffConformerOptimizationParams, UffConformerOptimizationResult, UffConformerResult,
    UffEnergyGradient, UffEvaluationParams, UffOptimizationError, UffOptimizationErrorKind,
    UffOptimizationParams, UffOptimizationResult,
};

pub use crate::FunctionStatus;
pub(crate) use runtime::context::{BlockWrite, OpParts, OperationBlocks, PreservationProof};
pub(crate) use runtime::context::{PendingMolecule, PendingResult, ResultFinalizer};
pub(crate) use runtime::multiple::MultiOutputOpParts;
pub use runtime::multiple::StereoisomerIterator;
#[cfg(cosmolkit_runtime_privacy_probe)]
pub(crate) use runtime::registry::LazyOutputProbeAccess;
#[cfg(feature = "cap-stereo")]
pub(crate) use runtime::registry::PotentialStereoAccess;
#[cfg(feature = "cap-sanitize")]
pub(crate) use runtime::registry::SanitizeAccess;
#[cfg(feature = "cap-depict")]
pub(crate) use runtime::registry::With2dCoordinatesAccess;
#[cfg(feature = "cap-aromaticity")]
pub(crate) use runtime::registry::WithAssignedAromaticityAccess;
#[cfg(feature = "cap-radicals")]
pub(crate) use runtime::registry::WithAssignedRadicalsAccess;
#[cfg(feature = "cap-valence")]
pub(crate) use runtime::registry::WithAssignedValenceAccess;
#[cfg(feature = "cap-transforms")]
pub(crate) use runtime::registry::WithAtomPositionAccess;
#[cfg(feature = "cap-stereo")]
pub(crate) use runtime::registry::WithCipLabelsAccess;
#[cfg(feature = "cap-kekulize")]
pub(crate) use runtime::registry::WithKekulizedBondsAccess;
#[cfg(test)]
pub(crate) use runtime::registry::{
    CowCoordinatesFailureForTestAccess, CowCoordinatesForTestAccess,
    ReactionApplyReportForTestAccess,
};
#[cfg(feature = "cap-rings")]
pub(crate) use runtime::registry::{WithAssignedRingFamiliesAccess, WithAssignedRingsAccess};
#[cfg(feature = "cap-stereo")]
pub(crate) use runtime::registry::{WithChiralTagsFromStructureAccess, WithWedgedBondsAccess};
#[cfg(feature = "cap-hydrogens")]
pub(crate) use runtime::registry::{WithHydrogensAccess, WithoutHydrogensAccess};

#[cfg(feature = "cap-forcefields")]
pub(crate) mod mmff_optimization;
#[cfg(feature = "cap-forcefields")]
pub use mmff_optimization::{
    MmffConformerOptimizationParams, MmffOptimizationError, MmffOptimizationParams,
    MmffOptimizeMoleculeConfResult, MmffOptimizeMoleculeConfsResult, MmffOptimizeMoleculeResult,
};
#[cfg(feature = "cap-forcefields")]
pub(crate) use runtime::registry::{WithMmffOptimizedAccess, WithMmffOptimizedConformersAccess};

#[cfg(feature = "cap-resonance")]
mod resonance;
#[cfg(feature = "cap-resonance")]
pub(crate) use runtime::registry::ResonanceStructureAccess;

#[cfg(feature = "cap-tautomer")]
mod tautomer;
#[cfg(feature = "cap-tautomer")]
pub(crate) use runtime::registry::{
    CanonicalTautomerWithParamsAccess, EnumerateTautomersWithParamsAccess,
    WithAssignedSymmSssrAccess, WithInstalledTautomerScoreCacheAccess,
};

#[cfg(feature = "cap-transforms")]
pub(crate) use runtime::registry::{
    With2dCoordinateBlockAccess, With3dCoordinatesAccess, WithAdded3dConformerAccess,
    WithCleared3dConformersAccess, WithOnly3dConformerAccess,
};

#[cfg(feature = "cap-alignment")]
pub(crate) use runtime::registry::{WithAlignedConformersAccess, WithAlignmentToAccess};

#[cfg(feature = "cap-conformer")]
mod conformer;

#[cfg(feature = "cap-conformer")]
pub(crate) use runtime::registry::{
    With3dConformerAccess, With3dConformerResultAccess, With3dConformersAccess,
    With3dConformersResultAccess,
};

#[cfg(feature = "cap-stereoisomers")]
mod stereoisomers;
#[cfg(feature = "cap-stereoisomers")]
pub(crate) use runtime::registry::{
    EnumerateStereoisomersAccess, EnumerateStereoisomersWithRandomBitsAccess,
};

#[doc(hidden)]
#[cfg(feature = "cap-forcefields")]
pub use uff_optimization::__configuration_UffConformerOptimizationParams;
#[doc(hidden)]
#[cfg(feature = "cap-forcefields")]
pub use uff_optimization::__configuration_UffOptimizationParams;

pub(crate) use runtime::context::RuntimeWritePermit;
