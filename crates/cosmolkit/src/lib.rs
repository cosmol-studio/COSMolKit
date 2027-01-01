//! Public COSMolKit runtime.
//!
//! This crate owns the live [`Molecule`] value and the operation lifecycle.
//! Domain crates own chemistry algorithms and receive detached
//! [`cosmolkit_model`] blocks rather than a live molecule. Public adapters
//! delegate algorithms through declared operation capabilities.
//!
//! # Cargo features
//! Default features enable `full`. Plain names such as `core`, `bio`, and
//! `fingerprints` select functionality and include its public prerequisites.
//! For example, `reaction` includes search and SMILES APIs. With defaults
//! disabled, `core` is not implicit. Features compose additively and do not
//! change operation behavior.
//! `core` includes molecular format parsing/writing for text and files;
//! native binary archives and ordered batch processing are included in `core`.
//! Binary archives are not compiled on wasm32.
//! See the dependency tree at the top of the crate README.

#[cfg(doctest)]
#[path = "../tests/support/feature_gate_docs.rs"]
mod feature_gate_docs;

#[doc(hidden)]
pub mod binding_contract;
#[cfg(feature = "cap-forcefields")]
mod forcefields;

#[cfg(any(feature = "cap-fingerprints", feature = "cap-descriptors"))]
pub use cosmolkit_fingerprints::{
    AtomCodeError, AtomPairError, FingerprintError, FingerprintJsonError, FingerprintWorkerError,
    MorganError,
};
#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{
    AtomPairAtomInvariantsGenerator, AtomPairGeneratorParams, Fingerprint,
    FingerprintAdditionalOutput, MorganGeneratorParams, SparseBitFingerprint,
    SparseCountFingerprint, SparseCountFingerprint32, TopologicalTorsionError,
    TopologicalTorsionGeneratorParams,
};
#[cfg(all(feature = "cap-forcefields", not(target_family = "wasm")))]
pub use cosmolkit_forcefields::DispatchedUffOptimizationError;

#[cfg(feature = "cap-forcefields")]
pub use cosmolkit_forcefields::MmffParamTable;
#[cfg(feature = "cap-forcefields")]
pub use cosmolkit_forcefields::{OptimizationOutcome, OptimizationStatus};
#[cfg(feature = "cap-forcefields")]
pub use forcefields::{
    MmffAtomProperties, MmffMolPropertiesError, MmffProperties, MmffPropertiesParams, MmffVariant,
    UffParameterQueryError,
};
#[cfg(feature = "cap-forcefields")]
pub(crate) use ops::WithUffOptimizedAccess;
#[cfg(feature = "cap-forcefields")]
pub(crate) use ops::WithUffOptimizedConformersAccess;
#[cfg(feature = "cap-forcefields")]
pub use ops::{
    UffConformerOptimizationParams, UffConformerOptimizationResult, UffConformerResult,
    UffOptimizationError, UffOptimizationErrorKind, UffOptimizationParams, UffOptimizationResult,
};
#[cfg(feature = "cap-descriptors")]
mod descriptors;
#[cfg(feature = "cap-depict")]
mod drawing;
#[cfg(any(feature = "cap-layout", feature = "cap-stereo", feature = "cap-search"))]
mod query_depiction;
#[cfg(any(feature = "cap-layout", feature = "cap-stereo", feature = "cap-search"))]
pub use query_depiction::QueryGraphDepiction;
#[cfg(feature = "cap-descriptors")]
mod estate;
#[cfg(feature = "cap-descriptors")]
mod fragment_descriptors;

#[cfg(feature = "cap-depict")]
pub use cosmolkit_core::{DoubleLexicalReadErrorKind, SourceNumericStreamState};
#[cfg(feature = "cap-descriptors")]
pub use cosmolkit_core::{
    GasteigerCharge, GasteigerChargeError, GasteigerChargeInputError, GasteigerChargeParamError,
    GasteigerChargeParams,
};
#[cfg(feature = "cap-layout")]
pub use cosmolkit_depict::{
    Compute2DCoordinatesParams as Coordinate2DParams, CoordGenParams, CoordGenTemplate,
    Coordinate2DBackend,
};
#[cfg(any(feature = "cap-layout", feature = "cap-fingerprints"))]
pub use cosmolkit_depict::{
    CoordGenTemplateSelection, Coordinate2DLayoutError, Coordinate2DTemplateError,
    DepictError as Coordinate2DError,
};
#[cfg(feature = "cap-depict")]
pub use cosmolkit_depict::{DrawingError, SvgParseError, XmlParseError, XmlTextPos};
#[cfg(feature = "cap-descriptors")]
#[doc(hidden)]
pub use cosmolkit_descriptors::for_each_rdkit_fragment_descriptor;
#[cfg(feature = "cap-descriptors")]
pub use cosmolkit_descriptors::{
    BertzMethod, GraphComplexityError, IpcError, IpcMethod, MorganDensityError, QedDesirabilities,
    QedProperties, QedScoreError, QedWeights, SaScoreError, SpacialScoreError,
};
#[cfg(feature = "cap-descriptors")]
pub use cosmolkit_descriptors::{
    CrippenTotals, DescriptorError, DescriptorSearchCause, LabuteAsaContributions,
    PartialChargeExtrema, RotatableBondsOptions,
};
#[cfg(feature = "cap-io")]
pub use cosmolkit_io::{MolPostError, MolProcessingError};
#[cfg(any(feature = "cap-smiles", feature = "cap-standardization"))]
pub use cosmolkit_smiles::FragmentWriteInputError;
#[cfg(feature = "cap-descriptors")]
pub use descriptors::{
    DescriptorReadError, IpcDistanceMatrix, MorganDensityReadError, SaScoreReadError,
};
#[cfg(feature = "cap-depict")]
pub use drawing::DrawingWriteError;
#[cfg(feature = "cap-alignment")]
mod alignment;
#[cfg(feature = "cap-kekulize")]
mod atom_ranking;
#[cfg(feature = "cap-inchi")]
mod inchi;
#[cfg(feature = "cap-matrices")]
mod matrices;
// Concrete error vocabulary shared by source algorithms. These type exports
// do not enable their sibling public operations or parameter constructors.
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-layout",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
pub use cosmolkit_core::{
    AdjustHsError, AromaticityError, AtomPathSubsetCopyError, AtropisomerError,
    AttachmentExpansionError, BondCutError, BondDirectionStereoError, CanonicalRankError,
    ChemistryProblemError, CipRankError, CleanupError, ConjugationError, Coordinate3DReadError,
    CoordinateInputError, DoubleBondStereoError, DoubleLexicalReadError,
    FragmentCoordinateViewError, FullCopyComponentError, HybridizationError, HydrogenError,
    KekulizeError, LegacyStereoError, MatrixError, MoleculeFragmentsError,
    MoleculeFragmentsFailure, OrderedFragmentBuildError, PathError, PeriodicTableError,
    PotentialStereoError, PropertyCacheError, PropertyIntReadError, PropertyStringError,
    PropertyUIntReadError, PropertyULongReadError, RadicalError, RequiredPropertyStringError,
    RingDecomposerError, RingFindingError, SanitizeError, SelectedBondCopyError,
    SelectedSubstanceGroupCopyError, StereoError, StereoOrderError, ThreadCountError,
    TransformError, UIntLexicalReadError, UnsignedStreamArrayError, WedgeError,
    indexed_edits::IndexedGraphError, parser_helpers::ParserCarrierError,
    parser_stereo_order::CxStereoGroupMergeError, parser_stereo_order::ParserStereoOrderError,
};
mod molecule;
#[cfg(feature = "cap-kekulize")]
#[doc(hidden)]
pub use atom_ranking::__configuration_AtomRankParams;
#[cfg(feature = "cap-kekulize")]
pub use atom_ranking::AtomRankParams;
#[cfg(feature = "cap-transforms")]
mod graph_queries;

#[cfg(feature = "cap-transforms")]
pub use cosmolkit_core::GraphPath;

#[doc(hidden)]
pub use cosmolkit_macros::{Configuration, project_configuration};
#[cfg(feature = "cap-transforms")]
pub use graph_queries::*;
mod molecule_builder;
#[cfg(feature = "cap-inchi")]
pub use cosmolkit_inchi::{InchiError, InchiErrorKind};
#[cfg(feature = "cap-inchi")]
pub use inchi::{
    InchiDiagnostic, InchiDiagnosticLevel, InchiReadParams, InchiResult, InchiWriteParams,
    inchi_to_key,
};
#[cfg(feature = "cap-reaction")]
mod reaction;
#[cfg(all(feature = "cap-reaction", not(feature = "cap-smiles")))]
pub use cosmolkit_reaction::CxSmilesFields;
#[cfg(all(feature = "cap-reaction", not(feature = "cap-search")))]
pub use cosmolkit_reaction::SubstructMatchParams;
#[cfg(feature = "cap-fragmentation")]
pub use cosmolkit_reaction::{
    BricsDecompositionError, RecapDecomposition, RecapDecompositionError, RecapLookupError,
};
#[cfg(any(feature = "cap-reaction", feature = "cap-standardization"))]
pub use cosmolkit_reaction::{CxParseError, ReactionApplyError, ReactionParseError};
#[cfg(feature = "cap-reaction")]
pub use cosmolkit_reaction::{
    ReactionApplyParams, ReactionCoordinateSelection, ReactionModelError, ReactionParseParams,
    ReactionRunParams, ReactionSingleRunParams, ReactionTemplateRemovalParams,
    ReactionValidationParams, ReactionWriteError, ReactionWriteParams,
};
#[cfg(any(
    feature = "cap-reaction",
    feature = "cap-fragmentation",
    feature = "cap-standardization"
))]
pub use cosmolkit_reaction::{
    ReactionInitializationError, ReactionProductError, ReactionRole, ReactionRunError,
    ReactionValidationError, ReactionValidationIssue, ReactionValidationIssueKind,
    ReactionValidationReport, ReactionValidationSeverity,
};
#[cfg(feature = "cap-reaction")]
pub(crate) use ops::{
    ApplyReactionAccess, ReactionProductsAccess, ReactionProductsFromInputsAccess, RunAccess,
};
#[cfg(feature = "cap-reaction")]
pub use reaction::{
    Reaction, ReactionApplyResult, ReactionTemplateRemoval, parse_smirks, parse_smirks_with_params,
};
#[cfg(feature = "cap-fingerprints")]
mod fingerprint_batch;
#[cfg(feature = "cap-fingerprints")]
mod fingerprint_params;
#[cfg(feature = "cap-fingerprints")]
pub use fingerprint_batch::{FingerprintBatch, FingerprintBatchError};
#[cfg(feature = "cap-fingerprints")]
mod morgan;
#[cfg(feature = "cap-fingerprints")]
mod morgan_reusable;
#[cfg(feature = "cap-fingerprints")]
pub use morgan_reusable::{
    MorganAtomInvariantsGenerator, MorganBondInvariantsGenerator, MorganCallParams,
    MorganFingerprintGenerator, MorganSettings,
};
#[cfg(feature = "cap-batch")]
mod batch;
#[doc(hidden)]
pub mod ops;
#[cfg(feature = "cap-resonance")]
mod resonance;
#[cfg(feature = "cap-io")]
pub use cosmolkit_io::SdfReadError;
#[cfg(feature = "cap-resonance")]
#[doc(hidden)]
pub use cosmolkit_resonance::{
    __ck_configuration_ResonanceParams, __configuration_ResonanceParams,
};
#[cfg(feature = "cap-resonance")]
pub use cosmolkit_resonance::{Error as ResonanceFailure, ResonanceMethod, ResonanceParams};
#[cfg(feature = "cap-resonance")]
pub(crate) use ops::ResonanceStructureAccess;
#[cfg(feature = "cap-tautomer")]
pub(crate) use ops::{WithAssignedSymmSssrAccess, WithInstalledTautomerScoreCacheAccess};
#[cfg(feature = "cap-resonance")]
pub use resonance::{ResonanceError, ResonanceSupplier};
#[cfg(feature = "cap-io")]
mod sdf;
#[cfg(feature = "cap-batch")]
pub use batch::{
    BatchError, BatchErrorMode, BatchParams, BatchQueryParams, BatchRecord, BatchValidationError,
    MoleculeBatch,
};
#[cfg(all(feature = "cap-batch", feature = "cap-depict"))]
pub use batch::{BatchImageError, BatchImageParams};
#[cfg(feature = "cap-batch")]
pub use cosmolkit_batch::BatchExportReport;
#[cfg(all(feature = "cap-io", feature = "cap-batch"))]
mod sdf_batch;
#[cfg(all(feature = "cap-io", feature = "cap-batch"))]
pub use sdf_batch::{BatchExportParams, SdfBatchIterator, SdfReaderBatchIterator};
#[cfg(feature = "cap-fragmentation")]
mod fragmentation;
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::__ck_configuration_PainsParams;
#[cfg(feature = "cap-fragmentation")]
pub use cosmolkit_search::{BricsBondMatch, RBricsBondMatch};
#[cfg(feature = "cap-search")]
pub use cosmolkit_search::{PainsError, PainsFamily, PainsMatch, PainsParams};
#[cfg(feature = "cap-search")]
pub mod search;
#[cfg(any(
    feature = "cap-descriptors",
    feature = "cap-fragmentation",
    feature = "cap-search"
))]
mod search_target;
#[cfg(feature = "cap-search")]
pub use search::{
    compile_query, maximum_common_substructure, maximum_common_substructure_with_params,
    parse_smarts, parse_smarts_with_params, write_cx_smarts, write_smarts,
};
#[cfg(feature = "cap-smiles")]
mod smiles;
mod strict;

#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-forcefields",
    feature = "cap-descriptors",
    feature = "cap-layout"
))]
pub use cosmolkit_search::MatchError;
#[cfg(any(
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-descriptors"
))]
pub use cosmolkit_search::SmartsWriteError;
#[cfg(feature = "cap-search")]
pub use cosmolkit_search::{
    AtomComparator as McsAtomComparator, BondComparator as McsBondComparator, CompiledQuery,
    MatchResult, McsAtomCompareParameters, McsBondCompareParameters,
    McsCandidateMatchError as McsError, McsError as SearchMcsError, McsParameters,
    McsProgressError, McsResult, SmartsParseParams, SmartsWriteParams, SubstructMatchParams,
};
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-forcefields",
    feature = "cap-descriptors",
    feature = "cap-layout",
    feature = "cap-standardization"
))]
pub use cosmolkit_search::{CxQueryLoweringError, QueryCompileError, SmartsParseError};
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::{ExtraAtomCheck, ExtraBondCheck, ExtraFinalCheck, SearchTarget};
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-fragmentation",
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-forcefields",
    feature = "cap-descriptors",
    feature = "cap-layout",
    feature = "cap-standardization"
))]
pub use cosmolkit_search::{QueryMatchContextError, SubstructMatchError};
#[cfg(any(
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-descriptors"
))]
pub use cosmolkit_smiles::SmartsTraversalError;

pub use binding_contract::conveniences::*;
#[doc(hidden)]
pub use binding_contract::{
    BINDING_CONTRACT, BINDING_CONTRACT_CONVENIENCES, BINDING_CONTRACT_KEYWORDS,
    BINDING_CONTRACT_PROPERTIES, BINDING_CONTRACT_PYTHON_ADAPTERS,
    BINDING_CONTRACT_PYTHON_COLLECTIONS, BindingCallableContract, BindingConfigurationField,
    BindingContractEntry, BindingConvenienceContract, BindingDefault, BindingItem,
    BindingJavascriptProjection, BindingKeywordContract, BindingKind, BindingOwner,
    BindingParameterContract, BindingPropertyAccess, BindingPropertyContract,
    BindingPythonAdapterContract, BindingReceiver, BindingTypeRole, FunctionStatus, StateModel,
};
#[cfg(feature = "cap-bio")]
mod bio;
#[cfg(feature = "cap-bio")]
mod ccd;
#[cfg(feature = "cap-bio")]
pub use ccd::{CcdDictionary, CcdEntry};
#[cfg(feature = "cap-bio")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_CcdComponentParams;
#[cfg(feature = "cap-bio")]
pub use cosmolkit_io::ccd::{
    CcdComponent, CcdComponentAtom, CcdComponentBond, CcdComponentBondType, CcdComponentError,
    CcdComponentErrorKind, CcdComponentParams,
};
#[cfg(all(feature = "cap-bio", feature = "cap-io", feature = "cap-stereo"))]
mod ccd_molecule;
#[cfg(feature = "cap-bio")]
pub use bio::{
    BioAtom, BioChain, BioModel, BioOperationError, BioResidue, BioSelection, BioStructure,
    Protein, ProteinReadError,
};
#[cfg(all(feature = "cap-bio", feature = "cap-io", feature = "cap-stereo"))]
#[doc(hidden)]
pub use ccd_molecule::__configuration_CcdMoleculeParams;
#[cfg(all(feature = "cap-bio", feature = "cap-io", feature = "cap-stereo"))]
pub use ccd_molecule::{CcdConversionError, CcdMoleculeParams, CcdMoleculeResult, CcdStereoSource};
#[cfg(feature = "cap-bio")]
#[doc(hidden)]
pub use cosmolkit_bio::__ck_configuration_BioCrystalCell;
#[cfg(feature = "cap-bio")]
pub use cosmolkit_bio::{
    AltLocLabel, AltLocRequest, AtomAddress, AtomName, AtomSourceIds, BioAltLocGroupId,
    BioAssembly, BioAssemblyError, BioAssemblyGenerator, BioAssemblyId, BioAssemblyOperator,
    BioAssemblySpecialKind, BioAsu, BioAtomId, BioAtomRow, BioBasicRefinementInfo, BioCalcFlag,
    BioChainId, BioChainRow, BioCisPep, BioConnection, BioConnectionKind, BioCoordinateBlock,
    BioCoordinateFormat, BioCrystalCell, BioCrystalInfo, BioDiffractionInfo, BioEntityDbRef,
    BioEntityId, BioEntityRow, BioExperimentInfo, BioExperimentalCrystalInfo, BioHelix,
    BioHelixClass, BioMetadata, BioModRes, BioModelId, BioModelRow, BioNcsOperator,
    BioRefinementInfo, BioRefinementRestraint, BioReflectionsInfo, BioResidueId, BioResidueRow,
    BioRowChainError, BioRowModelError, BioRowSpan, BioRowTraverseError, BioSelectionCopyCause,
    BioSelectionCopyError, BioSelectionMatchError, BioSheet, BioSiftsUnpResidue,
    BioSoftwareClassification, BioSoftwareItem, BioStrand, BioStructureError, BioStructureParts,
    BioStructureSourceState, BioTlsGroup, BioTlsSelection, BioTransform, ChainKind, ChainSourceIds,
    EntityKind, EntitySourceIds, PdbAtomSerial, PdbChainId, PdbSeqId, PolymerKind, ProteinAtomIter,
    ProteinAtomRef, ProteinChainIter, ProteinChainRef, ProteinProjectionError, ProteinResidueIter,
    ProteinResidueRef, ProteinSelectionSummary, ResidueAddress, ResidueCode, ResidueCodeParseError,
    ResidueIdentity, ResidueInfo, ResidueInfoKind, ResidueKind, ResidueName, ResidueSequenceError,
    ResidueSourceIds, UNKNOWN_TABULATED_RESIDUE_INDEX, expand_one_letter,
    expand_one_letter_sequence, find_residue_info, find_residue_info_index, residue_code,
    residue_info, residue_info_checked,
};
#[cfg(feature = "cap-rings")]
pub use cosmolkit_core::RingSearchParams;
#[cfg(all(feature = "cap-bio", feature = "cap-io", feature = "cap-stereo"))]
#[doc(hidden)]
pub use cosmolkit_core::{AtomicSymbolLookupError, StereoFrom3DError};
#[cfg(all(feature = "cap-bio", feature = "cap-io", feature = "cap-stereo"))]
pub use cosmolkit_io::ccd::{
    CcdDate, CcdDescriptor, CcdMoleculeError, CcdProperties, CcdReleaseStatus,
};
#[cfg(feature = "cap-rings")]
mod rings;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-layout",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
pub use cosmolkit_core::AromaticityModel;
#[cfg(feature = "cap-aromaticity")]
pub use cosmolkit_core::AromaticityParams;
#[cfg(feature = "cap-hydrogens")]
pub use cosmolkit_core::{AddHsParams, RemoveHsParams};
#[cfg(feature = "cap-valence")]
pub use cosmolkit_core::{ValenceModel, ValenceParams};
#[cfg(feature = "cap-rings")]
pub use rings::RingSearchResult;
// Detached metadata and its error are always-present model vocabulary.

#[cfg(any(feature = "cap-matrices", feature = "cap-descriptors"))]
pub use cosmolkit_core::DenseMatrix;
#[cfg(feature = "cap-matrices")]
pub use cosmolkit_core::DistanceMatrix3dParams;
#[cfg(feature = "cap-kekulize")]
pub use cosmolkit_core::KekulizeParams;
#[cfg(feature = "cap-transforms")]
pub use cosmolkit_core::{AtomPositionParams, BondCut};
#[cfg(feature = "cap-sanitize")]
pub use cosmolkit_core::{
    ChemistryProblem, ChemistryProblemReport, SanitizeOperations, SanitizeParams,
};
#[cfg(feature = "cap-stereo")]
pub use cosmolkit_core::{
    PotentialStereoCenter, PotentialStereoDescriptor, PotentialStereoInfo, PotentialStereoParams,
    PotentialStereoSpecified, PotentialStereoType, RingStereoRelation, StructureTagParams,
};

#[cfg(feature = "cap-bio")]
pub use cosmolkit_io::cif::{CifReadError, CifReadErrorKind};
#[cfg(feature = "cap-bio")]
pub use cosmolkit_io::{
    BioMmcifReadError, BioMmcifReadStage, BioMmcifWriteError, BioMmcifWriteParams, BioPdbReadError,
    BioPdbReadParams, BioPdbReadStage, BioPdbWriteError, BioPdbWriteParams, BioReadError,
    BioReadParams,
};
#[cfg(feature = "cap-bio")]
pub use cosmolkit_io::{BioSelectionParseError, SelectionSeqidRangeError, SelectionSyntaxError};
pub use cosmolkit_model as model;
pub use cosmolkit_model::*;
pub use cosmolkit_model::{AtomMetadata, ValenceError};
#[cfg(any(
    feature = "cap-fragmentation",
    feature = "cap-smiles",
    feature = "cap-standardization",
    feature = "cap-stereoisomers",
    feature = "cap-descriptors",
    feature = "cap-fingerprints",
    feature = "cap-conformer"
))]
pub use cosmolkit_smiles::{CxCoordinateSelection, SmilesParseError, SmilesStereoError};
#[cfg(feature = "cap-smiles")]
pub use cosmolkit_smiles::{
    CxSmilesFields, CxSmilesWriteParams, RandomSmilesWriteParams, SmilesParseParams,
    SmilesWriteParams,
};
#[cfg(any(
    feature = "cap-stereo",
    feature = "cap-descriptors",
    feature = "cap-fingerprints"
))]
pub use cosmolkit_stereo::CipLabelerError;
#[cfg(feature = "cap-stereo")]
pub use cosmolkit_stereo::{CipLabelOptions, StereoReadError};
#[cfg(feature = "cap-matrices")]
pub use matrices::DistanceMatrixParams;
pub use molecule::{Molecule, MoleculeAtom};
pub use molecule_builder::MoleculeBuilder;
#[cfg(feature = "cap-fingerprints")]
pub use morgan::{MorganFingerprintParams, MorganInvariants, MorganReadError};
#[cfg(feature = "cap-fingerprints")]
mod fingerprint_preparation;
#[cfg(feature = "cap-fingerprints")]
pub use fingerprint_preparation::FingerprintPreparationError;
#[cfg(feature = "cap-fingerprints")]
mod atom_pair;
#[cfg(feature = "cap-fingerprints")]
pub use atom_pair::{AtomPairFingerprintParams, AtomPairReadError};
#[cfg(feature = "cap-fingerprints")]
mod legacy_topological_torsion;
#[cfg(feature = "cap-fingerprints")]
pub use legacy_topological_torsion::LegacyTopologicalTorsionParams;
#[cfg(feature = "cap-fingerprints")]
mod topological_torsion;
#[cfg(feature = "cap-transforms")]
#[doc(hidden)]
pub use cosmolkit_core::{
    __ck_configuration_SubgraphExtractionParams, __configuration_SubgraphExtractionParams,
};
#[cfg(feature = "cap-transforms")]
pub use cosmolkit_core::{SubgraphExtractionParams, SubgraphSelection};
#[cfg(feature = "cap-standardization")]
#[doc(hidden)]
pub use cosmolkit_standardize::{
    __ck_configuration_LargestFragmentChooser, __ck_configuration_UnchargerParams,
    __configuration_LargestFragmentChooser, __configuration_UnchargerParams,
};
#[cfg(feature = "cap-standardization")]
pub use cosmolkit_standardize::{
    ChargePolicyError, FragmentNormalizationError, FragmentPolicyError, FragmentPreparationError,
    FragmentRecombinationError, FragmentRemover, FunctionalGroupNormalizationError,
    LargestFragmentChooser, MetalDisconnectionError, NormalizationCatalogError, UnchargerParams,
};
#[cfg(feature = "cap-transforms")]
#[doc(hidden)]
pub use ops::__configuration_FragmentExtractionParams;
#[cfg(feature = "cap-standardization")]
#[doc(hidden)]
pub use ops::__configuration_StandardizationParentParams;
pub(crate) use ops::DerivedState;
#[cfg(cosmolkit_runtime_privacy_probe)]
pub(crate) use ops::LazyOutputProbeAccess;
#[cfg(feature = "cap-stereo")]
pub(crate) use ops::PotentialStereoAccess;
#[cfg(feature = "cap-stereo")]
#[doc(inline)]
pub use ops::PotentialStereoResult;
#[cfg(feature = "cap-sanitize")]
pub(crate) use ops::SanitizeAccess;
#[cfg(feature = "cap-layout")]
pub(crate) use ops::With2dCoordinatesAccess;
#[cfg(feature = "cap-aromaticity")]
pub(crate) use ops::WithAssignedAromaticityAccess;
#[cfg(feature = "cap-radicals")]
pub(crate) use ops::WithAssignedRadicalsAccess;
#[cfg(feature = "cap-valence")]
pub(crate) use ops::WithAssignedValenceAccess;
#[cfg(feature = "cap-transforms")]
pub(crate) use ops::WithAtomPositionAccess;
#[cfg(feature = "cap-transforms")]
pub(crate) use ops::WithAtomPropertyAccess;
#[cfg(feature = "cap-stereo")]
pub(crate) use ops::WithCipLabelsAccess;
#[cfg(feature = "cap-kekulize")]
pub(crate) use ops::WithKekulizedBondsAccess;
#[cfg(feature = "cap-standardization")]
pub(crate) use ops::{
    AssignCleanupStereochemistryReportAccess, ChooseFragmentReportAccess,
    NormalizeFunctionalGroupsReportAccess, PrepareNormalizationReportAccess,
    RemoveCleanupHydrogensReportAccess, WithDisconnectedMetalsAccess,
    WithFunctionalGroupsNormalizedByFragmentAccess, WithReionizedSitesAccess,
    WithRetainedFragmentAtomsAccess, WithUnchargedSitesAccess,
};
#[doc(hidden)]
pub use ops::{
    BlockAccess, BlockSet, FeatureSpec, FeatureSpecIter, MOLECULE_OPS, MoleculeOpKind,
    MoleculeOpOutput, MoleculeOpSpec, OPERATION_INVARIANT_MATRIX, OperationDomain,
    OperationInvariantEntry, PARITY_MATRIX, ParityMatrixEntry, ParityPolicy, SUPPORT_MATRIX,
    SupportMatrixEntry, feature_spec, feature_specs, operation_invariant,
    operation_invariant_matrix, operation_parity, operation_spec, operation_specs, parity_matrix,
    support_matrix,
};
pub(crate) use ops::{BlockWrite, MultiOutputOpParts, OpParts, OperationBlocks, PreservationProof};
#[cfg(test)]
pub(crate) use ops::{
    CowCoordinatesFailureForTestAccess, CowCoordinatesForTestAccess,
    ReactionApplyReportForTestAccess,
};
#[cfg(feature = "cap-transforms")]
pub(crate) use ops::{
    ExtractSubgraphWithParamsAccess, WithAtomReplacedAccess, WithAtomsRenumberedAccess,
    WithBondReplacedAccess, WithMoleculeAppendedAccess, WithoutAtomAccess,
};
#[cfg(feature = "cap-transforms")]
pub use ops::{FragmentExtractionParams, MappedFragment};
#[cfg(feature = "cap-standardization")]
pub use ops::{
    FragmentStandardizationError, MoleculeStandardizationError, StandardizationParentParams,
};
#[cfg(feature = "cap-transforms")]
pub(crate) use ops::{
    FragmentsAccess, FragmentsWithAtomMappingWithParamsAccess, LargestFragmentAccess,
    WithBondsCutAccess,
};
#[cfg(feature = "cap-transforms")]
pub use ops::{MappedSubgraph, SubgraphMapping};
#[doc(inline)]
pub use ops::{OperationError, UnsupportedFeatureError};
#[cfg(feature = "cap-stereo")]
pub(crate) use ops::{WithChiralTagsFromStructureAccess, WithWedgedBondsAccess};
mod atom_property_access;
pub use atom_property_access::AtomPropertyReadError;
pub(crate) use ops::{PendingMolecule, PendingResult, ResultFinalizer};
#[cfg(feature = "cap-rings")]
pub(crate) use ops::{WithAssignedRingFamiliesAccess, WithAssignedRingsAccess};
#[cfg(feature = "cap-hydrogens")]
pub(crate) use ops::{WithHydrogensAccess, WithoutHydrogensAccess};
#[cfg(feature = "cap-io")]
pub use sdf::{SdfCoordinateMode, SdfError, SdfGraph, SdfReadParams, SdfRecord};
#[cfg(feature = "cap-smiles")]
pub use smiles::{
    FragmentCxSmilesWriteParams, FragmentSmilesWriteParams, SmilesError, SmilesWriteError,
};
#[cfg(feature = "cap-fingerprints")]
pub use topological_torsion::{
    TopologicalTorsionCallParams, TopologicalTorsionFingerprintGenerator,
    TopologicalTorsionFingerprintParams, TopologicalTorsionReadError, TopologicalTorsionSettings,
};

/// Returns RDKit periodic-table metadata for an element, including the dummy (`*`).
///
/// All elements with atomic numbers `0..=118` are supported. The record contains
/// the canonical symbol, period, outer electron count, complete ordered valence
/// list, `Rb0` bond radius in angstroms, atomic weight, and most common isotope
/// mass number. Source-defined zeros
/// and the unrestricted-valence sentinel `-1` are preserved.
///
/// The returned symbol and valence slice borrow immutable shared table data.
/// This query has no options or errors and does not change any molecule.
#[cfg(feature = "cap-valence")]
#[must_use]
pub fn element_info(element: Element) -> ElementInfo {
    // Source: RDKit 2026.03.1, Code/GraphMol/{PeriodicTable,atomic_data}.h.
    // These field-access anchors describe the delegated core table lookup;
    // Element's checked identity satisfies the numeric source preconditions.
    // RDKit✔️✔️: std::string getElementSymbol(UINT atomicNumber) const {
    // RDKit✔️✔️:   PRECONDITION(atomicNumber < byanum.size(), "Atomic number not found");
    // RDKit✔️✔️:   return byanum[atomicNumber].Symbol();
    // RDKit✔️✔️: }
    // RDKit✔️✔️: double getAtomicWeight(UINT atomicNumber) const {
    // RDKit✔️✔️:   PRECONDITION(atomicNumber < byanum.size(), "Atomic number not found");
    // RDKit✔️✔️:   double mass = byanum[atomicNumber].Mass();
    // RDKit✔️✔️:   return mass;
    // RDKit✔️✔️: }
    // RDKit✔️✔️: double getRb0(UINT atomicNumber) const {
    // RDKit✔️✔️:   PRECONDITION(atomicNumber < byanum.size(), "Atomic number not found");
    // RDKit✔️✔️:   return byanum[atomicNumber].Rb0();
    // RDKit✔️✔️: }
    // RDKit✔️✔️: const INT_VECT &getValenceList(UINT atomicNumber) const {
    // RDKit✔️✔️:   PRECONDITION(atomicNumber < byanum.size(), "Atomic number not found");
    // RDKit✔️✔️:   return byanum[atomicNumber].ValenceList();
    // RDKit✔️✔️: }
    // RDKit✔️✔️: int getNouterElecs(UINT atomicNumber) const {
    // RDKit✔️✔️:   PRECONDITION(atomicNumber < byanum.size(), "Atomic number not found");
    // RDKit✔️✔️:   return byanum[atomicNumber].NumOuterShellElec();
    // RDKit✔️✔️: }
    // RDKit✔️✔️: int AtomicNum() const { return anum; }
    // RDKit✔️✔️: unsigned int Row() const { return row; }
    // Warm lookup is O(1), returns a Copy record and borrows the existing
    // static valence slice without allocation. Cold initialization remains
    // the single core-owned table initialization.
    cosmolkit_core::element_info(element)
}

#[cfg(feature = "ctrl-c")]
pub use cosmolkit_core::source_control_c::{disable_ctrl_c, enable_ctrl_c};

/// Returns the crate version at compile time.
#[must_use]
pub fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

#[cfg(feature = "cap-forcefields")]
pub use ops::{
    MmffConformerOptimizationParams, MmffOptimizationError, MmffOptimizationParams,
    MmffOptimizeMoleculeConfResult, MmffOptimizeMoleculeConfsResult, MmffOptimizeMoleculeResult,
};

#[cfg(feature = "cap-forcefields")]
pub(crate) use ops::{WithMmffOptimizedAccess, WithMmffOptimizedConformersAccess};

#[cfg(feature = "cap-forcefields")]
pub use forcefields::{MmffEnergyGradient, MmffEvaluationParams};

#[cfg(feature = "cap-tautomer")]
mod tautomer;
#[cfg(feature = "cap-tautomer")]
pub use cosmolkit_tautomer::TautomerTransformError;
#[cfg(feature = "cap-tautomer")]
pub(crate) use ops::{CanonicalTautomerWithParamsAccess, EnumerateTautomersWithParamsAccess};
#[cfg(feature = "cap-tautomer")]
#[doc(hidden)]
pub use tautomer::canonical_tautomer_from_molecule_hosts_with_params;
#[cfg(feature = "cap-tautomer")]
pub use tautomer::{
    TautomerCatalogError, TautomerEnumeration, TautomerEnumerationCallback,
    TautomerEnumerationStatus, TautomerMoleculeView, TautomerParams, TautomerProgress,
    TautomerRunError, TautomerScore, TautomerScoreParams, TautomerScoreTerm, TautomerScorer,
    canonical_tautomer_from_molecules, canonical_tautomer_from_molecules_with_params,
    default_tautomer_score_terms,
};

#[cfg(all(feature = "cap-bio", feature = "cap-io"))]
pub use bio::BioMoleculeError;
#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{
    AtomCodeExplanation, AtomCodeExplanationError, AtomPairsParameters,
};
#[cfg(all(feature = "cap-bio", feature = "cap-serialization"))]
pub use cosmolkit_io::ProteinTransferError;
#[cfg(feature = "cap-bio")]
pub use cosmolkit_io::{
    AtomSiteIdentityField, CoordinateBlockSelectionError, MissingAtomSiteIdentityField,
    MmcifAssemblyError, MmcifAtomSiteGroupingError, MmcifAtomSiteRowOutOfBounds,
    MmcifAtomSiteScalarError, MmcifCcdRestoreError, MmcifCisPepError, MmcifConnectionError,
    MmcifCrystalInfoError, MmcifEntityInfoError, MmcifHelixError, MmcifLabelAddressError,
    MmcifModResError, MmcifOperationExprError, MmcifSequenceIdError, MmcifSheetError,
    MmcifSiftsUnpError, MmcifTlsInfoError, PdbResidueKeyError,
};
#[cfg(all(feature = "cap-bio", feature = "cap-io"))]
pub use cosmolkit_io::{BioMoleculeConversionError, BioMoleculeParams, PdbPostprocessError};
#[cfg(feature = "cap-bio")]
pub use cosmolkit_io::{
    ChemCompAtomError, ChemCompModelError, JsonError, JsonErrorKind, MmjsonReadError,
    MmjsonStructureError, MmjsonUnexpectedType, MmjsonValueError,
};
#[cfg(feature = "cap-serialization")]
pub use cosmolkit_io::{MoleculeTransferError, PickleError};
#[cfg(feature = "cap-bio")]
pub use cosmolkit_io::{
    PdbAtomFieldError, PdbChargeError, PdbCisPepRecordError, PdbConectError,
    PdbConnectionFinalizationError, PdbCrystalError, PdbDbRefError, PdbHeaderError, PdbHelixError,
    PdbInputFormatError, PdbLinkNameCounter, PdbLinkRecordError, PdbModResError,
    PdbModelTransitionError, PdbMtrixError, PdbReaderCause, PdbRemark3Error, PdbRemark200Error,
    PdbRemark350Error, PdbRemarkError, PdbRemarkFinalizationError, PdbRemarkMetadataError,
    PdbSheetError, PdbSsbondRecordError, PdbSsbondResolutionError, PdbStructureFinalizationError,
};
#[cfg(feature = "cap-fingerprints")]
pub use ops::AtomPairAtomCodeResult;
#[cfg(feature = "cap-fingerprints")]
pub(crate) use ops::WithAtomPairAtomCodeAccess;
#[cfg(feature = "cap-hashing")]
pub(crate) use ops::{MurckoDecomposeAccess, MurckoScaffoldAccess, NetScaffoldAccess};
#[cfg(feature = "cap-forcefields")]
pub use ops::{UffEnergyGradient, UffEvaluationParams};

#[cfg(feature = "cap-hashing")]
mod molecular_hash;

#[cfg(feature = "cap-hashing")]
pub use cosmolkit_core::ScaffoldError;
#[cfg(feature = "cap-hashing")]
pub use cosmolkit_fingerprints::MoleculeHashError;

#[cfg(feature = "cap-transforms")]
pub use cosmolkit_core::{
    Coordinate2DInputParams, Coordinate3DInputParams, CoordinateZPolicy, Replace3DCoordinatesParams,
};

#[cfg(feature = "cap-transforms")]
pub(crate) use ops::{
    With2dCoordinateBlockAccess, With3dCoordinatesAccess, WithAdded3dConformerAccess,
    WithCleared3dConformersAccess, WithOnly3dConformerAccess,
};

#[cfg(feature = "cap-fingerprints")]
mod avalon_fingerprint;
#[cfg(feature = "cap-fingerprints")]
mod layered_fingerprint;
#[cfg(feature = "cap-fingerprints")]
pub use avalon_fingerprint::AvalonFingerprintError;
#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{
    AvalonError as AvalonEngineError, AvalonFingerprintFlags, AvalonFingerprintParams,
};
#[cfg(feature = "cap-fingerprints")]
mod topological_torsion_path;
#[cfg(feature = "cap-alignment")]
pub use cosmolkit_alignment::{
    AlignmentAtomMap, AlignmentParameters, AlignmentResult, AlignmentTransform,
    AllConformerRmsdParameters, BestAlignmentParameters, ConformerAlignmentParameters,
    ConformerAlignmentReport, ConformerRmsd, CoordinateRmsdParameters,
};

#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{
    LAYERED_FINGERPRINT_MAX_LAYERS, LAYERED_FINGERPRINT_SUBSTRUCTURE_LAYERS,
    LAYERED_FINGERPRINT_VERSION, LayeredFingerprintError, LayeredFingerprintLayers,
    LayeredFingerprintParams, LayeredFingerprintResult,
};
#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{TopologicalTorsionPathScoreError, explain_path_score};
#[cfg(feature = "cap-fingerprints")]
pub use layered_fingerprint::{
    fingerprint_layered_query_with_output_with_params, fingerprint_layered_query_with_params,
};

#[cfg(feature = "cap-alignment")]
pub(crate) use ops::{WithAlignedConformersAccess, WithAlignmentToAccess};

#[cfg(feature = "cap-fingerprints")]
mod maccs_fingerprint;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_MaccsFingerprintParams;
#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{MaccsFingerprintError, MaccsFingerprintParams};

#[cfg(any(feature = "cap-conformer", feature = "cap-stereoisomers"))]
mod conformer_projection;

#[cfg(feature = "cap-conformer")]
mod conformer;
#[cfg(feature = "cap-conformer")]
pub use conformer::{ConformerRunError, EmbedFailureCause, EmbedFailureCountError, EmbedParams};
#[cfg(any(feature = "cap-conformer", feature = "cap-stereoisomers"))]
pub use cosmolkit_conformer::{
    BoundKind, BoundsMatrixError, BoundsQueryError, ConformerError, EmbedSeedError,
    GenerationError, GenerationFailure, GraphBoundsError, MatrixAxis, PruningError,
};

#[cfg(feature = "cap-conformer")]
pub use conformer::{EmbedMoleculeResult, EmbedMultipleConfsResult, EmbedTermination};

#[cfg(feature = "cap-conformer")]
pub(crate) use ops::{
    With3dConformerAccess, With3dConformerResultAccess, With3dConformersAccess,
    With3dConformersResultAccess,
};
#[cfg(feature = "cap-fingerprints")]
mod pattern_fingerprint;
#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{
    PATTERN_FINGERPRINT_VERSION, PatternFingerprintError, PatternFingerprintParams,
};
#[cfg(feature = "cap-fingerprints")]
pub use pattern_fingerprint::{fingerprint_pattern_query, fingerprint_pattern_query_with_params};

#[cfg(feature = "cap-fingerprints")]
mod topological_fingerprint;
#[cfg(feature = "cap-fingerprints")]
pub use cosmolkit_fingerprints::{
    TopologicalFingerprintError, TopologicalFingerprintOutput, TopologicalFingerprintOutputRequest,
    TopologicalFingerprintParams, TopologicalFingerprintResult,
};
#[cfg(feature = "cap-fingerprints")]
pub use topological_fingerprint::{
    fingerprint_topological_query_with_output_with_params,
    fingerprint_topological_query_with_params,
};

#[cfg(all(feature = "cap-batch", feature = "cap-fingerprints"))]
pub use cosmolkit_fingerprints::{
    BatchFingerprintAdditionalOutput, BatchFingerprintOutput, BatchFingerprintOutputError,
};

#[cfg(feature = "cap-io")]
mod molecular_io;
#[cfg(feature = "cap-io")]
pub use cosmolkit_io::SdfWriteError;
#[cfg(feature = "cap-io")]
mod property_text;
#[cfg(feature = "cap-io")]
mod sdf_supplier;
#[cfg(feature = "cap-io")]
pub use molecular_io::{
    Mol2PostError, Mol2ReadError, Mol2ReadParams, Mol2Type, MolBlockWriteParams,
    MolCoordinateSelection, MolWriteError, MolecularIoError, PdbReadFlags, PdbWriteError,
    PdbWriteFlags, PdbWriteParams, SdfFormat, XyzReadError, XyzWriteError, XyzWriteParams,
};
#[cfg(feature = "cap-stereoisomers")]
pub use ops::StereoisomerIterator;
#[cfg(feature = "cap-io")]
pub use property_text::property_value_to_text;
#[cfg(feature = "cap-io")]
pub use sdf_supplier::{
    SdfDataset, SdfDatasetIterator, SdfReader, SdfRecordMetadata, SdfRecordStream,
};

#[cfg(feature = "cap-stereoisomers")]
mod stereoisomers;
#[cfg(feature = "cap-stereoisomers")]
pub(crate) use ops::{EnumerateStereoisomersAccess, EnumerateStereoisomersWithRandomBitsAccess};
#[cfg(feature = "cap-stereoisomers")]
pub use stereoisomers::{
    EnumerationError, EnumerationRunError, StereoisomerOptions, StereoisomerRandomSource,
};

#[cfg(feature = "cap-forcefields")]
mod persistent_forcefields;
#[cfg(feature = "cap-forcefields")]
pub use persistent_forcefields::{
    ForceFieldAngleConstraintParams, ForceFieldDistanceConstraintParams, ForceFieldEnergyGradient,
    ForceFieldError, ForceFieldMinimizeOutcome, ForceFieldMinimizeParams,
    ForceFieldPositionConstraintParams, ForceFieldTorsionConstraintParams, MmffForceFieldError,
    MmffForceFieldParams, MolecularForceField, MolecularForceFieldErrorKind, UffForceFieldError,
    UffForceFieldParams,
};

#[cfg(feature = "cap-transforms")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_AtomPositionParams;
#[cfg(feature = "cap-transforms")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_Coordinate3DInputParams;
#[cfg(feature = "cap-matrices")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_DistanceMatrix3dParams;
#[cfg(feature = "cap-kekulize")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_KekulizeParams;
#[cfg(feature = "cap-stereo")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_PotentialStereoParams;
#[cfg(feature = "cap-hydrogens")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_RemoveHsParams;
#[cfg(feature = "cap-transforms")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_Replace3DCoordinatesParams;
#[cfg(feature = "cap-rings")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_RingSearchParams;
#[cfg(feature = "cap-stereo")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_StructureTagParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_PatternFingerprintParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_TopologicalFingerprintOutputRequest;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use cosmolkit_forcefields::__ck_configuration_MmffConformerOptimizationParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use cosmolkit_forcefields::__ck_configuration_MmffEvaluationParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use cosmolkit_forcefields::__ck_configuration_MmffOptimizationParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use cosmolkit_forcefields::__ck_configuration_MmffPropertiesParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use cosmolkit_forcefields::__ck_configuration_UffEvaluationParams;
#[cfg(all(feature = "cap-bio", feature = "cap-io"))]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_BioMoleculeParams;
#[cfg(feature = "cap-bio")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_BioPdbReadParams;
#[cfg(feature = "cap-bio")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_BioPdbWriteParams;
#[cfg(feature = "cap-io")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_XyzWriteParams;
#[cfg(feature = "cap-reaction")]
#[doc(hidden)]
pub use cosmolkit_reaction::__ck_configuration_ReactionApplyParams;
#[cfg(feature = "cap-reaction")]
#[doc(hidden)]
pub use cosmolkit_reaction::__ck_configuration_ReactionTemplateRemovalParams;
#[cfg(feature = "cap-reaction")]
#[doc(hidden)]
pub use cosmolkit_reaction::__ck_configuration_ReactionValidationParams;
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::__ck_configuration_McsAtomCompareParameters;
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::__ck_configuration_McsBondCompareParameters;
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::__ck_configuration_SmartsWriteParams;
#[cfg(feature = "cap-smiles")]
#[doc(hidden)]
pub use cosmolkit_smiles::__ck_configuration_RandomSmilesWriteParams;
#[cfg(feature = "cap-inchi")]
#[doc(hidden)]
pub use inchi::__configuration_InchiReadParams;
#[cfg(feature = "cap-inchi")]
#[doc(hidden)]
pub use inchi::__configuration_InchiWriteParams;
#[cfg(feature = "cap-matrices")]
#[doc(hidden)]
pub use matrices::__configuration_DistanceMatrixParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use ops::__configuration_UffConformerOptimizationParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use ops::__configuration_UffOptimizationParams;

#[cfg(all(feature = "cap-batch", feature = "cap-depict"))]
#[doc(hidden)]
pub use batch::__configuration_BatchImageParams;
#[cfg(feature = "cap-alignment")]
#[doc(hidden)]
pub use cosmolkit_alignment::__ck_configuration_AlignmentParameters;
#[cfg(feature = "cap-alignment")]
#[doc(hidden)]
pub use cosmolkit_alignment::__ck_configuration_AllConformerRmsdParameters;
#[cfg(feature = "cap-alignment")]
#[doc(hidden)]
pub use cosmolkit_alignment::__ck_configuration_BestAlignmentParameters;
#[cfg(feature = "cap-alignment")]
#[doc(hidden)]
pub use cosmolkit_alignment::__ck_configuration_ConformerAlignmentParameters;
#[cfg(feature = "cap-alignment")]
#[doc(hidden)]
pub use cosmolkit_alignment::__ck_configuration_CoordinateRmsdParameters;
#[cfg(feature = "cap-hydrogens")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_AddHsParams;
#[cfg(feature = "cap-layout")]
#[doc(hidden)]
pub use cosmolkit_depict::__ck_configuration_Compute2DCoordinatesParams as __ck_configuration_Coordinate2DParams;
#[cfg(feature = "cap-layout")]
#[doc(hidden)]
pub use cosmolkit_depict::{__ck_configuration_CoordGenParams, __configuration_CoordGenParams};
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_AtomPairGeneratorParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_LayeredFingerprintParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_MorganGeneratorParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_TopologicalFingerprintParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_TopologicalTorsionGeneratorParams;
#[cfg(feature = "cap-reaction")]
#[doc(hidden)]
pub use cosmolkit_reaction::__ck_configuration_ReactionParseParams;
#[cfg(feature = "cap-reaction")]
#[doc(hidden)]
pub use cosmolkit_reaction::__ck_configuration_ReactionRunParams;
#[cfg(feature = "cap-reaction")]
#[doc(hidden)]
pub use cosmolkit_reaction::__ck_configuration_ReactionWriteParams;
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::__ck_configuration_McsParameters;
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::__ck_configuration_SmartsParseParams;
#[cfg(feature = "cap-smiles")]
#[doc(hidden)]
pub use cosmolkit_smiles::__ck_configuration_CxSmilesWriteParams;
#[cfg(feature = "cap-smiles")]
#[doc(hidden)]
pub use cosmolkit_smiles::__ck_configuration_SmilesParseParams;
#[cfg(feature = "cap-stereo")]
#[doc(hidden)]
pub use cosmolkit_stereo::__ck_configuration_CipLabelOptions;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use legacy_topological_torsion::__configuration_LegacyTopologicalTorsionParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use morgan_reusable::__configuration_MorganCallParams;
#[cfg(feature = "cap-smiles")]
#[doc(hidden)]
pub use smiles::__configuration_FragmentCxSmilesWriteParams;
#[cfg(feature = "cap-smiles")]
#[doc(hidden)]
pub use smiles::__configuration_FragmentSmilesWriteParams;
#[cfg(feature = "cap-tautomer")]
#[doc(hidden)]
pub use tautomer::__configuration_TautomerScoreParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use topological_torsion::__configuration_TopologicalTorsionCallParams;

#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use atom_pair::__configuration_AtomPairFingerprintParams;
#[cfg(feature = "cap-batch")]
#[doc(hidden)]
pub use batch::__configuration_BatchParams;
#[cfg(feature = "cap-batch")]
#[doc(hidden)]
pub use batch::__configuration_BatchQueryParams;
#[cfg(feature = "cap-batch")]
#[doc(hidden)]
pub use cosmolkit_batch::__ck_configuration_BatchExportParams;
#[cfg(feature = "cap-conformer")]
#[doc(hidden)]
pub use cosmolkit_conformer::__ck_configuration_EmbedParams;
#[cfg(feature = "cap-aromaticity")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_AromaticityParams;
#[cfg(feature = "cap-transforms")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_Coordinate2DInputParams;
#[cfg(feature = "cap-sanitize")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_SanitizeParams;
#[cfg(feature = "cap-valence")]
#[doc(hidden)]
pub use cosmolkit_core::__ck_configuration_ValenceParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_AtomPairAtomInvariantsGenerator;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use cosmolkit_fingerprints::__ck_configuration_AvalonFingerprintParams;
#[cfg(feature = "cap-bio")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_BioMmcifWriteParams;
#[cfg(feature = "cap-bio")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_BioReadParams;
#[cfg(feature = "cap-io")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_MolBlockWriteParams;
#[cfg(feature = "cap-io")]
#[doc(hidden)]
pub use cosmolkit_io::__ck_configuration_PdbExportParams as __ck_configuration_PdbWriteParams;
#[cfg(feature = "cap-reaction")]
#[doc(hidden)]
pub use cosmolkit_reaction::__ck_configuration_ReactionSingleRunParams;
#[cfg(feature = "cap-search")]
#[doc(hidden)]
pub use cosmolkit_search::__ck_configuration_SubstructMatchParams;
#[cfg(feature = "cap-smiles")]
#[doc(hidden)]
pub use cosmolkit_smiles::__ck_configuration_SmilesWriteParams;
#[cfg(feature = "cap-stereoisomers")]
#[doc(hidden)]
pub use cosmolkit_stereo::__ck_configuration_StereoisomerOptions;
#[cfg(feature = "cap-io")]
#[doc(hidden)]
pub use molecular_io::__configuration_Mol2ReadParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use morgan::__configuration_MorganFingerprintParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use morgan_reusable::__configuration_MorganBondInvariantsGenerator;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use persistent_forcefields::__configuration_ForceFieldAngleConstraintParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use persistent_forcefields::__configuration_ForceFieldDistanceConstraintParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use persistent_forcefields::__configuration_ForceFieldMinimizeParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use persistent_forcefields::__configuration_ForceFieldPositionConstraintParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use persistent_forcefields::__configuration_ForceFieldTorsionConstraintParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use persistent_forcefields::__configuration_MmffForceFieldParams;
#[cfg(feature = "cap-forcefields")]
#[doc(hidden)]
pub use persistent_forcefields::__configuration_UffForceFieldParams;
#[cfg(feature = "cap-io")]
#[doc(hidden)]
pub use sdf::__configuration_SdfReadParams;
#[cfg(feature = "cap-tautomer")]
#[doc(hidden)]
pub use tautomer::__configuration_TautomerParams;
#[cfg(feature = "cap-fingerprints")]
#[doc(hidden)]
pub use topological_torsion::__configuration_TopologicalTorsionFingerprintParams;

#[cfg(feature = "cap-descriptors")]
#[doc(hidden)]
pub use cosmolkit_core::{
    __ck_configuration_GasteigerChargeParams, __configuration_GasteigerChargeParams,
};

#[cfg(feature = "cap-descriptors")]
#[doc(hidden)]
pub use cosmolkit_descriptors::{__ck_configuration_QedWeights, __configuration_QedWeights};

#[cfg(any(feature = "cap-forcefields", feature = "cap-stereoisomers"))]
pub use cosmolkit_forcefields::{
    AutomaticForceFieldConstructionError, ConformerOptimizerCause, ConformerOptimizerError,
    CrystalffTorsionPreferencesError, DistGeomForceFieldError, ForceFieldAngleIndexArgument,
    ForceFieldAngleRangeBound, ForceFieldBondIndexArgument, ForceFieldConstructionError,
    ForceFieldIndexArgument, ForceFieldKernelError, ForceFieldTorsionIndexArgument,
    MissingExplicitHydrogensError, MmffAngleLookupError, MmffBuilderError, MmffOopLookupError,
    MmffOptimizationError as MmffOptimizationSourceError, MmffOptimizationFailure, MmffParamError,
    MmffParamParseCause, MmffParamParseError, MmffTorLookupError, MmffVdwParseError,
    NonbondedAssemblyError, NonbondedFragmentMappingError, OptimizationStageError,
    SerialConformerOptimizationError, SerialCoordinateCountError, SerialResultCapacityError,
    SerialUffOptimizationError, SingleConformerOptimizationError, UffBondMathError, UffBoundsCause,
    UffBoundsError, UffBuilderError, UffConformerError, UffDefaultTorsionQueryError,
    UffEvaluationError, UffEvaluationFailure, UffInversionContributionError,
    UffInversionIndexArgument, UffParamError, UffParameterError, UffParameterErrorKind,
    UffPreparedOptimizationError, UffPreparedValenceField, UffSingleError, UffThreadCountError,
    UffTorsionBondQueryError, UffTypingError, UffTypingInput,
};

#[cfg(any(feature = "cap-alignment", feature = "cap-stereoisomers"))]
pub use cosmolkit_alignment::{AlignmentError, ThreadSelectionError};

#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-layout",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
pub use cosmolkit_core::{SanitizeStage, SubstanceGroupAtomList};
