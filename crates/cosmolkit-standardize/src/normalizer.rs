//! Functional-group normalization with the built-in RDKit 2026.09.3 transforms.
//! Source: MolStandardize/Normalize.cpp and TransformCatalog (BSD-3-Clause).

mod catalog;
mod fragment_input;
mod fragment_recombine;
mod fragment_selection;
#[cfg(test)]
mod tests;

use std::sync::OnceLock;

use cosmolkit_core::{
    RingFindType, RingFindingError, RingInfo, RingSearchParams, SanitizeError, SanitizeOperations,
    SanitizeParams, ValenceAssignment, sanitize_in_place_with_source_state,
    symmetrized_sssr_with_existing,
};
use cosmolkit_model::{CoordinateBlock, MoleculeProperties, TopologyBlock};
use cosmolkit_reaction::{
    Reaction, ReactionApplyError, ReactionInitializationError, ReactionInput, ReactionParseError,
    apply_first_transform, initialize_reaction, parse_smirks,
};

use catalog::NORMALIZATIONS;
pub use fragment_input::{FragmentPreparationError, NormalizationFragment};
pub use fragment_recombine::FragmentRecombinationError;
pub use fragment_selection::FragmentNormalizationError;

/// Select standalone normalization products in source fragment order. Empty input has no components.
pub fn normalize_fragments(
    topology: &TopologyBlock,
    coordinates: &CoordinateBlock,
    properties: &MoleculeProperties,
    rings: Option<&RingInfo>,
) -> Result<Vec<NormalizationFragment>, FragmentNormalizationError> {
    let fragments = fragment_input::extract_fragments(topology, coordinates, properties, rings)?;
    if fragments.is_empty() {
        return Ok(Vec::new());
    }
    let catalog = normalization_transforms()?;
    // RDKit❗✔️:   for (const auto &frag : frags) {
    // RDKit✔️✔️:     frag->updatePropertyCache(false);
    // RDKit✔️✔️:     ROMOL_SPTR nfrag(this->normalizeFragment(*frag, transforms));
    // RDKit✔️✔️:     nfrags.push_back(nfrag);
    // RDKit✔️✔️:   }
    fragments
        .into_iter()
        .enumerate()
        .map(|(index, fragment)| {
            NormalizationFragment::prepare(index, fragment)?.normalize(catalog)
        })
        .collect()
}

/// Return the assembled standalone product, or no product for a zero-atom input.
pub fn normalize_by_fragment(
    topology: &TopologyBlock,
    coordinates: &CoordinateBlock,
    properties: &MoleculeProperties,
    rings: Option<&RingInfo>,
) -> Result<Option<NormalizationFragment>, FragmentNormalizationError> {
    let fragments = normalize_fragments(topology, coordinates, properties, rings)?;
    Ok(fragment_recombine::recombine_normalized_fragments(
        fragments,
    )?)
}

// RDKit✔️✔️:   this->MAX_RESTARTS = 200;
const MAX_RESTARTS: usize = 200;

/// A built-in rule could not be prepared. Ordinals are one-based in catalog order.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum NormalizationCatalogError {
    #[error("could not parse normalization rule {rule} ({name}): {source}")]
    Parse {
        rule: usize,
        name: &'static str,
        source: ReactionParseError,
    },
    #[error("could not initialize normalization rule {rule} ({name}): {source}")]
    Initialization {
        rule: usize,
        name: &'static str,
        source: ReactionInitializationError,
    },
    #[error(
        "normalization rule {rule} ({name}) is not a single-reactant, single-product transform without new atoms"
    )]
    TransformShape { rule: usize, name: &'static str },
}

/// Failure of whole-molecule normalization, including the stage that reached it.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FunctionalGroupNormalizationError {
    #[error(transparent)]
    Catalog(#[from] NormalizationCatalogError),
    #[error("normalization ring preparation: {0}")]
    RingPreparation(#[from] RingFindingError),
    #[error("normalization rule {rule}: {source}")]
    Apply {
        rule: usize,
        source: ReactionApplyError,
    },
    #[error("sanitizing the result of normalization rule {rule}: {source}")]
    Sanitize { rule: usize, source: SanitizeError },
}

fn normalization_transforms() -> Result<&'static [Reaction], NormalizationCatalogError> {
    static TRANSFORMS: OnceLock<Result<Box<[Reaction]>, NormalizationCatalogError>> =
        OnceLock::new();
    TRANSFORMS
        .get_or_init(|| {
            NORMALIZATIONS
                .iter()
                .enumerate()
                .map(|(index, &(name, smarts))| {
                    let rule = index + 1;
                    // RDKit❗✔️:   auto transformation = RxnSmartsToChemicalReaction(smarts);
                    let parsed = parse_smirks(smarts).map_err(|source| {
                        NormalizationCatalogError::Parse { rule, name, source }
                    })?;
                    // RDKit❗✔️:     transform->initReactantMatchers();
                    let reaction =
                        initialize_reaction(&parsed, &Default::default()).map_err(|source| {
                            NormalizationCatalogError::Initialization { rule, name, source }
                        })?;
                    // RDKit✔️✔️:     if (transform->getNumProductTemplates() != 1 ||
                    // RDKit✔️✔️:         transform->getNumReactantTemplates() != 1 ||
                    // RDKit✔️✔️:         transform->getProducts()[0]->getNumAtoms() >
                    // RDKit✔️✔️:             transform->getReactants()[0]->getNumAtoms()) {
                    let ([reactant], [product]) =
                        (reaction.reactant_templates(), reaction.product_templates())
                    else {
                        return Err(NormalizationCatalogError::TransformShape { rule, name });
                    };
                    if product.num_atoms() > reactant.num_atoms() {
                        return Err(NormalizationCatalogError::TransformShape { rule, name });
                    }
                    Ok(reaction)
                })
                .collect()
        })
        .as_deref()
        .map_err(Clone::clone)
}

fn transform_sanitize_params() -> SanitizeParams {
    // ALL includes reserved bits; construct the mask from the named stages.
    use SanitizeOperations as S;
    SanitizeParams {
        operations: S::SYMM_RINGS
            | S::KEKULIZE
            | S::FIND_RADICALS
            | S::SET_AROMATICITY
            | S::SET_CONJUGATION
            | S::SET_HYBRIDIZATION
            | S::CLEANUP_CHIRALITY
            | S::ADJUST_HS
            | S::CLEANUP_ORGANOMETALLICS
            | S::CLEANUP_ATROPISOMERS,
    }
}

/// A first matching functional-group edit, with the original atom and bond rows.
pub struct FunctionalGroupEdit {
    rule: usize,
    topology: TopologyBlock,
    properties: Option<MoleculeProperties>,
}

/// Prepare the ring information used by whole-molecule rule matching, without updating valence.
pub fn prepare_normalization_rings(
    topology: &TopologyBlock,
    rings: &mut Option<RingInfo>,
) -> Result<(), FunctionalGroupNormalizationError> {
    // RDKit✔️✔️:   if (!mol.getNumAtoms()) {
    // RDKit✔️✔️:     return;
    // RDKit✔️✔️:   }
    if topology.atoms.is_empty() {
        return Ok(());
    }
    // RDKit❗✔️:       tparams->getTransformations();
    normalization_transforms()?;
    // RDKit✔️✔️:   if (!mol.getRingInfo()->isSymmSssr()) {
    // RDKit✔️✔️:     MolOps::symmetrizeSSSR(mol);
    // RDKit✔️✔️:   }
    if !rings.as_ref().is_some_and(RingInfo::is_symm_sssr) {
        let state = rings.get_or_insert_with(|| {
            RingInfo::new(
                RingFindType::OtherOrUnknown,
                topology.atoms.len(),
                topology.bonds.len(),
            )
        });
        symmetrized_sssr_with_existing(topology, state, true, &RingSearchParams::default())?;
    }
    Ok(())
}

impl FunctionalGroupEdit {
    /// Apply the first matching catalog rule to a detached copy. The input
    /// remains borrowed on a pass without an edit.
    pub fn first(
        topology: &TopologyBlock,
        coordinates: &CoordinateBlock,
        properties: &MoleculeProperties,
        rings: Option<&RingInfo>,
        valence: Option<&ValenceAssignment>,
    ) -> Result<Option<Self>, FunctionalGroupNormalizationError> {
        // RDKit❗❌:     for (auto &transform : transforms) {
        // RDKit❗❌:       constexpr bool removeUnmatchedAtoms = false;
        // RDKit❗❌:       if (transform->runReactant(mol, removeUnmatchedAtoms)) {
        // The reaction owner clones topology on a match, not for every trial.
        let input = ReactionInput {
            topology,
            coordinates,
            properties,
            rings,
            valence,
        };
        for (index, transform) in normalization_transforms()?.iter().enumerate() {
            let rule = index + 1;
            let changes = apply_first_transform(transform, input)
                .map_err(|source| FunctionalGroupNormalizationError::Apply { rule, source })?;
            if let Some((topology, _)) = changes.change {
                return Ok(Some(Self {
                    rule,
                    topology,
                    properties: changes.properties,
                }));
            }
        }
        Ok(None)
    }

    /// Install this edit, sanitize its result, and continue the same catalog traversal.
    pub fn finish(
        mut self,
        topology: &mut TopologyBlock,
        coordinates: &CoordinateBlock,
        properties: &mut MoleculeProperties,
        rings: &mut Option<RingInfo>,
        valence: &mut Option<ValenceAssignment>,
    ) -> Result<(), FunctionalGroupNormalizationError> {
        // RDKit❗❌:   for (unsigned int i = 0; i < MAX_RESTARTS; ++i) {
        for restart in 0..MAX_RESTARTS {
            *topology = self.topology;
            if let Some(updated) = self.properties {
                *properties = updated;
            }

            // RDKit❗✔️:         constexpr unsigned int sanitizeOps = MolOps::SANITIZE_ALL ^
            // RDKit❗✔️:                                              MolOps::SANITIZE_CLEANUP ^
            // RDKit❗✔️:                                              MolOps::SANITIZE_PROPERTIES;
            // RDKit❗✔️:         try {
            // RDKit❗✔️:           MolOps::sanitizeMol(mol, failed, sanitizeOps);
            // RDKit❗✔️:         } catch (MolSanitizeException &) {
            match sanitize_in_place_with_source_state(
                topology,
                properties,
                rings,
                &transform_sanitize_params(),
                None,
            ) {
                Ok(rows) => *valence = Some(rows),
                Err(source) => {
                    *valence = Some(ValenceAssignment::from_stored_fields(&topology.atoms));
                    if !source.is_mol_sanitize_exception() {
                        return Err(FunctionalGroupNormalizationError::Sanitize {
                            rule: self.rule,
                            source,
                        });
                    }
                }
            }

            // RDKit✔️✔️:         loop_break = true;
            // RDKit✔️✔️:         break;
            if restart + 1 == MAX_RESTARTS {
                break;
            }
            // RDKit✔️✔️:     if (!loop_break) {
            // RDKit✔️✔️:       return;
            // RDKit✔️✔️:     }
            let Some(next) = Self::first(
                topology,
                coordinates,
                properties,
                rings.as_ref(),
                valence.as_ref(),
            )?
            else {
                break;
            };
            self = next;
        }
        Ok(())
    }
}

/// Normalize a detached whole molecule. A propagated error leaves its working state intact
/// up to the failing source instruction.
pub fn normalize_functional_groups(
    topology: &mut TopologyBlock,
    coordinates: &CoordinateBlock,
    properties: &mut MoleculeProperties,
    rings: &mut Option<RingInfo>,
    valence: &mut Option<ValenceAssignment>,
) -> Result<(), FunctionalGroupNormalizationError> {
    if topology.atoms.is_empty() {
        return Ok(());
    }
    prepare_normalization_rings(topology, rings)?;
    if let Some(edit) = FunctionalGroupEdit::first(
        topology,
        coordinates,
        properties,
        rings.as_ref(),
        valence.as_ref(),
    )? {
        edit.finish(topology, coordinates, properties, rings, valence)?;
    }
    Ok(())
}
