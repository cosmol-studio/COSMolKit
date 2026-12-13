//! Standalone normalization: choose one reaction product within each fragment.
use std::collections::BTreeSet;

use cosmolkit_core::{SanitizeError, sanitize_in_place_with_source_state};
use cosmolkit_model::{AtomId, BondId, PropertyText};
use cosmolkit_reaction::{
    Reaction, ReactionInput, ReactionProduct, ReactionRowOrigin, ReactionRunError,
    run_transform_products,
};
use cosmolkit_smiles::{SmilesParseError, write_smiles_recording_order};

use super::fragment_input::{FragmentPreparationError, NormalizationFragment};
use super::{MAX_RESTARTS, NormalizationCatalogError, transform_sanitize_params};

#[derive(Clone, Debug, PartialEq, thiserror::Error)]
pub enum FragmentNormalizationError {
    #[error(transparent)]
    Catalog(#[from] NormalizationCatalogError),
    #[error("preparing normalization fragments: {0}")]
    Preparation(#[from] FragmentPreparationError),
    #[error("recombining normalization fragments: {0}")]
    Recombination(#[from] super::fragment_recombine::FragmentRecombinationError),
    #[error("generating products for normalization rule {rule}: {source}")]
    Products {
        rule: usize,
        source: ReactionRunError,
    },
    #[error("normalization rule {rule}, product set {set} contained no product molecule")]
    EmptyProductSet { rule: usize, set: usize },
    #[error("sanitizing a product of normalization rule {rule}: {source}")]
    Sanitize { rule: usize, source: SanitizeError },
    #[error("writing the product SMILES for normalization rule {rule}: {source}")]
    CanonicalSmiles {
        rule: usize,
        source: SmilesParseError,
    },
    #[error(
        "normalization rule {rule}: invalid {kind} origin {input}:{row} (one input with {count} rows)"
    )]
    InvalidOrigin {
        rule: usize,
        kind: &'static str,
        input: usize,
        row: usize,
        count: usize,
    },
}

impl NormalizationFragment {
    /// Select the reference product for this prepared fragment, including its reaction metadata.
    pub(super) fn normalize(
        mut self,
        transforms: &[Reaction],
    ) -> Result<Self, FragmentNormalizationError> {
        // RDKit✔️✔️:   std::set<std::string> seenProductSmiles;
        let mut accepted = BTreeSet::new();
        // RDKit❗❌:   for (unsigned int i = 0; i < MAX_RESTARTS; ++i) {
        'restart: for _ in 0..MAX_RESTARTS {
            // RDKit❗❌:     for (auto &transform : transforms) {
            // RDKit❗❌:       SmilesMolPair product = applyTransform(nfrag, *transform);
            for (index, transform) in transforms.iter().enumerate() {
                if let Some((key, product)) = self.apply_rule(index + 1, transform)? {
                    // RDKit✔️✔️:       if (!product.first.empty() && !seenProductSmiles.count(product.first)) {
                    // RDKit✔️✔️:         seenProductSmiles.insert(product.first);
                    // RDKit✔️✔️:         nfrag = product.second;
                    if !key.is_empty() && accepted.insert(key) {
                        self = product;
                        continue 'restart;
                    }
                }
            }
            // RDKit✔️✔️:     if (!loop_break) {
            // RDKit✔️✔️:       return nfrag;
            break;
        }
        Ok(self)
    }

    fn apply_rule(
        &self,
        rule: usize,
        transform: &Reaction,
    ) -> Result<Option<(PropertyText, Self)>, FragmentNormalizationError> {
        let mut selected: Option<(PropertyText, Self)> = None;
        // RDKit❗❌:   for (unsigned int i = 0; i < 20; ++i) {
        for _ in 0..20 {
            let input = selected.as_ref().map_or(self, |(_, fragment)| fragment);
            let Some((key, product)) = input.select_product(rule, transform)? else {
                // RDKit✔️✔️:       if (i) {
                // RDKit✔️✔️:         return smilesMolPair;
                // RDKit✔️✔️:       return std::make_pair(std::string(), nullptr);
                break;
            };
            selected = Some((key, input.with_product(rule, product)?));
        }
        Ok(selected)
    }

    fn select_product(
        &self,
        rule: usize,
        transform: &Reaction,
    ) -> Result<Option<(PropertyText, ReactionProduct)>, FragmentNormalizationError> {
        let input = ReactionInput {
            topology: &self.topology,
            coordinates: &self.coordinates,
            properties: &self.properties,
            rings: self.rings.as_ref(),
            valence: Some(&self.valence),
        };
        // RDKit❗❌:     std::vector<MOL_SPTR_VECT> products =
        // RDKit❗❌:         transform.runReactants({smilesMolPair.second});
        let sets = run_transform_products(transform, input)
            .map_err(|source| FragmentNormalizationError::Products { rule, source })?;
        // RDKit✔️🔝:     std::map<std::string, ROMOL_SPTR> pdts;
        // Retain only the current minimum. Later products with equal keys
        // replace it, so no other map entry can affect the selected product.
        let mut best: Option<(PropertyText, ReactionProduct)> = None;
        // RDKit❗❌:     for (auto &pdt : products) {
        for (set, products) in sets.into_iter().enumerate() {
            // RDKit✔️✔️:         auto *tmol = static_cast<RWMol *>(pdt.front().get());
            let mut product = products
                .into_iter()
                .next()
                .ok_or(FragmentNormalizationError::EmptyProductSet { rule, set })?;
            // RDKit❗✔️:         MolOps::sanitizeMol(*tmol, failed, sanitizeOps);
            match sanitize_in_place_with_source_state(
                &mut product.topology,
                &mut product.properties,
                &mut product.rings,
                &transform_sanitize_params(),
                None,
            ) {
                Ok(valence) => product.valence = valence,
                Err(source) if source.is_mol_sanitize_exception() => continue,
                Err(source) => return Err(FragmentNormalizationError::Sanitize { rule, source }),
            }
            // RDKit❗❌:         pdts[MolToSmiles(*tmol)] = pdt.front();
            // RDKit❗✔️:       } catch (MolSanitizeException &) {
            let key = match write_smiles_recording_order(
                &product.topology,
                &product.coordinates,
                &mut product.properties,
                product.rings.as_ref(),
            ) {
                Ok(key) => key,
                Err(SmilesParseError::WriterKekulize(source))
                    if source.is_mol_sanitize_exception() =>
                {
                    continue;
                }
                Err(source) => {
                    return Err(FragmentNormalizationError::CanonicalSmiles { rule, source });
                }
            };
            // RDKit✔️🔝:       smilesMolPair = std::move(*pdts.begin());
            if best.as_ref().is_none_or(|(prior, _)| key <= *prior) {
                best = Some((key, product));
            }
        }
        Ok(best)
    }

    fn with_product(
        &self,
        rule: usize,
        product: ReactionProduct,
    ) -> Result<Self, FragmentNormalizationError> {
        // react_atom_idx belongs to the immediate reactant. Compose the separate
        // runtime origins without modifying that product property.
        let atom_origins = original_rows(
            rule,
            "atom",
            product.atom_origins,
            &self.atom_origins,
            AtomId::index,
        )?;
        let bond_origins = original_rows(
            rule,
            "bond",
            product.bond_origins,
            &self.bond_origins,
            BondId::index,
        )?;
        Ok(Self {
            topology: product.topology,
            coordinates: product.coordinates,
            properties: product.properties,
            rings: product.rings,
            valence: product.valence,
            atom_origins,
            bond_origins,
        })
    }
}

fn original_rows<Row: Copy>(
    rule: usize,
    kind: &'static str,
    origins: Vec<Option<ReactionRowOrigin<Row>>>,
    original: &[Option<Row>],
    index: impl Fn(Row) -> usize,
) -> Result<Vec<Option<Row>>, FragmentNormalizationError> {
    origins
        .into_iter()
        .map(|origin| {
            let Some(origin) = origin else {
                return Ok(None);
            };
            let row = index(origin.row);
            if origin.input == 0
                && let Some(source) = original.get(row)
            {
                return Ok(*source);
            }
            Err(FragmentNormalizationError::InvalidOrigin {
                rule,
                kind,
                input: origin.input,
                row,
                count: original.len(),
            })
        })
        .collect()
}

#[cfg(test)]
mod limits {
    use super::super::tests::fragment_for_selection;
    use super::*;
    use cosmolkit_reaction::{initialize_reaction, parse_smirks};

    fn transform(smirks: &str) -> Reaction {
        initialize_reaction(&parse_smirks(smirks).unwrap(), &Default::default()).unwrap()
    }

    #[test]
    fn a_rule_returns_its_twentieth_product_even_if_another_site_remains() {
        let smiles = format!("[13CH3]{}[12CH3]", "[12CH2]".repeat(20));
        let fragment = fragment_for_selection(&smiles);
        let spread = transform("[13C:1]-[12C:2]>>[13C:1]-[13C:2]");
        let (_, product) = fragment.apply_rule(1, &spread).unwrap().unwrap();
        let count = |f: &NormalizationFragment| {
            f.topology
                .atoms
                .iter()
                .filter(|a| a.isotope() == Some(13))
                .count()
        };
        assert_eq!(count(&product), 21);
        assert_eq!(count(&fragment.normalize(&[spread]).unwrap()), 22);
    }

    #[test]
    fn the_two_hundredth_accepted_rule_returns_a_product_without_another_restart() {
        // Each rule changes one isotope once, so an extra restart has an observable product.
        let rules: Vec<_> = (1..=201)
            .map(|n| transform(&format!("[{n}C:1]>>[{}C:1]", n + 1)))
            .collect();
        let product = fragment_for_selection("[1CH4]").normalize(&rules).unwrap();
        assert_eq!(product.topology.atoms[0].isotope(), Some(201));
    }

    #[test]
    fn a_previously_accepted_proposal_advances_to_the_next_rule() {
        let rules = ["[13C:1]>>[14C:1]", "[14C:1]>>[13C:1]", "[13C:1]>>[15C:1]"].map(transform);
        let product = fragment_for_selection("[13CH4]").normalize(&rules).unwrap();
        assert_eq!(product.topology.atoms[0].isotope(), Some(15));
    }
}
