//! Bindings for MolStandardize fragment and charge policies.
use crate::standardization_errors::{
    FragmentPolicyError, FragmentStandardizationError, MoleculeStandardizationError,
};
use crate::{Molecule, input, operation_errors::OperationError};
use cosmolkit as ck;
use serde::Deserialize;
use tsify::{Ts, Tsify};
use wasm_bindgen::prelude::*;

ck::__ck_configuration_StandardizationParentParams!(
    crate::project_parameters,
    ck::StandardizationParentParams,
    {},
    { StandardizationParentParams }
);
ck::__ck_configuration_LargestFragmentChooser!(
    crate::project_parameters,
    ck::LargestFragmentChooser,
    {},
    { LargestFragmentChooser }
);
ck::__ck_configuration_UnchargerParams!(crate::project_parameters, ck::UnchargerParams, {}, {
    UnchargerParams
});

/// Reusable ordered catalog for removing whole components of a molecule.
#[wasm_bindgen]
pub struct FragmentRemover(ck::FragmentRemover);
crate::fields::value_field!(
    ck::FragmentRemover,
    FragmentRemover,
    FragmentRemoverInput,
    "FragmentRemover"
);

#[derive(Deserialize, Tsify)]
#[serde(default, rename_all = "camelCase")]
pub struct FragmentRemoverOptions {
    #[tsify(optional)]
    leave_last: bool,
    #[tsify(optional)]
    skip_if_all_match: bool,
}

impl Default for FragmentRemoverOptions {
    fn default() -> Self {
        Self {
            leave_last: true,
            skip_if_all_match: false,
        }
    }
}

#[derive(Deserialize, Tsify)]
#[serde(default, rename_all = "camelCase")]
pub struct CustomFragmentRemoverOptions {
    #[tsify(optional)]
    leave_last: bool,
    #[tsify(optional)]
    skip_if_all_match: bool,
    #[tsify(optional)]
    prepare_ring_info: bool,
}

impl Default for CustomFragmentRemoverOptions {
    fn default() -> Self {
        let options = FragmentRemoverOptions::default();
        Self {
            leave_last: options.leave_last,
            skip_if_all_match: options.skip_if_all_match,
            prepare_ring_info: false,
        }
    }
}

#[derive(Deserialize, Tsify)]
#[serde(transparent)]
pub struct FragmentRuleRows(
    #[tsify(type = "ReadonlyArray<readonly [string, string]>")] Vec<Vec<String>>,
);

#[wasm_bindgen]
impl FragmentRemover {
    /// Use the built-in MolStandardize salt and solvent rules.
    #[wasm_bindgen(constructor)]
    pub fn new(options: Option<Ts<FragmentRemoverOptions>>) -> Result<Self, JsValue> {
        let policy = match options {
            Some(value) => {
                input::check_options(&value.js_value(), &["leaveLast", "skipIfAllMatch"])?;
                let options: FragmentRemoverOptions = input::decode(value)?;
                ck::FragmentRemover::new(options.leave_last, options.skip_if_all_match)
            }
            None => ck::FragmentRemover::try_default(),
        };
        policy.map(Self).map_err(FragmentPolicyError::from_rust)
    }

    /// Replace the built-in catalog with ordered [name, SMARTS] pairs. Set
    /// prepareRingInfo to evaluate ring predicates on unsanitized components.
    #[wasm_bindgen(js_name = fromRules)]
    pub fn from_rules(
        rules: Ts<FragmentRuleRows>,
        options: Option<Ts<CustomFragmentRemoverOptions>>,
    ) -> Result<Self, JsValue> {
        let options = match options {
            Some(value) => {
                input::check_options(
                    &value.js_value(),
                    &["leaveLast", "skipIfAllMatch", "prepareRingInfo"],
                )?;
                input::decode(value)?
            }
            None => CustomFragmentRemoverOptions::default(),
        };
        let rules = input::decode(rules)?
            .0
            .into_iter()
            .map(|row| {
                input::fixed_array::<String, 2, serde::de::value::Error>(row)
                    .map(|[name, smarts]| (name, smarts))
                    .map_err(|e| JsValue::from(js_sys::TypeError::new(&e.to_string())))
            })
            .collect::<Result<Vec<_>, _>>()?;
        ck::FragmentRemover::from_rules(
            &rules,
            options.leave_last,
            options.skip_if_all_match,
            options.prepare_ring_info,
        )
        .map(Self)
        .map_err(FragmentPolicyError::from_rust)
    }

    /// Keep the group present before the last matching rule would empty the molecule.
    #[wasm_bindgen(getter, js_name = leaveLast)]
    pub fn leave_last(&self) -> bool {
        self.0.leave_last()
    }

    /// Keep the original molecule when every component matches, overriding leaveLast.
    #[wasm_bindgen(getter, js_name = skipIfAllMatch)]
    pub fn skip_if_all_match(&self) -> bool {
        self.0.skip_if_all_match()
    }

    /// Prepare ring information on components used for matching.
    #[wasm_bindgen(getter, js_name = prepareRingInfo)]
    pub fn prepare_ring_info(&self) -> bool {
        self.0.prepare_ring_info()
    }
}

impl FragmentRemover {
    fn with_policy<R>(
        value: Option<&FragmentRemoverInput>,
        apply: impl FnOnce(&ck::FragmentRemover) -> Result<R, JsValue>,
    ) -> Result<R, JsValue> {
        Self::with_optional_ref(value, |policy| match policy {
            Some(policy) => apply(policy),
            None => apply(&Self::new(None)?.0),
        })
    }
}

#[wasm_bindgen]
impl Molecule {
    /// Return a copy after default metal disconnection and charge adjustment.
    #[wasm_bindgen(js_name = withDisconnectedMetals)]
    pub fn with_disconnected_metals(&self) -> Result<Molecule, JsValue> {
        self.0
            .with_disconnected_metals()
            .map(Molecule)
            .map_err(MoleculeStandardizationError::from_rust)
    }

    /// Disconnect default metal–ligand bonds in place.
    #[wasm_bindgen(js_name = disconnectMetals_)]
    pub fn disconnect_metals_(&mut self) -> Result<(), JsValue> {
        self.0
            .disconnect_metals_()
            .map_err(MoleculeStandardizationError::from_rust)
    }

    /// Return a copy after whole-molecule functional-group normalization.
    #[wasm_bindgen(js_name = withNormalizedFunctionalGroups)]
    pub fn with_normalized_functional_groups(&self) -> Result<Molecule, JsValue> {
        self.0
            .with_normalized_functional_groups()
            .map(Molecule)
            .map_err(MoleculeStandardizationError::from_rust)
    }

    /// Normalize functional groups in place without splitting fragments.
    #[wasm_bindgen(js_name = normalizeFunctionalGroups_)]
    pub fn normalize_functional_groups_(&mut self) -> Result<(), JsValue> {
        self.0
            .normalize_functional_groups_()
            .map_err(MoleculeStandardizationError::from_rust)
    }

    /// Return a copy after standalone fragment-by-fragment normalization.
    #[wasm_bindgen(js_name = withFunctionalGroupsNormalizedByFragment)]
    pub fn with_functional_groups_normalized_by_fragment(&self) -> Result<Molecule, JsValue> {
        self.0
            .with_functional_groups_normalized_by_fragment()
            .map(Molecule)
            .map_err(MoleculeStandardizationError::from_rust)
    }

    /// Return a copy after the cleanup pipeline.
    #[wasm_bindgen(js_name = withCleanedStructure)]
    pub fn with_cleaned_structure(&self) -> Result<Molecule, JsValue> {
        self.0
            .with_cleaned_structure()
            .map(Molecule)
            .map_err(MoleculeStandardizationError::from_rust)
    }

    /// Run the cleanup pipeline in place.
    #[wasm_bindgen(js_name = cleanStructure_)]
    pub fn clean_structure_(&mut self) -> Result<(), JsValue> {
        self.0
            .clean_structure_()
            .map_err(MoleculeStandardizationError::from_rust)
    }

    /// Select the representative fragment, optionally skipping preliminary cleanup.
    #[wasm_bindgen(js_name = withFragmentParent)]
    pub fn with_fragment_parent(
        &self,
        params: Option<StandardizationParentParamsInput>,
    ) -> Result<Molecule, JsValue> {
        StandardizationParentParams::with_input(params.as_ref(), |params| {
            self.0
                .with_fragment_parent_with_params(params)
                .map(Molecule)
                .map_err(MoleculeStandardizationError::from_rust)
        })
    }

    /// Select the representative fragment in place.
    #[wasm_bindgen(js_name = fragmentParent_)]
    pub fn fragment_parent_(
        &mut self,
        params: Option<StandardizationParentParamsInput>,
    ) -> Result<(), JsValue> {
        StandardizationParentParams::with_input(params.as_ref(), |params| {
            self.0
                .fragment_parent_with_params_(params)
                .map_err(MoleculeStandardizationError::from_rust)
        })
    }

    /// Uncharge the fragment parent and run final cleanup, even when preliminary cleanup is skipped.
    #[wasm_bindgen(js_name = withChargeParent)]
    pub fn with_charge_parent(
        &self,
        params: Option<StandardizationParentParamsInput>,
    ) -> Result<Molecule, JsValue> {
        StandardizationParentParams::with_input(params.as_ref(), |params| {
            self.0
                .with_charge_parent_with_params(params)
                .map(Molecule)
                .map_err(MoleculeStandardizationError::from_rust)
        })
    }

    /// Replace this molecule with its charge parent.
    #[wasm_bindgen(js_name = chargeParent_)]
    pub fn charge_parent_(
        &mut self,
        params: Option<StandardizationParentParamsInput>,
    ) -> Result<(), JsValue> {
        StandardizationParentParams::with_input(params.as_ref(), |params| {
            self.0
                .charge_parent_with_params_(params)
                .map_err(MoleculeStandardizationError::from_rust)
        })
    }

    /// Select the representative component and sanitize the returned molecule.
    #[wasm_bindgen(js_name = withLargestFragmentChosen)]
    pub fn with_largest_fragment_chosen(
        &self,
        chooser: Option<LargestFragmentChooserInput>,
    ) -> Result<Molecule, JsValue> {
        LargestFragmentChooser::with_input(chooser.as_ref(), |policy| {
            self.0
                .with_largest_fragment_chosen(policy)
                .map(Molecule)
                .map_err(FragmentStandardizationError::from_rust)
        })
    }

    /// Retain the representative component in this molecule without final sanitization.
    #[wasm_bindgen(js_name = chooseLargestFragment_)]
    pub fn choose_largest_fragment_(
        &mut self,
        chooser: Option<LargestFragmentChooserInput>,
    ) -> Result<(), JsValue> {
        LargestFragmentChooser::with_input(chooser.as_ref(), |policy| {
            self.0
                .choose_largest_fragment_(policy)
                .map_err(FragmentStandardizationError::from_rust)
        })
    }

    /// Return a molecule after applying the supplied or built-in removal catalog.
    #[wasm_bindgen(js_name = withoutMatchedFragments)]
    pub fn without_matched_fragments(
        &self,
        remover: Option<FragmentRemoverInput>,
    ) -> Result<Molecule, JsValue> {
        FragmentRemover::with_policy(remover.as_ref(), |policy| {
            self.0
                .without_matched_fragments(policy)
                .map(Molecule)
                .map_err(FragmentStandardizationError::from_rust)
        })
    }

    /// Remove whole matching components from this molecule without final sanitization.
    #[wasm_bindgen(js_name = removeMatchedFragments_)]
    pub fn remove_matched_fragments_(
        &mut self,
        remover: Option<FragmentRemoverInput>,
    ) -> Result<(), JsValue> {
        FragmentRemover::with_policy(remover.as_ref(), |policy| {
            self.0
                .remove_matched_fragments_(policy)
                .map_err(FragmentStandardizationError::from_rust)
        })
    }

    /// Return a copy after reionizing charge sites with the default policy.
    /// This operation does not guarantee a neutral molecule.
    #[wasm_bindgen(js_name = withReionizedSites)]
    pub fn with_reionized_sites(&self) -> Result<Molecule, JsValue> {
        self.0
            .with_reionized_sites()
            .map(Molecule)
            .map_err(OperationError::from_rust)
    }

    /// Reionize in place. A strict valence failure retains the atom edits reached.
    #[wasm_bindgen(js_name = reionize_)]
    pub fn reionize_(&mut self) -> Result<(), JsValue> {
        self.0.reionize_().map_err(OperationError::from_rust)
    }

    /// Neutralize eligible sites on a copy using the default or supplied policy.
    #[wasm_bindgen(js_name = withUnchargedSites)]
    pub fn with_uncharged_sites(
        &self,
        params: Option<UnchargerParamsInput>,
    ) -> Result<Molecule, JsValue> {
        UnchargerParams::with_input(params.as_ref(), |policy| {
            self.0
                .with_uncharged_sites_with_params(policy)
                .map(Molecule)
                .map_err(OperationError::from_rust)
        })
    }

    /// Neutralize eligible sites in place using the default or supplied policy.
    #[wasm_bindgen(js_name = uncharge_)]
    pub fn uncharge_(&mut self, params: Option<UnchargerParamsInput>) -> Result<(), JsValue> {
        UnchargerParams::with_input(params.as_ref(), |policy| {
            self.0
                .uncharge_with_params_(policy)
                .map_err(OperationError::from_rust)
        })
    }
}
