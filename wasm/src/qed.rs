use crate::{Molecule, descriptor_errors::DescriptorReadError, errors::enum_error, input};
use cosmolkit as ck;
use tsify::Ts;
use wasm_bindgen::prelude::*;

enum_error!(QedScoreError, QedScoreErrorKind, ck::QedScoreError, {
    ZeroWeightSum => ck::QedScoreError::ZeroWeightSum,
    Overflow => ck::QedScoreError::Overflow { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn field(&self) -> Option<String> {
        match self.inner.as_ref() {
            ck::QedScoreError::Overflow { field } => Some((*field).into()),
            ck::QedScoreError::ZeroWeightSum => None,
        }
    }
});

#[derive(serde::Deserialize, tsify::Tsify)]
#[serde(deny_unknown_fields)]
pub struct QedWeightValues {
    mw: f64,
    alogp: f64,
    hba: f64,
    hbd: f64,
    psa: f64,
    rotb: f64,
    arom: f64,
    alerts: f64,
}

/// The eight molecular values used to calculate QED.
#[wasm_bindgen]
pub struct QedProperties(ck::QedProperties);

/// The eight QED component desirabilities after their ADS transforms.
#[wasm_bindgen]
pub struct QedDesirabilities(ck::QedDesirabilities);

/// Named weights for the eight QED components.
#[wasm_bindgen]
pub struct QedWeights(ck::QedWeights);

#[wasm_bindgen]
impl QedProperties {
    /// Molecular weight after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn mw(&self) -> f64 {
        self.0.mw
    }

    /// Wildman–Crippen logP after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn alogp(&self) -> f64 {
        self.0.alogp
    }

    /// QED hydrogen-bond acceptor count after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn hba(&self) -> u32 {
        self.0.hba
    }

    /// Hydrogen-bond donor count after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn hbd(&self) -> u32 {
        self.0.hbd
    }

    /// Topological polar surface area after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn psa(&self) -> f64 {
        self.0.psa
    }

    /// Strict rotatable bond count after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn rotb(&self) -> u32 {
        self.0.rotb
    }

    /// QED aromatic ring count after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn arom(&self) -> u32 {
        self.0.arom
    }

    /// Number of matching QED structural-alert rules after QED hydrogen removal.
    #[wasm_bindgen(getter)]
    pub fn alerts(&self) -> u32 {
        self.0.alerts
    }

    /// Apply the QED desirability function for each component.
    pub fn desirabilities(&self) -> Result<QedDesirabilities, JsValue> {
        self.0
            .desirabilities()
            .map(QedDesirabilities)
            .map_err(QedScoreError::from_rust)
    }

    /// Compute a weighted QED score from the saved components.
    pub fn score(&self, weights: &QedWeights) -> Result<f64, JsValue> {
        self.0.score(weights.0).map_err(QedScoreError::from_rust)
    }
}

#[wasm_bindgen]
impl QedDesirabilities {
    /// Desirability for molecular weight.
    #[wasm_bindgen(getter)]
    pub fn mw(&self) -> f64 {
        self.0.mw
    }

    /// Desirability for wildman–Crippen logP.
    #[wasm_bindgen(getter)]
    pub fn alogp(&self) -> f64 {
        self.0.alogp
    }

    /// Desirability for qED hydrogen-bond acceptor count.
    #[wasm_bindgen(getter)]
    pub fn hba(&self) -> f64 {
        self.0.hba
    }

    /// Desirability for hydrogen-bond donor count.
    #[wasm_bindgen(getter)]
    pub fn hbd(&self) -> f64 {
        self.0.hbd
    }

    /// Desirability for topological polar surface area.
    #[wasm_bindgen(getter)]
    pub fn psa(&self) -> f64 {
        self.0.psa
    }

    /// Desirability for strict rotatable bond count.
    #[wasm_bindgen(getter)]
    pub fn rotb(&self) -> f64 {
        self.0.rotb
    }

    /// Desirability for qED aromatic ring count.
    #[wasm_bindgen(getter)]
    pub fn arom(&self) -> f64 {
        self.0.arom
    }

    /// Desirability for number of matching QED structural-alert rules.
    #[wasm_bindgen(getter)]
    pub fn alerts(&self) -> f64 {
        self.0.alerts
    }
}

#[wasm_bindgen]
impl QedWeights {
    #[wasm_bindgen(constructor)]
    pub fn new(values: Ts<QedWeightValues>) -> Result<QedWeights, JsValue> {
        input::check_options(
            &values.js_value(),
            &["mw", "alogp", "hba", "hbd", "psa", "rotb", "arom", "alerts"],
        )?;
        let QedWeightValues {
            mw,
            alogp,
            hba,
            hbd,
            psa,
            rotb,
            arom,
            alerts,
        } = input::decode(values)?;
        Ok(Self(ck::QedWeights {
            mw,
            alogp,
            hba,
            hbd,
            psa,
            rotb,
            arom,
            alerts,
        }))
    }

    /// Default RDKit weights.
    pub fn mean() -> QedWeights {
        Self(ck::QedWeights::MEAN)
    }

    /// RDKit's WEIGHT_MAX profile.
    pub fn max() -> QedWeights {
        Self(ck::QedWeights::MAX)
    }

    /// Equal weights (RDKit WEIGHT_NONE).
    pub fn unit() -> QedWeights {
        Self(ck::QedWeights::UNIT)
    }

    /// Weight on molecular weight.
    #[wasm_bindgen(getter)]
    pub fn mw(&self) -> f64 {
        self.0.mw
    }

    /// Weight on wildman–Crippen logP.
    #[wasm_bindgen(getter)]
    pub fn alogp(&self) -> f64 {
        self.0.alogp
    }

    /// Weight on qED hydrogen-bond acceptor count.
    #[wasm_bindgen(getter)]
    pub fn hba(&self) -> f64 {
        self.0.hba
    }

    /// Weight on hydrogen-bond donor count.
    #[wasm_bindgen(getter)]
    pub fn hbd(&self) -> f64 {
        self.0.hbd
    }

    /// Weight on topological polar surface area.
    #[wasm_bindgen(getter)]
    pub fn psa(&self) -> f64 {
        self.0.psa
    }

    /// Weight on strict rotatable bond count.
    #[wasm_bindgen(getter)]
    pub fn rotb(&self) -> f64 {
        self.0.rotb
    }

    /// Weight on qED aromatic ring count.
    #[wasm_bindgen(getter)]
    pub fn arom(&self) -> f64 {
        self.0.arom
    }

    /// Weight on number of matching QED structural-alert rules.
    #[wasm_bindgen(getter)]
    pub fn alerts(&self) -> f64 {
        self.0.alerts
    }
}

#[wasm_bindgen]
impl Molecule {
    /// Calculate QED components after removing hydrogens on a copy.
    #[wasm_bindgen(js_name = qedProperties)]
    pub fn qed_properties(&self) -> Result<QedProperties, JsValue> {
        self.0
            .qed_properties()
            .map(QedProperties)
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count hydrogen-bond acceptors with QED's SMARTS.
    #[wasm_bindgen(js_name = qedHba)]
    pub fn qed_hba(&self) -> Result<u32, JsValue> {
        self.0.qed_hba().map_err(DescriptorReadError::from_rust)
    }

    /// Count SSSR rings after applying QED's aliphatic-ring deletion rule.
    #[wasm_bindgen(js_name = qedAromaticRingCount)]
    pub fn qed_aromatic_ring_count(&self) -> Result<u32, JsValue> {
        self.0
            .qed_aromatic_ring_count()
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count distinct matching QED structural-alert rules.
    #[wasm_bindgen(js_name = qedStructuralAlertCount)]
    pub fn qed_structural_alert_count(&self) -> Result<u32, JsValue> {
        self.0
            .qed_structural_alert_count()
            .map_err(DescriptorReadError::from_rust)
    }
}
