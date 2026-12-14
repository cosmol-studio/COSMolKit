use crate::{Molecule, descriptor_errors::DescriptorReadError, errors::enum_error};
use cosmolkit as ck;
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

/// The eight molecular values used to calculate QED.
#[wasm_bindgen]
pub struct QedProperties(ck::QedProperties);

/// The eight QED component desirabilities after their ADS transforms.
#[wasm_bindgen]
pub struct QedDesirabilities(ck::QedDesirabilities);

ck::__ck_configuration_QedWeights!(crate::project_parameters, ck::QedWeights, {}, {
    QedWeights
});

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
    /// Native C++ arithmetic can return infinity or NaN for overflow or zero-sum weights.
    pub fn score(&self, weights: &QedWeights) -> Result<f64, JsValue> {
        weights
            .inner
            .read(|weights| self.0.score(*weights).map_err(QedScoreError::from_rust))?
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
    /// Default RDKit weights.
    pub fn mean() -> QedWeights {
        Self {
            inner: crate::storage::NativeField::owned(ck::QedWeights::MEAN),
        }
    }

    /// RDKit's WEIGHT_MAX profile.
    pub fn max() -> QedWeights {
        Self {
            inner: crate::storage::NativeField::owned(ck::QedWeights::MAX),
        }
    }

    /// Equal weights (RDKit WEIGHT_NONE).
    pub fn unit() -> QedWeights {
        Self {
            inner: crate::storage::NativeField::owned(ck::QedWeights::UNIT),
        }
    }
}

#[wasm_bindgen]
impl Molecule {
    /// Calculate QED components after removing hydrogens on a copy.
    #[wasm_bindgen(js_name = qedProperties)]
    pub fn qed_properties(&self) -> Result<QedProperties, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .qed_properties()
            .map(QedProperties)
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count hydrogen-bond acceptors with QED's SMARTS.
    #[wasm_bindgen(js_name = qedHba)]
    pub fn qed_hba(&self) -> Result<u32, JsValue> {
        let native_mol = self.native()?;

        native_mol.qed_hba().map_err(DescriptorReadError::from_rust)
    }

    /// Count SSSR rings after applying QED's aliphatic-ring deletion rule.
    #[wasm_bindgen(js_name = qedAromaticRingCount)]
    pub fn qed_aromatic_ring_count(&self) -> Result<u32, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .qed_aromatic_ring_count()
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count distinct matching QED structural-alert rules.
    #[wasm_bindgen(js_name = qedStructuralAlertCount)]
    pub fn qed_structural_alert_count(&self) -> Result<u32, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .qed_structural_alert_count()
            .map_err(DescriptorReadError::from_rust)
    }
}
