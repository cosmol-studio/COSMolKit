use crate::{
    descriptor_errors::DescriptorReadError, error_framework::error_projection, native::Molecule,
};
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

error_projection!(QedScoreError, QedScoreErrorKind, ck::QedScoreError, "descriptors", {
    ZeroWeightSum, Overflow { field },
}, methods = {
    #[getter]
    /// The overflowing ADS component, or `QED` for the final exponential.
    fn field(&self) -> Option<&'static str> {
        match self.inner {
            ck::QedScoreError::Overflow { field } => Some(field),
            ck::QedScoreError::ZeroWeightSum => None,
        }
    }
});

crate::configuration::type_projection! {
    value(eq)
    /// The eight molecular values used to calculate QED.
    pub struct QedProperties {
        pub(crate) inner: ck::QedProperties,
    }
}

crate::configuration::type_projection! {
    value(eq)
    /// The eight QED component desirabilities after their ADS transforms.
    pub struct QedDesirabilities {
        pub(crate) inner: ck::QedDesirabilities,
    }
}

crate::configuration::type_projection! {
    value(eq)
    /// Named weights for the eight QED components.
    pub struct QedWeights {
        pub(crate) inner: ck::QedWeights,
    }
}

#[pymethods]
impl QedProperties {
    /// Molecular weight after QED hydrogen removal.
    #[getter]
    fn mw(&self) -> f64 {
        self.inner.mw
    }

    /// Wildman–Crippen logP after QED hydrogen removal.
    #[getter]
    fn alogp(&self) -> f64 {
        self.inner.alogp
    }

    /// QED hydrogen-bond acceptor count after QED hydrogen removal.
    #[getter]
    fn hba(&self) -> u32 {
        self.inner.hba
    }

    /// Hydrogen-bond donor count after QED hydrogen removal.
    #[getter]
    fn hbd(&self) -> u32 {
        self.inner.hbd
    }

    /// Topological polar surface area after QED hydrogen removal.
    #[getter]
    fn psa(&self) -> f64 {
        self.inner.psa
    }

    /// Strict rotatable bond count after QED hydrogen removal.
    #[getter]
    fn rotb(&self) -> u32 {
        self.inner.rotb
    }

    /// QED aromatic ring count after QED hydrogen removal.
    #[getter]
    fn arom(&self) -> u32 {
        self.inner.arom
    }

    /// Number of matching QED structural-alert rules after QED hydrogen removal.
    #[getter]
    fn alerts(&self) -> u32 {
        self.inner.alerts
    }

    /// Apply the QED desirability function for each component.
    ///
    /// Returns
    /// -------
    /// QedDesirabilities
    ///     The eight transformed components.
    ///
    /// Raises
    /// ------
    /// QedScoreError
    ///     If any component's exponential overflows.
    fn desirabilities(&self) -> PyResult<QedDesirabilities> {
        self.inner
            .desirabilities()
            .map(|inner| QedDesirabilities { inner })
            .map_err(QedScoreError::from_rust)
    }

    /// Compute a weighted QED score from the saved components.
    ///
    /// Parameters
    /// ----------
    /// weights : QedWeights
    ///     Weights for the eight QED components.
    ///
    /// Returns
    /// -------
    /// float
    ///     Weighted QED score.
    ///
    /// Raises
    /// ------
    /// QedScoreError
    ///     If an ADS or final score exponential overflows, or the weight sum is zero.
    fn score(&self, weights: &QedWeights) -> PyResult<f64> {
        self.inner
            .score(weights.inner)
            .map_err(QedScoreError::from_rust)
    }
}

#[pymethods]
impl QedDesirabilities {
    /// Desirability for molecular weight.
    #[getter]
    fn mw(&self) -> f64 {
        self.inner.mw
    }

    /// Desirability for wildman–Crippen logP.
    #[getter]
    fn alogp(&self) -> f64 {
        self.inner.alogp
    }

    /// Desirability for qED hydrogen-bond acceptor count.
    #[getter]
    fn hba(&self) -> f64 {
        self.inner.hba
    }

    /// Desirability for hydrogen-bond donor count.
    #[getter]
    fn hbd(&self) -> f64 {
        self.inner.hbd
    }

    /// Desirability for topological polar surface area.
    #[getter]
    fn psa(&self) -> f64 {
        self.inner.psa
    }

    /// Desirability for strict rotatable bond count.
    #[getter]
    fn rotb(&self) -> f64 {
        self.inner.rotb
    }

    /// Desirability for qED aromatic ring count.
    #[getter]
    fn arom(&self) -> f64 {
        self.inner.arom
    }

    /// Desirability for number of matching QED structural-alert rules.
    #[getter]
    fn alerts(&self) -> f64 {
        self.inner.alerts
    }
}

#[pymethods]
impl QedWeights {
    #[new]
    #[pyo3(signature = (*, mw, alogp, hba, hbd, psa, rotb, arom, alerts))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        mw: f64,
        alogp: f64,
        hba: f64,
        hbd: f64,
        psa: f64,
        rotb: f64,
        arom: f64,
        alerts: f64,
    ) -> Self {
        Self {
            inner: ck::QedWeights {
                mw,
                alogp,
                hba,
                hbd,
                psa,
                rotb,
                arom,
                alerts,
            },
        }
    }

    #[staticmethod]
    /// Default RDKit weights.
    fn mean() -> Self {
        Self {
            inner: ck::QedWeights::MEAN,
        }
    }

    #[staticmethod]
    /// RDKit's WEIGHT_MAX profile.
    fn max() -> Self {
        Self {
            inner: ck::QedWeights::MAX,
        }
    }

    #[staticmethod]
    /// Equal weights (RDKit WEIGHT_NONE).
    fn unit() -> Self {
        Self {
            inner: ck::QedWeights::UNIT,
        }
    }

    /// Weight on molecular weight.
    #[getter]
    fn mw(&self) -> f64 {
        self.inner.mw
    }

    /// Weight on wildman–Crippen logP.
    #[getter]
    fn alogp(&self) -> f64 {
        self.inner.alogp
    }

    /// Weight on qED hydrogen-bond acceptor count.
    #[getter]
    fn hba(&self) -> f64 {
        self.inner.hba
    }

    /// Weight on hydrogen-bond donor count.
    #[getter]
    fn hbd(&self) -> f64 {
        self.inner.hbd
    }

    /// Weight on topological polar surface area.
    #[getter]
    fn psa(&self) -> f64 {
        self.inner.psa
    }

    /// Weight on strict rotatable bond count.
    #[getter]
    fn rotb(&self) -> f64 {
        self.inner.rotb
    }

    /// Weight on qED aromatic ring count.
    #[getter]
    fn arom(&self) -> f64 {
        self.inner.arom
    }

    /// Weight on number of matching QED structural-alert rules.
    #[getter]
    fn alerts(&self) -> f64 {
        self.inner.alerts
    }
}

#[pymethods]
impl Molecule {
    /// Calculate QED components after removing hydrogens on a copy.
    fn qed_properties(&self, py: Python<'_>) -> PyResult<QedProperties> {
        py.detach(|| self.inner.qed_properties())
            .map(|inner| QedProperties { inner })
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count hydrogen-bond acceptors with QED's SMARTS.
    fn qed_hba(&self, py: Python<'_>) -> PyResult<u32> {
        py.detach(|| self.inner.qed_hba())
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count SSSR rings after applying QED's aliphatic-ring deletion rule.
    fn qed_aromatic_ring_count(&self, py: Python<'_>) -> PyResult<u32> {
        py.detach(|| self.inner.qed_aromatic_ring_count())
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count distinct matching QED structural-alert rules.
    fn qed_structural_alert_count(&self, py: Python<'_>) -> PyResult<u32> {
        py.detach(|| self.inner.qed_structural_alert_count())
            .map_err(DescriptorReadError::from_rust)
    }
}
