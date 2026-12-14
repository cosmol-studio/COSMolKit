use crate::Molecule;
use crate::descriptor_errors::{DescriptorError, DescriptorReadError};
use crate::errors::{child, enum_error};
use crate::model_errors::AtomPropertyError;
use crate::morgan_errors::MorganError;
use crate::potential_stereo_errors::PotentialStereoError;
use crate::storage::ReadonlyValue;
use cosmolkit as ck;
use wasm_bindgen::{JsCast, prelude::*};

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(typescript_type = "DescriptorReadError | MorganDensityError")]
    #[derive(Clone)]
    pub type MorganDensityReadSource;
    #[wasm_bindgen(typescript_type = "DescriptorError | MorganError")]
    #[derive(Clone)]
    pub type MorganDensitySource;
    #[wasm_bindgen(typescript_type = "DescriptorReadError | SaScoreError")]
    #[derive(Clone)]
    pub type SaScoreReadSource;
    #[wasm_bindgen(
        typescript_type = "MorganError | DescriptorError | PotentialStereoError | AtomPropertyError"
    )]
    #[derive(Clone)]
    pub type SaScoreSource;
}

fn morgan_density_read_source(
    owner: &ReadonlyValue<ck::MorganDensityReadError>,
) -> Option<MorganDensityReadSource> {
    use ck::MorganDensityReadError as E;
    Some(match owner.as_ref() {
        E::Preparation(_) => child!(owner, E::Preparation, DescriptorReadError),
        E::Calculation(_) => child!(owner, E::Calculation, MorganDensityError),
    })
}

enum_error!(MorganDensityReadError, MorganDensityReadErrorKind, ck::MorganDensityReadError, {
    Preparation => ck::MorganDensityReadError::Preparation(_),
    Calculation => ck::MorganDensityReadError::Calculation(_),
}, {}, source = MorganDensityReadSource, cause = morgan_density_read_source);

fn morgan_density_source(
    owner: &ReadonlyValue<ck::MorganDensityError>,
) -> Option<MorganDensitySource> {
    use ck::MorganDensityError as E;
    Some(match owner.as_ref() {
        E::HeavyAtoms(_) => child!(owner, E::HeavyAtoms, DescriptorError),
        E::Fingerprint(_) => child!(owner, E::Fingerprint, MorganError),
    })
}

enum_error!(MorganDensityError, MorganDensityErrorKind, ck::MorganDensityError, {
    HeavyAtoms => ck::MorganDensityError::HeavyAtoms(_),
    Fingerprint => ck::MorganDensityError::Fingerprint(_),
}, {}, source = MorganDensitySource, cause = morgan_density_source);

fn sa_score_read_source(owner: &ReadonlyValue<ck::SaScoreReadError>) -> Option<SaScoreReadSource> {
    use ck::SaScoreReadError as E;
    Some(match owner.as_ref() {
        E::Preparation(_) => child!(owner, E::Preparation, DescriptorReadError),
        E::Calculation(_) => child!(owner, E::Calculation, SaScoreError),
    })
}

enum_error!(SaScoreReadError, SaScoreReadErrorKind, ck::SaScoreReadError, {
    Preparation => ck::SaScoreReadError::Preparation(_),
    Calculation => ck::SaScoreReadError::Calculation(_),
}, {}, source = SaScoreReadSource, cause = sa_score_read_source);

fn sa_score_source(owner: &ReadonlyValue<ck::SaScoreError>) -> Option<SaScoreSource> {
    use ck::SaScoreError as E;
    Some(match owner.as_ref() {
        E::Fingerprint(_) => child!(owner, E::Fingerprint, MorganError),
        E::Complexity(_) => child!(owner, E::Complexity, DescriptorError),
        E::Stereo(_) => child!(owner, E::Stereo, PotentialStereoError),
        E::AtomProperty(_) => child!(owner, E::AtomProperty, AtomPropertyError),
        E::EmptyGraph | E::NoFragments | E::FragmentId { .. } => return None,
    })
}

enum_error!(SaScoreError, SaScoreErrorKind, ck::SaScoreError, {
    EmptyGraph => ck::SaScoreError::EmptyGraph,
    NoFragments => ck::SaScoreError::NoFragments,
    FragmentId => ck::SaScoreError::FragmentId { .. },
    Fingerprint => ck::SaScoreError::Fingerprint(_),
    Complexity => ck::SaScoreError::Complexity(_),
    Stereo => ck::SaScoreError::Stereo(_),
    AtomProperty => ck::SaScoreError::AtomProperty(_),
}, {
    #[wasm_bindgen(getter)]
    pub fn id(&self) -> Option<u64> {
        match self.inner.as_ref() {
            ck::SaScoreError::FragmentId { id } => Some(*id),
            _ => None,
        }
    }
}, source = SaScoreSource, cause = sa_score_source);

#[wasm_bindgen]
impl Molecule {
    /// Count valence electrons, including formal charge and hydrogens.
    #[wasm_bindgen(js_name = numValenceElectrons)]
    pub fn num_valence_electrons(&self) -> Result<i64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .num_valence_electrons()
            .map_err(DescriptorReadError::from_rust)
    }

    /// Sum the radical electrons stored on the atoms.
    #[wasm_bindgen(js_name = numRadicalElectrons)]
    pub fn num_radical_electrons(&self) -> Result<u32, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .num_radical_electrons()
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count distinct radius-1 sparse Morgan identifiers per heavy atom.
    #[wasm_bindgen(js_name = fpDensityMorgan1)]
    pub fn fp_density_morgan_1(&self) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .fp_density_morgan_1()
            .map_err(MorganDensityReadError::from_rust)
    }

    /// Count distinct radius-2 sparse Morgan identifiers per heavy atom.
    #[wasm_bindgen(js_name = fpDensityMorgan2)]
    pub fn fp_density_morgan_2(&self) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .fp_density_morgan_2()
            .map_err(MorganDensityReadError::from_rust)
    }

    /// Count distinct radius-3 sparse Morgan identifiers per heavy atom.
    #[wasm_bindgen(js_name = fpDensityMorgan3)]
    pub fn fp_density_morgan_3(&self) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .fp_density_morgan_3()
            .map_err(MorganDensityReadError::from_rust)
    }

    /// Calculate the spacial score per heavy atom.
    #[wasm_bindgen(js_name = spacialScore)]
    pub fn spacial_score(&self) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .spacial_score()
            .map_err(DescriptorReadError::from_rust)
    }

    /// Calculate the spacial score of the supplied graph, including explicit hydrogens.
    #[wasm_bindgen(js_name = absoluteSpacialScore)]
    pub fn absolute_spacial_score(&self) -> Result<u64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .absolute_spacial_score()
            .map_err(DescriptorReadError::from_rust)
    }

    /// Calculate the RDKit 2026.09.2 Contrib SA score. Empty molecules have no score.
    #[wasm_bindgen(js_name = saScoreLegacy)]
    pub fn sa_score_legacy(&self) -> Result<Option<f64>, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .sa_score_legacy()
            .map_err(SaScoreReadError::from_rust)
    }

    /// Calculate the native RDKit SA score with corrected upper-tail smoothing.
    #[wasm_bindgen(js_name = saScoreCore)]
    pub fn sa_score_core(&self) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .sa_score_core()
            .map_err(SaScoreReadError::from_rust)
    }
}
