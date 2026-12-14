use crate::descriptor_errors::{DescriptorError, DescriptorReadError};
use crate::error_framework::{ErrorObject, Source, error_projection};
use crate::io_source_errors::ErrorRef;
use crate::model_edit_errors::AtomPropertyError;
use crate::morgan_errors::MorganError;
use crate::native::Molecule;
use crate::potential_stereo_errors::PotentialStereoError;
use crate::retained_error::RetainedError;
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

fn project_cause(node: ErrorRef) -> PyErr {
    macro_rules! retained {
        ($($name:ident),+ $(,)?) => { $(
            if node.error().is::<ck::$name>() { return $name::from_ref(node); }
        )+ };
    }
    retained!(
        DescriptorReadError,
        MorganDensityError,
        SaScoreError,
        MorganError
    );

    macro_rules! value {
        ($($name:ident),+ $(,)?) => { $(
            if let Some(value) = node.error().downcast_ref::<ck::$name>() {
                return $name::from_rust(value.clone());
            }
        )+ };
    }
    value!(DescriptorError, PotentialStereoError, AtomPropertyError);
    unreachable!("unmodeled concrete source in the native descriptor score error graph")
}

type MorganDensityReadSource =
    Source<ErrorObject<DescriptorReadError>, ErrorObject<MorganDensityError>>;
type MorganDensitySource = Source<ErrorObject<DescriptorError>, ErrorObject<MorganError>>;
type SaScoreReadSource = Source<ErrorObject<DescriptorReadError>, ErrorObject<SaScoreError>>;
type SaScoreSource = Source<
    ErrorObject<MorganError>,
    Source<
        ErrorObject<DescriptorError>,
        Source<ErrorObject<PotentialStereoError>, ErrorObject<AtomPropertyError>>,
    >,
>;

error_projection!(retained MorganDensityReadError, MorganDensityReadErrorKind, ck::MorganDensityReadError, "descriptors", {
    Preparation(_), Calculation(_),
}, cause = |inner: &RetainedError<ck::MorganDensityReadError>| inner.node().source().map(project_cause), source = Option<MorganDensityReadSource>);

error_projection!(retained MorganDensityError, MorganDensityErrorKind, ck::MorganDensityError, "descriptors", {
    HeavyAtoms(_), Fingerprint(_),
}, cause = |inner: &RetainedError<ck::MorganDensityError>| inner.node().source().map(project_cause), source = Option<MorganDensitySource>);

error_projection!(retained SaScoreReadError, SaScoreReadErrorKind, ck::SaScoreReadError, "descriptors", {
    Preparation(_), Calculation(_),
}, cause = |inner: &RetainedError<ck::SaScoreReadError>| inner.node().source().map(project_cause), source = Option<SaScoreReadSource>);

error_projection!(retained SaScoreError, SaScoreErrorKind, ck::SaScoreError, "descriptors", {
    EmptyGraph, NoFragments, FragmentId { id: u64 }, Fingerprint(_), Complexity(_), Stereo(_), AtomProperty(_),
}, cause = |inner: &RetainedError<ck::SaScoreError>| inner.node().source().map(project_cause), source = Option<SaScoreSource>);

#[pymethods]
impl Molecule {
    /// Count valence electrons, including formal charge and hydrogens.
    fn num_valence_electrons(&self, py: Python<'_>) -> PyResult<i64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.num_valence_electrons())
            .map_err(DescriptorReadError::from_rust)
    }

    /// Sum the radical electrons stored on the atoms.
    fn num_radical_electrons(&self, py: Python<'_>) -> PyResult<u32> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.num_radical_electrons())
            .map_err(DescriptorReadError::from_rust)
    }

    /// Count distinct radius-1 sparse Morgan identifiers per heavy atom.
    fn fp_density_morgan_1(&self, py: Python<'_>) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.fp_density_morgan_1())
            .map_err(MorganDensityReadError::from_rust)
    }

    /// Count distinct radius-2 sparse Morgan identifiers per heavy atom.
    fn fp_density_morgan_2(&self, py: Python<'_>) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.fp_density_morgan_2())
            .map_err(MorganDensityReadError::from_rust)
    }

    /// Count distinct radius-3 sparse Morgan identifiers per heavy atom.
    fn fp_density_morgan_3(&self, py: Python<'_>) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.fp_density_morgan_3())
            .map_err(MorganDensityReadError::from_rust)
    }

    /// Calculate the spacial score per heavy atom.
    fn spacial_score(&self, py: Python<'_>) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.spacial_score())
            .map_err(DescriptorReadError::from_rust)
    }

    /// Calculate the spacial score of the supplied graph, including explicit hydrogens.
    fn absolute_spacial_score(&self, py: Python<'_>) -> PyResult<u64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.absolute_spacial_score())
            .map_err(DescriptorReadError::from_rust)
    }

    /// Calculate the RDKit 2026.09.2 Contrib SA score. Empty molecules have no score.
    fn sa_score_legacy(&self, py: Python<'_>) -> PyResult<Option<f64>> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.sa_score_legacy())
            .map_err(SaScoreReadError::from_rust)
    }

    /// Calculate the native RDKit SA score with corrected upper-tail smoothing.
    fn sa_score_core(&self, py: Python<'_>) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.sa_score_core())
            .map_err(SaScoreReadError::from_rust)
    }
}
