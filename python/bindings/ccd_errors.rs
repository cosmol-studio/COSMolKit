//! The native CCD reader's recoverable diagnostics stay on its result.
//! Fatal errors retain the precise Rust payload and source relationship.
use crate::bio_mmcif_writer::CifReadError;
use crate::chemical_values::enum_value;
use crate::cip_atom_code_errors::CipLabelerError;
use crate::double_stereo_errors::{DoubleBondStereoError, DoubleStereoSource};
use crate::error_framework::{ErrorObject, Source, error_projection};
use crate::model_edit_errors::{AtomPropertyError, MoleculePropertyError};
use crate::model_errors::{CoordinateValidationError, TopologyValidationError};
use crate::operation_errors::OperationError;
use crate::property_values::decode_source_text;
use crate::retained_error::RetainedError;
use crate::ring_errors::{RingFindingError, RingSource};
use crate::sanitize_errors::{SanitizeError, SanitizeSource};
use crate::stereo_errors::{LegacySource, LegacyStereoError, StereoError};
use crate::topology_edit_errors::{EditSource, TopologyEditError};
use crate::valence_errors::ValenceError;
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

enum_value!(CcdComponentErrorKind, { InvalidFile, Deserialization, Key, Index, Value, Overflow });

error_projection! {record
#[doc = r#"{"role":"error_record"}"#]
pub struct CcdComponentError { inner: ck::CcdComponentError }
}
error_projection! {methods impl CcdComponentError {
    /// Structural component reader domain.
    #[getter]
    fn domain(&self) -> &'static str { "ccd" }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    /// Failure category reported by the structural reader.
    fn kind(&self) -> CcdComponentErrorKind { self.inner.kind.into() }
    /// Native explanation of the failure.
    #[getter]
    fn message(&self) -> &str { &self.inner.message }
    /// Warnings emitted before conversion failed.
    #[getter]
    fn warnings(&self) -> Vec<String> { self.inner.warnings.clone() }
    fn __str__(&self) -> String { self.inner.to_string() }
}}
impl CcdComponentError {
    pub(crate) fn from_rust(inner: ck::CcdComponentError) -> PyErr {
        let ck::CcdComponentError {
            kind: _,
            message: _,
            warnings: _,
        } = &inner;
        Python::attach(|py| match Py::new(py, Self { inner }) {
            Ok(value) => crate::error_framework::from_payload(value),
            Err(error) => error,
        })
    }
}

error_projection! {record
#[doc = r#"{"role":"error_record"}"#]
pub struct AtomicSymbolLookupError {inner:ck::AtomicSymbolLookupError}
}
error_projection! {methods impl AtomicSymbolLookupError {
    /// Atomic symbol lookup domain.
    #[getter]
    fn domain(&self)->&'static str { "element" }
    /// Symbol submitted to the periodic table lookup.
    #[getter]
    fn symbol(&self,py:Python<'_>)->PyResult<String> {
        let ck::AtomicSymbolLookupError{symbol}=&self.inner;
        decode_source_text(py,symbol)
    }
    fn __str__(&self)->String {self.inner.to_string()}
}}
impl AtomicSymbolLookupError {
    fn from_rust(inner: ck::AtomicSymbolLookupError) -> PyErr {
        Python::attach(|py| match Py::new(py, Self { inner }) {
            Ok(value) => crate::error_framework::from_payload(value),
            Err(error) => error,
        })
    }
}

// Transparent Rust variants delegate source() to the payload's own source.
// The nested value itself remains separately accessible even for a leaf.
type PerceptionSource = Source<LegacySource, Source<DoubleStereoSource, RingSource>>;
type PerceptionPayload = Source<
    Source<ErrorObject<ValenceError>, ErrorObject<RingFindingError>>,
    Source<
        Source<ErrorObject<DoubleBondStereoError>, ErrorObject<StereoError>>,
        Source<ErrorObject<LegacyStereoError>, ErrorObject<MoleculePropertyError>>,
    >,
>;

fn perception_payload(error: &ck::StereoFrom3DError) -> Option<PyErr> {
    use ck::StereoFrom3DError as E;
    Some(match error {
        E::ConformerNotFound { .. } => return None,
        E::Valence(v) => ValenceError::from_rust(v.clone()),
        E::Rings(v) => RingFindingError::from_rust(v.clone()),
        E::BondDirections(v) => DoubleBondStereoError::from_rust(v.clone()),
        E::Tags(v) => StereoError::from_rust(v.clone()),
        E::Legacy(v) => LegacyStereoError::from_rust(v.clone()),
        E::Property(v) => MoleculePropertyError::from_rust(v.clone()),
    })
}
error_projection!(retained StereoFrom3DError,StereoFrom3DErrorKind,ck::StereoFrom3DError,"stereo",{
    ConformerNotFound{requested:i32}, Valence(_), Rings(_), BondDirections(_), Tags(_), Legacy(_), Property(_),
},cause=|inner: &RetainedError<ck::StereoFrom3DError>|Python::attach(|py|perception_payload(inner.as_ref()).and_then(|e|e.cause(py))),
source=Option<PerceptionSource>,methods={
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    /// Nested failure retained by a transparent 3D assignment variant.
    fn value(&self,py:Python<'_>)->PyResult<Option<PerceptionPayload>> {
        perception_payload(self.inner.as_ref()).map(|e|e.value(py).extract().map_err(Into::into)).transpose()
    }
});

type ReaderSource = Source<
    ErrorObject<AtomicSymbolLookupError>,
    Source<EditSource, Source<SanitizeSource, PerceptionSource>>,
>;
type ReaderPayload = Source<
    Source<ErrorObject<CifReadError>, ErrorObject<AtomPropertyError>>,
    Source<
        Source<ErrorObject<CoordinateValidationError>, ErrorObject<TopologyEditError>>,
        Source<
            ErrorObject<TopologyValidationError>,
            Source<ErrorObject<SanitizeError>, ErrorObject<StereoFrom3DError>>,
        >,
    >,
>;

fn reader_payload(inner: &RetainedError<ck::CcdMoleculeError>) -> Option<PyErr> {
    use ck::CcdMoleculeError as E;
    Some(match inner.as_ref() {
        E::Cif(v) => CifReadError::from_rust(v.clone()),
        E::AtomProperty(v) => AtomPropertyError::from_rust(v.clone()),
        E::Coordinate(v) => CoordinateValidationError::from_rust(v.clone()),
        E::Insertion(v) => TopologyEditError::from_rust(v.clone()),
        E::Topology(v) => TopologyValidationError::from_rust(v.clone()),
        E::Sanitize(v) => SanitizeError::from_rust(v.clone()),
        E::Stereo(_) => {
            StereoFrom3DError::from_ref(inner.node().project(
                |node| match node.downcast_ref::<E>() {
                    Some(E::Stereo(v)) => v,
                    _ => unreachable!("immutable CCD stereo payload"),
                },
            ))
        }
        _ => return None,
    })
}

error_projection!(retained CcdMoleculeError,CcdMoleculeErrorKind,ck::CcdMoleculeError,"ccd",{
    Macromolecule, MissingCategories(_), MissingValue{column:usize}, EmptyElement{row},
    Element{row,source}, ChargeOverflow{row,message:&'static str}, MissingConformerTable{block:String},
    MissingAtomId, Cif(_), AtomProperty(_), Coordinate(_), Insertion(_), Topology(_), Sanitize(_),
    MissingConformerName{id}, ConformerIdOverflow{id}, Stereo(_), MissingNullableProperty{tag},
    MissingStringProperty{tag}, MissingReleaseStatus, IncompleteModifiedDate, InvalidModifiedDate(_), ModifiedDateOverflow(_),
},cause=|inner:&RetainedError<ck::CcdMoleculeError>|match inner.as_ref() {
    ck::CcdMoleculeError::Element{source,..}=>Some(AtomicSymbolLookupError::from_rust(source.clone())),
    _=>Python::attach(|py|reader_payload(inner).and_then(|e|e.cause(py))),
},source=Option<ReaderSource>,methods={
    /// Atom row involved in element or charge conversion, when available.
    #[getter]
    fn row(&self)->Option<usize> {
        use ck::CcdMoleculeError as E;
        match self.inner.as_ref() {
            E::EmptyElement{row}|E::Element{row,..}|E::ChargeOverflow{row,..}=>Some(*row),
            _=>None,
        }
    }
    /// Conformer identifier involved in a name or identifier failure.
    #[getter]
    fn id(&self)->Option<usize> {
        use ck::CcdMoleculeError as E;
        match self.inner.as_ref() {
            E::MissingConformerName{id}|E::ConformerIdOverflow{id}=>Some(*id),
            _=>None,
        }
    }
    /// Missing scalar field, if the reader looked up a required property.
    #[getter]
    fn tag(&self)->Option<&str> {
        use ck::CcdMoleculeError as E;
        match self.inner.as_ref() {
            E::MissingNullableProperty{tag}|E::MissingStringProperty{tag}=>Some(tag),
            _=>None,
        }
    }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    /// Stored message of a missing-category or date failure, or nested native failure.
    fn value(&self,py:Python<'_>)->PyResult<Option<Source<String,ReaderPayload>>> {
        use ck::CcdMoleculeError as E;
        match self.inner.as_ref() {
            E::MissingCategories(v)|E::InvalidModifiedDate(v)=>Ok(Some(Source::First(v.clone()))),
            E::ModifiedDateOverflow(v)=>Ok(Some(Source::First((*v).to_owned()))),
            _=>reader_payload(&self.inner).map(|e|e.value(py).extract().map(Source::Second).map_err(Into::into)).transpose(),
        }
    }
});

type ConversionSource = Source<
    ErrorObject<CcdMoleculeError>,
    Source<
        ErrorObject<CipLabelerError>,
        Source<ErrorObject<OperationError>, ErrorObject<LegacyStereoError>>,
    >,
>;
error_projection!(retained CcdConversionError,CcdConversionErrorKind,ck::CcdConversionError,"ccd",{
    Reader(_),Stereo(_),Construction(_),Declared(_),
},cause=|inner:&RetainedError<ck::CcdConversionError>| {
    let node=inner.node().source()?;
    Some(match inner.as_ref() {
        ck::CcdConversionError::Reader(_)=>CcdMoleculeError::from_ref(node),
        ck::CcdConversionError::Stereo(v)=>CipLabelerError::from_rust(v.clone()),
        ck::CcdConversionError::Construction(_)=>OperationError::from_ref(node),
        ck::CcdConversionError::Declared(v)=>LegacyStereoError::from_rust(v.clone()),
    })
},source=Option<ConversionSource>);
