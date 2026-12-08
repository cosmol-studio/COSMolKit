//! Complete native wedge/traversal dependencies for the SMARTS writer.
use crate::chemical_values::ChiralTag;
use crate::error_framework::{Source, error_projection};
use crate::model_edit_errors::AtomPropertyError;
use crate::model_errors::{CoordinateValidationError, TopologyValidationError};
use crate::potential_stereo_errors::{PotentialSource, PotentialStereoError};
use crate::property_numeric_errors::PropertyUIntReadError;
use crate::property_values::{PropertyValueKind, decode_source_text};
use crate::ring_errors::{RingFindingError, RingSource};
use crate::smiles_parse_errors::SmilesParseError;
use crate::stereo_errors::{AtropisomerError, LegacyStereoError, StereoError, StereoSource};
use crate::stereo_order_errors::StereoOrderError;
use crate::valence_errors::ValenceError;
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

pub(crate) type WedgeSource = Source<
    Source<StereoSource, PotentialSource>,
    Source<
        RingSource,
        Source<
            crate::error_framework::ErrorObject<TopologyValidationError>,
            Source<
                crate::error_framework::ErrorObject<CoordinateValidationError>,
                Source<
                    crate::error_framework::ErrorObject<PropertyUIntReadError>,
                    crate::error_framework::ErrorObject<AtomPropertyError>,
                >,
            >,
        >,
    >,
>;

error_projection!(WedgeError, WedgeErrorKind, ck::WedgeError, "stereo", {
    Missing2DConformer { conformer_id }, Ambiguous2DConformers { count },
    SourcePrecondition { message: &'static str }, SourceStateIndex { state, index, count },
    SourceIndexWidth { state, index }, SourceSignedScoreOverflow { atom, operation: &'static str },
    UnsignedRankOverflow { atom, property, value }, Topology(_), Coordinates(_),
    BondOutOfRange { bond, bond_count: usize }, NonSingleBond { bond }, CenterNotIncident { bond, center },
    UnsupportedCenterTag { center, tag: ChiralTag => |value: &ck::ChiralTag| (*value).into() },
    Geometry(_), StereoOrder(_), PotentialStereo(_), RingFinding(_), Atropisomer(_),
    InvalidStereoRank { atom, property, value }, InvalidStereoRankType { atom, property, kind },
}, cause = |inner: &ck::WedgeError| Python::attach(|py| match inner {
    ck::WedgeError::Topology(value) => Some(TopologyValidationError::from_rust(value.clone())),
    ck::WedgeError::Coordinates(value) => Some(CoordinateValidationError::from_rust(value.clone())),
    ck::WedgeError::Geometry(value) => StereoError::from_rust(value.clone()).cause(py),
    ck::WedgeError::StereoOrder(value) => StereoOrderError::from_rust(value.clone()).cause(py),
    ck::WedgeError::PotentialStereo(value) => PotentialStereoError::from_rust(value.clone()).cause(py),
    ck::WedgeError::RingFinding(value) => RingFindingError::from_rust(value.clone()).cause(py),
    ck::WedgeError::Atropisomer(value) => AtropisomerError::from_rust(value.clone()).cause(py),
    ck::WedgeError::Missing2DConformer { .. } | ck::WedgeError::Ambiguous2DConformers { .. }
    | ck::WedgeError::SourcePrecondition { .. } | ck::WedgeError::SourceStateIndex { .. }
    | ck::WedgeError::SourceIndexWidth { .. } | ck::WedgeError::SourceSignedScoreOverflow { .. }
    | ck::WedgeError::UnsignedRankOverflow { .. } | ck::WedgeError::BondOutOfRange { .. }
    | ck::WedgeError::NonSingleBond { .. } | ck::WedgeError::CenterNotIncident { .. }
    | ck::WedgeError::UnsupportedCenterTag { .. } | ck::WedgeError::InvalidStereoRank { .. }
    | ck::WedgeError::InvalidStereoRankType { .. } => None,
}), source = Option<WedgeSource>, methods = {
    #[getter]
    /// Requested missing 2D conformer ID; None for automatic selection or other variants.
    fn conformer_id(&self) -> Option<usize> { match self.inner {
        ck::WedgeError::Missing2DConformer { conformer_id } => conformer_id, _ => None,
    } }
    #[getter]
    /// Number of ambiguous 2D conformers, or the entry count of a source index error.
    fn count(&self) -> Option<usize> { match self.inner {
        ck::WedgeError::Ambiguous2DConformers { count } | ck::WedgeError::SourceStateIndex { count, .. } => Some(count), _ => None,
    } }

    #[getter]
    #[doc = "Native wedge-assignment state whose index failed validation; None otherwise."] fn state(&self) -> Option<&'static str> { match self.inner {
        ck::WedgeError::SourceStateIndex { state, .. } | ck::WedgeError::SourceIndexWidth { state, .. } => Some(state), _ => None,
    } }
    #[getter]
    #[doc = "Index reported by the failing native check. Applies to WedgeError.SourceStateIndex, WedgeError.SourceIndexWidth. None when this payload is absent."] fn index(&self) -> Option<usize> { match self.inner {
        ck::WedgeError::SourceStateIndex { index, .. } | ck::WedgeError::SourceIndexWidth { index, .. } => Some(index), _ => None,
    } }
    #[getter]
    #[doc = "Atom identifier implicated in the failure. Applies to WedgeError.SourceSignedScoreOverflow, WedgeError.UnsignedRankOverflow, WedgeError.InvalidStereoRank, WedgeError.InvalidStereoRankType. None when this payload is absent."] fn atom(&self) -> Option<usize> { match self.inner {
        ck::WedgeError::SourceSignedScoreOverflow { atom, .. } | ck::WedgeError::UnsignedRankOverflow { atom, .. }
        | ck::WedgeError::InvalidStereoRank { atom, .. } | ck::WedgeError::InvalidStereoRankType { atom, .. } => Some(atom.index()), _ => None,
    } }
    #[getter]
    #[doc = "Property name involved in the failure. Applies to WedgeError.UnsignedRankOverflow, WedgeError.InvalidStereoRank, WedgeError.InvalidStereoRankType. None when this payload is absent."] fn property(&self) -> Option<&'static str> { match self.inner {
        ck::WedgeError::UnsignedRankOverflow { property, .. } | ck::WedgeError::InvalidStereoRank { property, .. }
        | ck::WedgeError::InvalidStereoRankType { property, .. } => Some(property), _ => None,
    } }
    #[getter]
    #[doc = "Value rejected or reported by the native operation. Applies to WedgeError.UnsignedRankOverflow, WedgeError.InvalidStereoRank. None when this payload is absent."] fn value(&self, py: Python<'_>) -> PyResult<Option<Source<u32, String>>> { match &self.inner {
        ck::WedgeError::UnsignedRankOverflow { value, .. } => Ok(Some(Source::First(*value))),
        ck::WedgeError::InvalidStereoRank { value, .. } => decode_source_text(py, value).map(|text| Some(Source::Second(text))), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Native failure-specific category or value kind. Applies to WedgeError.InvalidStereoRankType. None when this payload is absent."] fn kind(&self) -> Option<PropertyValueKind> { match self.inner {
        ck::WedgeError::InvalidStereoRankType { kind, .. } => Some(kind.into()), _ => None,
    } }
    #[getter]
    #[doc = "Bond identifier implicated in the failure. Applies to WedgeError.BondOutOfRange, WedgeError.NonSingleBond, WedgeError.CenterNotIncident. None when this payload is absent."] fn bond(&self) -> Option<usize> { match self.inner {
        ck::WedgeError::BondOutOfRange { bond, .. } | ck::WedgeError::NonSingleBond { bond }
        | ck::WedgeError::CenterNotIncident { bond, .. } => Some(bond.index()), _ => None,
    } }
    #[getter]
    #[doc = "Stereochemical center reported by the native check. Applies to WedgeError.CenterNotIncident, WedgeError.UnsupportedCenterTag. None when this payload is absent."] fn center(&self) -> Option<usize> { match self.inner {
        ck::WedgeError::CenterNotIncident { center, .. } | ck::WedgeError::UnsupportedCenterTag { center, .. } => Some(center.index()), _ => None,
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured TopologyValidationError payload of WedgeError.Topology; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn topology(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<TopologyValidationError>>> { match &self.inner {
        ck::WedgeError::Topology(value) => TopologyValidationError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured CoordinateValidationError payload of WedgeError.Coordinates; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn coordinates(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<CoordinateValidationError>>> { match &self.inner {
        ck::WedgeError::Coordinates(value) => CoordinateValidationError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured StereoError payload of WedgeError.Geometry; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn geometry(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<StereoError>>> { match &self.inner {
        ck::WedgeError::Geometry(value) => StereoError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured StereoOrderError payload of WedgeError.StereoOrder; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn stereo_order(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<StereoOrderError>>> { match &self.inner {
        ck::WedgeError::StereoOrder(value) => StereoOrderError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured PotentialStereoError payload of WedgeError.PotentialStereo; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn potential_stereo(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<PotentialStereoError>>> { match &self.inner {
        ck::WedgeError::PotentialStereo(value) => PotentialStereoError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured RingFindingError payload of WedgeError.RingFinding; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn ring_finding(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<RingFindingError>>> { match &self.inner {
        ck::WedgeError::RingFinding(value) => RingFindingError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured AtropisomerError payload of WedgeError.Atropisomer; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn atropisomer(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<AtropisomerError>>> { match &self.inner {
        ck::WedgeError::Atropisomer(value) => AtropisomerError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
});

error_projection!(SmartsTraversalError, SmartsTraversalErrorKind, ck::SmartsTraversalError, "search", {
    Valence(_), Stereo(_), Traversal(_),
}, cause = |inner: &ck::SmartsTraversalError| match inner {
    ck::SmartsTraversalError::Valence(value) => Some(ValenceError::from_rust(value.clone())),
    ck::SmartsTraversalError::Stereo(value) => Some(LegacyStereoError::from_rust(value.as_ref().clone())),
    ck::SmartsTraversalError::Traversal(value) => Some(SmilesParseError::from_rust(value.clone())),
}, source = Option<Source<crate::error_framework::ErrorObject<ValenceError>, Source<crate::error_framework::ErrorObject<LegacyStereoError>, crate::error_framework::ErrorObject<SmilesParseError>>>>);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model_errors::StereoGroupError;
    use std::sync::Arc;

    #[test]
    fn wedge_and_smarts_traversal_keep_exact_causes_typed_payloads_and_rank_values() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let native = ck::WedgeError::Geometry(ck::StereoError::StereoGroup(
                ck::StereoGroupError::DuplicateAtom,
            ));
            assert!(native.source().unwrap().is::<ck::StereoGroupError>());
            let display = native.to_string();
            let error = WedgeError::from_rust(native);
            assert_eq!(error.value(py).str()?.to_str()?, display);
            let cause = error.value(py).getattr("source")?;
            assert!(cause.is_instance(<StereoGroupError as crate::error_framework::ExceptionPayload>::exception_type(py).expect("error backend").as_any())?);
            assert!(cause.is(&error.value(py).getattr("__cause__")?));
            let payload = error.value(py).getattr("geometry")?;
            assert!(payload.is_instance(<StereoError as crate::error_framework::ExceptionPayload>::exception_type(py).expect("error backend").as_any())?);
            assert!(error.value(py).setattr("geometry", py.None()).is_err());
            let error = WedgeError::from_rust(ck::WedgeError::Coordinates(
                ck::CoordinateValidationError::RowCount {
                    dimension: "3D",
                    conformer: 3,
                    rows: 1,
                    atom_count: 2,
                },
            ));
            assert!(
                error
                    .value(py)
                    .getattr("source")?
                    .is_instance(<CoordinateValidationError as crate::error_framework::ExceptionPayload>::exception_type(py).expect("error backend").as_any())?
            );
            let error = WedgeError::from_rust(ck::WedgeError::UnsignedRankOverflow {
                atom: ck::AtomId::new(usize::MAX),
                property: "_CIPRank",
                value: u32::MAX,
            });
            assert_eq!(
                error.value(py).getattr("atom")?.extract::<usize>()?,
                usize::MAX
            );
            assert_eq!(
                error.value(py).getattr("value")?.extract::<u32>()?,
                u32::MAX
            );
            let error = WedgeError::from_rust(ck::WedgeError::InvalidStereoRank {
                atom: ck::AtomId::new(0),
                property: "_CIPRank",
                value: "bad\0rank".into(),
            });
            assert_eq!(
                error.value(py).getattr("value")?.extract::<String>()?,
                "bad\0rank"
            );
            assert!(error.value(py).getattr("source")?.is_none());
            let error = WedgeError::from_rust(ck::WedgeError::InvalidStereoRankType {
                atom: ck::AtomId::new(0),
                property: "_CIPRank",
                kind: ck::PropertyValueKind::Bool,
            });
            assert!(
                error
                    .value(py)
                    .getattr("kind")?
                    .extract::<PropertyValueKind>()?
                    == PropertyValueKind::Bool
            );
            assert!(
                error
                    .value(py)
                    .getattr("variant")?
                    .extract::<WedgeErrorKind>()?
                    == WedgeErrorKind::InvalidStereoRankType
            );
            let cases = [
                (
                    ck::SmartsTraversalError::Valence(
                        ck::ValenceError::ExplicitValenceCacheNotInitialized {
                            atom: ck::AtomId::new(0),
                        },
                    ),
                    "ValenceError",
                ),
                (
                    ck::SmartsTraversalError::Stereo(Arc::new(
                        ck::LegacyStereoError::InvalidTopology(
                            ck::TopologyValidationError::AdjacencyMismatch,
                        ),
                    )),
                    "LegacyStereoError",
                ),
                (
                    ck::SmartsTraversalError::Traversal(ck::SmilesParseError::Syntax {
                        offset: 3,
                        message: "unclosed branch".into(),
                    }),
                    "SmilesParseError",
                ),
            ];
            for (native, class) in cases {
                assert!(native.source().is_some());
                let display = native.to_string();
                let error = SmartsTraversalError::from_rust(native);
                assert_eq!(error.value(py).str()?.to_str()?, display);
                let cause = error.value(py).getattr("source")?;
                assert_eq!(
                    cause
                        .getattr("__class__")?
                        .getattr("__name__")?
                        .extract::<String>()?,
                    class
                );
                assert!(cause.is(&error.value(py).getattr("__cause__")?));
            }
            Ok(())
        })
        .unwrap();
    }
}
