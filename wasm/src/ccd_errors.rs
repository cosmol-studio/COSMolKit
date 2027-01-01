//! Preserve fatal CCD reader errors and their native cause chains.

use crate::{
    bio_read_errors::CifReadError,
    cip_labeler_errors::CipLabelerError,
    double_stereo_errors,
    errors::{child, enum_error, error_projection},
    legacy_stereo_errors::{self, LegacyDouble, LegacyRings, LegacyStereoCause, LegacyValence},
    model_errors::{
        self, AtomPropertyError, CoordinateValidationError, MoleculePropertyError,
        TopologyValidationError,
    },
    operation_errors::OperationError,
    ring_errors, sanitize_errors, stereo_errors,
    storage::ReadonlyValue,
    topology_errors, valence_errors,
};
use ck::{
    CcdConversionError as Conversion, CcdMoleculeError as Reader, StereoFrom3DError as Perception,
};
use cosmolkit as ck;
use wasm_bindgen::{JsCast, prelude::*};

error_projection!(AtomicSymbolLookupError, ck::AtomicSymbolLookupError, {
    #[wasm_bindgen(getter)]
    pub fn symbol(&self) -> Result<String, JsValue> {
        crate::property_errors::text(&self.inner.symbol)
    }
});

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(
        typescript_type = "CcdMoleculeError | CipLabelerError | OperationError | LegacyStereoError"
    )]
    #[derive(Clone)]
    pub type CcdConversionCause;
    #[wasm_bindgen(
        typescript_type = "AtomicSymbolLookupError | StereoGroupError | ValenceError | ConjugationError | HybridizationError | RingFindingError | TopologyValidationError | CoordinateValidationError | BondValueError | StereoOrderError | AtomPropertyError | PropertyIntReadError | TemplateAttachmentOrderError | MappingValidationError | PropertyUIntReadError | CanonicalRankError | DoubleBondStereoError | MoleculePropertyError | QueryStateError | CleanupError | PropertyCacheError | KekulizeError | RadicalError | AromaticityError | AtropisomerError | StereoError | AdjustHsError"
    )]
    #[derive(Clone)]
    pub type CcdReaderCause;
    #[wasm_bindgen(typescript_type = "AtomicSymbolLookupError")]
    pub type ElementSource;
    #[wasm_bindgen(typescript_type = "CifReadError")]
    pub type CifPayload;
    #[wasm_bindgen(typescript_type = "AtomPropertyError")]
    pub type AtomPropertyPayload;
    #[wasm_bindgen(typescript_type = "CoordinateValidationError")]
    pub type CoordinatePayload;
    #[wasm_bindgen(typescript_type = "TopologyEditError")]
    pub type InsertionPayload;
    #[wasm_bindgen(typescript_type = "TopologyValidationError")]
    pub type TopologyPayload;
    #[wasm_bindgen(typescript_type = "SanitizeError")]
    pub type SanitizePayload;
    #[wasm_bindgen(typescript_type = "StereoFrom3DError")]
    pub type PerceptionPayload;
    #[wasm_bindgen(typescript_type = "StereoError")]
    pub type TagsPayload;
    #[wasm_bindgen(typescript_type = "LegacyStereoError")]
    pub type LegacyPayload;
    #[wasm_bindgen(typescript_type = "MoleculePropertyError")]
    pub type PropertyPayload;
}

// Each tuple variant is transparent in Rust. It has a typed payload, but
// only the payload's own source is the source of the enclosing error.
fn perception_cause(error: &Perception) -> Option<LegacyStereoCause> {
    match error {
        Perception::ConformerNotFound { .. } | Perception::Property(_) => None,
        Perception::Valence(v) => valence_errors::cause(v).map(JsCast::unchecked_into),
        Perception::Rings(v) => ring_errors::cause(v).map(JsCast::unchecked_into),
        Perception::BondDirections(v) => double_stereo_errors::cause(v).map(JsCast::unchecked_into),
        Perception::Tags(v) => stereo_errors::cause(v).map(JsCast::unchecked_into),
        Perception::Legacy(v) => legacy_stereo_errors::cause(v),
    }
}

enum_error!(StereoFrom3DError, StereoFrom3DErrorKind, Perception, {
    ConformerNotFound => Perception::ConformerNotFound { .. },
    Valence => Perception::Valence(_),
    Rings => Perception::Rings(_),
    BondDirections => Perception::BondDirections(_),
    Tags => Perception::Tags(_),
    Legacy => Perception::Legacy(_),
    Property => Perception::Property(_),
}, {
    #[wasm_bindgen(getter)]
    pub fn requested(&self) -> Option<i32> {
        match *self.inner { Perception::ConformerNotFound { requested } => Some(requested), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn valence(&self) -> Option<LegacyValence> {
        matches!(*self.inner, Perception::Valence(_)).then(|| child!(self.inner, Perception::Valence, valence_errors::ValenceError))
    }
    #[wasm_bindgen(getter)]
    pub fn rings(&self) -> Option<LegacyRings> {
        matches!(*self.inner, Perception::Rings(_)).then(|| child!(self.inner, Perception::Rings, ring_errors::RingFindingError))
    }
    #[wasm_bindgen(getter, js_name = bondDirections)]
    pub fn bond_directions(&self) -> Option<LegacyDouble> {
        matches!(*self.inner, Perception::BondDirections(_)).then(|| child!(self.inner, Perception::BondDirections, double_stereo_errors::DoubleBondStereoError))
    }
    #[wasm_bindgen(getter)]
    pub fn tags(&self) -> Option<TagsPayload> {
        matches!(*self.inner, Perception::Tags(_)).then(|| child!(self.inner, Perception::Tags, stereo_errors::StereoError))
    }
    #[wasm_bindgen(getter)]
    pub fn legacy(&self) -> Option<LegacyPayload> {
        matches!(*self.inner, Perception::Legacy(_)).then(|| child!(self.inner, Perception::Legacy, legacy_stereo_errors::LegacyStereoError))
    }
    #[wasm_bindgen(getter)]
    pub fn property(&self) -> Option<PropertyPayload> {
        matches!(*self.inner, Perception::Property(_)).then(|| child!(self.inner, Perception::Property, MoleculePropertyError))
    }
}, source = LegacyStereoCause, cause = |e: &ReadonlyValue<Perception>| perception_cause(e.as_ref()));

fn element_source(owner: &ReadonlyValue<Reader>) -> Option<ElementSource> {
    matches!(owner.as_ref(), Reader::Element { .. }).then(|| {
        AtomicSymbolLookupError::from_owner(owner.child(|e| match e {
            Reader::Element { source, .. } => source,
            _ => unreachable!("immutable element error"),
        }))
        .unchecked_into()
    })
}

fn reader_cause(owner: &ReadonlyValue<Reader>) -> Option<CcdReaderCause> {
    match owner.as_ref() {
        Reader::Element { .. } => element_source(owner).map(JsCast::unchecked_into),
        Reader::Insertion(v) => topology_errors::cause(v).map(JsCast::unchecked_into),
        Reader::Topology(v) => model_errors::topology_cause(v).map(JsCast::unchecked_into),
        Reader::Sanitize(v) => sanitize_errors::cause(v).map(JsCast::unchecked_into),
        Reader::Stereo(v) => perception_cause(v).map(JsCast::unchecked_into),
        _ => None,
    }
}

enum_error!(CcdMoleculeError, CcdMoleculeErrorKind, Reader, {
    Macromolecule => Reader::Macromolecule,
    MissingCategories => Reader::MissingCategories(_),
    MissingValue => Reader::MissingValue { .. },
    EmptyElement => Reader::EmptyElement { .. },
    Element => Reader::Element { .. },
    ChargeOverflow => Reader::ChargeOverflow { .. },
    MissingConformerTable => Reader::MissingConformerTable { .. },
    MissingAtomId => Reader::MissingAtomId,
    Cif => Reader::Cif(_),
    AtomProperty => Reader::AtomProperty(_),
    Coordinate => Reader::Coordinate(_),
    Insertion => Reader::Insertion(_),
    Topology => Reader::Topology(_),
    Sanitize => Reader::Sanitize(_),
    MissingConformerName => Reader::MissingConformerName { .. },
    ConformerIdOverflow => Reader::ConformerIdOverflow { .. },
    Stereo => Reader::Stereo(_),
    MissingNullableProperty => Reader::MissingNullableProperty { .. },
    MissingStringProperty => Reader::MissingStringProperty { .. },
    MissingReleaseStatus => Reader::MissingReleaseStatus,
    IncompleteModifiedDate => Reader::IncompleteModifiedDate,
    InvalidModifiedDate => Reader::InvalidModifiedDate(_),
    ModifiedDateOverflow => Reader::ModifiedDateOverflow(_),
}, {
    #[wasm_bindgen(getter, js_name = missingCategories)]
    pub fn missing_categories(&self) -> Option<String> {
        match self.inner.as_ref() { Reader::MissingCategories(v) => Some(v.clone()), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn column(&self) -> Option<usize> {
        match *self.inner { Reader::MissingValue { column } => Some(column), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn row(&self) -> Option<usize> {
        match *self.inner {
            Reader::EmptyElement { row } | Reader::Element { row, .. } | Reader::ChargeOverflow { row, .. } => Some(row),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<ElementSource> { element_source(&self.inner) }
    #[wasm_bindgen(getter)]
    pub fn message(&self) -> Option<String> {
        match *self.inner { Reader::ChargeOverflow { message, .. } => Some(message.into()), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn block(&self) -> Option<String> {
        match self.inner.as_ref() { Reader::MissingConformerTable { block } => Some(block.clone()), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn id(&self) -> Option<usize> {
        match *self.inner {
            Reader::MissingConformerName { id } | Reader::ConformerIdOverflow { id } => Some(id),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn tag(&self) -> Option<String> {
        match *self.inner {
            Reader::MissingNullableProperty { tag } | Reader::MissingStringProperty { tag } => Some(tag.into()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter, js_name = invalidModifiedDate)]
    pub fn invalid_modified_date(&self) -> Option<String> {
        match self.inner.as_ref() { Reader::InvalidModifiedDate(v) => Some(v.clone()), _ => None }
    }
    #[wasm_bindgen(getter, js_name = modifiedDateOverflow)]
    pub fn modified_date_overflow(&self) -> Option<String> {
        match *self.inner { Reader::ModifiedDateOverflow(v) => Some(v.into()), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn cif(&self) -> Option<CifPayload> {
        matches!(*self.inner, Reader::Cif(_)).then(|| child!(self.inner, Reader::Cif, CifReadError))
    }
    #[wasm_bindgen(getter, js_name = atomProperty)]
    pub fn atom_property(&self) -> Option<AtomPropertyPayload> {
        matches!(*self.inner, Reader::AtomProperty(_)).then(|| child!(self.inner, Reader::AtomProperty, AtomPropertyError))
    }
    #[wasm_bindgen(getter)]
    pub fn coordinate(&self) -> Option<CoordinatePayload> {
        matches!(*self.inner, Reader::Coordinate(_)).then(|| child!(self.inner, Reader::Coordinate, CoordinateValidationError))
    }
    #[wasm_bindgen(getter)]
    pub fn insertion(&self) -> Option<InsertionPayload> {
        matches!(*self.inner, Reader::Insertion(_)).then(|| child!(self.inner, Reader::Insertion, topology_errors::TopologyEditError))
    }
    #[wasm_bindgen(getter)]
    pub fn topology(&self) -> Option<TopologyPayload> {
        matches!(*self.inner, Reader::Topology(_)).then(|| child!(self.inner, Reader::Topology, TopologyValidationError))
    }
    #[wasm_bindgen(getter)]
    pub fn sanitize(&self) -> Option<SanitizePayload> {
        matches!(*self.inner, Reader::Sanitize(_)).then(|| child!(self.inner, Reader::Sanitize, sanitize_errors::SanitizeError))
    }
    #[wasm_bindgen(getter)]
    pub fn stereo(&self) -> Option<PerceptionPayload> {
        matches!(*self.inner, Reader::Stereo(_)).then(|| child!(self.inner, Reader::Stereo, StereoFrom3DError))
    }
}, source = CcdReaderCause, cause = reader_cause);

fn conversion_cause(owner: &ReadonlyValue<Conversion>) -> Option<CcdConversionCause> {
    Some(match owner.as_ref() {
        Conversion::Reader(_) => child!(owner, Conversion::Reader, CcdMoleculeError),
        Conversion::Stereo(_) => child!(owner, Conversion::Stereo, CipLabelerError),
        Conversion::Construction(_) => child!(owner, Conversion::Construction, OperationError),
        Conversion::Declared(_) => child!(
            owner,
            Conversion::Declared,
            legacy_stereo_errors::LegacyStereoError
        ),
    })
}

enum_error!(CcdConversionError, CcdConversionErrorKind, Conversion, {
    Reader => Conversion::Reader(_),
    Stereo => Conversion::Stereo(_),
    Construction => Conversion::Construction(_),
    Declared => Conversion::Declared(_),
}, {}, source = CcdConversionCause, cause = conversion_cause);
