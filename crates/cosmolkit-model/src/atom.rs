use crate::PropertyText;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt,
};

use cosmolkit_types::{ChiralTag, Element, Hybridization};

use crate::PropertyValue;
use crate::property_value::PropertyStore;

/// An atom-table index local to a molecule or query graph.
///
/// Canonical Rust index rules:
///
/// | Meaning | Rust type |
/// | --- | --- |
/// | An atom identifier | `AtomId` |
/// | A bond identifier | [`crate::BondId`] |
/// | Atom selections and matched target atoms | `Vec<AtomId>` or a borrowed slice |
/// | Bond selections and matched target bonds | `Vec<BondId>` or a borrowed slice |
/// | Counts, ordinary collection positions, matrix rows/columns | `usize` |
/// | Fingerprint bit positions, hashes and invariant values | Their corresponding integer types |
///
/// The type distinguishes atoms from bonds; construction does not validate
/// bounds or molecule identity. Topology edits may change indices: use the
/// operation's topology mapping to translate between old and new index spaces.
/// Source-format row numbers/bookmarks and private numerical scratch indices
/// retain their own meaning. Python/JavaScript projections represent IDs as integers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(transparent)]
pub struct AtomId(usize);

impl AtomId {
    #[must_use]
    pub const fn new(index: usize) -> Self {
        Self(index)
    }

    #[must_use]
    pub const fn index(self) -> usize {
        self.0
    }

    /// Explicitly view native atom indices as typed IDs without copying.
    /// This packages their meaning; it does not validate bounds or ownership.
    #[must_use]
    pub fn from_indices(indices: &[usize]) -> &[Self] {
        // SAFETY: repr(transparent) guarantees usize's layout and alignment.
        // Every usize is a valid AtomId (new imposes no validity invariant).
        // The immutable view retains the input's lifetime and element count.
        unsafe { std::slice::from_raw_parts(indices.as_ptr().cast(), indices.len()) }
    }

    /// Borrow the stored indices without copying or losing their ordering.
    #[must_use]
    pub fn as_indices(ids: &[Self]) -> &[usize] {
        // SAFETY: AtomId is transparent over usize, with identical layout;
        // immutable borrowing preserves the allocation and reference lifetime.
        unsafe { std::slice::from_raw_parts(ids.as_ptr().cast(), ids.len()) }
    }
}

impl From<usize> for AtomId {
    fn from(index: usize) -> Self {
        Self::new(index)
    }
}

impl From<AtomId> for usize {
    fn from(id: AtomId) -> Self {
        id.index()
    }
}

impl fmt::Display for AtomId {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}", self.0)
    }
}

/// An atom-local property could not be stored.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum AtomPropertyError {
    #[error("atom property key cannot be empty")]
    EmptyKey,
    #[error("computed property list has the wrong value kind: {0}")]
    ComputedListKind(crate::PropertyValueError),
}

/// One ordered template-attachment entry carried by an atom.
///
/// `target` is a canonical COSMolKit atom-table id. Source row numbers and
/// bookmarks must be resolved before this value is constructed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TemplateAttachment {
    target: AtomId,
    label: String,
}

impl TemplateAttachment {
    #[must_use]
    pub fn new(target: AtomId, label: impl Into<String>) -> Self {
        Self {
            target,
            label: label.into(),
        }
    }

    #[must_use]
    pub const fn target(&self) -> AtomId {
        self.target
    }

    #[must_use]
    pub fn label(&self) -> &str {
        &self.label
    }
}

/// Ordered template attachment state associated with one carrier atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TemplateAttachmentOrder {
    entries: Vec<TemplateAttachment>,
}

/// A template attachment order violates its local structural invariants.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum TemplateAttachmentOrderError {
    #[error("template attachment order must contain at least one entry")]
    Empty,
    #[error(
        "template attachment entry {duplicate_position} repeats target {target} from entry {first_position}"
    )]
    DuplicateTarget {
        first_position: usize,
        duplicate_position: usize,
        target: AtomId,
    },
    #[error(
        "template attachment entry {duplicate_position} repeats label {label:?} from entry {first_position}"
    )]
    DuplicateLabel {
        first_position: usize,
        duplicate_position: usize,
        label: String,
    },
    #[error(
        "template attachment entry {position} references atom {target}, out of range for {atom_count} atoms"
    )]
    TargetOutOfRange {
        position: usize,
        target: AtomId,
        atom_count: usize,
    },
    #[error(
        "template attachment entry {position} references atom {target}, outside a mapping of length {mapping_len}"
    )]
    MappingTargetOutOfRange {
        position: usize,
        target: AtomId,
        mapping_len: usize,
    },
    #[error("template attachment entry {position} loses referenced atom {target}")]
    TargetRemoved { position: usize, target: AtomId },
}

impl TemplateAttachmentOrder {
    pub fn new(entries: Vec<TemplateAttachment>) -> Result<Self, TemplateAttachmentOrderError> {
        if entries.is_empty() {
            return Err(TemplateAttachmentOrderError::Empty);
        }
        let mut targets = BTreeMap::new();
        let mut labels = BTreeMap::new();
        for (position, entry) in entries.iter().enumerate() {
            if let Some(first_position) = targets.insert(entry.target(), position) {
                return Err(TemplateAttachmentOrderError::DuplicateTarget {
                    first_position,
                    duplicate_position: position,
                    target: entry.target(),
                });
            }
            if let Some(first_position) = labels.insert(entry.label(), position) {
                return Err(TemplateAttachmentOrderError::DuplicateLabel {
                    first_position,
                    duplicate_position: position,
                    label: entry.label().to_owned(),
                });
            }
        }
        Ok(Self { entries })
    }

    #[must_use]
    pub fn entries(&self) -> &[TemplateAttachment] {
        &self.entries
    }

    pub fn validate_for_atom_count(
        &self,
        atom_count: usize,
    ) -> Result<(), TemplateAttachmentOrderError> {
        for (position, entry) in self.entries.iter().enumerate() {
            if entry.target().index() >= atom_count {
                return Err(TemplateAttachmentOrderError::TargetOutOfRange {
                    position,
                    target: entry.target(),
                    atom_count,
                });
            }
        }
        Ok(())
    }

    /// Remap every referenced atom through one validated old-to-new index map.
    #[doc(hidden)]
    pub fn remapped(
        &self,
        old_to_new: &[Option<AtomId>],
    ) -> Result<Self, TemplateAttachmentOrderError> {
        let mut entries = Vec::with_capacity(self.entries.len());
        for (position, entry) in self.entries.iter().enumerate() {
            let Some(mapped) = old_to_new.get(entry.target().index()) else {
                return Err(TemplateAttachmentOrderError::MappingTargetOutOfRange {
                    position,
                    target: entry.target(),
                    mapping_len: old_to_new.len(),
                });
            };
            let Some(target) = *mapped else {
                return Err(TemplateAttachmentOrderError::TargetRemoved {
                    position,
                    target: entry.target(),
                });
            };
            entries.push(TemplateAttachment::new(target, entry.label()));
        }
        Self::new(entries)
    }
}

/// Typed atom-level PDB residue metadata.
///
/// This models the RDKit `AtomPDBResidueInfo` subset needed by hydrogen
/// addition. It is atom state, not generic string props, so topology operations
/// remap it with the atom row.
#[derive(Debug, Clone)]
pub struct AtomPdbResidueInfo {
    atom_name: PropertyText,
    serial_number: i32,
    alt_loc: PropertyText,
    residue_name: PropertyText,
    residue_number: i32,
    chain_id: PropertyText,
    insertion_code: PropertyText,
    occupancy: f64,
    temp_factor: f64,
    is_hetero_atom: bool,
    secondary_structure: u32,
    segment_number: u32,
    monomer_class: PropertyText,
}

impl PartialEq for AtomPdbResidueInfo {
    fn eq(&self, other: &Self) -> bool {
        self.atom_name == other.atom_name
            && self.serial_number == other.serial_number
            && self.alt_loc == other.alt_loc
            && self.residue_name == other.residue_name
            && self.residue_number == other.residue_number
            && self.chain_id == other.chain_id
            && self.insertion_code == other.insertion_code
            && self.occupancy.to_bits() == other.occupancy.to_bits()
            && self.temp_factor.to_bits() == other.temp_factor.to_bits()
            && self.is_hetero_atom == other.is_hetero_atom
            && self.secondary_structure == other.secondary_structure
            && self.segment_number == other.segment_number
            && self.monomer_class == other.monomer_class
    }
}

impl Eq for AtomPdbResidueInfo {}

impl Default for AtomPdbResidueInfo {
    fn default() -> Self {
        // RDKit✔️✔️: AtomPDBResidueInfo() : AtomMonomerInfo(PDBRESIDUE) {}
        Self::new("", 0, "", 0, "", false)
    }
}

impl AtomPdbResidueInfo {
    #[must_use]
    pub fn new(
        atom_name: impl Into<PropertyText>,
        serial_number: i32,
        residue_name: impl Into<PropertyText>,
        residue_number: i32,
        chain_id: impl Into<PropertyText>,
        is_hetero_atom: bool,
    ) -> Self {
        // RDKit✔️✔️:   AtomMonomerInfo(AtomMonomerType typ, std::string nm = "", std::string residueName = "",
        // RDKit✔️✔️:                   int resNum = 0, std::string chainId = "", std::string monomerClass = "")
        // RDKit✔️✔️:       : d_monomerType(typ), d_name(std::move(nm)), d_residueNumber(resNum),
        // RDKit✔️✔️:         d_chainId(std::move(chainId)), d_monomerClass(std::move(monomerClass)),
        // RDKit✔️✔️:         d_residueName(std::move(residueName)) {}
        // RDKit✔️✔️:   AtomPDBResidueInfo(const std::string &atomName, int serialNumber = 0,
        // RDKit✔️✔️:                      std::string altLoc = "", std::string residueName = "",
        // RDKit✔️✔️:                      int residueNumber = 0, std::string chainId = "",
        // RDKit✔️✔️:                      std::string insertionCode = "", double occupancy = 1.0,
        // RDKit✔️✔️:                      double tempFactor = 0.0, bool isHeteroAtom = false,
        // RDKit✔️✔️:                      unsigned int secondaryStructure = 0,
        // RDKit✔️✔️:                      unsigned int segmentNumber = 0,
        // RDKit✔️✔️:                      std::string monomerClass = "")
        // RDKit✔️✔️:       : AtomMonomerInfo(PDBRESIDUE, atomName, residueName, residueNumber, chainId,
        // RDKit✔️✔️:                         monomerClass),
        // RDKit✔️✔️:         d_serialNumber(serialNumber),
        // RDKit✔️✔️:         d_altLoc(std::move(altLoc)),
        // RDKit✔️✔️:         d_insertionCode(std::move(insertionCode)),
        // RDKit✔️✔️:         d_occupancy(occupancy),
        // RDKit✔️✔️:         d_tempFactor(tempFactor),
        // RDKit✔️✔️:         df_heteroAtom(isHeteroAtom),
        // RDKit✔️✔️:         d_secondaryStructure(secondaryStructure),
        // RDKit✔️✔️:         d_segmentNumber(segmentNumber) {}
        // Native std::string fields each own their counted bytes. Canonical
        // PropertyText moves owned buffers or copies borrowed slices once,
        // including NUL and high bytes. One store; no decode/second text view.
        // Scalar defaults/order and bit equality remain the existing state.
        // Local cost: one owning buffer per field, O(total field bytes), no
        // whole-atom clone, UTF8 validation scan or intermediate conversion.
        Self {
            atom_name: atom_name.into(),
            serial_number,
            alt_loc: PropertyText::new(),
            residue_name: residue_name.into(),
            residue_number,
            chain_id: chain_id.into(),
            insertion_code: PropertyText::new(),
            occupancy: 1.0,
            temp_factor: 0.0,
            is_hetero_atom,
            secondary_structure: 0,
            segment_number: 0,
            monomer_class: PropertyText::new(),
        }
    }

    #[must_use]
    pub fn with_alt_loc(mut self, alt_loc: impl Into<PropertyText>) -> Self {
        // RDKit✔️✔️: void setAltLoc(const std::string &val) { d_altLoc = val; }
        self.alt_loc = alt_loc.into();
        self
    }

    #[must_use]
    pub fn with_insertion_code(mut self, insertion_code: impl Into<PropertyText>) -> Self {
        // RDKit✔️✔️: void setInsertionCode(const std::string &val) { d_insertionCode = val; }
        self.insertion_code = insertion_code.into();
        self
    }

    #[must_use]
    pub const fn with_occupancy(mut self, occupancy: f64) -> Self {
        // RDKit✔️✔️: void setOccupancy(double val) { d_occupancy = val; }
        self.occupancy = occupancy;
        self
    }

    #[must_use]
    pub const fn with_temp_factor(mut self, temp_factor: f64) -> Self {
        // RDKit✔️✔️: void setTempFactor(double val) { d_tempFactor = val; }
        self.temp_factor = temp_factor;
        self
    }

    #[must_use]
    pub const fn with_secondary_structure(mut self, secondary_structure: u32) -> Self {
        // RDKit✔️✔️: void setSecondaryStructure(unsigned int val) { d_secondaryStructure = val; }
        self.secondary_structure = secondary_structure;
        self
    }

    #[must_use]
    pub const fn with_segment_number(mut self, segment_number: u32) -> Self {
        // RDKit✔️✔️: void setSegmentNumber(unsigned int val) { d_segmentNumber = val; }
        self.segment_number = segment_number;
        self
    }

    #[must_use]
    pub fn with_monomer_class(mut self, monomer_class: impl Into<PropertyText>) -> Self {
        // RDKit✔️✔️: void setMonomerClass(const std::string &val) { d_monomerClass = val; }
        self.monomer_class = monomer_class.into();
        self
    }

    #[must_use]
    pub fn atom_name(&self) -> &PropertyText {
        // RDKit✔️✔️: const std::string &getName() const { return d_name; }
        &self.atom_name
    }

    #[must_use]
    pub const fn serial_number(&self) -> i32 {
        // RDKit✔️✔️: int getSerialNumber() const { return d_serialNumber; }
        self.serial_number
    }

    #[must_use]
    pub fn alt_loc(&self) -> &PropertyText {
        // RDKit✔️✔️: const std::string &getAltLoc() const { return d_altLoc; }
        &self.alt_loc
    }

    #[must_use]
    pub fn residue_name(&self) -> &PropertyText {
        // RDKit✔️✔️: const std::string &getResidueName() const { return d_residueName; }
        &self.residue_name
    }

    #[must_use]
    pub const fn residue_number(&self) -> i32 {
        // RDKit✔️✔️: int getResidueNumber() const { return d_residueNumber; }
        self.residue_number
    }

    #[must_use]
    pub fn chain_id(&self) -> &PropertyText {
        // RDKit✔️✔️: const std::string &getChainId() const { return d_chainId; }
        &self.chain_id
    }

    #[must_use]
    pub fn insertion_code(&self) -> &PropertyText {
        // RDKit✔️✔️: const std::string &getInsertionCode() const { return d_insertionCode; }
        &self.insertion_code
    }

    #[must_use]
    pub const fn occupancy(&self) -> f64 {
        // RDKit✔️✔️: double getOccupancy() const { return d_occupancy; }
        self.occupancy
    }

    #[must_use]
    pub const fn temp_factor(&self) -> f64 {
        // RDKit✔️✔️: double getTempFactor() const { return d_tempFactor; }
        self.temp_factor
    }

    #[must_use]
    pub const fn is_hetero_atom(&self) -> bool {
        // RDKit✔️✔️: bool getIsHeteroAtom() const { return df_heteroAtom; }
        self.is_hetero_atom
    }

    #[must_use]
    pub const fn secondary_structure(&self) -> u32 {
        // RDKit✔️✔️: unsigned int getSecondaryStructure() const { return d_secondaryStructure; }
        self.secondary_structure
    }

    #[must_use]
    pub const fn segment_number(&self) -> u32 {
        // RDKit✔️✔️: unsigned int getSegmentNumber() const { return d_segmentNumber; }
        self.segment_number
    }

    #[must_use]
    pub fn monomer_class(&self) -> &PropertyText {
        // RDKit✔️✔️: const std::string &getMonomerClass() const { return d_monomerClass; }
        &self.monomer_class
    }
}

/// Non-identity atom carrier state shared by ordinary and query atoms.
///
/// Keeping this bundle in one place prevents query-only numeric identity from
/// requiring a dummy `Atom` or a second implementation of atom properties.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AtomProperties {
    pub(crate) formal_charge: i8,
    pub(crate) explicit_hydrogens: u8,
    pub(crate) chiral_tag: ChiralTag,
    pub(crate) chiral_permutation: Option<u32>,
    pub(crate) unknown_stereo: bool,
    pub(crate) mol_parity: Option<i32>,
    pub(crate) mol_inversion_flag: Option<i32>,
    pub(crate) implicit_hydrogen: bool,
    pub(crate) tracked_isotopic_hydrogens: Vec<u16>,
    pub(crate) is_aromatic: bool,
    pub(crate) isotope: Option<u16>,
    pub(crate) atom_map: Option<u32>,
    pub(crate) no_implicit: bool,
    pub(crate) radical_electrons: u8,
    pub(crate) hybridization: Hybridization,
    pub(crate) source_valence_facts: crate::SourceAtomValenceFacts,
    // BEGIN RDKIT CPP FUNCTION Atom::initFromOther temporary flags
    // RDKit❗✔️: d_flags = other.d_flags;
    // END RDKIT CPP FUNCTION Atom::initFromOther temporary flags
    // The existing derived Clone transports this one typed scalar with the
    // surrounding carrier; do not fold it into ordinary/computed properties.
    pub(crate) temporary_flags: u64,
    pub(crate) props: PropertyStore,
    pub(crate) pdb_residue_info: Option<AtomPdbResidueInfo>,
    pub(crate) template_attachment_order: Option<TemplateAttachmentOrder>,
}

impl AtomProperties {
    pub(crate) const fn new() -> Self {
        Self {
            formal_charge: 0,
            explicit_hydrogens: 0,
            chiral_tag: ChiralTag::Unspecified,
            chiral_permutation: None,
            unknown_stereo: false,
            mol_parity: None,
            mol_inversion_flag: None,
            implicit_hydrogen: false,
            tracked_isotopic_hydrogens: Vec::new(),
            is_aromatic: false,
            isotope: None,
            atom_map: None,
            no_implicit: false,
            radical_electrons: 0,
            hybridization: Hybridization::Unspecified,
            source_valence_facts: crate::SourceAtomValenceFacts::UNINITIALIZED,
            // BEGIN RDKIT CPP MEMBER Atom::d_flags default
            // RDKit✔️✔️: std::uint64_t d_flags = 0ul;
            // END RDKIT CPP MEMBER Atom::d_flags default
            temporary_flags: 0,
            props: PropertyStore::new(),
            pdb_residue_info: None,
            template_attachment_order: None,
        }
    }

    pub(crate) fn set_prop(
        &mut self,
        key: impl Into<PropertyText>,
        value: impl Into<PropertyValue>,
    ) -> Result<(), AtomPropertyError> {
        let key = key.into();
        validate_property_key(&key)?;
        // A non-computed write does not remove an existing computed marker.
        self.props
            .set(key, value.into())
            .map_err(|error| match error {
                crate::property_value::PropertyStoreError::EmptyKey => AtomPropertyError::EmptyKey,
                crate::property_value::PropertyStoreError::ComputedListKind(source) => {
                    AtomPropertyError::ComputedListKind(source)
                }
            })?;
        Ok(())
    }

    pub(crate) fn set_computed_prop(
        &mut self,
        key: impl Into<PropertyText>,
        value: impl Into<PropertyValue>,
    ) -> Result<(), AtomPropertyError> {
        // RDKit✔️🔝: if (computed) {
        // RDKit✔️🔝:   STR_VECT compLst;
        // RDKit✔️🔝:   getPropIfPresent(RDKit::detail::computedPropName, compLst);
        // RDKit✔️🔝:   if (std::find(compLst.begin(), compLst.end(), key) == compLst.end()) {
        // RDKit✔️🔝:     compLst.emplace_back(key);
        // RDKit✔️🔝:     d_props.setVal(RDKit::detail::computedPropName, compLst);
        // RDKit✔️🔝:   }
        // RDKit✔️🔝: }
        // RDKit✔️🔝: d_props.setVal(key, val);
        // Delegate to the canonical ordered dictionary and real computed vector.
        let key = key.into();
        validate_property_key(&key)?;
        self.props
            .set_computed(key, value.into())
            .map_err(|error| match error {
                crate::property_value::PropertyStoreError::EmptyKey => AtomPropertyError::EmptyKey,
                crate::property_value::PropertyStoreError::ComputedListKind(source) => {
                    AtomPropertyError::ComputedListKind(source)
                }
            })?;
        Ok(())
    }

    pub(crate) fn clear_prop(&mut self, key: impl AsRef<[u8]>) -> Result<(), AtomPropertyError> {
        // RDKit✔️🔝: auto svi = std::find(compLst.begin(), compLst.end(), key);
        // RDKit✔️🔝: if (svi != compLst.end()) {
        // RDKit✔️🔝:   compLst.erase(svi);
        // RDKit✔️🔝:   d_props.setVal(RDKit::detail::computedPropName, compLst);
        // RDKit✔️🔝: }
        // BEGIN RDKIT CPP FUNCTION Dict::clearVal
        // RDKit✔️🔝: for (auto it = _data.begin(); it < _data.end(); ++it) {
        // RDKit✔️🔝:   if (it->key == what) {
        // RDKit✔️🔝:     if (_hasNonPodData) {
        // RDKit✔️🔝:       RDValue::cleanup_rdvalue(it->val);
        // RDKit✔️🔝:     }
        // RDKit✔️🔝:     _data.erase(it);
        // RDKit✔️🔝:     return;
        // RDKit✔️🔝:   }
        // RDKit✔️🔝: }
        // END RDKIT CPP FUNCTION Dict::clearVal
        // Tree/set removal plus the ordered-index erase preserves the source
        // transition with logarithmic value lookup and one linear key erase.
        self.props.clear(key).map_err(AtomPropertyError::from)
    }

    pub(crate) fn clear_computed_props(&mut self) -> Result<(), AtomPropertyError> {
        // RDKit✔️🔝: for (const auto &key : compLst) {
        // RDKit✔️🔝:   d_props.clearVal(key);
        // RDKit✔️🔝: }
        // Moving the set avoids the source vector copy. Tree removal followed
        // by one ordered-index retain improves on repeated source vector erases
        // while preserving exact membership-based clearing.
        self.props.clear_computed().map_err(AtomPropertyError::from)
    }

    pub(crate) fn remap_template_attachment_order(
        &mut self,
        old_to_new: &[Option<AtomId>],
    ) -> Result<(), TemplateAttachmentOrderError> {
        let Some(order) = &self.template_attachment_order else {
            return Ok(());
        };
        let remapped = order.remapped(old_to_new)?;
        self.template_attachment_order = Some(remapped);
        Ok(())
    }
}

/// Atom construction payload.
///
/// `AtomSpec` is deliberately separate from `Atom`: callers provide facts, and
/// builders assign indices. Future agents must not add an `index` field here.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomSpec {
    element: Element,
    properties: AtomProperties,
}

impl AtomSpec {
    #[must_use]
    pub const fn new(element: Element) -> Self {
        Self {
            element,
            properties: AtomProperties::new(),
        }
    }

    #[must_use]
    pub const fn with_element(mut self, element: Element) -> Self {
        self.element = element;
        self
    }

    #[must_use]
    pub const fn with_formal_charge(mut self, formal_charge: i8) -> Self {
        self.properties.formal_charge = formal_charge;
        self
    }

    #[must_use]
    pub const fn with_explicit_hydrogens(mut self, explicit_hydrogens: u8) -> Self {
        self.properties.explicit_hydrogens = explicit_hydrogens;
        self
    }

    #[must_use]
    pub const fn with_chiral_tag(mut self, chiral_tag: ChiralTag) -> Self {
        self.properties.chiral_tag = chiral_tag;
        self
    }

    #[must_use]
    pub const fn with_chiral_permutation(mut self, chiral_permutation: u32) -> Self {
        self.properties.chiral_permutation = Some(chiral_permutation);
        self
    }

    #[must_use]
    pub const fn without_chiral_permutation(mut self) -> Self {
        self.properties.chiral_permutation = None;
        self
    }

    #[must_use]
    pub const fn with_unknown_stereo(mut self, unknown_stereo: bool) -> Self {
        self.properties.unknown_stereo = unknown_stereo;
        self
    }

    #[must_use]
    pub const fn with_mol_parity(mut self, mol_parity: i32) -> Self {
        self.properties.mol_parity = Some(mol_parity);
        self
    }

    #[must_use]
    pub const fn without_mol_parity(mut self) -> Self {
        self.properties.mol_parity = None;
        self
    }

    #[must_use]
    pub const fn with_mol_inversion_flag(mut self, mol_inversion_flag: i32) -> Self {
        self.properties.mol_inversion_flag = Some(mol_inversion_flag);
        self
    }

    #[must_use]
    pub const fn without_mol_inversion_flag(mut self) -> Self {
        self.properties.mol_inversion_flag = None;
        self
    }

    #[must_use]
    pub const fn with_implicit_hydrogen(mut self, implicit_hydrogen: bool) -> Self {
        self.properties.implicit_hydrogen = implicit_hydrogen;
        self
    }

    #[must_use]
    pub fn with_tracked_isotopic_hydrogens(mut self, isotopes: Vec<u16>) -> Self {
        self.properties.tracked_isotopic_hydrogens = isotopes;
        self
    }

    #[must_use]
    pub fn without_tracked_isotopic_hydrogens(mut self) -> Self {
        self.properties.tracked_isotopic_hydrogens.clear();
        self
    }

    #[must_use]
    pub const fn with_aromatic(mut self, is_aromatic: bool) -> Self {
        self.properties.is_aromatic = is_aromatic;
        self
    }

    #[must_use]
    pub const fn with_isotope(mut self, isotope: u16) -> Self {
        // RDKit✔️✔️: unsigned int getIsotope() const { return d_isotope; }
        // Preserve the model's zero-as-absence projection at construction,
        // not just at the getter. This is a constant-time sentinel conversion.
        self.properties.isotope = if isotope == 0 { None } else { Some(isotope) };
        self
    }

    #[must_use]
    pub const fn without_isotope(mut self) -> Self {
        self.properties.isotope = None;
        self
    }

    #[must_use]
    pub const fn with_atom_map(mut self, atom_map: u32) -> Self {
        self.properties.atom_map = Some(atom_map);
        self
    }

    #[must_use]
    pub const fn without_atom_map(mut self) -> Self {
        self.properties.atom_map = None;
        self
    }

    #[must_use]
    pub const fn with_no_implicit(mut self, no_implicit: bool) -> Self {
        self.properties.no_implicit = no_implicit;
        self
    }

    #[must_use]
    pub const fn with_radical_electrons(mut self, radical_electrons: u8) -> Self {
        self.properties.radical_electrons = radical_electrons;
        self
    }

    #[must_use]
    pub const fn with_hybridization(mut self, hybridization: Hybridization) -> Self {
        self.properties.hybridization = hybridization;
        self
    }

    #[must_use]
    pub fn with_prop(
        mut self,
        key: impl Into<PropertyText>,
        value: impl Into<PropertyValue>,
    ) -> Result<Self, AtomPropertyError> {
        self.properties.set_prop(key, value)?;
        Ok(self)
    }

    #[must_use]
    pub fn with_computed_prop(
        mut self,
        key: impl Into<PropertyText>,
        value: impl Into<PropertyValue>,
    ) -> Result<Self, AtomPropertyError> {
        self.properties.set_computed_prop(key, value)?;
        Ok(self)
    }

    #[must_use]
    pub fn with_pdb_residue_info(mut self, info: AtomPdbResidueInfo) -> Self {
        self.properties.pdb_residue_info = Some(info);
        self
    }

    #[must_use]
    pub fn without_pdb_residue_info(mut self) -> Self {
        self.properties.pdb_residue_info = None;
        self
    }

    #[must_use]
    pub fn with_template_attachment_order(mut self, order: TemplateAttachmentOrder) -> Self {
        self.properties.template_attachment_order = Some(order);
        self
    }

    #[must_use]
    pub fn without_template_attachment_order(mut self) -> Self {
        self.properties.template_attachment_order = None;
        self
    }

    #[must_use]
    pub const fn element(&self) -> Element {
        self.element
    }

    #[must_use]
    pub const fn formal_charge(&self) -> i8 {
        self.properties.formal_charge
    }

    #[must_use]
    pub const fn explicit_hydrogens(&self) -> u8 {
        self.properties.explicit_hydrogens
    }

    #[must_use]
    pub const fn chiral_tag(&self) -> ChiralTag {
        self.properties.chiral_tag
    }

    #[must_use]
    pub const fn chiral_permutation(&self) -> Option<u32> {
        self.properties.chiral_permutation
    }

    #[must_use]
    pub const fn unknown_stereo(&self) -> bool {
        self.properties.unknown_stereo
    }

    #[must_use]
    pub const fn mol_parity(&self) -> Option<i32> {
        self.properties.mol_parity
    }

    #[must_use]
    pub const fn mol_inversion_flag(&self) -> Option<i32> {
        self.properties.mol_inversion_flag
    }

    #[must_use]
    pub const fn implicit_hydrogen(&self) -> bool {
        self.properties.implicit_hydrogen
    }

    #[must_use]
    pub fn tracked_isotopic_hydrogens(&self) -> &[u16] {
        &self.properties.tracked_isotopic_hydrogens
    }

    #[must_use]
    pub const fn is_aromatic(&self) -> bool {
        self.properties.is_aromatic
    }

    #[must_use]
    pub const fn isotope(&self) -> Option<u16> {
        self.properties.isotope
    }

    #[must_use]
    pub const fn atom_map(&self) -> Option<u32> {
        self.properties.atom_map
    }

    #[must_use]
    pub const fn no_implicit(&self) -> bool {
        self.properties.no_implicit
    }

    #[must_use]
    pub const fn radical_electrons(&self) -> u8 {
        self.properties.radical_electrons
    }

    #[must_use]
    pub const fn hybridization(&self) -> Hybridization {
        self.properties.hybridization
    }

    #[must_use]
    pub fn props(&self) -> &BTreeMap<PropertyText, PropertyValue> {
        self.properties.props.values()
    }

    #[must_use]
    pub fn prop(&self, key: impl AsRef<[u8]>) -> Option<&PropertyValue> {
        self.properties.props.get(key.as_ref())
    }

    /// Read a required detached property without conversion.
    #[doc(hidden)]
    pub fn prop_required(
        &self,
        key: impl AsRef<[u8]>,
    ) -> Result<&crate::PropertyValue, crate::MissingPropertyError> {
        self.properties.props.get_required(key)
    }

    #[must_use]
    pub fn is_prop_computed(
        &self,
        key: impl AsRef<[u8]>,
    ) -> Result<bool, crate::PropertyValueError> {
        self.properties.props.is_computed(key)
    }

    #[must_use]
    pub fn computed_prop_names(
        &self,
    ) -> Result<Option<&[PropertyText]>, crate::PropertyValueError> {
        self.properties.props.computed_names()
    }

    #[must_use]
    pub const fn pdb_residue_info(&self) -> Option<&AtomPdbResidueInfo> {
        self.properties.pdb_residue_info.as_ref()
    }

    #[must_use]
    pub const fn template_attachment_order(&self) -> Option<&TemplateAttachmentOrder> {
        self.properties.template_attachment_order.as_ref()
    }

    pub(crate) fn into_query_parts(self) -> (Element, AtomProperties) {
        (self.element, self.properties)
    }
}

fn validate_property_key(key: &PropertyText) -> Result<(), AtomPropertyError> {
    // BEGIN RDKIT CPP FUNCTION RDProps::setProp empty-key precondition
    // RDKit✔️✔️: if(key.empty()) {
    // RDKit✔️✔️:   throw ValueErrorException("Cannot set property with empty key");
    // RDKit✔️✔️: }
    // END RDKIT CPP FUNCTION RDProps::setProp empty-key precondition
    if key.is_empty() {
        Err(AtomPropertyError::EmptyKey)
    } else {
        Ok(())
    }
}

/// CK user-metadata namespace, shared by public writes and opt-in propagation.
/// Underscore-prefixed properties are private/derived, not user annotations.
/// The remaining excluded names are source atom-map/reaction bookkeeping.
#[doc(hidden)]
pub fn is_user_atom_property(key: &[u8]) -> bool {
    !key.is_empty()
        && !key.starts_with(b"_")
        && !matches!(
            key,
            b"molAtomMapNumber"
                | b"molInversionFlag"
                | b"molParity"
                | b"react_atom_idx"
                | b"react_idx"
                | b"old_mapno"
                | b"was_dummy"
                | b"dummyLabel"
                | b"molRxnRole"
                | b"molRxnComponent"
        )
}

/// Immutable atom record owned by `Molecule`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Atom {
    id: AtomId,
    element: Element,
    properties: AtomProperties,
}

/// Borrows an atom's property names and values in source insertion order.
///
/// This is a narrow domain boundary for writers that reproduce ordered
/// property formats. Mutation remains owned by [`Atom`].
pub fn ordered_atom_properties(
    atom: &Atom,
) -> impl ExactSizeIterator<Item = (&PropertyText, &PropertyValue)> + '_ {
    // BEGIN RDKIT CPP FUNCTION Dict::keys / RDProps::getPropList
    // RDKit❗✔️: for (const auto &item : _data) {
    // RDKit❗✔️:   res.push_back(item.key);
    // RDKit❗✔️: }
    // RDKit❗✔️: const STR_VECT &tmp = d_props.keys();
    // RDKit❗✔️: auto pos = tmp.begin();
    // RDKit❗✔️: while (pos != tmp.end()) {
    // RDKit❗✔️:   res.push_back(*pos);
    // RDKit❗✔️:   ++pos;
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION Dict::keys / RDProps::getPropList
    // Behavior remains partial for source typed RDValue-to-string conversion;
    // modeled String values and key order are borrowed without copying.
    // The iterator avoids the source temporary key vector; tree value lookups
    // are logarithmic and do not worsen the source dictionary scan cost.
    atom.properties.props.ordered()
}

/// Restores detached canonical template attachment state. The order value's
/// constructor validates local uniqueness; topology validation checks target
/// ranges before runtime installation. This boundary grants no live mutation.
#[doc(hidden)]
pub fn replace_atom_template_attachment_order(
    atom: &mut Atom,
    order: Option<TemplateAttachmentOrder>,
) {
    atom.properties.template_attachment_order = order;
}

impl Atom {
    /// Replace detached canonical records atomically; no live storage access.
    #[doc(hidden)]
    pub fn replace_property_records(
        &mut self,
        records: impl IntoIterator<Item = (PropertyText, PropertyValue)>,
    ) -> Result<(), AtomPropertyError> {
        // ROOT CK-a88d982c9d33462896acbb759460e4e8: necessary codec carrier
        // transport. Replay ordinary set into a fresh store; reserved entries
        // retain their tag and position without invoking computed operations.
        let mut replacement = crate::property_value::PropertyStore::new();
        for (key, value) in records {
            replacement
                .set(key, value)
                .map_err(AtomPropertyError::from)?;
        }
        self.properties.props = replacement;
        Ok(())
    }

    /// Borrow property records using the source private/computed include flags.
    #[doc(hidden)]
    pub fn property_records(
        &self,
        include_private: bool,
        include_computed: bool,
    ) -> Result<impl Iterator<Item = (&PropertyText, &crate::PropertyValue)> + '_, AtomPropertyError>
    {
        self.properties
            .props
            .filtered_ordered(include_private, include_computed)
            .map_err(AtomPropertyError::from)
    }

    pub fn from_spec(id: AtomId, spec: AtomSpec) -> Self {
        let (element, properties) = spec.into_query_parts();
        Self {
            id,
            element,
            properties,
        }
    }

    pub(crate) fn from_query_parts(
        id: AtomId,
        element: Element,
        properties: AtomProperties,
    ) -> Self {
        Self {
            id,
            element,
            properties,
        }
    }

    pub(crate) fn source_common_properties(&self) -> &AtomProperties {
        &self.properties
    }

    pub(crate) fn into_query_parts(self) -> (AtomId, Element, AtomProperties) {
        (self.id, self.element, self.properties)
    }

    pub(crate) fn set_source_index(&mut self, id: AtomId) {
        // RDKit✔️✔️: void setIdx(unsigned int index) { d_index = index; }
        self.id = id;
    }

    #[doc(hidden)]
    pub fn with_id(mut self, id: AtomId) -> Self {
        self.id = id;
        self
    }

    /// Replace just the source property dictionary, preserving the replacement's chemical fields.
    #[doc(hidden)]
    pub fn replace_source_properties_from(&mut self, source: &Self) {
        self.properties
            .props
            .update_from(&source.properties.props, false);
    }

    #[doc(hidden)]
    pub fn set_element(&mut self, element: Element) {
        // RDKit✔️✔️: void setAtomicNum(int newNum) { d_atomicNum = newNum; }
        self.element = element;
    }

    #[must_use]
    pub const fn id(&self) -> AtomId {
        // RDKit✔️✔️: unsigned int getIdx() const { return d_index; }
        self.id
    }

    #[must_use]
    pub const fn element(&self) -> Element {
        self.element
    }

    #[must_use]
    pub const fn atomic_number(&self) -> u8 {
        // RDKit✔️✔️: int getAtomicNum() const { return d_atomicNum; }
        self.element.atomic_number()
    }

    /// Returns the source-compatible temporary atom flag word.
    #[doc(hidden)]
    #[must_use]
    pub const fn temporary_flags(&self) -> u64 {
        // BEGIN RDKIT CPP FUNCTION Atom::getFlags
        // RDKit✔️✔️: std::uint64_t getFlags() const { return d_flags; }
        // END RDKIT CPP FUNCTION Atom::getFlags
        self.properties.temporary_flags
    }

    /// Sets the source-compatible temporary atom flag word.
    #[doc(hidden)]
    pub fn set_temporary_flags(&mut self, flags: u64) {
        // BEGIN RDKIT CPP FUNCTION Atom::setFlags
        // RDKit✔️✔️: void setFlags(std::uint64_t flags) { d_flags = flags; }
        // END RDKIT CPP FUNCTION Atom::setFlags
        self.properties.temporary_flags = flags;
    }

    /// Borrow the source's stored values without invoking a valence getter.
    #[doc(hidden)]
    pub const fn source_valence_facts(&self) -> crate::SourceAtomValenceFacts {
        self.properties.source_valence_facts
    }

    /// Transport actual producer values; MODEL performs no calculation.
    #[doc(hidden)]
    pub fn set_source_valence_facts(&mut self, facts: crate::SourceAtomValenceFacts) {
        self.properties.source_valence_facts = facts;
    }

    #[must_use]
    pub const fn formal_charge(&self) -> i8 {
        // RDKit✔️✔️: int getFormalCharge() const { return d_formalCharge; }
        self.properties.formal_charge
    }

    #[must_use]
    pub const fn explicit_hydrogens(&self) -> u8 {
        // RDKit✔️✔️: unsigned int getNumExplicitHs() const { return d_numExplicitHs; }
        self.properties.explicit_hydrogens
    }

    #[must_use]
    pub const fn chiral_tag(&self) -> ChiralTag {
        // RDKit✔️✔️: ChiralType getChiralTag() const {
        // RDKit✔️✔️:   return static_cast<ChiralType>(d_chiralTag);
        // RDKit✔️✔️: }
        self.properties.chiral_tag
    }

    #[must_use]
    pub const fn chiral_permutation(&self) -> Option<u32> {
        self.properties.chiral_permutation
    }

    #[must_use]
    pub const fn unknown_stereo(&self) -> bool {
        self.properties.unknown_stereo
    }

    #[must_use]
    pub const fn mol_parity(&self) -> Option<i32> {
        self.properties.mol_parity
    }

    #[must_use]
    pub const fn mol_inversion_flag(&self) -> Option<i32> {
        self.properties.mol_inversion_flag
    }

    #[must_use]
    pub const fn implicit_hydrogen(&self) -> bool {
        self.properties.implicit_hydrogen
    }

    #[must_use]
    pub fn tracked_isotopic_hydrogens(&self) -> &[u16] {
        &self.properties.tracked_isotopic_hydrogens
    }

    #[must_use]
    pub const fn is_aromatic(&self) -> bool {
        // RDKit✔️✔️: bool getIsAromatic() const { return df_isAromatic; }
        self.properties.is_aromatic
    }

    #[must_use]
    pub const fn isotope(&self) -> Option<u16> {
        // RDKit✔️✔️: unsigned int getIsotope() const { return d_isotope; }
        // Source zero is projected as absence in the detached value.
        self.properties.isotope
    }

    #[must_use]
    pub const fn atom_map(&self) -> Option<u32> {
        self.properties.atom_map
    }

    #[must_use]
    pub const fn no_implicit(&self) -> bool {
        // RDKit✔️✔️: bool getNoImplicit() const { return df_noImplicit; }
        self.properties.no_implicit
    }

    #[must_use]
    pub const fn radical_electrons(&self) -> u8 {
        // RDKit✔️✔️: unsigned int getNumRadicalElectrons() const { return d_numRadicalElectrons; }
        self.properties.radical_electrons
    }

    #[must_use]
    pub const fn hybridization(&self) -> Hybridization {
        // RDKit✔️✔️: HybridizationType getHybridization() const {
        // RDKit✔️✔️:   return static_cast<HybridizationType>(d_hybrid);
        // RDKit✔️✔️: }
        self.properties.hybridization
    }

    #[must_use]
    pub fn props(&self) -> &BTreeMap<PropertyText, PropertyValue> {
        self.properties.props.values()
    }

    #[must_use]
    pub fn prop(&self, key: impl AsRef<[u8]>) -> Option<&PropertyValue> {
        self.properties.props.get(key.as_ref())
    }

    /// Read a required detached property without conversion.
    #[doc(hidden)]
    pub fn prop_required(
        &self,
        key: impl AsRef<[u8]>,
    ) -> Result<&crate::PropertyValue, crate::MissingPropertyError> {
        self.properties.props.get_required(key)
    }

    /// Return the exact unsigned legacy CIP rank stored by its sole owner.
    pub fn cip_rank(&self) -> Result<Option<u32>, crate::PropertyValueError> {
        self.prop("_CIPRank")
            .map(|value| value.as_uint())
            .transpose()
    }
    pub const fn chiral_tag_code(&self) -> i64 {
        self.chiral_tag().rdkit_code()
    }
    pub const fn chiral_tag_name(&self) -> &'static str {
        self.chiral_tag().rdkit_name()
    }

    /// Return the persisted modern CIP neighbor ranking without suppressing
    /// malformed stored values or changing any rank/order.
    pub fn cip_neighbor_order(&self) -> Result<Option<Vec<u32>>, crate::CipDescriptorError> {
        crate::cip::neighbor_order_from_property(self.prop("_CIPNeighborOrder"))
    }

    /// Returns whether a property is registered as computed state.
    #[must_use]
    pub fn is_prop_computed(
        &self,
        key: impl AsRef<[u8]>,
    ) -> Result<bool, crate::PropertyValueError> {
        self.properties.props.is_computed(key)
    }

    #[must_use]
    pub fn computed_prop_names(
        &self,
    ) -> Result<Option<&[PropertyText]>, crate::PropertyValueError> {
        self.properties.props.computed_names()
    }

    /// Returns the modern CIP descriptor persisted on this atom, if present.
    pub fn cip_descriptor(
        &self,
    ) -> Result<Option<crate::CipDescriptor>, crate::CipDescriptorError> {
        // Reading a present property using the wrong kind must propagate its
        // typed conversion error; it is not an absent descriptor.
        let value = self
            .prop("_CIPCode")
            .map(|value| value.as_string())
            .transpose()?;
        crate::cip::descriptor_from_property(value)
    }

    #[must_use]
    pub const fn pdb_residue_info(&self) -> Option<&AtomPdbResidueInfo> {
        self.properties.pdb_residue_info.as_ref()
    }

    #[must_use]
    pub const fn template_attachment_order(&self) -> Option<&TemplateAttachmentOrder> {
        self.properties.template_attachment_order.as_ref()
    }

    /// Apply the shared detached atom-index remap to typed attachment state.
    #[doc(hidden)]
    pub fn remap_template_attachment_order(
        &mut self,
        old_to_new: &[Option<AtomId>],
    ) -> Result<(), TemplateAttachmentOrderError> {
        self.properties.remap_template_attachment_order(old_to_new)
    }

    #[doc(hidden)]
    pub fn set_chiral_tag(&mut self, chiral_tag: ChiralTag) {
        // RDKit✔️✔️: void setChiralTag(ChiralType what) { d_chiralTag = what; }
        self.properties.chiral_tag = chiral_tag;
    }

    #[doc(hidden)]
    pub fn set_chiral_permutation(&mut self, chiral_permutation: Option<u32>) {
        self.properties.chiral_permutation = chiral_permutation;
    }

    #[doc(hidden)]
    pub fn set_unknown_stereo(&mut self, unknown_stereo: bool) {
        self.properties.unknown_stereo = unknown_stereo;
    }

    #[doc(hidden)]
    pub fn set_mol_parity(&mut self, mol_parity: Option<i32>) {
        self.properties.mol_parity = mol_parity;
    }

    #[doc(hidden)]
    pub fn set_mol_inversion_flag(&mut self, mol_inversion_flag: Option<i32>) {
        self.properties.mol_inversion_flag = mol_inversion_flag;
    }

    #[doc(hidden)]
    pub fn set_implicit_hydrogen(&mut self, implicit_hydrogen: bool) {
        self.properties.implicit_hydrogen = implicit_hydrogen;
    }

    #[doc(hidden)]
    pub fn set_tracked_isotopic_hydrogens(&mut self, isotopes: Vec<u16>) {
        self.properties.tracked_isotopic_hydrogens = isotopes;
    }

    #[doc(hidden)]
    pub fn set_aromatic(&mut self, is_aromatic: bool) {
        // RDKit✔️✔️: void setIsAromatic(bool what) { df_isAromatic = what; }
        self.properties.is_aromatic = is_aromatic;
    }

    #[doc(hidden)]
    pub fn set_formal_charge(&mut self, formal_charge: i8) {
        // RDKit✔️✔️: void setFormalCharge(int what) { d_formalCharge = what; }
        self.properties.formal_charge = formal_charge;
    }

    #[doc(hidden)]
    pub fn set_explicit_hydrogens(&mut self, explicit_hydrogens: u8) {
        // RDKit✔️✔️: void setNumExplicitHs(unsigned int what) { d_numExplicitHs = what; }
        self.properties.explicit_hydrogens = explicit_hydrogens;
    }

    #[doc(hidden)]
    pub fn set_isotope(&mut self, isotope: Option<u16>) {
        // RDKit✔️✔️: void Atom::setIsotope(unsigned int what) { d_isotope = what; }
        // Source zero is projected as `None` in the detached value.
        self.properties.isotope = isotope.filter(|value| *value != 0);
    }

    #[doc(hidden)]
    pub fn set_atom_map(&mut self, atom_map: Option<u32>) {
        self.properties.atom_map = atom_map;
    }

    #[doc(hidden)]
    pub fn set_no_implicit(&mut self, no_implicit: bool) {
        // RDKit✔️✔️: void setNoImplicit(bool what) { df_noImplicit = what; }
        self.properties.no_implicit = no_implicit;
    }

    #[doc(hidden)]
    pub fn set_radical_electrons(&mut self, radical_electrons: u8) {
        // RDKit✔️✔️: void setNumRadicalElectrons(unsigned int num) { d_numRadicalElectrons = num; }
        self.properties.radical_electrons = radical_electrons;
    }

    #[doc(hidden)]
    pub fn set_prop(
        &mut self,
        key: impl Into<PropertyText>,
        value: impl Into<PropertyValue>,
    ) -> Result<(), AtomPropertyError> {
        self.properties.set_prop(key, value)
    }

    #[doc(hidden)]
    pub fn set_computed_prop(
        &mut self,
        key: impl Into<PropertyText>,
        value: impl Into<PropertyValue>,
    ) -> Result<(), AtomPropertyError> {
        self.properties.set_computed_prop(key, value)
    }

    #[doc(hidden)]
    pub fn clear_prop(&mut self, key: impl AsRef<[u8]>) -> Result<(), AtomPropertyError> {
        self.properties.clear_prop(key)
    }

    #[doc(hidden)]
    pub fn clear_computed_props(&mut self) -> Result<(), AtomPropertyError> {
        self.properties.clear_computed_props()
    }

    #[doc(hidden)]
    pub fn set_hybridization(&mut self, hybridization: Hybridization) {
        // RDKit✔️✔️: void setHybridization(HybridizationType what) { d_hybrid = what; }
        self.properties.hybridization = hybridization;
    }

    #[doc(hidden)]
    pub fn set_pdb_residue_info(&mut self, info: Option<AtomPdbResidueInfo>) {
        self.properties.pdb_residue_info = info;
    }
}

impl From<crate::property_value::PropertyStoreError> for AtomPropertyError {
    fn from(error: crate::property_value::PropertyStoreError) -> Self {
        match error {
            crate::property_value::PropertyStoreError::EmptyKey => Self::EmptyKey,
            crate::property_value::PropertyStoreError::ComputedListKind(source) => {
                Self::ComputedListKind(source)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    // These original fixtures contain UTF-8 literals. Decode only their
    // borrowed test projection; raw-byte controls assert as_bytes directly.
    // Invalid bytes fail this assertion, never change a chemistry outcome.
    fn fixture_text(value: &crate::PropertyText) -> &str {
        std::str::from_utf8(value.as_bytes()).expect("unchanged UTF-8 fixture bytes")
    }

    use super::*;
    use crate::{AtomQueryPredicate, QueryAtom, QueryNode};

    fn assert_property_order_invariant(properties: &AtomProperties, expected: &[&str]) {
        let keys = properties.props.ordered_keys();
        assert_eq!(keys.iter().map(fixture_text).collect::<Vec<_>>(), expected);
        assert_eq!(keys.len(), properties.props.values().len());
        assert_eq!(keys.iter().collect::<BTreeSet<_>>().len(), keys.len());
        assert!(
            keys.iter()
                .all(|key| properties.props.values().contains_key(key))
        );
        assert!(
            properties
                .props
                .values()
                .keys()
                .all(|key| keys.contains(key))
        );
    }

    #[test]
    fn atom_property_order_preserves_insert_overwrite_delete_and_reinsert() {
        let mut properties = AtomProperties::new();
        assert_property_order_invariant(&properties, &[]);

        properties.set_prop("z", "last").unwrap();
        assert_property_order_invariant(&properties, &["z"]);
        properties.set_prop("a", "first").unwrap();
        assert_property_order_invariant(&properties, &["z", "a"]);

        properties.set_prop("z", "updated").unwrap();
        assert_property_order_invariant(&properties, &["z", "a"]);
        assert_eq!(
            properties
                .props
                .get("z".as_bytes())
                .map(|value| fixture_text(value.as_string().unwrap())),
            Some("updated")
        );

        properties
            .clear_prop("z")
            .expect("original fixture property clear succeeds");
        assert_property_order_invariant(&properties, &["a"]);
        properties
            .clear_prop("missing")
            .expect("original fixture property clear succeeds");
        assert_property_order_invariant(&properties, &["a"]);

        properties.set_prop("z", "reinserted").unwrap();
        assert_property_order_invariant(&properties, &["a", "z"]);
    }

    #[test]
    fn atom_property_order_tracks_computed_updates_and_clearing() {
        let mut properties = AtomProperties::new();
        properties.set_prop("z", "ordinary").unwrap();
        assert_property_order_invariant(&properties, &["z"]);
        properties.set_computed_prop("c", "computed").unwrap();
        assert_property_order_invariant(&properties, &["z", "__computedProps", "c"]);
        properties.set_prop("a", "ordinary").unwrap();
        assert_property_order_invariant(&properties, &["z", "__computedProps", "c", "a"]);

        properties.set_prop("c", "overwritten").unwrap();
        assert_property_order_invariant(&properties, &["z", "__computedProps", "c", "a"]);
        assert!(properties.props.is_computed("c").unwrap());
        properties.set_computed_prop("z", "now-computed").unwrap();
        assert_property_order_invariant(&properties, &["z", "__computedProps", "c", "a"]);
        assert!(properties.props.is_computed("z").unwrap());

        properties.clear_prop("c");
        assert_property_order_invariant(&properties, &["z", "__computedProps", "a"]);
        assert!(!properties.props.is_computed("c").unwrap());
        properties.set_computed_prop("c", "reinserted").unwrap();
        assert_property_order_invariant(&properties, &["z", "__computedProps", "a", "c"]);

        properties.clear_computed_props();
        assert_property_order_invariant(&properties, &["__computedProps", "a"]);
        assert!(
            properties
                .props
                .computed_names()
                .unwrap()
                .expect("computed list retained")
                .is_empty()
        );
        assert_eq!(
            properties
                .props
                .get("a".as_bytes())
                .map(|value| fixture_text(value.as_string().unwrap())),
            Some("ordinary")
        );
    }

    #[test]
    fn atom_property_order_invalid_key_is_atomic_and_clone_round_trips_preserve_order() {
        let mut properties = AtomProperties::new();
        properties.set_prop("z", "last").unwrap();
        properties.set_computed_prop("a", "first").unwrap();
        assert_property_order_invariant(&properties, &["z", "__computedProps", "a"]);

        let before_invalid = properties.clone();
        assert_eq!(
            properties.set_prop("", "invalid"),
            Err(AtomPropertyError::EmptyKey)
        );
        assert_eq!(properties, before_invalid);
        assert_property_order_invariant(&properties, &["z", "__computedProps", "a"]);
        assert_eq!(
            properties.set_computed_prop("", "invalid"),
            Err(AtomPropertyError::EmptyKey)
        );
        assert_eq!(properties, before_invalid);
        assert_property_order_invariant(&properties, &["z", "__computedProps", "a"]);

        let spec = AtomSpec {
            element: Element::C,
            properties,
        };
        let cloned_spec = spec.clone();
        assert_property_order_invariant(&spec.properties, &["z", "__computedProps", "a"]);
        assert_property_order_invariant(&cloned_spec.properties, &["z", "__computedProps", "a"]);

        let atom = Atom::from_spec(AtomId::new(0), spec);
        let cloned_atom = atom.clone();
        assert_property_order_invariant(&atom.properties, &["z", "__computedProps", "a"]);
        assert_property_order_invariant(&cloned_atom.properties, &["z", "__computedProps", "a"]);

        let query = QueryAtom::from_parts(
            atom,
            QueryNode::predicate(AtomQueryPredicate::AtomicNumber(6)),
        );
        let round_tripped = query.try_to_atom().unwrap();
        assert_property_order_invariant(&round_tripped.properties, &["z", "__computedProps", "a"]);
    }

    #[test]
    fn typed_property_transport_atom_copy_and_query_round_trip_preserve_values_and_order() {
        let spec = AtomSpec::new(Element::C)
            .with_prop("first", PropertyValue::Int(7))
            .unwrap()
            .with_computed_prop("computed", PropertyValue::Double(-0.0))
            .unwrap()
            .with_prop("first", PropertyValue::Bool(true))
            .unwrap();
        let source_spec = spec.clone();
        assert_property_order_invariant(
            &spec.properties,
            &["first", "__computedProps", "computed"],
        );
        assert_eq!(spec.prop("first"), Some(&PropertyValue::Bool(true)));
        assert_eq!(spec.prop("computed"), Some(&PropertyValue::Double(-0.0)));
        assert!(spec.is_prop_computed("computed").unwrap());

        let atom = Atom::from_spec(AtomId::new(0), spec);
        let source_atom = atom.clone();
        let query = QueryAtom::from_parts(
            atom.clone(),
            QueryNode::predicate(AtomQueryPredicate::AtomicNumber(6)),
        );
        let round_tripped = query.try_to_atom().unwrap();

        assert_eq!(source_spec.prop("first"), Some(&PropertyValue::Bool(true)));
        assert_eq!(atom, source_atom);
        assert_eq!(round_tripped, source_atom);
        assert_property_order_invariant(
            &round_tripped.properties,
            &["first", "__computedProps", "computed"],
        );
        assert_eq!(query.prop("first"), Some(&PropertyValue::Bool(true)));
        assert_eq!(query.prop("computed"), Some(&PropertyValue::Double(-0.0)));
        assert!(query.is_prop_computed("computed").unwrap());
    }
}

#[cfg(test)]
mod flags_tests {
    use super::*;

    fn carbon(id: usize) -> Atom {
        Atom::from_spec(AtomId::new(id), AtomSpec::new(Element::C))
    }

    #[test]
    fn cf3d_flags_atom_zero_default_all_bits_and_masks() {
        let mut atom = carbon(0);
        assert_eq!(atom.temporary_flags(), 0);

        for bit in 0..u64::BITS {
            let expected = 1_u64 << bit;
            atom.set_temporary_flags(expected);
            assert_eq!(atom.temporary_flags(), expected, "bit {bit}");
            assert_eq!(atom.clone().temporary_flags(), expected, "clone bit {bit}");
        }

        for expected in [u64::MAX, 0xAAAA_AAAA_AAAA_AAAA, 0x5555_5555_5555_5555] {
            atom.set_temporary_flags(expected);
            assert_eq!(atom.temporary_flags(), expected);
            assert_eq!(atom.clone().temporary_flags(), expected);
        }
    }

    #[test]
    fn cf3d_flags_atom_clone_id_remap_clear_and_source_isolation() {
        let mut source = carbon(1);
        source.set_temporary_flags(0x8123_4567_89AB_CDEF);
        source
            .set_computed_prop("derived", "value")
            .expect("valid computed property");

        let mut clone = source.clone();
        assert_eq!(clone, source, "derived equality compares representation");
        clone.set_temporary_flags(0xFEDC_BA98_7654_3210);
        assert_eq!(source.temporary_flags(), 0x8123_4567_89AB_CDEF);
        assert_eq!(clone.temporary_flags(), 0xFEDC_BA98_7654_3210);
        assert_ne!(
            clone, source,
            "temporary flags are part of stored representation"
        );

        let remapped = clone.clone().with_id(AtomId::new(9));
        assert_eq!(remapped.id(), AtomId::new(9));
        assert_eq!(remapped.temporary_flags(), 0xFEDC_BA98_7654_3210);

        clone
            .clear_computed_props()
            .expect("original fixture property clear succeeds");
        assert_eq!(clone.temporary_flags(), 0xFEDC_BA98_7654_3210);
        assert_eq!(clone.prop("derived"), None);
        assert!(
            clone
                .computed_prop_names()
                .unwrap()
                .expect("computed list retained")
                .is_empty()
        );
        assert_eq!(source.temporary_flags(), 0x8123_4567_89AB_CDEF);
        assert_eq!(
            source.prop("derived"),
            Some(&PropertyValue::String("value".into()))
        );
    }
}
