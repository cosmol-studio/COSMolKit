//! Detached structural and metadata values for a single dictionary component.

use crate::BioAtomId;

/// Annotations of one selected atom. Names and symbols preserve their spelling.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CcdComponentAtom {
    pub chain_id: String,
    pub res_id: i64,
    pub ins_code: String,
    pub res_name: String,
    pub hetero: bool,
    pub atom_name: String,
    pub element: String,
    pub charge: i64,
}

/// Structural bond codes from Biotite 2.0.0, src/rust/structure/bonds.rs 15–26.
/// Only the eight codes produced by the component reader are represented.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum CcdComponentBondType {
    Single = 1,
    Double = 2,
    Triple = 3,
    Quadruple = 4,
    AromaticSingle = 5,
    AromaticDouble = 6,
    AromaticTriple = 7,
    Aromatic = 9,
}

/// A bond between selected atom rows, in ascending endpoint order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CcdComponentBond {
    pub atom1: BioAtomId,
    pub atom2: BioAtomId,
    pub bond_type: CcdComponentBondType,
}

/// A structural component and the warnings emitted while reading it.
#[derive(Debug, Clone, PartialEq)]
pub struct CcdComponent {
    /// Selected rows in dictionary order.
    pub atoms: Vec<CcdComponentAtom>,
    /// One XYZ triple per selected atom, in ångströms.
    pub coordinates: Vec<[f32; 3]>,
    /// The first occurrence of each pair fixes its position. The last fixes its type.
    /// An unavailable bond category leaves this field absent.
    pub bonds: Option<Vec<CcdComponentBond>>,
    pub warnings: Vec<String>,
}

/// A calendar date read from a component dictionary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CcdDate {
    pub year: u16,
    pub month: u8,
    pub day: u8,
}

impl std::fmt::Display for CcdDate {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:04}-{:02}-{:02}", self.year, self.month, self.day)
    }
}

/// Release codes in PDBe CCDUtils 2.0.1, core/models.py 79–95.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum CcdReleaseStatus {
    NotSet = 0,
    Del = 1,
    Hold = 2,
    Hpub = 3,
    Obs = 4,
    RefOnly = 5,
    Rel = 6,
}

impl std::fmt::Display for CcdReleaseStatus {
    /// Canonical CCDUtils spelling, including the unknown status.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::NotSet => "NOT_SET",
            Self::Del => "DEL",
            Self::Hold => "HOLD",
            Self::Hpub => "HPUB",
            Self::Obs => "OBS",
            Self::RefOnly => "REF_ONLY",
            Self::Rel => "REL",
        })
    }
}

/// Component fields returned by the molecular reader.
#[derive(Debug, Clone, PartialEq)]
pub struct CcdProperties {
    pub id: String,
    pub name: String,
    pub formula: String,
    pub modified_date: CcdDate,
    pub pdbx_release_status: CcdReleaseStatus,
    pub weight: f64,
}

/// One descriptor or identifier in CCDUtils record order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CcdDescriptor {
    pub descriptor_type: String,
    pub program: String,
    pub program_version: String,
    pub value: String,
}
