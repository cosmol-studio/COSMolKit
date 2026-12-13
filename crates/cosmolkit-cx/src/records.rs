use cosmolkit_model::PropertyText;
use std::fmt;

/// A syntax error reported while reading a CX extension block.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxParseError {
    /// Byte offset within the supplied CX text, when known.
    pub offset: usize,
    /// Stable source-facing error description.
    pub message: String,
}

impl CxParseError {
    #[must_use]
    pub fn new(offset: usize, message: impl Into<String>) -> Self {
        Self {
            offset,
            message: message.into(),
        }
    }
}

impl fmt::Display for CxParseError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{} at byte {}", self.message, self.offset)
    }
}

impl std::error::Error for CxParseError {}

/// Ordered parser progress, including source-committed checkpoints on failure.
///
/// `consumed` is the parser's actual byte iterator position. It is independent
/// of any diagnostic offset carried by `error`.
#[derive(Debug, Clone, PartialEq)]
pub struct CxParseProgress {
    records: Vec<CxRecord>,
    checkpoints: Vec<CxProgressCheckpoint>,
    consumed: usize,
    complete: bool,
    error: Option<CxParseError>,
    // Native terminal diagnostic; output follows successful replay of all
    // earlier source effects. Syntax scanning alone cannot decide that order.
    source_warning: Option<Vec<u8>>,
    enhanced_stereo_duplicate_atom: Option<u32>,
}

impl CxParseProgress {
    pub(crate) fn from_parts(
        records: Vec<CxRecord>,
        checkpoints: Vec<CxProgressCheckpoint>,
        consumed: usize,
        complete: bool,
        error: Option<CxParseError>,
    ) -> Self {
        Self {
            records,
            checkpoints,
            consumed,
            complete,
            error,
            source_warning: None,
            enhanced_stereo_duplicate_atom: None,
        }
    }

    pub(crate) fn with_source_warning(mut self, warning: Option<Vec<u8>>) -> Self {
        self.source_warning = warning;
        self
    }

    pub(crate) fn with_enhanced_stereo_duplicate_atom(mut self, atom: Option<u32>) -> Self {
        self.enhanced_stereo_duplicate_atom = atom;
        self
    }

    /// Native parser duplicate identity; excludes constructor-level duplicates.
    #[doc(hidden)]
    #[must_use]
    pub const fn enhanced_stereo_duplicate_atom(&self) -> Option<u32> {
        self.enhanced_stereo_duplicate_atom
    }

    /// Emit the captured terminal source diagnostic only after earlier graph
    /// effects were replayed successfully. Result-only syntax adapters have no
    /// graph effects to replay and emit before translating their syntax error.
    #[doc(hidden)]
    pub fn emit_source_warning(&self) {
        // RDKit✔️✔️:           BOOST_LOG(rdWarningLog)
        // RDKit✔️✔️:               << "unrecognized rb value: " << n2 << std::endl;
        // Source payload is already captured from the converted native count,
        // not recovered from message text or reparsed input. Preserve bytes,
        // newline and flush with nonthrowing source-default I/O. RDLog enable
        // flags, alternate sinks and prefix formatting remain unmodeled.
        use std::io::Write;
        if let Some(warning) = &self.source_warning {
            let mut output = std::io::stderr().lock();
            let _ = output.write_all(warning).and_then(|_| output.flush());
        }
    }

    /// Parsed record state in source order. On failure, the final record may
    /// contain only the prefix that was scanned before the failure.
    #[must_use]
    pub fn records(&self) -> &[CxRecord] {
        &self.records
    }

    /// Source-ordered mutation checkpoints referencing `records()`.
    #[must_use]
    pub fn checkpoints(&self) -> &[CxProgressCheckpoint] {
        &self.checkpoints
    }

    /// Actual byte position of the CX iterator, not an error diagnostic offset.
    #[must_use]
    pub fn consumed(&self) -> usize {
        self.consumed
    }

    /// Whether the parser consumed a complete CX block.
    #[must_use]
    pub fn is_complete(&self) -> bool {
        self.complete
    }

    /// Syntax failure, if parsing stopped before the closing pipe.
    #[must_use]
    pub fn error(&self) -> Option<&CxParseError> {
        self.error.as_ref()
    }

    /// Consume completed syntax progress without scanning or copying it again.
    #[doc(hidden)]
    pub fn into_parsed(self) -> Result<ParsedCxExtensions, CxParseError> {
        self.emit_source_warning();
        let (records, _, consumed, complete, error) = self.into_parts();
        if !complete {
            return Err(error.unwrap_or_else(|| {
                CxParseError::new(consumed, "failure parsing CXSMILES extensions")
            }));
        }
        Ok(ParsedCxExtensions::new(records, consumed))
    }

    pub(crate) fn into_parts(
        self,
    ) -> (
        Vec<CxRecord>,
        Vec<CxProgressCheckpoint>,
        usize,
        bool,
        Option<CxParseError>,
    ) {
        (
            self.records,
            self.checkpoints,
            self.consumed,
            self.complete,
            self.error,
        )
    }
}

/// A source-ordered checkpoint for a destination effect.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CxProgressCheckpoint {
    /// Index into [`CxParseProgress::records`].
    pub record_index: usize,
    /// Item index within a record when the source commits one item at a time.
    /// For a hierarchy relationship Begin this identifies the parent row;
    /// its Item checkpoints retain the flat child index.
    pub item_index: Option<usize>,
    /// Actual source iterator byte position at this commit.
    pub cursor: usize,
    /// Source commit point represented by this checkpoint.
    pub phase: CxProgressPhase,
}

/// Commit phase reported by a CX progress checkpoint.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CxProgressPhase {
    /// The source helper began and its initial progress record is available.
    /// A hierarchy relationship also begins immediately after its parent
    /// integer is read, before the colon and complete child list are parsed.
    Begin,
    /// The progress record received one item; its destination effect may be
    /// deferred until the helper completes.
    Item,
    /// The source helper completed and its final destination effect is ready.
    Complete,
}

/// Parsed CX extension records and the byte position after the closing pipe.
#[derive(Debug, Clone, PartialEq)]
pub struct ParsedCxExtensions {
    records: Vec<CxRecord>,
    consumed: usize,
}

impl ParsedCxExtensions {
    #[must_use]
    pub fn new(records: Vec<CxRecord>, consumed: usize) -> Self {
        Self { records, consumed }
    }

    #[must_use]
    pub fn records(&self) -> &[CxRecord] {
        &self.records
    }

    #[must_use]
    pub fn consumed(&self) -> usize {
        self.consumed
    }

    #[must_use]
    pub fn into_records(self) -> Vec<CxRecord> {
        self.records
    }
}

/// A representation-independent CX extension record.
#[derive(Debug, Clone, PartialEq)]
pub enum CxRecord {
    Coordinates(CxCoordinates),
    AtomLabels(Vec<Option<PropertyText>>),
    AtomValues(Vec<Option<PropertyText>>),
    AtomProperties(Vec<CxAtomProperty>),
    CoordinateBonds(CxCoordinateBonds),
    ZeroBonds(Vec<usize>),
    EnhancedStereo(CxEnhancedStereo),
    Unsaturation(Vec<usize>),
    RingBonds(Vec<CxRingBond>),
    LinkNodes(Vec<CxLinkNode>),
    DataSGroup(CxDataSGroup),
    SGroupHierarchy(Vec<CxSGroupHierarchy>),
    PolymerSGroup(CxPolymerSGroup),
    Substitution(Vec<CxAtomConstraint>),
    VariableAttachments(Vec<CxVariableAttachment>),
    WedgedBonds(Vec<CxWedgeBond>),
    DoubleBondStereo(CxDoubleBondStereo),
    Radicals(Vec<CxRadical>),
    Unknown(PropertyText),
}

/// First out-of-range member of an absolute, OR or AND stereo group.
/// CK checks explicit members against the complete input graph. A reaction
/// template's local VALID_ATIDX window only selects which members to apply.
/// Group identifiers are independent of the atom count.
#[doc(hidden)]
pub fn invalid_stereo_atom(records: &[CxRecord], atom_count: usize) -> Option<usize> {
    records.iter().find_map(|record| match record {
        CxRecord::EnhancedStereo(group) => group.atoms.iter().copied().find(|&i| i >= atom_count),
        _ => None,
    })
}

/// CX coordinate conformer values. Empty entries represent omitted points.
#[derive(Debug, Clone, PartialEq)]
pub struct CxCoordinates {
    pub conformer: usize,
    pub values: Vec<Option<[f64; 3]>>,
    pub is_3d: bool,
}

/// An atom property assignment from an `atomProp:` record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxAtomProperty {
    pub atom: usize,
    pub name: PropertyText,
    pub value: PropertyText,
}

/// A CX coordinate or hydrogen bond annotation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxCoordinateBonds {
    pub kind: CxCoordinateBondKind,
    pub bonds: Vec<CxBondReference>,
}

/// Bond kind encoded by the CX `C:` and `H:` records.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CxCoordinateBondKind {
    Dative,
    Hydrogen,
}

/// A bond reference uses the source atom and CX/SMILES bond indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CxBondReference {
    pub atom: usize,
    pub bond: usize,
}

/// Enhanced stereo group assignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxEnhancedStereo {
    pub kind: CxStereoGroupKind,
    pub group_id: u32,
    pub atoms: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CxStereoGroupKind {
    Absolute,
    Or,
    And,
}

/// Ring-bond count constraint from `rb:`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CxRingBond {
    pub atom: usize,
    pub constraint: CxCountConstraint,
}

/// Substitution count constraint from `s:`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CxAtomConstraint {
    pub atom: usize,
    pub constraint: CxCountConstraint,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CxCountConstraint {
    Exact(u32),
    LessEqual(u32),
    QueryScan,
}

/// A CX wedge/dash bond annotation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxWedgeBond {
    pub atom: usize,
    pub bond: usize,
    pub direction: CxWedgeDirection,
    pub configuration: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CxWedgeDirection {
    Unknown,
    BeginWedge,
    BeginDash,
}

/// A cis/trans/unknown double-bond stereo assignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxDoubleBondStereo {
    pub stereo: CxDoubleBondStereoKind,
    pub bonds: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CxDoubleBondStereoKind {
    Any,
    Cis,
    Trans,
}

/// A radical assignment from a `^n:` section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CxRadical {
    pub atom: usize,
    pub electrons: u8,
}

/// One link-node declaration from an `LN:` record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxLinkNode {
    pub atom: usize,
    pub start_repetitions: usize,
    pub end_repetitions: usize,
    /// Explicit outer atoms. When absent, the destination must obtain the two
    /// neighbours of `atom` after validating that its degree is exactly two.
    pub outer_atoms: Option<[usize; 2]>,
}

/// A data substance-group syntax record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxDataSGroup {
    pub atoms: Vec<usize>,
    pub field_name: PropertyText,
    pub data: PropertyText,
    pub query_op: PropertyText,
    pub field_info: PropertyText,
    pub field_tag: PropertyText,
    pub coordinates: Option<PropertyText>,
}

/// One parent-to-children relationship from an `SgH:` record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxSGroupHierarchy {
    pub parent: usize,
    pub children: Vec<usize>,
}

/// A polymer substance-group syntax record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxPolymerSGroup {
    pub type_code: PropertyText,
    pub atoms: Vec<usize>,
    pub label: PropertyText,
    pub connect: PropertyText,
    pub head_crossings: Vec<usize>,
    pub tail_crossings: Vec<usize>,
}

/// One variable-attachment declaration from an `m:` record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxVariableAttachment {
    pub atom: usize,
    pub endpoints: Vec<usize>,
}

#[cfg(test)]
mod recovery_chem29_cx {
    use super::*;
    use crate::parse_cx_extensions_progress_with_atom_window;
    #[test]
    fn completed_progress_moves_records_and_preserves_syntax_errors() {
        let progress = parse_cx_extensions_progress_with_atom_window("|$alpha;beta$|", 0, 2);
        assert!(progress.is_complete());
        let records = progress.records().as_ptr();
        let consumed = progress.consumed();
        let parsed = progress.into_parsed().unwrap();
        assert_eq!(parsed.records().as_ptr(), records);
        assert_eq!(parsed.consumed(), consumed);
        let invalid = parse_cx_extensions_progress_with_atom_window("|$alpha", 0, 2);
        let expected = invalid.error().unwrap().clone();
        assert_eq!(invalid.into_parsed().unwrap_err(), expected);
    }

    #[test]
    fn duplicate_valid_members_stop_before_completion_with_exact_warning() {
        for text in ["|a:0,0,o2:1|", "|o7:0,0,&2:1|", "|&7:0,0,a:1|"] {
            let p = parse_cx_extensions_progress_with_atom_window(text, 0, 2);
            assert!(!p.is_complete());
            assert_eq!(p.enhanced_stereo_duplicate_atom(), Some(0));
            assert_eq!(
                &text[..p.consumed()],
                text.split(",0").next().unwrap().to_owned() + ",0"
            );
            assert!(
                !p.checkpoints()
                    .iter()
                    .any(|c| c.phase == CxProgressPhase::Complete)
            );
            // Exact source payload is a private captured diagnostic, not printed during syntax scan.
            assert_eq!(
                p.source_warning.as_deref(),
                Some(b"Atom 0 appears more than once in stereo group specification!\n".as_slice())
            );
        }
    }
    #[test]
    fn invalid_duplicate_members_and_wrapped_empty_window_are_ignored() {
        let p = parse_cx_extensions_progress_with_atom_window("|a:99,99,0|", 0, 2);
        assert!(p.is_complete());
        assert_eq!(p.enhanced_stereo_duplicate_atom(), None);
        let p = parse_cx_extensions_progress_with_atom_window("|o2:10,10,11|", 10, 2);
        assert!(!p.is_complete());
        assert_eq!(p.enhanced_stereo_duplicate_atom(), Some(10));
        let p = parse_cx_extensions_progress_with_atom_window(
            "|a:4294967295,4294967295,0,0|",
            u32::MAX,
            2,
        );
        assert!(p.is_complete());
        assert_eq!(p.enhanced_stereo_duplicate_atom(), None);
    }
    #[test]
    fn completed_prefix_survives_failed_group_and_suffix_is_unscanned() {
        let text = "|o1:0,&2:1,1,a:0|";
        let p = parse_cx_extensions_progress_with_atom_window(text, 0, 2);
        assert_eq!(p.records().len(), 2);
        assert_eq!(p.enhanced_stereo_duplicate_atom(), Some(1));
        let complete = p
            .checkpoints()
            .iter()
            .filter(|c| c.phase == CxProgressPhase::Complete)
            .collect::<Vec<_>>();
        assert_eq!(complete.len(), 1);
        assert_eq!(complete[0].record_index, 0);
        assert_eq!(&text[..p.consumed()], "|o1:0,&2:1,1");
    }
    #[test]
    fn checked_cx_integer_never_wraps_onto_a_valid_member() {
        let text = "|a:4294967296,4294967296|";
        let p = parse_cx_extensions_progress_with_atom_window(text, 0, 2);
        // CK rejects overflow after the digit run, before duplicate detection,
        // independently of the host's pointer width and atoi implementation.
        assert!(!p.is_complete());
        assert_eq!(p.consumed(), 3 + "4294967296".len());
        assert_eq!(p.error().map(|error| error.offset), Some(3));
        assert_eq!(p.enhanced_stereo_duplicate_atom(), None);
        assert_eq!(p.source_warning, None);
        let CxRecord::EnhancedStereo(group) = &p.records()[0] else {
            panic!("enhanced record")
        };
        assert!(group.atoms.is_empty());
        assert_eq!(p.checkpoints().len(), 1);
        assert_eq!(p.checkpoints()[0].phase, CxProgressPhase::Begin);
    }
}
