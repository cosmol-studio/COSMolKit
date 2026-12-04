//! Immutable source identifiers retained from PDB/mmCIF input.

use compact_str::CompactString;

/// PDB atom serial number. This is source provenance, not a row identifier.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PdbAtomSerial(i32);

impl PdbAtomSerial {
    #[must_use]
    pub const fn new(value: i32) -> Self {
        // Gemmi✔️✔️: int serial = 0;
        Self(value)
    }

    #[must_use]
    pub const fn value(self) -> i32 {
        self.0
    }
}

/// PDB/mmCIF chain identifier within COSMolKit's declared four-byte boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PdbChainId {
    bytes: [u8; 4],
    len: u8,
}

impl PdbChainId {
    /// Constructs an identifier without trimming or case conversion.
    #[must_use]
    pub fn from_ascii(bytes: &[u8]) -> Option<Self> {
        // Gemmi❗✔️: struct Chain {
        // Gemmi❗✔️:   static const char* what() { return "Chain"; }
        // Gemmi❗✔️:   std::string name;
        //
        // Behavior review: Gemmi retains an unrestricted string. COSMolKit's
        // approved representational boundary is zero through four ASCII bytes;
        // the IO owner reports wider/non-ASCII source identifiers structurally.
        // Complexity review: validation and the bounded copy are O(n), n <= 4,
        // with no heap allocation.
        if bytes.len() > 4 || !bytes.is_ascii() {
            return None;
        }
        let mut stored = [0; 4];
        stored[..bytes.len()].copy_from_slice(bytes);
        Some(Self {
            bytes: stored,
            len: bytes.len() as u8,
        })
    }

    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        self.bytes.split_at(self.len as usize).0
    }

    #[must_use]
    pub fn as_str(&self) -> &str {
        // Construction accepts ASCII only, so this conversion is infallible.
        std::str::from_utf8(self.as_bytes()).expect("PdbChainId invariant")
    }
}

/// PDB author residue sequence number and optional insertion code.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct PdbSeqId {
    seq_num: i32,
    ins_code: Option<u8>,
}

impl PdbSeqId {
    #[must_use]
    pub const fn new(seq_num: i32, ins_code: Option<u8>) -> Self {
        // Gemmi✔️✔️: struct SeqId {
        // Gemmi✔️✔️:   using OptionalNum = OptionalInt<INT_MIN>;
        // Gemmi✔️✔️:
        // Gemmi✔️✔️:   OptionalNum num;   // sequence number
        // Gemmi✔️✔️:   char icode = ' ';  // insertion code
        Self { seq_num, ins_code }
    }

    #[must_use]
    pub const fn seq_num(self) -> i32 {
        self.seq_num
    }

    #[must_use]
    pub const fn ins_code(self) -> Option<u8> {
        self.ins_code
    }
}

/// Exact atom-name bytes: mmCIF logical text or all four raw PDB columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct AtomName {
    bytes: [u8; 4],
    len: u8,
}

impl AtomName {
    #[must_use]
    pub fn from_ascii(bytes: &[u8]) -> Option<Self> {
        // Gemmi❗✔️: struct Atom {
        // Gemmi❗✔️:   static const char* what() { return "Atom"; }
        // Gemmi❗✔️:   std::string name;
        // Behavior review: the single canonical value preserves actual
        // source bytes/length. PDB supplies four raw columns; mmCIF supplies
        // the decoded logical spelling. The approved maximum-four/ASCII
        // boundary is checked, never implemented by padding or truncation.
        // Complexity review: fixed-capacity copy, no allocation; source
        // std::string construction is O(n), here bounded by four bytes.
        if bytes.len() > 4 || !bytes.is_ascii() {
            return None;
        }
        let mut stored = [0; 4];
        stored[..bytes.len()].copy_from_slice(bytes);
        Some(Self {
            bytes: stored,
            len: bytes.len() as u8,
        })
    }

    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes[..self.len as usize]
    }

    #[must_use]
    pub fn as_str(&self) -> &str {
        std::str::from_utf8(self.as_bytes()).expect("AtomName invariant")
    }
}

/// Exact ASCII residue name, without a PDB column-width restriction.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct ResidueName(CompactString);

impl ResidueName {
    #[must_use]
    pub fn from_ascii(bytes: &[u8]) -> Option<Self> {
        // Gemmi✔️✔️: struct ResidueId {
        // Gemmi✔️✔️:   SeqId seqid;
        // Gemmi✔️✔️:   std::string segment; // segid - up to 4 characters in the PDB file
        // Gemmi✔️✔️:   std::string name;
        //
        // Behavior review: retain the complete name, including empty names,
        // within this ASCII constructor's input domain. PDB column widths
        // belong to the PDB reader/writer, not to Gemmi's residue model.
        // Complexity review: O(n) validation and copy like std::string;
        // CompactString keeps ordinary residue names inline without allocation.
        if !bytes.is_ascii() {
            return None;
        }
        Some(Self(CompactString::from(std::str::from_utf8(bytes).ok()?)))
    }

    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        self.0.as_bytes()
    }

    #[must_use]
    pub fn as_str(&self) -> &str {
        self.0.as_str()
    }
}

/// Present alternate-location byte after IO has interpreted missing markers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct AltLocLabel(u8);

impl AltLocLabel {
    #[must_use]
    pub const fn new(value: u8) -> Self {
        // Gemmi✔️✔️: char altloc = '\0'; // 0 if not set
        Self(value)
    }

    #[must_use]
    pub const fn value(self) -> u8 {
        self.0
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct AtomSourceIds {
    serial: Option<PdbAtomSerial>,
}

impl AtomSourceIds {
    #[must_use]
    pub const fn new(serial: Option<PdbAtomSerial>) -> Self {
        Self { serial }
    }

    #[must_use]
    pub const fn serial(self) -> Option<PdbAtomSerial> {
        self.serial
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Default)]
pub struct ResidueSourceIds {
    seq_id: Option<PdbSeqId>,
    label_seq_id: Option<i32>,
    segment_id: Option<[u8; 4]>,
    subchain_id: Option<CompactString>,
    label_entity_id: Option<CompactString>,
}

impl ResidueSourceIds {
    #[must_use]
    pub fn new(
        seq_id: Option<PdbSeqId>,
        label_seq_id: Option<i32>,
        segment_id: Option<[u8; 4]>,
        subchain_id: Option<String>,
        label_entity_id: Option<String>,
    ) -> Option<Self> {
        // Gemmi✔️✔️: std::string subchain;   // mmCIF _atom_site.label_asym_id
        // Gemmi✔️✔️: std::string entity_id;  // mmCIF _atom_site.label_entity_id
        // Gemmi✔️✔️: OptionalNum label_seq;  // mmCIF _atom_site.label_seq_id
        //
        // Source entity spelling is retained as source text, not confused
        // with the hierarchy unit's future stable EntityId row identity.
        // Storage only: inline short UTF-8 labels so residue-block COW does
        // not allocate one buffer per identifier. Owned long buffers transfer
        // through CompactString; the String inputs and &str outputs stay unchanged.
        if segment_id.is_some_and(|segment| !segment.is_ascii()) {
            return None;
        }
        Some(Self {
            seq_id,
            label_seq_id,
            segment_id,
            subchain_id: subchain_id.map(CompactString::from),
            label_entity_id: label_entity_id.map(CompactString::from),
        })
    }

    #[must_use]
    pub const fn seq_id(&self) -> Option<PdbSeqId> {
        self.seq_id
    }

    #[must_use]
    pub const fn label_seq_id(&self) -> Option<i32> {
        self.label_seq_id
    }

    #[must_use]
    pub const fn segment_id(&self) -> Option<&[u8; 4]> {
        self.segment_id.as_ref()
    }

    #[must_use]
    pub fn subchain_id(&self) -> Option<&str> {
        self.subchain_id.as_deref()
    }

    #[must_use]
    pub fn label_entity_id(&self) -> Option<&str> {
        self.label_entity_id.as_deref()
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Default)]
pub struct ChainSourceIds {
    auth_chain_id: Option<PdbChainId>,
    label_asym_id: Option<CompactString>,
}

impl ChainSourceIds {
    #[must_use]
    pub fn new(auth_chain_id: Option<PdbChainId>, label_asym_id: Option<String>) -> Self {
        Self {
            auth_chain_id,
            label_asym_id: label_asym_id.map(CompactString::from),
        }
    }

    #[must_use]
    pub const fn auth_chain_id(&self) -> Option<PdbChainId> {
        self.auth_chain_id
    }

    /// Borrowed variant of [`auth_chain_id`](Self::auth_chain_id) for
    /// allocation-free chain-name resolution (BIO-CID C23, narrowed by
    /// BIO-C22-NAME). Crate-private: `ChainSourceIds` is re-exported
    /// through the root crate, so any `pub` method here would be
    /// publicly exposed there — this internal helper stays unreachable
    /// from outside the crate (proved below).
    ///
    /// ```compile_fail
    /// // E0624: `auth_chain_id_ref` is crate-private and cannot be
    /// // referenced from an external crate, even as a method item.
    /// let method: fn(
    ///     &cosmolkit_bio::ChainSourceIds,
    /// ) -> Option<&cosmolkit_bio::PdbChainId> =
    ///     cosmolkit_bio::ChainSourceIds::auth_chain_id_ref;
    /// let _ = method;
    /// ```
    ///
    /// ```no_run
    /// // Control: the existing PUBLIC by-value accessor compiles.
    /// let ids = cosmolkit_bio::ChainSourceIds::new(None, None);
    /// let _ = ids.auth_chain_id();
    /// ```
    #[must_use]
    pub(crate) fn auth_chain_id_ref(&self) -> Option<&PdbChainId> {
        self.auth_chain_id.as_ref()
    }

    #[must_use]
    pub fn label_asym_id(&self) -> Option<&str> {
        self.label_asym_id.as_deref()
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Default)]
pub struct EntitySourceIds {
    source_entity_id: CompactString,
}

impl EntitySourceIds {
    #[must_use]
    pub fn new(source_entity_id: String) -> Self {
        Self {
            source_entity_id: source_entity_id.into(),
        }
    }

    #[must_use]
    pub fn source_entity_id(&self) -> &str {
        &self.source_entity_id
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_source_ids_preserve_text_and_public_signatures() {
        // The storage representation must not leak into public signatures.
        let _: fn(
            Option<PdbSeqId>,
            Option<i32>,
            Option<[u8; 4]>,
            Option<String>,
            Option<String>,
        ) -> Option<ResidueSourceIds> = ResidueSourceIds::new;
        let _: fn(Option<PdbChainId>, Option<String>) -> ChainSourceIds = ChainSourceIds::new;
        let _: fn(String) -> EntitySourceIds = EntitySourceIds::new;
        for text in ["", "Axp", "标签\0A", &"long-label".repeat(32)] {
            let residue = ResidueSourceIds::new(
                None,
                Some(7),
                Some(*b"SEG1"),
                Some(text.into()),
                Some(text.into()),
            )
            .unwrap();
            let chain = ChainSourceIds::new(PdbChainId::from_ascii(b"A"), Some(text.into()));
            let entity = EntitySourceIds::new(text.into());
            assert_eq!(residue.subchain_id(), Some(text));
            assert_eq!(residue.label_entity_id(), Some(text));
            assert_eq!(residue.label_seq_id(), Some(7));
            assert_eq!(residue.segment_id(), Some(b"SEG1"));
            assert_eq!(chain.label_asym_id(), Some(text));
            assert_eq!(entity.source_entity_id(), text);
            assert_eq!(residue.clone(), residue);
            assert_eq!(chain.clone(), chain);
            assert_eq!(entity.clone(), entity);
            if text.len() <= 12 {
                assert!(!residue.subchain_id.as_ref().unwrap().is_heap_allocated());
                assert!(
                    !residue
                        .label_entity_id
                        .as_ref()
                        .unwrap()
                        .is_heap_allocated()
                );
                assert!(!chain.label_asym_id.as_ref().unwrap().is_heap_allocated());
                assert!(!entity.source_entity_id.is_heap_allocated());
            }
        }
        let absent = ResidueSourceIds::new(None, None, None, None, None).unwrap();
        let empty = ResidueSourceIds::new(None, None, None, Some(String::new()), None).unwrap();
        assert_eq!(absent.subchain_id(), None);
        assert_eq!(empty.subchain_id(), Some(""));
        assert_ne!(absent, empty);
        assert!(ResidueSourceIds::new(None, None, Some([0xff; 4]), None, None).is_none());
    }
}
