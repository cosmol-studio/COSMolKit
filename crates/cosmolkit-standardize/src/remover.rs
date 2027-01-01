//! Ordered whole-component removal from RDKit's MolStandardize/Fragment.cpp.

use std::sync::{Arc, OnceLock};

use cosmolkit_core::{
    FragmentCoordinateView, FragmentSourceMetadataView, MoleculeFragment, RingInfo,
    ValenceAssignment, get_molecule_fragments_with_source_outputs, symmetrized_sssr,
};
use cosmolkit_model::{AtomId, CoordinateBlock, MoleculeProperties, TopologyBlock};
use cosmolkit_search::{
    CompiledQuery, QueryMatchContextError, SearchTarget, SmartsParseParams, SubstructMatchError,
    SubstructMatchParams, build_query_match_context, parse_smarts,
    try_get_substruct_match_count_with_compiled_query_and_context,
};

use crate::{FragmentPolicyError, FragmentRetention, catalog::BUILTIN};

#[derive(Debug, PartialEq)]
struct Rule {
    name: String,
    query: CompiledQuery,
}

/// An immutable ordered catalog and its behavior when every component matches.
#[derive(Debug, Clone, PartialEq)]
pub struct FragmentRemover {
    rules: Arc<[Rule]>,
    leave_last: bool,
    skip_if_all_match: bool,
    prepare_ring_info: bool,
}

impl FragmentRemover {
    /// Keep the remaining components when a rule would remove all of them.
    pub const DEFAULT_LEAVE_LAST: bool = true;
    /// Whether to keep the original molecule when all components match.
    pub const DEFAULT_SKIP_IF_ALL_MATCH: bool = false;
    /// Whether to prepare ring information before matching components.
    pub const DEFAULT_PREPARE_RING_INFO: bool = false;

    /// Use the bundled catalog and keep the remaining components if a rule would remove them all.
    pub fn try_default() -> Result<Self, FragmentPolicyError> {
        // RDKit✔️✔️:   this->LEAVE_LAST = true;
        // RDKit✔️✔️:   this->SKIP_IF_ALL_MATCH = false;
        Self::new(Self::DEFAULT_LEAVE_LAST, Self::DEFAULT_SKIP_IF_ALL_MATCH)
    }

    /// Use RDKit's bundled MolStandardize catalog (not its SaltRemover catalog).
    pub fn new(leave_last: bool, skip_if_all_match: bool) -> Result<Self, FragmentPolicyError> {
        // RDKit✔️✔️:   if (fgroupFile.empty()) {
        // RDKit✔️🔝:     d_funcGroups = readFuncGroups(defaults::defaultFragments);
        // Later policies share the immutable compiled catalog instead of parsing its SMARTS again.
        static CATALOG: OnceLock<Result<Arc<[Rule]>, FragmentPolicyError>> = OnceLock::new();
        let rules = CATALOG
            .get_or_init(|| Self::compile(BUILTIN.iter().copied()))
            .clone()?;
        Ok(Self {
            rules,
            leave_last,
            skip_if_all_match,
            prepare_ring_info: Self::DEFAULT_PREPARE_RING_INFO,
        })
    }

    /// Replace the bundled catalog with ordered (name, SMARTS) pairs; an empty list matches nothing.
    /// Set `prepare_ring_info` to compute symmetrized SSSR on components used for matching.
    /// This leaves the input and surviving components unsanitized if they were unsanitized on entry.
    pub fn from_rules(
        rules: &[(String, String)],
        leave_last: bool,
        skip_if_all_match: bool,
        prepare_ring_info: bool,
    ) -> Result<Self, FragmentPolicyError> {
        // RDKit✔️✔️:   d_funcGroups = readFuncGroups(data);
        let rules = Self::compile(
            rules
                .iter()
                .map(|(name, pattern)| (name.as_str(), pattern.as_str())),
        )?;
        Ok(Self {
            rules,
            leave_last,
            skip_if_all_match,
            prepare_ring_info,
        })
    }

    fn compile<'a>(
        rows: impl Iterator<Item = (&'a str, &'a str)>,
    ) -> Result<Arc<[Rule]>, FragmentPolicyError> {
        // FragmentCatalogUtils.cpp
        // RDKit✔️✔️: std::vector<std::shared_ptr<ROMol>> readFuncGroups(
        // RDKit✔️✔️:     const std::vector<std::pair<std::string, std::string>> &data) {
        // RDKit✔️✔️:   std::vector<std::shared_ptr<ROMol>> funcGroups;
        // RDKit✔️✔️:   for (const auto &pr : data) {
        // RDKit✔️✔️:     auto mol = getMol(pr.first, pr.second);
        // RDKit✔️✔️:     if (mol) {
        // RDKit✔️✔️:       funcGroups.push_back(std::shared_ptr<ROMol>(mol));
        // RDKit✔️✔️:     }
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   return funcGroups;
        // RDKit✔️✔️: }
        // RDKit✔️✔️: ROMol *getMol(const std::string &name, const std::string &smarts) {
        // RDKit✔️✔️:   auto mol = SmartsToMol(smarts);
        // RDKit✔️✔️:   if (!mol) {
        // RDKit✔️✔️:     throw ValueErrorException("Failed parsing fragment SMARTS: " + smarts);
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   mol->setProp(common_properties::_Name, name);
        // RDKit❌❌:   mol->setProp(common_properties::_fragSMARTS, smarts);
        // RDKit✔️✔️:   return mol;
        // RDKit✔️✔️: }
        // A rule retains its name for diagnostics and its compiled query for matching.
        // The upstream molecule's private SMARTS text is not exposed by the catalog.
        let params = SmartsParseParams::default();
        rows.enumerate()
            .map(|(index, (name, pattern))| {
                let graph = parse_smarts(pattern, &params).map_err(|source| {
                    FragmentPolicyError::ParseRule {
                        index,
                        name: name.to_owned(),
                        source,
                    }
                })?;
                let query = CompiledQuery::compile(graph).map_err(|source| {
                    FragmentPolicyError::CompileRule {
                        index,
                        name: name.to_owned(),
                        source,
                    }
                })?;
                Ok(Rule {
                    name: name.to_owned(),
                    query,
                })
            })
            .collect()
    }

    pub fn leave_last(&self) -> bool {
        self.leave_last
    }

    pub fn skip_if_all_match(&self) -> bool {
        self.skip_if_all_match
    }

    pub fn prepare_ring_info(&self) -> bool {
        self.prepare_ring_info
    }

    /// Apply catalog priority to whole components, retaining original atom indices.
    pub fn select(
        &self,
        topology: &TopologyBlock,
        coordinates: &CoordinateBlock,
        properties: &MoleculeProperties,
        rings: Option<&RingInfo>,
        valence: Option<&ValenceAssignment>,
    ) -> Result<FragmentRetention, FragmentPolicyError> {
        // RDKit❗❌:   const std::vector<std::shared_ptr<ROMol>> &fgrps = fparams->getFuncGroups();
        // RDKit❗❌:   bool sanitizeFrags = false;
        // RDKit❗❌:   // provides the list of atom numbers in each fragment
        // RDKit❗❌:   std::vector<std::vector<int>> atomFragMapping;
        // RDKit❗❌:   // track original fragment index with the fragment itself
        // RDKit❗❌:   std::vector<std::pair<boost::shared_ptr<ROMol>, unsigned int>> frags;
        // RDKit❗❌:   for (const auto &frag :
        // RDKit❗❌:        MolOps::getMolFrags(mol, sanitizeFrags, nullptr, &atomFragMapping)) {
        // RDKit❗❌:     frags.emplace_back(frag, frags.size());
        // RDKit❗❌:   }
        let frags = get_molecule_fragments_with_source_outputs(
            topology,
            &FragmentCoordinateView::from_coordinate_block(coordinates),
            properties,
            false,
            true,
            None,
            None,
            FragmentSourceMetadataView {
                rings,
                atom_bookmarks: None,
                bond_bookmarks: None,
            },
        )?;
        let mut frags: Vec<_> = frags
            .into_iter()
            .map(|fragment| MatchComponent {
                valence: valence.map(|v| component_valence(v, fragment.component_atoms())),
                fragment,
                prepared_rings: None,
            })
            .collect();
        let mut survivors: Vec<usize> = (0..frags.len()).collect();
        let mut next = Vec::with_capacity(survivors.len());
        // FragmentRemover uses SubstructMatch(...).size(), so later orientations
        // can raise a precondition error even after a complete first match.
        let params = SubstructMatchParams::default();
        // RDKit❗✔️:   for (auto &fgci : fgrps) {
        // RDKit❗✔️:     size_t oCount = frags.size();
        // RDKit❗✔️:     if (!oCount) {
        // RDKit❗✔️:       break;
        // RDKit❗✔️:     }
        // RDKit❗✔️:     auto tfrags = frags;
        // RDKit❗✔️:     // remove any fragments that this
        // RDKit❗✔️:     frags.erase(std::remove_if(
        // RDKit❗✔️:                     frags.begin(), frags.end(),
        // RDKit❗✔️:                     [&fgci](const std::pair<boost::shared_ptr<ROMol>,
        // RDKit❗✔️:                                             unsigned int> &frag) -> bool {
        // RDKit❗✔️:                       return fgci->getNumAtoms() == frag.first->getNumAtoms() &&
        // RDKit❗✔️:                              fgci->getNumBonds() == frag.first->getNumBonds() &&
        // RDKit❗✔️:                              SubstructMatch(*frag.first, *fgci).size() > 0;
        // RDKit❗✔️:                     }),
        // RDKit❗✔️:                 frags.end());
        for (index, rule) in self.rules.iter().enumerate() {
            if survivors.is_empty() {
                break;
            }
            next.clear();
            for &fi in &survivors {
                let matched = frags[fi]
                    .matches(&rule.query, self.prepare_ring_info, &params)
                    .map_err(|source| FragmentPolicyError::MatchRule {
                        index,
                        name: rule.name.clone(),
                        source,
                    })?;
                if !matched {
                    next.push(fi);
                }
            }
            // RDKit✔️✔️:     if (this->LEAVE_LAST && !this->SKIP_IF_ALL_MATCH && frags.empty()) {
            // RDKit✔️✔️:       // All the remaining fragments match this pattern - leave them all
            // RDKit✔️✔️:       frags = tfrags;
            // RDKit✔️✔️:       break;
            // RDKit✔️✔️:     }
            if next.is_empty() && self.leave_last && !self.skip_if_all_match {
                break;
            }
            std::mem::swap(&mut survivors, &mut next);
        }
        // RDKit✔️✔️:   if (frags.empty()) {
        // RDKit✔️✔️:     if (this->SKIP_IF_ALL_MATCH) {
        // RDKit✔️✔️:       BOOST_LOG(rdInfoLog)
        // RDKit✔️✔️:           << "All fragments matched; original molecule returned." << std::endl;
        // RDKit✔️✔️:     } else {
        // RDKit✔️✔️:       mol.beginBatchEdit();
        // RDKit✔️✔️:       for (auto i = 0u; i < mol.getNumAtoms(); ++i) {
        // RDKit✔️✔️:         mol.removeAtom(i);
        // RDKit✔️✔️:       }
        // RDKit✔️✔️:       mol.commitBatchEdit();
        // RDKit✔️✔️:     }
        // RDKit✔️✔️:     return;
        // RDKit✔️✔️:   }
        if survivors.len() == frags.len() || (survivors.is_empty() && self.skip_if_all_match) {
            return Ok(FragmentRetention::All);
        }
        if survivors.is_empty() {
            return Ok(FragmentRetention::Subset(Vec::new()));
        }

        // RDKit✔️✔️:   boost::dynamic_bitset<> atomsToRemove(mol.getNumAtoms());
        // RDKit✔️✔️:   atomsToRemove.set();
        // RDKit✔️✔️:   // loop over remaining fragments and track atoms we aren't keeping
        // RDKit✔️✔️:   for (const auto &frag : frags) {
        // RDKit✔️✔️:     unsigned int fragIdx = frag.second;
        // RDKit✔️✔️:     for (auto atomIdx : atomFragMapping[fragIdx]) {
        // RDKit✔️✔️:       atomsToRemove.set(atomIdx, false);
        // RDKit✔️✔️:     }
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   // remove the atoms that need to go
        // RDKit✔️✔️:   mol.beginBatchEdit();
        // RDKit✔️✔️:   for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        // RDKit✔️✔️:     if (atomsToRemove[i]) {
        // RDKit✔️✔️:       mol.removeAtom(i);
        // RDKit✔️✔️:     }
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   mol.commitBatchEdit();
        let mut kept = vec![false; topology.atoms.len()];
        for fi in survivors {
            for atom in frags[fi].fragment.component_atoms() {
                kept[atom.index()] = true;
            }
        }
        Ok(FragmentRetention::Subset(
            kept.into_iter()
                .enumerate()
                .filter_map(|(i, keep)| keep.then_some(AtomId::new(i)))
                .collect(),
        ))
    }
}

// Project the source atom cache onto fragment-local indices; no valence
// calculation or sanitizer is implied by copying an unsanitized component.
fn component_valence(source: &ValenceAssignment, atoms: &[AtomId]) -> ValenceAssignment {
    let (explicit_valence, implicit_hydrogens) = atoms
        .iter()
        .map(|&id| {
            let row = source.source_atom_facts(id);
            (
                i32::from(row.explicit_valence),
                i32::from(row.implicit_valence),
            )
        })
        .unzip();
    ValenceAssignment {
        explicit_valence,
        implicit_hydrogens,
    }
}

struct MatchComponent {
    fragment: MoleculeFragment,
    valence: Option<ValenceAssignment>,
    prepared_rings: Option<RingInfo>,
}

impl MatchComponent {
    fn matches(
        &mut self,
        query: &CompiledQuery,
        prepare_ring_info: bool,
        params: &SubstructMatchParams,
    ) -> Result<bool, SubstructMatchError> {
        let topology = self.fragment.topology();
        if query.num_atoms() != topology.atoms.len() || query.num_bonds() != topology.bonds.len() {
            return Ok(false);
        }

        let source_rings = self.fragment.source_metadata().rings.as_ref();
        if prepare_ring_info
            && self.prepared_rings.is_none()
            && !source_rings.is_some_and(RingInfo::is_symm_sssr)
        {
            self.prepared_rings = Some(
                symmetrized_sssr(topology, &Default::default())
                    .map_err(QueryMatchContextError::Rings)?,
            );
        }

        let target = SearchTarget::new(
            topology,
            self.fragment.coordinates(),
            &topology.stereo_groups,
            self.prepared_rings.as_ref().or(source_rings),
            self.valence.as_ref(),
        );
        let context = build_query_match_context(&target);
        let hits = try_get_substruct_match_count_with_compiled_query_and_context(
            &target, query, params, &context,
        )?;
        Ok(hits != 0)
    }
}
