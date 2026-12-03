//  Copyright (c) 2015, Novartis Institutes for BioMedical Research Inc.
//  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//     * Neither the name of Novartis Institutes for BioMedical Research Inc.
//       nor the names of its contributors may be used to endorse or promote
//       products derived from this software without specific prior written
//       permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//

//! Source-ordered PAINS screening using the canonical detached matcher.

use std::sync::OnceLock;

use crate::{
    CompiledQuery, QueryCompileError, QueryMatchContext, SearchTarget, SmartsParseError,
    SmartsParseParams, SubstructMatchError, SubstructMatchParams, build_query_match_context,
    parse_smarts, try_get_substruct_atom_matches_with_compiled_query_and_context,
};

#[path = "pains_data.rs"]
mod data;

/// PAINS catalog family, in the order defined by RDKit's catalog flags.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PainsFamily {
    /// The 16 family-A rules.
    A,
    /// The 55 family-B rules.
    B,
    /// The 409 family-C rules.
    C,
}

/// Ordered PAINS catalog selection. Repeated families remain repeated.
#[derive(Debug, Clone, PartialEq, Eq, cosmolkit_macros::Configuration)]
pub struct PainsParams {
    /// Catalogs to search; an empty selection searches no rules.
    #[configuration(none_default)]
    pub families: Vec<PainsFamily>,
}

impl Default for PainsParams {
    fn default() -> Self {
        Self {
            families: vec![PainsFamily::A, PainsFamily::B, PainsFamily::C],
        }
    }
}

/// One matching rule and its first query-to-target atom mapping.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PainsMatch {
    family: PainsFamily,
    name: &'static str,
    atom_mapping: Vec<cosmolkit_model::AtomId>,
}

impl PainsMatch {
    /// Catalog containing the matched rule.
    #[must_use]
    pub const fn family(&self) -> PainsFamily {
        self.family
    }
    /// Exact upstream rule description.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        self.name
    }
    /// Target atom index at each merged-query atom index.
    #[must_use]
    pub fn atom_mapping(&self) -> &[cosmolkit_model::AtomId] {
        &self.atom_mapping
    }
}

/// A failed catalog rule, preserving its concrete parser/compiler/matcher cause.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum PainsError {
    /// A catalog SMARTS could not be parsed.
    #[error("PAINS {family:?} rule {name}: {source}")]
    Parse {
        family: PainsFamily,
        name: &'static str,
        source: SmartsParseError,
    },
    /// A parsed catalog query could not be compiled.
    #[error("PAINS {family:?} rule {name}: {source}")]
    Compile {
        family: PainsFamily,
        name: &'static str,
        source: QueryCompileError,
    },
    /// Matching the rule against the supplied target failed.
    #[error("PAINS {family:?} rule {name}: {source}")]
    Match {
        family: PainsFamily,
        name: &'static str,
        source: SubstructMatchError,
    },
}

struct Rule {
    name: &'static str,
    query: CompiledQuery,
}

fn compile_family(family: PainsFamily) -> Result<Vec<Rule>, PainsError> {
    // FilterCatalogEntry.cpp::MakeFilterCatalogEntry.
    // RDKit✔️✔️:   const int debugParse = 0;
    // RDKit✔️✔️:   const bool mergeHs = true;
    // RDKit✔️✔️:   ROMOL_SPTR pattern(SmartsToMol(data.smarts, debugParse, mergeHs));
    // RDKit✔️✔️:   const unsigned int minCount = data.max ? data.max + 1 : 1;
    // Every copied row has max=0: minCount=1 and the matcher default max=UINT_MAX.
    // Immutable parsed queries and compiled adjacency/order are retained once,
    // as the source catalog retains its patterns; no per-target compilation.
    let rows: &[(&str, &str)] = match family {
        PainsFamily::A => &data::A,
        PainsFamily::B => &data::B,
        PainsFamily::C => &data::C,
    };
    let params = SmartsParseParams {
        merge_hs: true,
        ..Default::default()
    };
    rows.iter()
        .map(|&(name, smarts)| {
            let query = parse_smarts(smarts, &params).map_err(|source| PainsError::Parse {
                family,
                name,
                source,
            })?;
            let query = CompiledQuery::compile(query).map_err(|source| PainsError::Compile {
                family,
                name,
                source,
            })?;
            Ok(Rule { name, query })
        })
        .collect()
}

fn catalog(family: PainsFamily) -> Result<&'static [Rule], PainsError> {
    static A: OnceLock<Result<Vec<Rule>, PainsError>> = OnceLock::new();
    static B: OnceLock<Result<Vec<Rule>, PainsError>> = OnceLock::new();
    static C: OnceLock<Result<Vec<Rule>, PainsError>> = OnceLock::new();
    let cached = match family {
        PainsFamily::A => &A,
        PainsFamily::B => &B,
        PainsFamily::C => &C,
    };
    cached
        .get_or_init(|| compile_family(family))
        .as_deref()
        .map_err(Clone::clone)
}

fn rule_match(
    target: &SearchTarget<'_>,
    context: &QueryMatchContext<'_>,
    family: PainsFamily,
    rule: &Rule,
    params: &SubstructMatchParams,
) -> Result<Option<PainsMatch>, PainsError> {
    // FilterMatchers.cpp::SmartsMatcher::getMatches; this branch covers all PAINS.
    // RDKit✔️✔️:   if (d_min_count == 1 && d_max_count == UINT_MAX) {
    // RDKit✔️✔️:     RDKit::MatchVectType match;
    // RDKit✔️✔️:     onPatExists = RDKit::SubstructMatch(mol, *d_pattern.get(), match);
    // RDKit✔️✔️:     if (onPatExists) {
    // RDKit✔️✔️:       matchVect.emplace_back(copy(), match);
    // RDKit✔️✔️:     }
    // Canonical fallible VF2 and recursive-query preparation, stopping after
    // the first mapping. Atom-only projection avoids unused bond mappings.
    let rows = try_get_substruct_atom_matches_with_compiled_query_and_context(
        target,
        &rule.query,
        params,
        context,
    )
    .map_err(|source| PainsError::Match {
        family,
        name: rule.name,
        source,
    })?;
    Ok(rows.into_iter().next().map(|atom_mapping| PainsMatch {
        family,
        name: rule.name,
        atom_mapping: atom_mapping
            .into_iter()
            .map(cosmolkit_model::AtomId::new)
            .collect(),
    }))
}

fn visit_matches(
    target: &SearchTarget<'_>,
    params: &PainsParams,
    mut visit: impl FnMut(PainsMatch) -> bool,
) -> Result<(), PainsError> {
    // FilterCatalog.cpp::FilterCatalogParams::fillCatalog.
    // RDKit✔️✔️:   for (auto catalogToAdd : getCatalogs()) {
    // RDKit✔️✔️:     const unsigned int entries = GetNumEntries(catalogToAdd);
    // RDKit✔️✔️:     for (unsigned int i = 0; i < entries; ++i) {
    // RDKit✔️✔️:       const FilterData_t &data = GetFilterData(catalogToAdd)[i];
    // Catalog construction precedes matching, including compilation of later
    // selected families. Repetition/order are preserved without cloning queries.
    for &family in &params.families {
        catalog(family)?;
    }
    if params.families.is_empty() {
        return Ok(());
    }
    let context = build_query_match_context(target);
    let match_params = SubstructMatchParams {
        max_matches: 1,
        ..Default::default()
    };
    for &family in &params.families {
        for rule in catalog(family)? {
            if let Some(found) = rule_match(target, &context, family, rule, &match_params)? {
                if !visit(found) {
                    return Ok(());
                }
            }
        }
    }
    Ok(())
}

/// Return every matching rule, preserving selected catalog and entry order.
pub fn pains_matches(
    target: &SearchTarget<'_>,
    params: &PainsParams,
) -> Result<Vec<PainsMatch>, PainsError> {
    // FilterCatalog.cpp::getFilterMatches.
    // RDKit✔️✔️:   for (const auto &d_entry : d_entries) {
    // RDKit✔️✔️:     d_entry->getFilterMatches(mol, result);
    // RDKit✔️✔️:   }
    let mut result = Vec::new();
    visit_matches(target, params, |found| {
        result.push(found);
        true
    })?;
    Ok(result)
}

/// Return the first matching rule in selected catalog and entry order.
pub fn first_pains_match(
    target: &SearchTarget<'_>,
    params: &PainsParams,
) -> Result<Option<PainsMatch>, PainsError> {
    // FilterCatalog.cpp::getFirstMatch.
    // RDKit✔️✔️:   for (const auto &d_entry : d_entries) {
    // RDKit✔️✔️:     if (d_entry->hasFilterMatch(mol)) {
    // RDKit✔️✔️:       return d_entry;
    // RDKit✔️✔️:     }
    let mut result = None;
    visit_matches(target, params, |found| {
        result = Some(found);
        false
    })?;
    Ok(result)
}

/// Whether any selected rule matches. Failures are never converted to no hit.
pub fn has_pains(target: &SearchTarget<'_>, params: &PainsParams) -> Result<bool, PainsError> {
    // FilterCatalog.cpp::hasMatch.
    // RDKit✔️✔️:   return getFirstMatch(mol) != nullptr;
    Ok(first_pains_match(target, params)?.is_some())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complete_source_catalog_compiles_and_is_retained() {
        for (family, count) in [
            (PainsFamily::A, 16),
            (PainsFamily::B, 55),
            (PainsFamily::C, 409),
        ] {
            let rules = catalog(family).unwrap();
            assert_eq!(rules.len(), count);
            assert!(std::ptr::eq(
                rules.as_ptr(),
                catalog(family).unwrap().as_ptr()
            ));
        }
    }

    #[cfg(feature = "smiles-integration")]
    #[test]
    fn source_witness_first_mapping_and_repeated_family_order() {
        // RDKit Code/GraphMol/test_data/pains.smi and filtercatalogtest.cpp.
        let record = cosmolkit_smiles::parse_smiles_complete_source(
            "O=C1C2OC2C(=O)c3cc4CCCCc4cc13",
            &Default::default(),
        )
        .unwrap();
        let rings = cosmolkit_core::fast_find_rings(&record.topology).unwrap();
        let valence = cosmolkit_core::assign_valence_with_options_for_topology(
            &record.topology,
            cosmolkit_core::ValenceModel::RdkitLike,
            false,
        )
        .unwrap();
        let target = SearchTarget::new(
            &record.topology,
            &record.coordinates,
            &record.topology.stereo_groups,
            Some(&rings),
            Some(&valence),
        );
        let params = PainsParams {
            families: vec![PainsFamily::C],
        };
        let found = pains_matches(&target, &params).unwrap();
        let first = first_pains_match(&target, &params).unwrap().unwrap();
        assert_eq!(first, found[0]);
        assert_eq!(first.name(), "keto_keto_gamma(5)");
        assert_eq!(
            cosmolkit_model::AtomId::as_indices(first.atom_mapping()),
            [0, 1, 2, 4, 5, 6, 7, 8, 9, 14, 15, 16]
        );
        assert!(has_pains(&target, &params).unwrap());
        let repeated = pains_matches(
            &target,
            &PainsParams {
                families: vec![PainsFamily::C, PainsFamily::C],
            },
        )
        .unwrap();
        assert_eq!(repeated, [found.clone(), found].concat());
    }

    #[cfg(feature = "smiles-integration")]
    #[test]
    fn reached_uninitialized_source_getter_retains_rule_and_match_error() {
        // RDKit Atom::getValence(IMPLICIT) rejects an uninitialized property
        // cache; screening must not initialize it or treat that failure as no hit.
        let mut record = cosmolkit_smiles::parse_smiles_complete_source(
            "O=C1C2OC2C(=O)c3cc4CCCCc4cc13",
            &Default::default(),
        )
        .unwrap();
        for atom in &mut record.topology.atoms {
            atom.set_source_valence_facts(cosmolkit_model::SourceAtomValenceFacts::UNINITIALIZED);
        }
        let target = SearchTarget::new(&record.topology, &record.coordinates, &[], None, None);
        let error = pains_matches(&target, &PainsParams::default()).unwrap_err();
        let PainsError::Match {
            family,
            name,
            source,
        } = &error
        else {
            panic!("expected the actual matcher failure, got {error}");
        };
        assert!(data::A.iter().any(|(rule, _)| rule == name));
        assert_eq!(*family, PainsFamily::A);
        assert!(matches!(
            source,
            SubstructMatchError::QueryContext(
                crate::QueryMatchContextError::ValencePrecondition { .. }
            )
        ));
        assert!(std::error::Error::source(&error).is_some());
    }

    #[test]
    fn empty_selection_and_empty_target_have_no_hits() {
        let topology = cosmolkit_model::TopologyBlock::default();
        let coordinates = cosmolkit_model::CoordinateBlock::default();
        let target = SearchTarget::new(&topology, &coordinates, &[], None, None);
        assert_eq!(
            pains_matches(&target, &PainsParams { families: vec![] }).unwrap(),
            vec![]
        );
        assert_eq!(
            first_pains_match(&target, &PainsParams::default()).unwrap(),
            None
        );
        assert!(!has_pains(&target, &PainsParams::default()).unwrap());
    }
}
