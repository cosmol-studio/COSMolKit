use cosmolkit_core::{
    RingInfo, ValenceAssignment, ValenceError, ValenceModel,
    assign_valence_with_options_for_topology, atom_valence_cache_needs_update,
    update_source_atom_cache,
};
use cosmolkit_model::{AtomId, CoordinateBlock, TopologyBlock};
use cosmolkit_search::{
    CompiledQuery, SearchTarget, SmartsParseParams, SubstructMatchParams,
    build_query_match_context, parse_smarts,
    try_get_substruct_atom_matches_with_compiled_query_and_context,
};

use crate::ChargePolicyError;

pub(super) struct Rule {
    name: &'static str,
    query: CompiledQuery,
}

impl Rule {
    pub(super) fn compile(name: &'static str, smarts: &str) -> Result<Self, ChargePolicyError> {
        let parsed = parse_smarts(smarts, &SmartsParseParams::default())
            .map_err(|source| ChargePolicyError::ParseRule { rule: name, source })?;
        let query = CompiledQuery::compile(parsed)
            .map_err(|source| ChargePolicyError::CompileRule { rule: name, source })?;
        Ok(Self { name, query })
    }
}

/// The policies edit the same detached atom rows and observe the source cache
/// at different stages. Only this view synchronizes the touched cache row.
pub(super) struct ChargeWorkingState<'a> {
    pub(super) topology: &'a mut TopologyBlock,
    pub(super) valence: &'a mut ValenceAssignment,
    pub(super) rings: Option<&'a RingInfo>,
    coordinates: &'a CoordinateBlock,
}

impl<'a> ChargeWorkingState<'a> {
    pub(super) fn prepare(
        topology: &'a mut TopologyBlock,
        coordinates: &'a CoordinateBlock,
        rings: Option<&'a RingInfo>,
        output_valence: &'a mut Option<ValenceAssignment>,
    ) -> Result<Self, ChargePolicyError> {
        // Both charge operation bodies have this same initial cache gate.
        // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: Reionizer::reionizeInPlace (cache gate)
        // RDKit❗✔️:   if (mol.needsUpdatePropertyCache()) {
        // RDKit❗✔️:     mol.updatePropertyCache(false);
        // RDKit❗✔️:   }
        // END RDKIT CPP FUNCTION
        // ROMol::needsUpdatePropertyCache tests atoms only.
        let atom_count = topology.atoms.len();
        let needs_update = output_valence.as_ref().map_or_else(
            || {
                topology.atoms.iter().any(|atom| {
                    let facts = atom.source_valence_facts();
                    atom_valence_cache_needs_update(
                        atom,
                        i32::from(facts.explicit_valence),
                        i32::from(facts.implicit_valence),
                    )
                })
            },
            |valence| {
                valence.explicit_valence.len() != atom_count
                    || valence.implicit_hydrogens.len() != atom_count
                    || topology.atoms.iter().any(|atom| {
                        let index = atom.id().index();
                        atom_valence_cache_needs_update(
                            atom,
                            valence.explicit_valence[index],
                            valence.implicit_hydrogens[index],
                        )
                    })
            },
        );

        if needs_update {
            *output_valence = Some(assign_valence_with_options_for_topology(
                topology,
                ValenceModel::RdkitLike,
                false,
            )?);
        }

        // The source owns these fields on the atoms. A live assignment, when
        // supplied, is the read projection and may contain the only copies. If
        // the atom rows supplied the values, do not overwrite those same rows.
        if let Some(valence) = output_valence.as_ref() {
            valence.store_on_atoms(&mut topology.atoms);
        }
        let valence = output_valence
            .get_or_insert_with(|| ValenceAssignment::from_stored_fields(&topology.atoms));
        Ok(Self {
            topology,
            valence,
            coordinates,
            rings,
        })
    }

    pub(super) fn mappings(
        &self,
        rule: &Rule,
        params: &SubstructMatchParams,
    ) -> Result<Vec<Vec<usize>>, ChargePolicyError> {
        let target = SearchTarget::new(
            self.topology,
            self.coordinates,
            &self.topology.stereo_groups,
            self.rings,
            Some(self.valence),
        );
        let context = build_query_match_context(&target);
        try_get_substruct_atom_matches_with_compiled_query_and_context(
            &target,
            &rule.query,
            params,
            &context,
        )
        .map_err(|source| ChargePolicyError::MatchRule {
            rule: rule.name,
            source,
        })
    }

    pub(super) fn refresh_after_edit(
        &mut self,
        atom: AtomId,
        strict: bool,
    ) -> Result<(), ChargePolicyError> {
        let result = update_source_atom_cache(self.topology, atom, strict);
        let facts = self.topology.atoms[atom.index()].source_valence_facts();
        // The kernel can update explicit valence before failing on implicit
        // valence; the reached rows are observable even on that error path.
        self.valence.explicit_valence[atom.index()] = i32::from(facts.explicit_valence);
        self.valence.implicit_hydrogens[atom.index()] = i32::from(facts.implicit_valence);
        result.map_err(ChargePolicyError::after_edit)
    }

    pub(super) fn total_formal_charge(&self) -> i64 {
        // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolOps.cpp :: getFormalCharge
        // RDKit❗✔️: int getFormalCharge(const ROMol &mol) {
        // RDKit❗✔️:   auto res = std::accumulate(mol.atoms().begin(), mol.atoms().end(), 0,
        // RDKit❗✔️:                              [](int accum, const auto atom) {
        // RDKit❗✔️:                                return accum + atom->getFormalCharge();
        // RDKit❗✔️:                              });
        // RDKit❗✔️:   return res;
        // RDKit❗✔️: };
        // END RDKIT CPP FUNCTION
        // Both Uncharger and getFormalCharge sum in atom order. The wider
        // accumulator avoids overflow outside the source C++ int result range.
        self.topology
            .atoms
            .iter()
            .map(|atom| i64::from(atom.formal_charge()))
            .sum()
    }
}

impl ChargePolicyError {
    pub(super) fn after_edit(source: ValenceError) -> Self {
        match source {
            ValenceError::InvalidValence { .. }
            | ValenceError::ExplicitValenceCacheNotInitialized { .. }
            | ValenceError::ImplicitValenceCacheNotInitialized { .. } => {
                Self::PartialValence(source)
            }
            _ => Self::Valence(source),
        }
    }
}
