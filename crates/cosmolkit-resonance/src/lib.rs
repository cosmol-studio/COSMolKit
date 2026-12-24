//! Resonance enumeration on sanitized COSMolKit topologies.
//! The RDKit supplier reproduces ordered results. The fixed-H policies
//! select sets of indexed drawings independently of that traversal.

mod fixed_h;
mod rdkit;
#[cfg(test)]
mod tests;

mod graph;
mod limits;
mod plan;
mod traversal;

#[doc(hidden)]
pub use plan::__configuration_ResonanceParams;
pub use plan::{ResonanceMethod, ResonanceParams, ResonancePlan};

use cosmolkit_core as ck;
use cosmolkit_model::{AtomPropertyError, BondId, TopologyBlock};
use thiserror::Error;

#[derive(Debug, Error)]
pub enum Error {
    #[error("{0}")]
    InvalidOptions(&'static str),
    #[error("resonance search timed out")]
    Timeout,
    #[error("resonance search exceeded its storage budget for {0}")]
    ResourceLimit(&'static str),
    #[error(transparent)]
    Valence(#[from] ck::ValenceError),
    #[error(transparent)]
    Kekulize(#[from] ck::KekulizeError),
    #[error(transparent)]
    Sanitize(#[from] ck::SanitizeError),
    #[error(transparent)]
    Properties(#[from] AtomPropertyError),
    #[error("unsupported conjugated bond order at {0:?}")]
    BondOrder(BondId),
    #[error("assignment exceeds the representable range: {0}")]
    Range(&'static str),
    #[error("no feasible fixed-H assignment")]
    Infeasible,
    #[error("sanitization changed the fixed-H assignment: {0}")]
    Drift(&'static str),
    #[error("structure {0} is out of range")]
    Index(usize),
    #[error("RDKit depth trimming left a conjugated group without a structure")]
    EmptyDepth,
}

struct Prepared {
    graph: TopologyBlock,
    atoms: Vec<AtomFacts>,
}

struct AtomFacts {
    outer: i32,
    valence: i32,
    hydrogens: u8,
}

impl Prepared {
    fn kekulize(
        input: &TopologyBlock,
        params: ck::KekulizeParams,
    ) -> Result<(Self, Option<ck::RingInfo>), Error> {
        let initial = ck::assign_valence(input, &Default::default())?;
        let assigned = ck::kekulize_with_query_state_and_ring_info(
            input,
            &params,
            None,
            None,
            Some(&initial),
        )?;
        let graph = assigned.topology;
        let valence = match assigned.final_valence {
            Some(v) => v,
            None => ck::assign_valence(&graph, &Default::default())?,
        };
        let mut atoms = Vec::with_capacity(graph.atoms.len());
        for atom in &graph.atoms {
            let implicit = ck::implicit_hydrogen_count_from_cache(atom, Some(&valence))?;
            let total = implicit + u32::from(atom.explicit_hydrogens());
            atoms.push(AtomFacts {
                outer: ck::periodic_table_outer_electrons(atom.atomic_number())?,
                valence: ck::cached_total_valence_from_assignment(atom, Some(&valence))?,
                hydrogens: total
                    .try_into()
                    .map_err(|_| Error::Range("hydrogen count"))?,
            });
        }
        Ok((Self { graph, atoms }, assigned.ring_update))
    }

    // Both materializers clear computed atom properties before using them.
    // Avoid cloning those values into every drawing. Clearing is idempotent;
    // a malformed list stays intact for the ordinary per-slot error check.
    fn trim_for_copies(&mut self, count: usize) {
        if count > 1 {
            for atom in &mut self.graph.atoms {
                if atom.clear_computed_props().is_err() {
                    break;
                }
            }
        }
    }
}
