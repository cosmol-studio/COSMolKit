use cosmolkit_core::{ValenceAssignment, ValenceModel, assign_valence_with_options_for_topology};
use cosmolkit_model::{BondOrder, TopologyBlock};
use cosmolkit_smiles::{SmilesParseParams, SmilesRecord, parse_smiles_complete_source};

pub(super) fn raw(smiles: &str) -> SmilesRecord {
    parse_smiles_complete_source(
        smiles,
        &SmilesParseParams {
            sanitize: false,
            remove_hs: false,
            ..Default::default()
        },
    )
    .unwrap()
}

pub(super) fn prepared_rows(topology: &TopologyBlock) -> ValenceAssignment {
    assign_valence_with_options_for_topology(topology, ValenceModel::RdkitLike, false).unwrap()
}

pub(super) fn indexed_rows(topology: &TopologyBlock) -> (String, String) {
    let atoms = topology
        .atoms
        .iter()
        .map(|a| {
            format!(
                "{}:{}:{}:{}",
                a.atomic_number(),
                a.formal_charge(),
                a.explicit_hydrogens(),
                u8::from(a.is_aromatic())
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let bonds = topology
        .bonds
        .iter()
        .map(|b| {
            let order = match b.order() {
                BondOrder::Single => "SINGLE",
                BondOrder::Double => "DOUBLE",
                BondOrder::Triple => "TRIPLE",
                BondOrder::Aromatic => "AROMATIC",
                other => panic!("unexpected bond order in the reference cases: {other:?}"),
            };
            format!(
                "{}:{}:{}:{}",
                b.begin().index(),
                b.end().index(),
                order,
                u8::from(b.is_aromatic())
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    (atoms, bonds)
}
