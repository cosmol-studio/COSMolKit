#[path = "../../tests/support/normalization.rs"]
mod support;

use super::*;
use cosmolkit_model::BondOrder;
use support::{indexed_rows, prepared_rows, raw};

#[test]
fn each_catalog_rule_rewrites_its_indexed_reference_substrate() {
    let fixture = include_str!("../../../../testdata/standardization/normalize_in_place.tsv");
    let rules = normalization_transforms().unwrap();
    let mut differences = Vec::new();
    for row in fixture.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let fields: Vec<_> = row.split('\t').collect();
        let index: usize = fields[0].parse().unwrap();
        let mut molecule = raw(fields[1]);
        let mut valence = Some(prepared_rows(&molecule.topology));
        let mut rings = Some(
            cosmolkit_core::symmetrized_sssr(&molecule.topology, &Default::default()).unwrap(),
        );
        let expected = (fields[2].to_owned(), fields[3].to_owned());

        let one = apply_first_transform(
            &rules[index - 1],
            ReactionInput {
                topology: &molecule.topology,
                coordinates: &molecule.coordinates,
                properties: &molecule.properties,
                valence: valence.as_ref(),
                rings: rings.as_ref(),
            },
        );
        match one.map(|edit| edit.change) {
            Ok(Some((topology, _mapping))) => {
                let found = indexed_rows(&topology);
                if found != expected {
                    differences.push(format!("rule {index} single: {found:?} != {expected:?}"));
                }
            }
            Ok(None) => differences.push(format!("rule {index}: no matching edit")),
            Err(e) => differences.push(format!("rule {index} single: {e}")),
        }

        match normalize_functional_groups(
            &mut molecule.topology,
            &molecule.coordinates,
            &mut molecule.properties,
            &mut rings,
            &mut valence,
        ) {
            Ok(()) => {
                let found = indexed_rows(&molecule.topology);
                if found != expected {
                    differences.push(format!(
                        "rule {index} whole molecule: {found:?} != {expected:?}"
                    ));
                }
            }
            Err(e) => differences.push(format!("rule {index} whole molecule: {e}")),
        }
    }
    assert!(differences.is_empty(), "{}", differences.join("\n"));
}

#[test]
fn caught_kekulization_keeps_the_edited_bonds_but_missing_cache_propagates_before_the_edit() {
    use cosmolkit_reaction::ReactionRunError;
    use cosmolkit_search::{QueryMatchContextError, SubstructMatchError};
    let mut m = raw("c1cccc1CS(=O)C");
    let mut valence = Some(prepared_rows(&m.topology));
    let mut rings = None;
    m.properties.set_computed_prop("sentinel", 7_i32).unwrap();
    normalize_functional_groups(
        &mut m.topology,
        &m.coordinates,
        &mut m.properties,
        &mut rings,
        &mut valence,
    )
    .unwrap();
    assert_eq!(
        (
            m.topology.atoms[6].formal_charge(),
            m.topology.atoms[7].formal_charge()
        ),
        (1, -1)
    );
    assert!(m.properties.prop("sentinel").is_none());
    let ring = rings.unwrap();
    assert_eq!(ring.num_rings(), 1);
    assert_eq!(ring.bond_rings()[0].len(), 5);
    for bond in &ring.bond_rings()[0] {
        let b = &m.topology.bonds[bond.index()];
        assert!(b.is_aromatic());
        assert_eq!(b.order(), BondOrder::Single);
    }

    let mut m = raw("c1ccccc1CS(=O)C");
    m.properties.set_computed_prop("sentinel", 7_i32).unwrap();
    let before = m.topology.clone();
    let (mut valence, mut rings) = (None, None);
    let error = normalize_functional_groups(
        &mut m.topology,
        &m.coordinates,
        &mut m.properties,
        &mut rings,
        &mut valence,
    )
    .unwrap_err();
    assert!(
        matches!(
            error,
            FunctionalGroupNormalizationError::Apply {
                source: ReactionApplyError::Matching(ReactionRunError::Matching {
                    source: SubstructMatchError::QueryContext(
                        QueryMatchContextError::ValencePrecondition { .. }
                    ),
                    ..
                }),
                ..
            }
        ),
        "{error:?}"
    );
    assert_eq!(m.topology, before);
    assert_eq!(rings.unwrap().num_rings(), 1);
    assert!(m.properties.prop("sentinel").is_some());
    assert!(valence.is_none());
}

#[test]
fn restart_limit_prefers_catalog_order_then_the_first_matching_site() {
    let mut m = raw(&format!("[Cl-]=O{}", ".CN(=O)=O".repeat(201)));
    let mut valence = Some(prepared_rows(&m.topology));
    let mut rings = None;
    normalize_functional_groups(
        &mut m.topology,
        &m.coordinates,
        &mut m.properties,
        &mut rings,
        &mut valence,
    )
    .unwrap();
    // The first component matches a later rule; all 200 restarts go to nitro groups.
    assert_eq!(m.topology.atoms[0].formal_charge(), -1);
    for (i, site) in m.topology.atoms[2..].chunks_exact(4).enumerate() {
        let charges = (
            site[1].formal_charge(),
            site[2].formal_charge(),
            site[3].formal_charge(),
        );
        assert_eq!(
            charges,
            if i < 200 { (1, -1, 0) } else { (0, 0, 0) },
            "nitro group {i}"
        );
    }
}

#[test]
fn empty_normalization_leaves_properties_and_unprepared_caches_alone() {
    let mut topology = TopologyBlock::default();
    let mut properties = MoleculeProperties::default();
    properties.set_computed_prop("sentinel", 7_i32).unwrap();
    let (mut valence, mut rings) = (None, None);
    normalize_functional_groups(
        &mut topology,
        &CoordinateBlock::default(),
        &mut properties,
        &mut rings,
        &mut valence,
    )
    .unwrap();
    assert!(properties.prop("sentinel").is_some());
    assert!(valence.is_none() && rings.is_none());
}

pub(super) fn fragment_for_selection(smiles: &str) -> NormalizationFragment {
    let record = raw(smiles);
    let mut fragments = fragment_input::extract_fragments(
        &record.topology,
        &record.coordinates,
        &record.properties,
        None,
    )
    .unwrap();
    assert_eq!(fragments.len(), 1, "{smiles}");
    NormalizationFragment::prepare(0, fragments.pop().unwrap()).unwrap()
}
