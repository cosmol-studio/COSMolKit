//! Recombine independently normalized fragments using RDKit `combineMols` ordering.

use std::borrow::Cow;

use cosmolkit_core::{ValenceAssignment, indexed_edits::IndexedGraphError};
use cosmolkit_model::{AtomId, BondId, MoleculePropertyError};

use super::fragment_input::NormalizationFragment;

/// A detached recombination step failed before a complete result was assembled.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FragmentRecombinationError {
    #[error("appending a normalized fragment: {0}")]
    Append(#[from] IndexedGraphError),
    #[error("fragment {fragment} has no atoms")]
    EmptyFragment { fragment: usize },
    #[error("fragment {fragment} has {origins} atom origins for {atoms} atoms")]
    AtomOriginCount {
        fragment: usize,
        origins: usize,
        atoms: usize,
    },
    #[error("fragment {fragment} has {origins} bond origins for {bonds} bonds")]
    BondOriginCount {
        fragment: usize,
        origins: usize,
        bonds: usize,
    },
    #[error("clearing computed molecule properties after recombination: {0}")]
    MoleculeProperties(#[source] MoleculePropertyError),
    #[error("clearing computed properties for atom {atom}: {source}")]
    AtomProperties {
        atom: AtomId,
        source: cosmolkit_model::AtomPropertyError,
    },
    #[error("clearing computed properties for bond {bond}: {source}")]
    BondProperties {
        bond: BondId,
        source: cosmolkit_model::BondValueError,
    },
}

/// Assemble the normalized fragments into one detached result.
///
/// RDKit starts with the last source fragment and appends earlier fragments in
/// source order. Empty input has no result; a single fragment is returned
/// without `combineMols` invalidation.
pub fn recombine_normalized_fragments(
    mut fragments: Vec<NormalizationFragment>,
) -> Result<Option<NormalizationFragment>, FragmentRecombinationError> {
    if fragments.is_empty() {
        // BEGIN RDKIT CPP FUNCTION Normalizer::normalize empty input
        // RDKit❌❌:   if (!mol.getNumAtoms()) {
        // RDKit❌❌:     return new ROMol(mol);
        // RDKit❌❌:   }
        // END RDKIT CPP FUNCTION Normalizer::normalize empty input
        // The facade owns the source copy path; this detached helper reports no fragments.
        return Ok(None);
    }
    for (index, fragment) in fragments.iter().enumerate() {
        validate_fragment(index, fragment)?;
    }

    // RDKit✔️✔️:   auto *outmol = new ROMol(*(nfrags.back()));
    // RDKit✔️✔️:   nfrags.pop_back();
    let mut result = fragments.pop().expect("the input was checked nonempty");
    if fragments.is_empty() {
        return Ok(Some(result));
    }

    // RDKit✔️✔️:   for (const auto &nfrag : nfrags) {
    // RDKit✔️✔️:     ROMol *tmol = combineMols(*outmol, *nfrag);
    // RDKit✔️✔️:     delete outmol;
    // RDKit✔️✔️:     outmol = tmol;
    // The selected fragment products have already composed their original-row
    // origins separately from the immediate `react_atom_idx` properties.
    for fragment in fragments {
        result = append_fragment(result, fragment)?;
    }
    Ok(Some(result))
}

fn validate_fragment(
    fragment_index: usize,
    fragment: &NormalizationFragment,
) -> Result<(), FragmentRecombinationError> {
    if fragment.topology.atoms.is_empty() {
        return Err(FragmentRecombinationError::EmptyFragment {
            fragment: fragment_index,
        });
    }
    if fragment.atom_origins.len() != fragment.topology.atoms.len() {
        return Err(FragmentRecombinationError::AtomOriginCount {
            fragment: fragment_index,
            origins: fragment.atom_origins.len(),
            atoms: fragment.topology.atoms.len(),
        });
    }
    if fragment.bond_origins.len() != fragment.topology.bonds.len() {
        return Err(FragmentRecombinationError::BondOriginCount {
            fragment: fragment_index,
            origins: fragment.bond_origins.len(),
            bonds: fragment.topology.bonds.len(),
        });
    }
    Ok(())
}

fn append_fragment(
    assembled: NormalizationFragment,
    appended: NormalizationFragment,
) -> Result<NormalizationFragment, FragmentRecombinationError> {
    // BEGIN RDKIT CPP FUNCTION ChemTransforms::combineMols graph assembly
    // RDKit✔️✔️: ROMol *combineMols(const ROMol &mol1, const ROMol &mol2,
    // RDKit✔️✔️:                    RDGeom::Point3D offset) {
    // RDKit✔️✔️:   auto *res = new RWMol(mol1);
    // RDKit✔️✔️:   int nAtoms1 = res->getNumAtoms();
    // RDKit✔️✔️:   res->insertMol(mol2);
    // END RDKIT CPP FUNCTION ChemTransforms::combineMols graph assembly
    let prepared = cosmolkit_core::indexed_edits::prepare_molecule_append_for_source_combine(
        &assembled.topology,
        &assembled.coordinates,
        &appended.topology,
        &appended.coordinates,
    )?;
    let NormalizationFragment {
        topology,
        coordinates,
        properties,
        rings,
        atom_origins,
        bond_origins,
        ..
    } = assembled;
    let mut topology = Cow::Owned(topology);
    let mut coordinates = Cow::Owned(coordinates);
    let mut properties = Cow::Owned(properties);
    cosmolkit_core::indexed_edits::append_molecule(
        &mut topology,
        &mut coordinates,
        &mut properties,
        prepared,
    );
    let mut topology = topology.into_owned();
    let coordinates = coordinates.into_owned();
    let mut properties = properties.into_owned();
    let mut rings = rings;

    // BEGIN RDKIT CPP FUNCTION ROMol::clearComputedProps
    // RDKit✔️✔️: void ROMol::clearComputedProps(bool includeRings) const {
    // RDKit✔️✔️:   if (includeRings) {
    // RDKit✔️✔️:     this->dp_ringInfo->reset();
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   RDProps::clearComputedProps();
    // RDKit✔️✔️:   for (auto atom : atoms()) {
    // RDKit✔️✔️:     atom->clearComputedProps();
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   for (auto bond : bonds()) {
    // RDKit✔️✔️:     bond->clearComputedProps();
    // RDKit✔️✔️:   }
    // RDKit✔️✔️: }
    // END RDKIT CPP FUNCTION ROMol::clearComputedProps
    // RDKit✔️✔️:   res->clearComputedProps(true);
    if let Some(ring_info) = &mut rings {
        ring_info.reset();
    }
    properties
        .clear_computed_props()
        .map_err(FragmentRecombinationError::MoleculeProperties)?;
    for atom in &mut topology.atoms {
        atom.clear_computed_props().map_err(|source| {
            FragmentRecombinationError::AtomProperties {
                atom: atom.id(),
                source,
            }
        })?;
    }
    for bond in &mut topology.bonds {
        bond.clear_computed_props().map_err(|source| {
            FragmentRecombinationError::BondProperties {
                bond: bond.id(),
                source,
            }
        })?;
    }

    let mut atom_origins = atom_origins;
    atom_origins.extend(appended.atom_origins);
    let mut bond_origins = bond_origins;
    bond_origins.extend(appended.bond_origins);
    let valence = ValenceAssignment::from_stored_fields(&topology.atoms);
    Ok(NormalizationFragment {
        topology,
        coordinates,
        properties,
        rings,
        valence,
        atom_origins,
        bond_origins,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmolkit_core::symmetrized_sssr;
    use cosmolkit_model::{
        Conformer2D, Conformer3D, CoordinateBlock, CoordinateDimension, PropertyText, PropertyValue,
    };
    use cosmolkit_smiles::{SmilesParseParams, SmilesRecord, parse_smiles_complete_source};

    fn raw(smiles: &str) -> SmilesRecord {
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

    fn normalized(smiles: &str) -> Vec<NormalizationFragment> {
        let input = raw(smiles);
        super::super::normalize_fragments(
            &input.topology,
            &input.coordinates,
            &input.properties,
            None,
        )
        .unwrap()
    }

    fn symbols(fragment: &NormalizationFragment) -> Vec<u8> {
        fragment
            .topology
            .atoms
            .iter()
            .map(|atom| atom.atomic_number())
            .collect()
    }

    #[test]
    fn empty_input_is_none_and_single_fragment_skips_combine_invalidation() {
        assert!(
            recombine_normalized_fragments(Vec::new())
                .unwrap()
                .is_none()
        );

        let mut fragment = normalized("C1CCCCC1").pop().unwrap();
        fragment
            .properties
            .set_computed_prop("normalization-cache", 7_i32)
            .unwrap();
        let original = fragment.clone();
        let result = recombine_normalized_fragments(vec![fragment])
            .unwrap()
            .unwrap();
        assert_eq!(result, original);
        assert!(result.properties.prop("normalization-cache").is_some());
        assert!(result.rings.as_ref().unwrap().is_initialized());
    }

    #[test]
    fn recombined_origins_and_bond_endpoints_are_in_product_order() {
        for (smiles, origins, endpoints) in [
            ("CC.O.N", [3, 0, 1, 2], (1, 2)),
            ("O.N.CC", [2, 3, 0, 1], (0, 1)),
        ] {
            let product = recombine_normalized_fragments(normalized(smiles))
                .unwrap()
                .unwrap();
            assert_eq!(product.atom_origins, origins.map(|i| Some(AtomId::new(i))));
            assert_eq!(product.bond_origins, [Some(BondId::new(0))]);
            let [bond] = product.topology.bonds.as_slice() else {
                panic!("expected one bond")
            };
            assert_eq!((bond.begin().index(), bond.end().index()), endpoints);
        }
    }

    #[test]
    fn recombination_clears_computed_molecule_atom_bond_and_ring_state() {
        let mut input = raw("O.C1CCCCC1");
        input.properties.set_prop("ordinary", "seed").unwrap();
        input
            .properties
            .set_computed_prop("computed-molecule", 9_i32)
            .unwrap();
        let rings = Some(symmetrized_sssr(&input.topology, &Default::default()).unwrap());
        let mut fragments = super::super::fragment_input::extract_fragments(
            &input.topology,
            &input.coordinates,
            &input.properties,
            rings.as_ref(),
        )
        .unwrap()
        .into_iter()
        .enumerate()
        .map(|(index, fragment)| {
            let mut fragment = NormalizationFragment::prepare(index, fragment).unwrap();
            for atom in &mut fragment.topology.atoms {
                atom.set_computed_prop("atom-cache", 1_i32).unwrap();
            }
            for bond in &mut fragment.topology.bonds {
                bond.set_computed_prop("bond-cache", 1_i32).unwrap();
            }
            fragment
                .normalize(super::super::normalization_transforms().unwrap())
                .unwrap()
        })
        .collect::<Vec<_>>();
        let original = input.clone();
        let result = recombine_normalized_fragments(std::mem::take(&mut fragments))
            .unwrap()
            .unwrap();

        assert_eq!(symbols(&result), [6, 6, 6, 6, 6, 6, 8]);
        assert_eq!(result.atom_origins[0], Some(AtomId::new(1)));
        assert_eq!(result.atom_origins[6], Some(AtomId::new(0)));
        assert_eq!(
            result.properties.prop("ordinary"),
            Some(&PropertyValue::String("seed".into()))
        );
        assert!(result.properties.prop("computed-molecule").is_none());
        assert!(
            result
                .topology
                .atoms
                .iter()
                .all(|atom| atom.prop("atom-cache").is_none())
        );
        assert!(
            result
                .topology
                .bonds
                .iter()
                .all(|bond| bond.prop("bond-cache").is_none())
        );
        assert!(!result.rings.as_ref().unwrap().is_initialized());
        assert_eq!(input, original);
        assert!(rings.as_ref().unwrap().is_initialized());
    }

    #[test]
    fn appended_reaction_rows_keep_fragment_local_provenance_and_global_origins() {
        let product = recombine_normalized_fragments(normalized("CS(=O)C.CC"))
            .unwrap()
            .unwrap();
        assert_eq!(
            product.atom_origins,
            [4, 5, 3, 1, 2, 0].map(|i| Some(AtomId::new(i)))
        );
        for (atom, row) in product.topology.atoms[2..].iter().zip([3, 1, 2, 0]) {
            assert_eq!(atom.prop("react_atom_idx"), Some(&PropertyValue::UInt(row)));
        }
    }

    #[test]
    fn an_absent_conformer_id_keeps_the_coordinates_inserted_by_ordinal() {
        let mut pair = normalized("C.O");
        pair[0].coordinates = CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(11, vec![[20.0, 21.0]])],
            ..Default::default()
        };
        pair[1].coordinates = CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(10, vec![[10.0, 11.0]])],
            ..Default::default()
        };
        assert!(matches!(
            cosmolkit_core::indexed_edits::prepare_molecule_append(
                &pair[1].topology,
                &pair[1].coordinates,
                &pair[0].topology,
                &pair[0].coordinates,
            ),
            Err(IndexedGraphError::CoordinateKey { dimension: 2, .. })
        ));
        let result = recombine_normalized_fragments(pair).unwrap().unwrap();
        assert_eq!(result.coordinates.conformers_2d.len(), 1);
        assert_eq!(result.coordinates.conformers_2d[0].id(), 10);
        assert_eq!(
            result.coordinates.conformers_2d[0].coordinates(),
            &[[10.0, 11.0], [20.0, 21.0]]
        );
    }

    #[test]
    fn cross_dimension_combine_retains_nonzero_z_in_a_2d_seed_carrier() {
        // RDKit 2026.09.3 Chem.CombineMols reference: a 2D ID 0 seed with
        // (1,2,0), combined with a 3D ID 0 atom at (8,9,4), returns one
        // is3D=false conformer with rows [(1,2,0), (8,9,4)].
        let mut fragments = normalized("C.O");
        fragments[0].coordinates = CoordinateBlock {
            conformers_3d: vec![
                Conformer3D::new(0, vec![[8.0, 9.0, 4.0]], true)
                    .with_prop("right-conf-property", "not copied"),
            ],
            source_coordinate_dim: Some(CoordinateDimension::ThreeD),
            ..Default::default()
        };
        fragments[1].coordinates = CoordinateBlock {
            conformers_2d: vec![
                Conformer2D::new(0, vec![[1.0, 2.0]]).with_prop("seed-conf-property", "preserved"),
            ],
            source_coordinate_dim: Some(CoordinateDimension::TwoD),
            ..Default::default()
        };
        let result = recombine_normalized_fragments(fragments).unwrap().unwrap();
        assert!(result.coordinates.conformers_2d.is_empty());
        assert_eq!(result.coordinates.conformers_3d.len(), 1);
        let conformer = &result.coordinates.conformers_3d[0];
        assert_eq!(conformer.id(), 0);
        assert!(!conformer.is_3d());
        assert_eq!(conformer.coordinates(), &[[1.0, 2.0, 0.0], [8.0, 9.0, 4.0]]);
        assert_eq!(
            conformer
                .props()
                .get(&PropertyText::from("seed-conf-property")),
            Some(&"preserved".into())
        );
        assert!(
            conformer
                .props()
                .get(&PropertyText::from("right-conf-property"))
                .is_none()
        );
        assert_eq!(
            result.coordinates.source_coordinate_dim,
            Some(CoordinateDimension::TwoD)
        );
        assert!(result.coordinates.source_conformer_order.is_none());

        let mut zero_z = normalized("C.O");
        zero_z[0].coordinates = CoordinateBlock {
            conformers_3d: vec![Conformer3D::new(0, vec![[8.0, 9.0, 0.0]], true)],
            ..Default::default()
        };
        zero_z[1].coordinates = CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(0, vec![[1.0, 2.0]])],
            ..Default::default()
        };
        let result = recombine_normalized_fragments(zero_z).unwrap().unwrap();
        assert_eq!(result.coordinates.conformers_2d.len(), 1);
        assert_eq!(
            result.coordinates.conformers_2d[0].coordinates(),
            &[[1.0, 2.0], [8.0, 9.0]]
        );

        for (right_id, expected) in [(0, 0.0_f64), (1, -0.0_f64)] {
            let mut pair = normalized("C.O");
            pair[0].coordinates = CoordinateBlock {
                conformers_3d: vec![Conformer3D::new(right_id, vec![[-0.0; 3]], true)],
                ..Default::default()
            };
            pair[1].coordinates = CoordinateBlock {
                conformers_2d: vec![Conformer2D::new(0, vec![[1.0, 2.0]])],
                ..Default::default()
            };
            let result = recombine_normalized_fragments(pair).unwrap().unwrap();
            let coordinates = &result.coordinates;
            let [x, y, z] = if let Some(xy) = coordinates.conformers_2d.first() {
                let [x, y] = xy.coordinates()[1];
                [x, y, 0.0]
            } else {
                coordinates.conformers_3d[0].coordinates()[1]
            };
            // combineMols adds its zero offset on an ID match. With no match,
            // the earlier insertMol copy by ordinal retains all three sign bits.
            assert_eq!([x, y, z].map(f64::to_bits), [expected.to_bits(); 3]);
        }

        let mut duplicate_ids = normalized("C.O");
        duplicate_ids[0].coordinates = CoordinateBlock {
            conformers_3d: vec![Conformer3D::new(0, vec![[8.0, 9.0, 4.0]], true)],
            ..Default::default()
        };
        duplicate_ids[1].coordinates = CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(0, vec![[1.0, 2.0]])],
            conformers_3d: vec![Conformer3D::new(0, vec![[3.0, 4.0, 5.0]], true)],
            source_conformer_order: Some(vec![
                CoordinateDimension::TwoD,
                CoordinateDimension::ThreeD,
            ]),
            ..Default::default()
        };
        let result = recombine_normalized_fragments(duplicate_ids)
            .unwrap()
            .unwrap();
        assert!(result.coordinates.conformers_2d.is_empty());
        assert_eq!(
            result
                .coordinates
                .conformers_3d
                .iter()
                .map(Conformer3D::id)
                .collect::<Vec<_>>(),
            [0, 0]
        );
        assert_eq!(
            result.coordinates.source_conformer_order,
            Some(vec![
                CoordinateDimension::ThreeD,
                CoordinateDimension::ThreeD
            ])
        );

        let mut no_seed_conformer = normalized("C.O");
        no_seed_conformer[0].coordinates = CoordinateBlock {
            conformers_2d: vec![
                Conformer2D::new(8, vec![[2.0, 3.0]])
                    .with_prop("right-conf-property", "not copied"),
            ],
            ..Default::default()
        };
        let result = recombine_normalized_fragments(no_seed_conformer)
            .unwrap()
            .unwrap();
        assert_eq!(result.coordinates.conformers_2d.len(), 1);
        assert_eq!(result.coordinates.conformers_2d[0].id(), 8);
        assert_eq!(
            result.coordinates.conformers_2d[0].coordinates(),
            &[[0.0, 0.0], [2.0, 3.0]]
        );
        assert!(
            result.coordinates.conformers_2d[0]
                .props()
                .get(&PropertyText::from("right-conf-property"))
                .is_none()
        );
    }

    #[test]
    fn invalid_origin_rows_fail_without_a_partial_recombination_result() {
        let mut fragment = normalized("C").pop().unwrap();
        fragment.atom_origins.clear();
        assert!(matches!(
            recombine_normalized_fragments(vec![fragment]),
            Err(FragmentRecombinationError::AtomOriginCount {
                fragment: 0,
                origins: 0,
                atoms: 1,
            })
        ));

        let mut empty = normalized("C").pop().unwrap();
        empty.topology.atoms.clear();
        empty.atom_origins.clear();
        assert!(matches!(
            recombine_normalized_fragments(vec![empty]),
            Err(FragmentRecombinationError::EmptyFragment { fragment: 0 })
        ));

        let input = raw("C.O");
        let original = input.clone();
        let mut fragments = super::super::normalize_fragments(
            &input.topology,
            &input.coordinates,
            &input.properties,
            None,
        )
        .unwrap();
        fragments[1].coordinates = CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(1, vec![[1.0, 2.0]])],
            conformers_3d: vec![Conformer3D::new(2, vec![[3.0, 4.0, 5.0]], true)],
            ..Default::default()
        };
        assert!(matches!(
            recombine_normalized_fragments(fragments),
            Err(FragmentRecombinationError::Append(
                IndexedGraphError::TopologyEdit(cosmolkit_model::TopologyEditError::Coordinate(
                    cosmolkit_model::CoordinateValidationError::MissingSourceConformerOrder
                ))
            ))
        ));
        assert_eq!(input, original);
    }
}
