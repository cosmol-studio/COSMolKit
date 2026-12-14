//! Detached source-fragment extraction and preparation for standalone normalization.

use cosmolkit_core::{
    FragmentCoordinateView, FragmentSourceMetadataView, MoleculeFragment, MoleculeFragmentsError,
    RingFindingError, RingInfo, ValenceAssignment, ValenceError, fast_find_rings,
    get_molecule_fragments_with_source_outputs, update_source_atom_cache,
};
use cosmolkit_model::{AtomId, BondId, CoordinateBlock, MoleculeProperties, TopologyBlock};

/// One extracted component prepared for standalone normalization.
#[derive(Debug, Clone, PartialEq)]
pub struct NormalizationFragment {
    pub topology: TopologyBlock,
    pub coordinates: CoordinateBlock,
    pub properties: MoleculeProperties,
    pub rings: Option<RingInfo>,
    pub valence: ValenceAssignment,
    /// Source atom rows in the input molecule, not reaction provenance properties.
    pub atom_origins: Vec<Option<AtomId>>,
    /// Source bond rows in the input molecule, not reaction provenance properties.
    pub bond_origins: Vec<Option<BondId>>,
}

/// A failure while extracting or preparing a normalization fragment.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FragmentPreparationError {
    #[error(transparent)]
    Extraction(#[from] MoleculeFragmentsError),
    #[error("updating property cache for fragment {fragment} atom {atom}: {source}")]
    PropertyCache {
        fragment: usize,
        atom: usize,
        source: ValenceError,
    },
    #[error("preparing rings for fragment {fragment}: {source}")]
    Rings {
        fragment: usize,
        source: RingFindingError,
    },
}

/// Extract unsanitized components in source order, copying conformers.
pub(super) fn extract_fragments(
    topology: &TopologyBlock,
    coordinates: &CoordinateBlock,
    properties: &MoleculeProperties,
    rings: Option<&RingInfo>,
) -> Result<Vec<MoleculeFragment>, FragmentPreparationError> {
    // BEGIN RDKIT CPP FUNCTION Normalizer::normalize fragment-input preparation
    // RDKit❗✔️:   if (!mol.getNumAtoms()) {
    // RDKit❗✔️:     return new ROMol(mol);
    // RDKit❗✔️:   }
    // RDKit✔️✔️:   bool sanitizeFrags = false;
    // RDKit❗❌:   MOL_SPTR_VECT frags = MolOps::getMolFrags(mol, sanitizeFrags);
    // END RDKIT CPP FUNCTION Normalizer::normalize fragment-input preparation
    // Empty extraction is intentionally distinct from Normalize's returned copy;
    // the caller handles its empty-copy contract before consulting fragment state.
    if topology.atoms.is_empty() {
        return Ok(Vec::new());
    }

    let source_metadata = FragmentSourceMetadataView {
        rings,
        atom_bookmarks: None,
        bond_bookmarks: None,
    };
    Ok(get_molecule_fragments_with_source_outputs(
        topology,
        &FragmentCoordinateView::from_coordinate_block(coordinates),
        properties,
        false,
        true,
        None,
        None,
        source_metadata,
    )?)
}

impl NormalizationFragment {
    pub(super) fn prepare(
        fragment_index: usize,
        fragment: MoleculeFragment,
    ) -> Result<Self, FragmentPreparationError> {
        let mut fragment_rings = fragment.source_metadata().rings.clone();
        let (mut fragment_topology, fragment_coordinates, fragment_properties, mapping, _) =
            fragment.into_mapped_parts();

        // RDKit✔️✔️:     frag->updatePropertyCache(false);
        // BEGIN RDKIT CPP FUNCTION ROMol::updatePropertyCache
        // RDKit✔️✔️: void ROMol::updatePropertyCache(bool strict) {
        // RDKit✔️✔️:   for (auto atom : atoms()) {
        // RDKit✔️✔️:     atom->updatePropertyCache(strict);
        // RDKit✔️✔️:   }
        // RDKit✔️🔝:   for (auto bond : bonds()) {
        // RDKit✔️🔝:     bond->updatePropertyCache(strict);
        // RDKit✔️🔝:   }
        // RDKit✔️✔️: }
        // END RDKIT CPP FUNCTION ROMol::updatePropertyCache
        // Bond::updatePropertyCache is a no-op in the pinned source.
        for atom_index in 0..fragment_topology.atoms.len() {
            update_source_atom_cache(&mut fragment_topology, AtomId::new(atom_index), false)
                .map_err(|source| FragmentPreparationError::PropertyCache {
                    fragment: fragment_index,
                    atom: atom_index,
                    source,
                })?;
        }
        let fragment_valence = ValenceAssignment::from_stored_fields(&fragment_topology.atoms);

        // BEGIN RDKIT CPP FUNCTION Normalizer::normalizeFragment ring preparation
        // RDKit✔️✔️:   if (!nfrag->getRingInfo()->isFindFastOrBetter()) {
        // RDKit✔️✔️:     MolOps::fastFindRings(*nfrag);
        // RDKit✔️✔️:   }
        // END RDKIT CPP FUNCTION Normalizer::normalizeFragment ring preparation
        if !fragment_rings
            .as_ref()
            .is_some_and(RingInfo::is_find_fast_or_better)
        {
            fragment_rings = Some(fast_find_rings(&fragment_topology).map_err(|source| {
                FragmentPreparationError::Rings {
                    fragment: fragment_index,
                    source,
                }
            })?);
        }

        Ok(Self {
            topology: fragment_topology,
            coordinates: fragment_coordinates,
            properties: fragment_properties,
            rings: fragment_rings,
            valence: fragment_valence,
            atom_origins: mapping.atoms().new_to_old().to_vec(),
            bond_origins: mapping.bonds().new_to_old().to_vec(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmolkit_core::{RingFindType, fast_find_rings};
    use cosmolkit_model::{Conformer2D, Conformer3D, CoordinateDimension};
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

    fn prepared(input: &SmilesRecord, rings: Option<&RingInfo>) -> Vec<NormalizationFragment> {
        extract_fragments(
            &input.topology,
            &input.coordinates,
            &input.properties,
            rings,
        )
        .unwrap()
        .into_iter()
        .enumerate()
        .map(|(i, fragment)| NormalizationFragment::prepare(i, fragment).unwrap())
        .collect()
    }

    #[test]
    fn prepares_raw_source_ordered_components_with_cache_origins_and_conformers() {
        let mut input = raw("CS(=O)C.O");
        input.properties.set_prop("ordinary", "source").unwrap();
        input.properties.set_computed_prop("cache", 7_i32).unwrap();
        input.coordinates.conformers_2d.push(Conformer2D::new(
            17,
            vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]],
        ));
        input.coordinates.conformers_3d.push(Conformer3D::new(
            23,
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [3.0, 0.0, 0.0],
                [4.0, 0.0, 0.0],
            ],
            true,
        ));
        input.coordinates.source_conformer_order =
            Some(vec![CoordinateDimension::TwoD, CoordinateDimension::ThreeD]);
        let original_topology = input.topology.clone();
        let original_coordinates = input.coordinates.clone();
        let original_properties = input.properties.clone();
        let fragments = prepared(&input, None);

        assert_eq!(fragments.len(), 2);
        let sulfoxide = &fragments[0];
        assert_eq!(sulfoxide.topology.atoms.len(), 4);
        assert_eq!(sulfoxide.topology.bonds.len(), 3);
        assert_eq!(sulfoxide.topology.atoms[1].formal_charge(), 0);
        assert_eq!(sulfoxide.topology.atoms[2].formal_charge(), 0);
        assert_eq!(
            sulfoxide.atom_origins,
            (0..4).map(|i| Some(AtomId::new(i))).collect::<Vec<_>>()
        );
        assert_eq!(
            sulfoxide.bond_origins,
            (0..3).map(|i| Some(BondId::new(i))).collect::<Vec<_>>()
        );
        assert_eq!(sulfoxide.valence.explicit_valence, vec![1, 4, 2, 1]);
        assert_eq!(sulfoxide.valence.implicit_hydrogens, vec![3, 0, 0, 3]);
        assert_eq!(
            sulfoxide.topology.atoms[0].source_valence_facts(),
            sulfoxide.valence.source_atom_facts(AtomId::new(0))
        );
        assert!(sulfoxide.rings.as_ref().unwrap().is_find_fast_or_better());
        assert_eq!(sulfoxide.coordinates.conformers_2d[0].id(), 17);
        assert_eq!(
            sulfoxide.coordinates.conformers_2d[0].coordinates(),
            &[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]]
        );
        assert_eq!(sulfoxide.coordinates.conformers_3d[0].id(), 23);
        assert_eq!(
            sulfoxide.coordinates.conformers_3d[0].coordinates(),
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [3.0, 0.0, 0.0]
            ]
        );
        assert_eq!(
            sulfoxide.properties.prop("ordinary"),
            Some(&cosmolkit_model::PropertyValue::String("source".into()))
        );
        assert!(sulfoxide.properties.prop("cache").is_none());

        let oxygen = &fragments[1];
        assert_eq!(oxygen.atom_origins, vec![Some(AtomId::new(4))]);
        assert!(oxygen.bond_origins.is_empty());
        assert_eq!(oxygen.valence.explicit_valence, vec![0]);
        assert_eq!(oxygen.valence.implicit_hydrogens, vec![2]);
        assert_eq!(
            oxygen.coordinates.conformers_2d[0].coordinates(),
            &[[4.0, 0.0]]
        );
        assert_eq!(
            oxygen.coordinates.conformers_3d[0].coordinates(),
            &[[4.0, 0.0, 0.0]]
        );
        assert!(oxygen.properties.prop("ordinary").is_none());
        assert!(oxygen.rings.as_ref().unwrap().is_find_fast_or_better());

        assert_eq!(input.topology, original_topology);
        assert_eq!(input.coordinates, original_coordinates);
        assert_eq!(input.properties, original_properties);
    }

    #[test]
    fn single_component_keeps_copied_rings_and_molecule_properties() {
        let mut input = raw("C1CCCCC1");
        input.properties.set_prop("ordinary", "preserved").unwrap();
        let source_rings = fast_find_rings(&input.topology).unwrap();
        assert_eq!(source_rings.find_type(), RingFindType::Fast);

        let fragments = prepared(&input, Some(&source_rings));

        assert_eq!(fragments.len(), 1);
        assert_eq!(fragments[0].rings.as_ref(), Some(&source_rings));
        assert_eq!(fragments[0].properties, input.properties);
        assert_eq!(
            fragments[0].atom_origins,
            (0..6).map(|i| Some(AtomId::new(i))).collect::<Vec<_>>()
        );
        assert_eq!(
            fragments[0].bond_origins,
            (0..6).map(|i| Some(BondId::new(i))).collect::<Vec<_>>()
        );
    }
}
