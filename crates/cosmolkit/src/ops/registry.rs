//! Sole declaration of molecule operations and generated contract matrices.

use cosmolkit_macros::molecule_ops;

use super::FeatureSpec;

#[cfg(feature = "cap-hashing")]
pub(crate) static SCAFFOLDS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-hashing",
    category: "chemistry",
    docs: "Source-distinct Murcko, ExtendedMurcko and MurckoDecompose scaffolds.",
};

#[cfg(feature = "cap-fingerprints")]
pub(crate) static FINGERPRINTS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-fingerprints",
    category: "fingerprints",
    docs: "Fingerprint values and source-defined atom-code CIP transformation.",
};

#[cfg(feature = "cap-forcefields")]
pub(crate) static FORCEFIELDS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-forcefields",
    category: "forcefields",
    docs: "Prepared UFF parameter queries and coordinate-only optimization.",
};
#[allow(unexpected_cfgs)]
#[cfg(cosmolkit_runtime_privacy_probe)]
pub(crate) static PRESERVE_PROBE_FEATURE: FeatureSpec = FeatureSpec {
    name: "preserve-privacy-probe",
    category: "internal-test",
    docs: "Compile-only proof that preservation grants no cache access.",
};

#[cfg(test)]
pub(crate) static COW_TEST_FEATURE: FeatureSpec = FeatureSpec {
    name: "cow-runtime-test",
    category: "internal-test",
    docs: "Internal registered-operation coverage for block-level COW.",
};

#[cfg(feature = "cap-hydrogens")]
pub(crate) static HYDROGENS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-hydrogens",
    category: "chemistry",
    docs: "Explicit-hydrogen topology transformations.",
};

#[cfg(feature = "cap-kekulize")]
pub(crate) static KEKULIZE_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-kekulize",
    category: "chemistry",
    docs: "RDKit-compatible Kekule bond assignment over molecule topology.",
};

#[cfg(feature = "cap-aromaticity")]
pub(crate) static AROMATICITY_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-aromaticity",
    category: "chemistry",
    docs: "RDKit-compatible aromatic atom and bond assignment over molecule topology.",
};

#[cfg(feature = "cap-valence")]
pub(crate) static VALENCE_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-valence",
    category: "chemistry",
    docs: "Explicit- and implicit-valence assignment over molecule topology.",
};

#[cfg(feature = "cap-radicals")]
pub(crate) static RADICALS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-radicals",
    category: "chemistry",
    docs: "Automatic radical-electron assignment over molecule topology.",
};

#[cfg(feature = "cap-rings")]
pub(crate) static RINGS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-rings",
    category: "chemistry",
    docs: "RDKit-compatible ring and ring-family assignment over molecule topology.",
};

#[cfg(feature = "cap-stereo")]
pub(crate) static STEREO_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-stereo",
    category: "chemistry",
    docs: "RDKit-compatible chiral-tag assignment, potential-stereochemistry perception, and modern CIP labeling.",
};

#[cfg(feature = "cap-transforms")]
pub(crate) static TRANSFORMS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-transforms",
    category: "coordinates",
    docs: "RDKit-compatible detached coordinate transforms and atom-position replacement.",
};

#[cfg(feature = "cap-depict")]
pub(crate) static DEPICT_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-depict",
    category: "coordinates",
    docs: "Source-backed 2D coordinate generation without changing existing 3D conformers; full parity remains open for an upstream-undefined partial-fragment sampling path.",
};

#[cfg(feature = "cap-sanitize")]
pub(crate) static SANITIZE_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-sanitize",
    category: "chemistry",
    docs: "RDKit-compatible molecule sanitization and chemistry-problem detection.",
};

#[cfg(feature = "cap-tautomer")]
pub(crate) static TAUTOMER_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-tautomer",
    category: "chemistry",
    docs: "Source-backed ordered tautomer enumeration and canonical selection.",
};

#[cfg(feature = "cap-alignment")]
pub(crate) static ALIGNMENT_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-alignment",
    category: "coordinates",
    docs: "Source-backed molecular and conformer alignment over detached values.",
};

#[cfg(feature = "cap-conformer")]
pub(crate) static CONFORMER_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-conformer",
    category: "coordinates",
    docs: "Source-backed distance geometry and independent 3D conformer storage.",
};

#[cfg(feature = "cap-resonance")]
pub(crate) static RESONANCE_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-resonance",
    category: "chemistry",
    docs: "Indexed resonance structures with fixed connectivity.",
};

#[cfg(feature = "cap-stereoisomers")]
pub(crate) static STEREOISOMERS_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-stereoisomers",
    category: "chemistry",
    docs: "Source-ordered lazy stereoisomer enumeration and upper-bound counts.",
};

#[cfg(feature = "cap-reaction")]
pub(crate) static REACTION_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-reaction",
    category: "chemistry",
    docs: "Source-backed reaction products and restricted in-place application.",
};

#[cfg(feature = "cap-standardization")]
pub(crate) static STANDARDIZATION_FEATURE: FeatureSpec = FeatureSpec {
    name: "cap-standardization",
    category: "chemistry",
    docs: "Fragment selection and removal, competitive reionization, and uncharging.",
};

molecule_ops! {
    #[cfg(feature = "cap-transforms")]
    op with_atom_property(atom: crate::AtomId, key: &str, value: &crate::PropertyValue) {
        method: with_atom_property,
        impl_fn: crate::ops::atom_properties::with_atom_property_impl,
        domain: topology,
        kind: weak,
        access: { read: [], write: [topology, derived_cache] },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, valence, aromaticity, stereo, coordinates],
            invalidate: [drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        status: native,
        parity: not_applicable,
        io_roundtrip: true,
        invariant_profile: "atom_user_property",
        inplace: true,
        inplace_method: set_atom_property_,
    }

    #[cfg(feature = "cap-transforms")]
    op fragments() {
        method: fragments,
        docs: "Return sanitized connected components in source order, including conformers, without changing self. Empty input returns an empty vector.",
        impl_fn: crate::ops::fragments::fragments_impl,
        output: multiple,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings], preserve: [], invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: fragment_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity: required_now, parity_profile: "fragments_rdkit_2026_03_6",
        invariant_profile: "fragment_compacting_mapping_order_coordinates_and_source_cow",
    }

    #[cfg(feature = "cap-transforms")]
    op fragments_with_atom_mapping_with_params(params: &crate::FragmentExtractionParams) {
        method: fragments_with_atom_mapping_with_params,
        default_method: fragments_with_atom_mapping, default_args: [&crate::FragmentExtractionParams::default()],
        docs: "Extract connected components in source order with conformers and local-to-source atom indices. Components are sanitized by default.",
        impl_fn: crate::ops::fragments::fragments_with_atom_mapping_impl,
        output: multiple, result_type: Vec<crate::MappedFragment>,
        assemble_fn: crate::ops::fragments::assemble_mapped_fragments,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings], preserve: [], invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: fragment_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity: required_now, parity_profile: "fragments_rdkit_atom_mapping",
        invariant_profile: "fragment_compacting_mapping_order_coordinates_and_source_cow",
    }

    #[cfg(feature = "cap-transforms")]
    op largest_fragment() {
        method: largest_fragment,
        docs: "Return the sanitized fragment with most atoms, choosing the last on ties. Empty input is an error; self remains unchanged.",
        impl_fn: crate::ops::fragments::largest_fragment_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings], preserve: [], invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: fragment_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity: required_now, parity_profile: "largest_fragment_source_order_last_tie",
        invariant_profile: "largest_fragment_mapping_and_source_cow",
    }

    #[cfg(feature = "cap-transforms")]
    op with_atoms_renumbered(order: &[crate::AtomId]) {
        method: with_atoms_renumbered, docs: "Renumber atoms using new-to-old source indices, remapping all conformer rows.",
        impl_fn: crate::ops::indexed_edits::with_atoms_renumbered_impl,
        domain: topology, kind: strong, access: {read: [], write:[topology, coordinates, properties, derived_cache]},
        derived_effects:{ recompute:[rings,ring_families], preserve:[], invalidate:[valence,aromaticity,stereo,coordinates,drawing,fingerprint], operation_defined:[] },
        cip_state:indexed_graph_source_transition, requires_mapping:required, feature:crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity:required_when_supported, parity_profile:"with_atoms_renumbered_rdkit_indexed", invariant_profile:"indexed_graph_mapping_coordinates_and_cow",
        inplace:true, inplace_method:renumber_atoms_,
    }

    #[cfg(feature = "cap-transforms")]
    op without_atom(atom: crate::AtomId) {
        method: without_atom, docs: "Delete the atom and its incident bonds, compacting surviving rows.",
        impl_fn: crate::ops::indexed_edits::without_atom_impl,
        domain: topology, kind: strong, access: {read: [], write:[topology, coordinates, properties, derived_cache]},
        derived_effects:{ recompute:[], preserve:[], invalidate:[valence,rings,ring_families,aromaticity,stereo,coordinates,drawing,fingerprint], operation_defined:[] },
        cip_state:indexed_graph_source_transition, requires_mapping:required, feature:crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity:required_when_supported, parity_profile:"without_atom_rdkit_indexed", invariant_profile:"indexed_graph_mapping_coordinates_and_cow",
        inplace:true, inplace_method:remove_atom_,
    }

    #[cfg(feature = "cap-transforms")]
    op with_atom_replaced(atom: crate::AtomId, replacement: &crate::AtomSpec, preserve_props: bool) {
        method: with_atom_replaced, docs: "Replace one atom slot, optionally using the original property dictionary.",
        impl_fn: crate::ops::indexed_edits::with_atom_replaced_impl,
        domain: topology, kind: weak, access: {read: [], write:[topology, derived_cache]},
        derived_effects:{ recompute:[], preserve:[], invalidate:[valence,rings,ring_families,aromaticity,stereo,coordinates,drawing,fingerprint], operation_defined:[] },
        cip_state:indexed_graph_source_transition, requires_mapping:none, feature:crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity:required_when_supported, parity_profile:"with_atom_replaced_rdkit_indexed", invariant_profile:"indexed_graph_mapping_coordinates_and_cow",
        inplace:true, inplace_method:replace_atom_,
    }

    #[cfg(feature = "cap-transforms")]
    op with_bond_replaced(bond: crate::BondId, replacement: &crate::BondSpec, preserve_props: bool, keep_sgroups: bool) {
        method: with_bond_replaced, docs: "Replace a bond in its original slot and retain its endpoints.",
        impl_fn: crate::ops::indexed_edits::with_bond_replaced_impl,
        domain: topology, kind: weak, access: {read: [], write:[topology, derived_cache]},
        derived_effects:{ recompute:[], preserve:[], invalidate:[valence,rings,ring_families,aromaticity,stereo,coordinates,drawing,fingerprint], operation_defined:[] },
        cip_state:indexed_graph_source_transition, requires_mapping:none, feature:crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity:required_when_supported, parity_profile:"with_bond_replaced_rdkit_indexed", invariant_profile:"indexed_graph_mapping_coordinates_and_cow",
        inplace:true, inplace_method:replace_bond_,
    }

    #[cfg(feature = "cap-transforms")]
    op with_molecule_appended(right: &crate::Molecule) {
        method: with_molecule_appended, docs: "Append a disjoint graph, pairing conformers by dimension and ID.",
        impl_fn: crate::ops::indexed_edits::with_molecule_appended_impl,
        domain: topology, kind: strong, access: {read: [], write:[topology, coordinates, properties, derived_cache]},
        derived_effects:{ recompute:[], preserve:[], invalidate:[valence,rings,ring_families,aromaticity,stereo,coordinates,drawing,fingerprint], operation_defined:[] },
        cip_state:indexed_graph_source_transition, requires_mapping:required, feature:crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity:required_when_supported, parity_profile:"with_molecule_appended_rdkit_indexed", invariant_profile:"indexed_graph_mapping_coordinates_and_cow",
        inplace:true, inplace_method:insert_molecule_,
    }

    #[cfg(feature = "cap-transforms")]
    op extract_subgraph_with_params(selection: &crate::SubgraphSelection, params: &crate::SubgraphExtractionParams) {
        method: extract_subgraph_with_params, docs: "Keep the selected atoms and bonds in source order and return their pre-call correspondence.",
        impl_fn: crate::ops::indexed_edits::extract_subgraph_with_params_impl,
        report_type: crate::SubgraphMapping, report_result_type: crate::MappedSubgraph, inplace_result_type: crate::SubgraphMapping,
        default_method: extract_subgraph, default_args:[&crate::SubgraphExtractionParams::default()], default_inplace_method: retain_subgraph_,
        domain: topology, kind: strong, access: {read: [], write:[topology, coordinates, properties, derived_cache]},
        derived_effects:{ recompute:[], preserve:[], invalidate:[valence,rings,ring_families,aromaticity,stereo,coordinates,drawing,fingerprint], operation_defined:[] },
        cip_state:indexed_graph_source_transition, requires_mapping:required, feature:crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity:required_when_supported, parity_profile:"extract_subgraph_with_params_rdkit_indexed", invariant_profile:"indexed_graph_mapping_coordinates_and_cow",
        inplace:true, inplace_method:retain_subgraph_with_params_,
    }

    #[cfg(feature = "cap-transforms")]
    op with_bonds_cut(cuts: &[crate::BondCut]) {
        method: with_bonds_cut,
        docs: "Cut the selected source bonds and attach a labeled dummy on each side. The result is one possibly disconnected molecule. Empty selections, duplicate bonds and stale endpoints are errors. Isotope labels use RDKit's uint16 narrowing.",
        impl_fn: crate::ops::fragments::with_bonds_cut_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [], preserve: [], invalidate: [valence, rings, ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: clear, requires_mapping: required,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity: required_now, parity_profile: "fragment_on_selected_bonds_rdkit",
        invariant_profile: "bond_cut_mapping_attachment_sides_and_cow",
        inplace: true, inplace_method: cut_bonds_,
    }

    #[cfg(feature = "cap-standardization")]
    op with_disconnected_metals {
        method: with_disconnected_metals,
        error_type: crate::MoleculeStandardizationError,
        docs: "Cut the default metal–ligand bonds and adjust charges.",
        impl_fn: crate::ops::standardization::disconnect_metals_impl,
        domain: topology, kind: strong,
        access: { read: [coordinates], write: [topology, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings, ring_families], preserve: [coordinates], invalidate: [aromaticity, stereo, drawing, fingerprint], operation_defined: [] },
        cip_state: indexed_graph_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "metal_disconnection_rdkit",
        invariant_profile: "metal_disconnection_reached_bond_and_valence_rows",
        inplace: true, inplace_method: disconnect_metals_,
    }

    #[cfg(feature = "cap-standardization")]
    op remove_cleanup_hydrogens_report {
        method: remove_cleanup_hydrogens_report, method_visibility: pub(crate),
        error_type: crate::MoleculeStandardizationError,
        docs: "Remove hydrogens during cleanup, propagating the source error.",
        impl_fn: crate::ops::standardization::cleanup::remove_cleanup_hydrogens_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings, ring_families], preserve: [], invalidate: [aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: indexed_graph_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "cleanup_rdkit",
        invariant_profile: "remove_hs_reached_graph_valence_and_rings",
        inplace: true, inplace_method: remove_cleanup_hydrogens_report_,
    }

    #[cfg(feature = "cap-standardization")]
    op assign_cleanup_stereochemistry_report {
        method: assign_cleanup_stereochemistry_report, method_visibility: pub(crate),
        report_type: Result<(), cosmolkit_core::LegacyStereoError>,
        docs: "Replace legacy stereo assignments after cleanup and publish their completion flag.",
        impl_fn: crate::ops::standardization::cleanup_stereo::assign_cleanup_stereochemistry_impl,
        domain: topology, kind: weak,
        access: { read: [coordinates], write: [topology, properties, derived_cache] },
        derived_effects: { recompute: [rings, ring_families, valence], preserve: [coordinates], invalidate: [aromaticity, stereo, drawing, fingerprint], operation_defined: [] },
        cip_state: indexed_graph_source_transition, requires_mapping: none,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "cleanup_rdkit",
        invariant_profile: "forced_legacy_stereo_reached_source_state",
        inplace: true, inplace_method: assign_cleanup_stereochemistry_report_,
    }

    #[cfg(feature = "cap-standardization")]
    op with_functional_groups_normalized_by_fragment {
        method: with_functional_groups_normalized_by_fragment,
        error_type: crate::MoleculeStandardizationError,
        docs: "Normalize fragments and recombine the selected products with their source mappings.",
        impl_fn: crate::ops::standardization::fragment_product::normalize_by_fragment_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings], preserve: [], invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: indexed_graph_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "normalize_by_fragment_rdkit",
        invariant_profile: "indexed_normalization_product_and_conformers",
    }

    #[cfg(feature = "cap-standardization")]
    op prepare_normalization_report {
        method: prepare_normalization_report, method_visibility: pub(crate),
        report_type: Result<Option<cosmolkit_standardize::FunctionalGroupEdit>, crate::FunctionalGroupNormalizationError>,
        docs: "Prepare symmetric rings and find the first matching normalization edit.",
        impl_fn: crate::ops::standardization::prepare_normalization_impl,
        domain: topology, kind: weak,
        access: { read: [topology, coordinates, properties], write: [derived_cache] },
        derived_effects: { recompute: [rings, ring_families], preserve: [valence, aromaticity, stereo, coordinates, drawing, fingerprint], invalidate: [], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "normalize_in_place_rdkit",
        invariant_profile: "weak_ring_cache_assignment",
        inplace: true, inplace_method: prepare_normalization_report_,
    }

    #[cfg(feature = "cap-standardization")]
    op normalize_functional_groups_report(edit: cosmolkit_standardize::FunctionalGroupEdit) {
        method: normalize_functional_groups_report, method_visibility: pub(crate),
        report_type: Result<(), crate::FunctionalGroupNormalizationError>,
        docs: "Apply ordered functional group edits without renumbering atoms.",
        impl_fn: crate::ops::standardization::normalize_functional_groups_impl,
        domain: topology, kind: weak,
        access: { read: [coordinates], write: [topology, properties, derived_cache] },
        derived_effects: { recompute: [rings, valence], preserve: [coordinates], invalidate: [ring_families, aromaticity, stereo, drawing, fingerprint], operation_defined: [] },
        cip_state: indexed_graph_source_transition, requires_mapping: none,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "normalize_in_place_rdkit",
        invariant_profile: "normalization_stable_rows_and_reached_state",
        inplace: true, inplace_method: normalize_functional_groups_report_,
    }

    #[cfg(feature = "cap-standardization")]
    op with_reionized_sites {
        method: reionized_sites_report, method_visibility: pub(crate),
        report_type: Result<(), crate::ChargePolicyError>,
        docs: "Apply the built-in charge corrections and competitive reionization to a copy of the whole molecule.",
        impl_fn: crate::ops::charge::reionize_impl,
        domain: topology, kind: weak,
        access: { read: [coordinates], write: [topology, derived_cache] },
        derived_effects: { recompute: [valence], preserve: [rings, ring_families, coordinates], invalidate: [aromaticity, stereo, drawing, fingerprint], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "reionize",
        invariant_profile: "charge_site_rows_and_source_valence",
        inplace: true, inplace_method: reionize_report_,
        inplace_docs: "Reionize the whole molecule in place. A strict valence error leaves completed atom edits and the reached valence cache on the receiver.",
    }

    #[cfg(feature = "cap-standardization")]
    op with_uncharged_sites(params: &crate::UnchargerParams) {
        method: uncharged_sites_report, method_visibility: pub(crate),
        report_type: Result<(), crate::ChargePolicyError>,
        docs: "Return a copy with eligible charges removed according to the supplied policy. The result may remain charged.",
        impl_fn: crate::ops::charge::uncharge_impl,
        domain: topology, kind: weak,
        access: { read: [coordinates], write: [topology, derived_cache] },
        derived_effects: { recompute: [valence], preserve: [rings, ring_families, coordinates], invalidate: [aromaticity, stereo, drawing, fingerprint], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "uncharge",
        invariant_profile: "charge_site_rows_and_source_valence",
        inplace: true, inplace_method: uncharge_report_,
    }

    #[cfg(feature = "cap-standardization")]
    op choose_fragment_report(chooser: &crate::LargestFragmentChooser) {
        method: choose_fragment_report, method_visibility: pub(crate),
        report_type: Result<cosmolkit_standardize::FragmentRetention, crate::FragmentPolicyError>,
        docs: "Select the largest fragment and record SMILES traversal orders before deletion.",
        impl_fn: crate::ops::standardization::choose_fragment_impl,
        domain: topology, kind: weak,
        access: { read: [topology, coordinates, derived_cache], write: [properties] },
        derived_effects: { recompute: [], preserve: [], invalidate: [], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "fragment_standardization_rdkit",
        invariant_profile: "chooser_fragment_smiles_output_order",
        inplace: true, inplace_method: choose_fragment_report_,
    }

    #[cfg(feature = "cap-standardization")]
    op with_retained_fragment_atoms(atoms: &[crate::AtomId]) {
        method: with_retained_fragment_atoms,
        method_visibility: pub(crate),
        impl_fn: crate::ops::standardization::with_retained_fragment_atoms_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence], preserve: [], invalidate: [rings, ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: indexed_graph_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::STANDARDIZATION_FEATURE,
        parity: required_now, parity_profile: "fragment_standardization_rdkit",
        invariant_profile: "batch_fragment_deletion_source_mapping",
        inplace: true, inplace_method: retain_fragment_atoms_,
    }

    #[cfg(feature = "cap-hashing")]
    op murcko_scaffold() {
        method: murcko_scaffold,
        docs: "Return the MolHash Murcko scaffold without changing self. Repeated terminal-atom pruning transfers bond order to hydrogen counts; calculated hydrogen state is required.",
        impl_fn: crate::ops::scaffolds::murcko_scaffold_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: {
            recompute: [valence, rings], preserve: [],
            invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: scaffold_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::SCAFFOLDS_FEATURE,
        parity: required_now, parity_profile: "murcko_scaffold_rdkit_2026_03_6",
        io_roundtrip: false, invariant_profile: "scaffold_compacting_mapping_source_stereo_and_metadata",
    }

    #[cfg(feature = "cap-hashing")]
    op net_scaffold() {
        method: net_scaffold,
        docs: "Return the MolHash ExtendedMurcko scaffold without changing self. Ring/linker atoms survive and directly attached substituents become dummy atoms; calculated hydrogen state is required.",
        impl_fn: crate::ops::scaffolds::net_scaffold_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: {
            recompute: [valence, rings], preserve: [],
            invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: scaffold_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::SCAFFOLDS_FEATURE,
        parity: required_now, parity_profile: "net_scaffold_rdkit_2026_03_6",
        io_roundtrip: false, invariant_profile: "scaffold_compacting_mapping_source_stereo_and_metadata",
    }

    #[cfg(feature = "cap-hashing")]
    op murcko_decompose() {
        method: murcko_decompose,
        docs: "Return ChemTransforms MurckoDecompose without changing self. Preserve rings, shortest-path linkers and their exocyclic double-bonded atoms. Nonempty input requires initialized ring information; this is not MolHash MurckoScaffold.",
        impl_fn: crate::ops::scaffolds::murcko_decompose_impl,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: {
            recompute: [], preserve: [],
            invalidate: [valence, rings, ring_families, aromaticity, stereo, coordinates, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: scaffold_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::SCAFFOLDS_FEATURE,
        parity: required_now, parity_profile: "murcko_decompose_rdkit_2026_03_6",
        io_roundtrip: false, invariant_profile: "scaffold_compacting_mapping_source_stereo_and_metadata",
    }

    #[cfg(feature = "cap-resonance")]
    op resonance_structure(plan: &crate::resonance::SourcePlan, index: usize) {
        method: resonance_structure, method_visibility: pub(crate),
        error_type: crate::resonance::SlotError,
        impl_fn: crate::ops::resonance::materialize,
        domain: topology, kind: weak,
        access: { read: [], write: [topology, properties, derived_cache] },
        derived_effects: {
            recompute: [valence], preserve: [coordinates],
            invalidate: [rings, ring_families, aromaticity, stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: clear, requires_mapping: none,
        feature: crate::ops::runtime::registry::RESONANCE_FEATURE,
        parity: required_now, parity_profile: "resonance_supplier",
        io_roundtrip: false,
        invariant_profile: "weak_resonance_structure",
    }

    #[cfg(feature = "cap-stereoisomers")]
    op enumerate_stereoisomers(options: &crate::StereoisomerOptions) {
        method: enumerate_stereoisomers_with_options, impl_fn: crate::ops::stereoisomers::enumerate_stereoisomers_impl,
        output: lazy_multiple, domain: topology, kind: weak,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [rings, valence], preserve: [ring_families],
            invalidate: [aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: stereoisomer_source_transition, requires_mapping: none,
        feature: crate::ops::runtime::registry::STEREOISOMERS_FEATURE,
        parity: required_now, parity_profile: "python_stereoisomer_enumeration_rdkit",
        invariant_profile: "lazy_stereoisomer_source_candidates",
        default_method: enumerate_stereoisomers,
        default_args: [&crate::StereoisomerOptions::default()],
    }

    #[cfg(feature = "cap-stereoisomers")]
    op enumerate_stereoisomers_with_random_bits(options: &crate::StereoisomerOptions, callback: Box<dyn FnMut(usize) -> Result<num_bigint::BigUint, String> + Send + Sync + 'static>) {
        method: enumerate_stereoisomers_with_random_bits, impl_fn: crate::ops::stereoisomers::enumerate_stereoisomers_with_random_bits_impl,
        output: lazy_multiple, domain: topology, kind: weak,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [rings, valence], preserve: [ring_families],
            invalidate: [aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: stereoisomer_source_transition, requires_mapping: none,
        feature: crate::ops::runtime::registry::STEREOISOMERS_FEATURE,
        parity: required_now, parity_profile: "python_stereoisomer_enumeration_rdkit",
        invariant_profile: "lazy_stereoisomer_source_candidates",
    }

    #[cfg(feature = "cap-reaction")]
    op reaction_products(reaction: &mut crate::Reaction, reactant_template: usize, params: &crate::ReactionSingleRunParams) {
        method: reaction_products_with_params,
        method_visibility: pub,
        impl_fn: crate::ops::reaction::reaction_products_impl,
        output: multiple,
        result_type: Vec<Vec<crate::Molecule>>,
        assemble_fn: crate::reaction::assemble_product_sets,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings], preserve: [], invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: reaction_source_transition, requires_mapping: reconstruction,
        feature: crate::ops::runtime::registry::REACTION_FEATURE,
        parity: required_now, parity_profile: "reaction_runner_rdkit_single_input",
        io_roundtrip: false, invariant_profile: "reaction_reconstruction_checked_row_origins_ordered_product_sets",
        default_method: reaction_products, default_args: [&crate::ReactionSingleRunParams::default()],
    }

    #[cfg(feature = "cap-reaction")]
    op run(reactants: &[&crate::Molecule], params: &crate::ReactionRunParams) {
        receiver_type: crate::Reaction,
        method: run,
        impl_fn: crate::ops::reaction::run_impl,
        output: multiple,
        result_type: Vec<Vec<crate::Molecule>>,
        assemble_fn: crate::reaction::assemble_product_sets,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings], preserve: [], invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: reaction_source_transition, requires_mapping: reconstruction,
        feature: crate::ops::runtime::registry::REACTION_FEATURE,
        parity: required_now, parity_profile: "reaction_runner_rdkit_multiple_inputs",
        io_roundtrip: false, invariant_profile: "reaction_multi_input_checked_origins_ordered_product_sets",
    }

    #[cfg(feature = "cap-reaction")]
    op reaction_products_from_inputs(reaction: &mut crate::Reaction, reactants: &[&crate::Molecule], params: &crate::ReactionRunParams) {
        method: reaction_products_from_inputs,
        method_visibility: pub,
        impl_fn: crate::ops::reaction::reaction_products_from_inputs_impl,
        output: multiple,
        result_type: Vec<Vec<crate::Molecule>>,
        assemble_fn: crate::reaction::assemble_product_sets,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings], preserve: [], invalidate: [ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: reaction_source_transition, requires_mapping: reconstruction,
        feature: crate::ops::runtime::registry::REACTION_FEATURE,
        parity: required_now, parity_profile: "reaction_runner_rdkit_multiple_inputs",
        io_roundtrip: false, invariant_profile: "reaction_multi_input_checked_origins_ordered_product_sets",
    }

    #[cfg(feature = "cap-reaction")]
    op apply_reaction(reaction: &mut crate::Reaction, params: &crate::ReactionApplyParams) {
        method: apply_reaction_with_params,
        method_visibility: pub,
        impl_fn: crate::ops::reaction::apply_reaction_impl,
        report_type: bool,
        report_result_type: crate::ReactionApplyResult,
        inplace_result_type: bool,
        domain: topology, kind: strong,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [], preserve: [], invalidate: [valence, rings, ring_families, aromaticity, stereo, coordinates, drawing, fingerprint], operation_defined: [] },
        cip_state: reaction_source_transition, requires_mapping: required,
        feature: crate::ops::runtime::registry::REACTION_FEATURE,
        parity: required_now, parity_profile: "reaction_runner_rdkit_restricted_apply",
        io_roundtrip: false, invariant_profile: "reaction_apply_source_bool_compact_mapping_all_coordinate_sets",
        default_method: apply_reaction, default_args: [&crate::ReactionApplyParams::default()],
        inplace: true, inplace_method: apply_reaction_with_params_, default_inplace_method: apply_reaction_,
    }

    #[cfg(feature = "cap-alignment")]
    op with_alignment_to(reference: &crate::Molecule, params: &crate::AlignmentParameters) {
        method: with_alignment_to_with_params,
        impl_fn: crate::ops::alignment::with_alignment_to_impl,
        report_type: crate::AlignmentResult,
        domain: coordinate, kind: weak,
        access: { read: [topology, properties], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, coordinates, fingerprint], invalidate: [drawing], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::ALIGNMENT_FEATURE,
        parity: required_now, parity_profile: "with_alignment_to_rdkit",
        io_roundtrip: false, invariant_profile: "coordinate_alignment_source_ordered_report",
        default_method: with_alignment_to, default_args: [&crate::AlignmentParameters::default()],
        inplace: true, inplace_method: align_to_with_params_, default_inplace_method: align_to_,
    }

    #[cfg(feature = "cap-alignment")]
    op with_aligned_conformers(params: &crate::ConformerAlignmentParameters) {
        method: with_aligned_conformers_with_params,
        impl_fn: crate::ops::alignment::with_aligned_conformers_impl,
        report_type: crate::ConformerAlignmentReport,
        domain: coordinate, kind: weak,
        access: { read: [topology, properties], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, coordinates, fingerprint], invalidate: [drawing], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::ALIGNMENT_FEATURE,
        parity: required_now, parity_profile: "with_aligned_conformers_rdkit",
        io_roundtrip: false, invariant_profile: "coordinate_alignment_source_ordered_report",
        default_method: with_aligned_conformers, default_args: [&crate::ConformerAlignmentParameters::default()],
        inplace: true, inplace_method: align_conformers_with_params_, default_inplace_method: align_conformers_,
    }

#[cfg(feature="cap-conformer")]
    op with_3d_conformer(params: &crate::EmbedParams) {
        method: with_3d_conformer_with_params, impl_fn: crate::ops::conformer::with_3d_conformer_impl,

        domain: coordinate, kind: weak,
        access: { read: [topology, properties], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, fingerprint], invalidate: [stereo, drawing], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::CONFORMER_FEATURE,
        parity: required_when_supported, parity_profile: "conformer77_source_generation",
        invariant_profile: "conformer77_preserve_2d_and_chemistry",
        inplace: true, inplace_method: embed_3d_conformer_with_params_,
        default_method: with_3d_conformer, default_args: [&crate::EmbedParams::etkdg_v3()], default_inplace_method: embed_3d_conformer_,
    }
#[cfg(feature="cap-conformer")]
    op with_3d_conformer_result(params: &crate::EmbedParams) {
        method: with_3d_conformer_result_with_params, impl_fn: crate::ops::conformer::with_3d_conformer_result_impl,
        report_type: crate::conformer::EmbedConformerReport, report_result_type: crate::EmbedMoleculeResult,
        domain: coordinate, kind: weak,
        access: { read: [topology, properties], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, fingerprint], invalidate: [stereo, drawing], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::CONFORMER_FEATURE,
        parity: required_when_supported, parity_profile: "conformer77_source_generation",
        invariant_profile: "conformer77_preserve_2d_and_chemistry",
        inplace: true, inplace_method: embed_3d_conformer_result_with_params_,
        default_method: with_3d_conformer_result, default_args: [&crate::EmbedParams::etkdg_v3()], default_inplace_method: embed_3d_conformer_result_,
    }
#[cfg(feature="cap-conformer")]
    op with_3d_conformers(num_confs: u32, params: &crate::EmbedParams) {
        method: with_3d_conformers_with_params, impl_fn: crate::ops::conformer::with_3d_conformers_impl,

        domain: coordinate, kind: weak,
        access: { read: [topology, properties], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, fingerprint], invalidate: [stereo, drawing], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::CONFORMER_FEATURE,
        parity: required_when_supported, parity_profile: "conformer77_source_generation",
        invariant_profile: "conformer77_preserve_2d_and_chemistry",
        inplace: true, inplace_method: embed_3d_conformers_with_params_,
        default_method: with_3d_conformers, default_args: [&crate::EmbedParams::etkdg_v3()], default_inplace_method: embed_3d_conformers_,
    }
#[cfg(feature="cap-conformer")]
    op with_3d_conformers_result(num_confs: u32, params: &crate::EmbedParams) {
        method: with_3d_conformers_result_with_params, impl_fn: crate::ops::conformer::with_3d_conformers_result_impl,
        report_type: crate::conformer::EmbedConformerReport, report_result_type: crate::EmbedMultipleConfsResult,
        domain: coordinate, kind: weak,
        access: { read: [topology, properties], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, fingerprint], invalidate: [stereo, drawing], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::CONFORMER_FEATURE,
        parity: required_when_supported, parity_profile: "conformer77_source_generation",
        invariant_profile: "conformer77_preserve_2d_and_chemistry",
        inplace: true, inplace_method: embed_3d_conformers_result_with_params_,
        default_method: with_3d_conformers_result, default_args: [&crate::EmbedParams::etkdg_v3()], default_inplace_method: embed_3d_conformers_result_,
    }
    #[cfg(feature = "cap-tautomer")]
    op enumerate_tautomers_with_params(params: &crate::TautomerParams) {
        method: enumerate_tautomers_with_params,
        default_method: enumerate_tautomers, default_args: [&crate::TautomerParams::default()],
        impl_fn: crate::ops::tautomer::enumerate_tautomers_impl,
        output: multiple,
        result_type: crate::TautomerEnumeration,
        assemble_fn: crate::tautomer::assemble_enumeration,
        domain: topology,
        kind: weak,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings, aromaticity, stereo, coordinates], preserve: [], invalidate: [ring_families, drawing, fingerprint], operation_defined: [] },
        cip_state: tautomer_source_transition,
        requires_mapping: identity,
        feature: crate::ops::runtime::registry::TAUTOMER_FEATURE,
        parity: required_now,
        parity_profile: "tautomer_current_v1_source_5000",
        io_roundtrip: false,
        invariant_profile: "tautomer_source_quickcopy_and_canonical_restoration",
    }

    #[cfg(feature = "cap-tautomer")]
    op canonical_tautomer_with_params(params: &crate::TautomerParams) {
        method: canonical_tautomer_with_params,
        default_method: canonical_tautomer, default_args: [&crate::TautomerParams::default()],
        impl_fn: crate::ops::tautomer::canonical_tautomer_impl,
        domain: topology,
        kind: weak,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [valence, rings, aromaticity, stereo, coordinates], preserve: [], invalidate: [ring_families, drawing, fingerprint], operation_defined: [] },
        cip_state: tautomer_source_transition,
        requires_mapping: identity,
        feature: crate::ops::runtime::registry::TAUTOMER_FEATURE,
        parity: required_now,
        parity_profile: "tautomer_current_v1_source_5000",
        io_roundtrip: false,
        invariant_profile: "tautomer_source_quickcopy_and_canonical_restoration",
    }

    #[cfg(feature = "cap-forcefields")]
    op with_mmff_optimized(params: &crate::MmffOptimizationParams) {
        method: with_mmff_optimized_with_params,
        impl_fn: crate::ops::mmff_optimization::with_mmff_optimized_impl,
        result_type: crate::MmffOptimizeMoleculeResult,
        domain: topology,
        kind: weak,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [rings, aromaticity], preserve: [ring_families, coordinates], invalidate: [valence, stereo, drawing, fingerprint], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::FORCEFIELDS_FEATURE,
        parity: required_now,
        parity_profile: "mmff_complete_optimization_rdkit",
        io_roundtrip: false,
        invariant_profile: "mmff_preparation_and_coordinates_value",
        default_method: with_mmff_optimized,
        default_args: [&crate::MmffOptimizationParams::default()],
    }
    #[cfg(feature = "cap-forcefields")]
    op with_mmff_optimized_conformers(params: &crate::MmffConformerOptimizationParams) {
        method: with_mmff_optimized_conformers_with_params,
        impl_fn: crate::ops::mmff_optimization::with_mmff_optimized_conformers_impl,
        result_type: crate::MmffOptimizeMoleculeConfsResult,
        domain: topology,
        kind: weak,
        access: { read: [], write: [topology, coordinates, properties, derived_cache] },
        derived_effects: { recompute: [rings, aromaticity], preserve: [ring_families, coordinates], invalidate: [valence, stereo, drawing, fingerprint], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::FORCEFIELDS_FEATURE,
        parity: required_now,
        parity_profile: "mmff_complete_optimization_rdkit",
        io_roundtrip: false,
        invariant_profile: "mmff_preparation_and_coordinates_value",
        default_method: with_mmff_optimized_conformers,
        default_args: [&crate::MmffConformerOptimizationParams::default()],
    }

    #[cfg(feature = "cap-fingerprints")]
    op with_atom_pair_atom_code(atom_id: crate::AtomId, branch_subtract: u32, include_chirality: bool, use_legacy_stereo_perception: bool) {
        method: with_atom_pair_atom_code,
        impl_fn: crate::ops::atom_pair_atom_code::with_atom_pair_atom_code_impl,
        result_type: crate::AtomPairAtomCodeResult,
        domain: topology,
        kind: weak,
        access: { read: [], write: [topology, properties, derived_cache] },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, valence, aromaticity, coordinates],
            invalidate: [stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: recompute,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::FINGERPRINTS_FEATURE,
        parity: required_now,
        parity_profile: "atom_pair_atom_code_guarded_cip_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_cip_label_assignment",
    }
    #[cfg(feature = "cap-forcefields")]
    op with_uff_optimized(params: &crate::UffOptimizationParams) {
        method: with_uff_optimized_with_params,
        impl_fn: crate::ops::uff_optimization::with_uff_optimized_impl,
        result_type: crate::UffOptimizationResult,
        domain: coordinate,
        kind: weak,
        access: { read: [topology, properties, derived_cache], write: [coordinates] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, coordinates, drawing, fingerprint], invalidate: [], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::FORCEFIELDS_FEATURE,
        parity: required_now,
        parity_profile: "uff_single_optimization_rdkit",
        io_roundtrip: false,
        invariant_profile: "uff_coordinate_only_prepared_value",
        default_method: with_uff_optimized,
        default_args: [&crate::UffOptimizationParams::default()],
    }
    #[cfg(feature = "cap-forcefields")]
    op with_uff_optimized_conformers(params: &crate::UffConformerOptimizationParams) {
        method: with_uff_optimized_conformers_with_params,
        impl_fn: crate::ops::uff_optimization::with_uff_optimized_conformers_impl,
        result_type: crate::UffConformerOptimizationResult,
        domain: coordinate,
        kind: weak,
        access: { read: [topology, properties, derived_cache], write: [coordinates] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, coordinates, drawing, fingerprint], invalidate: [], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::FORCEFIELDS_FEATURE,
        parity: required_now,
        parity_profile: "uff_conformer_optimization_rdkit",
        io_roundtrip: false,
        invariant_profile: "uff_conformers_coordinate_only_prepared_value",
        default_method: with_uff_optimized_conformers,
        default_args: [&crate::UffConformerOptimizationParams::default()],
    }
    #[cfg(cosmolkit_runtime_privacy_probe)]
    op lazy_output_probe {
        method: lazy_output_probe,
        impl_fn: crate::ops::runtime_privacy_probe::lazy_output_probe_impl,
        output: lazy_multiple,
        kind: weak,
        access: { read: [topology, properties], write: [] },
        derived_effects: { recompute: [], preserve: [], invalidate: [], operation_defined: [] },
        cip_state: preserve,
        feature: crate::ops::runtime::registry::PRESERVE_PROBE_FEATURE,
        parity: not_applicable,
        invariant_profile: "lazy-output-compile-probe",
    }
    #[cfg(cosmolkit_runtime_privacy_probe)]
    op preserve_cache_read_probe {
        method: preserve_cache_read_probe,
        impl_fn: crate::ops::runtime_privacy_probe::preserve_cache_read_probe_impl,
        kind: weak,
        access: { read: [derived_cache], write: [coordinates] },
        derived_effects: { recompute: [], preserve: [rings], invalidate: [], operation_defined: [] },
        cip_state: preserve,
        feature: crate::ops::runtime::registry::PRESERVE_PROBE_FEATURE,
        parity: not_applicable,
        invariant_profile: "preserve-cache-read-compile-probe",
    }
    #[cfg(cosmolkit_runtime_privacy_probe)]
    op preserve_cache_none_probe {
        method: preserve_cache_none_probe,
        impl_fn: crate::ops::runtime_privacy_probe::preserve_cache_none_probe_impl,
        kind: weak,
        access: { read: [], write: [coordinates] },
        derived_effects: { recompute: [], preserve: [rings], invalidate: [], operation_defined: [] },
        cip_state: preserve,
        feature: crate::ops::runtime::registry::PRESERVE_PROBE_FEATURE,
        parity: not_applicable,
        invariant_profile: "preserve-cache-none-compile-probe",
    }
    #[cfg(feature = "cap-sanitize")]
    op sanitize(params: &cosmolkit_core::SanitizeParams) {
        method: sanitize_with_params,
        inplace: true,
        inplace_method: sanitize_with_params_,
        default_inplace_method: sanitize_,
        impl_fn: crate::ops::sanitize::sanitize_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [],
            write: [topology, properties, derived_cache],
        },
        derived_effects: {
            recompute: [rings],
            preserve: [coordinates],
            invalidate: [
                ring_families,
                aromaticity,
                stereo,
                drawing,
                fingerprint,
            ],
            operation_defined: [valence],
        },
        cip_state: clear,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::SANITIZE_FEATURE,
        parity: required_now,
        parity_profile: "sanitize_rdkit",
        io_roundtrip: true,
        invariant_profile: "weak_sanitize_topology_state",
        default_method: sanitize,
        default_args: [&cosmolkit_core::SanitizeParams::default()],
    }

    #[cfg(feature = "cap-kekulize")]
    op with_kekulized_bonds(params: &cosmolkit_core::KekulizeParams) {
        method: with_kekulized_bonds_with_params,
        impl_fn: crate::ops::kekulize::kekulize_bonds_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [],
            write: [topology, properties, derived_cache],
        },
        derived_effects: {
            recompute: [rings],
            preserve: [ring_families, coordinates],
            invalidate: [aromaticity, stereo, drawing, fingerprint],
            operation_defined: [valence],
        },
        cip_state: preserve,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::KEKULIZE_FEATURE,
        parity: required_now,
        parity_profile: "kekulize_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_kekulize_bond_assignment",
        default_method: with_kekulized_bonds,
        default_args: [&cosmolkit_core::KekulizeParams::default()],
        inplace: true,
        inplace_method: kekulize_bonds_with_params_,
        default_inplace_method: kekulize_bonds_,
    }

    #[cfg(feature = "cap-aromaticity")]
    op with_assigned_aromaticity(params: &cosmolkit_core::AromaticityParams) {
        method: with_assigned_aromaticity_with_params,
        impl_fn: crate::ops::aromaticity::assign_aromaticity_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [],
            write: [topology, properties, derived_cache],
        },
        derived_effects: {
            recompute: [aromaticity, rings],
            preserve: [ring_families, coordinates],
            invalidate: [valence, stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: clear,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::AROMATICITY_FEATURE,
        parity: required_now,
        parity_profile: "assign_aromaticity_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_aromaticity_assignment",
        default_method: with_assigned_aromaticity,
        default_args: [&cosmolkit_core::AromaticityParams::default()],
        inplace: true,
        inplace_method: assign_aromaticity_with_params_,
        default_inplace_method: assign_aromaticity_,
    }

    #[cfg(feature = "cap-valence")]
    op with_assigned_valence(params: &cosmolkit_core::ValenceParams) {
        method: with_assigned_valence_with_params,
        impl_fn: crate::ops::valence::assign_valence_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [topology],
            write: [derived_cache],
        },
        derived_effects: {
            recompute: [valence],
            preserve: [rings, stereo],
            invalidate: [],
            operation_defined: [],
        },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::VALENCE_FEATURE,
        parity: required_now,
        parity_profile: "assign_valence_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_valence_cache_assignment",
        default_method: with_assigned_valence,
        default_args: [&cosmolkit_core::ValenceParams::default()],
        inplace: true,
        inplace_method: assign_valence_with_params_,
        default_inplace_method: assign_valence_,
    }

    #[cfg(feature = "cap-radicals")]
    op with_assigned_radicals {
        method: with_assigned_radicals,
        impl_fn: crate::ops::radicals::assign_radicals_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [],
            write: [topology, properties, derived_cache],
        },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, coordinates],
            invalidate: [valence, aromaticity, stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: clear,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::RADICALS_FEATURE,
        parity: required_now,
        parity_profile: "assign_radicals_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_radical_assignment",
        inplace: true,
        inplace_method: assign_radicals_,
    }

    #[cfg(feature = "cap-rings")]
    op with_assigned_rings {
        method: with_assigned_rings,
        impl_fn: crate::ops::rings::assign_rings_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [topology],
            write: [derived_cache],
        },
        derived_effects: {
            recompute: [rings],
            preserve: [valence, aromaticity, stereo, coordinates, drawing, fingerprint],
            invalidate: [ring_families],
            operation_defined: [],
        },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::RINGS_FEATURE,
        parity: required_now,
        parity_profile: "fast_find_rings_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_ring_cache_assignment",
        inplace: true,
        inplace_method: assign_rings_,
    }
    #[cfg(feature = "cap-tautomer")]
    op with_assigned_symm_sssr {
        method: with_assigned_symm_sssr,
        method_visibility: pub(crate),
        impl_fn: crate::ops::tautomer::assign_symm_sssr_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [topology],
            write: [derived_cache],
        },
        derived_effects: {
            recompute: [rings],
            preserve: [valence, aromaticity, stereo, coordinates, drawing, fingerprint],
            invalidate: [ring_families],
            operation_defined: [],
        },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TAUTOMER_FEATURE,
        parity: required_now,
        parity_profile: "tautomer_score_symmetrize_sssr_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_ring_cache_assignment",
        inplace: true,
        inplace_method: assign_symm_sssr_,
    }
    #[cfg(feature = "cap-tautomer")]
    op with_installed_tautomer_score_cache(rings: &cosmolkit_core::RingInfo) {
        method: with_installed_tautomer_score_cache,
        method_visibility: pub(crate),
        impl_fn: crate::ops::tautomer::install_tautomer_score_cache_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [topology],
            write: [derived_cache],
        },
        derived_effects: {
            recompute: [rings],
            preserve: [valence, aromaticity, stereo, coordinates, drawing, fingerprint],
            invalidate: [ring_families],
            operation_defined: [],
        },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TAUTOMER_FEATURE,
        parity: required_now,
        parity_profile: "tautomer_score_symmetrize_sssr_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_ring_cache_assignment",
        inplace: true,
        inplace_method: install_tautomer_score_cache_,
    }

    #[cfg(feature = "cap-rings")]
    op with_assigned_ring_families(params: &cosmolkit_core::RingSearchParams) {
        method: with_assigned_ring_families_with_params,
        impl_fn: crate::ops::rings::assign_ring_families_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [topology],
            write: [derived_cache],
        },
        derived_effects: {
            recompute: [ring_families],
            preserve: [rings, valence, aromaticity, stereo, coordinates, drawing, fingerprint],
            invalidate: [],
            operation_defined: [],
        },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::RINGS_FEATURE,
        parity: required_now,
        parity_profile: "find_ring_families_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_ring_family_cache_assignment",
        default_method: with_assigned_ring_families,
        default_args: [&cosmolkit_core::RingSearchParams::default()],
        inplace: true,
        inplace_method: assign_ring_families_with_params_,
        default_inplace_method: assign_ring_families_,
    }

    #[cfg(feature = "cap-stereo")]
    op with_chiral_tags_from_structure(params: &cosmolkit_core::StructureTagParams) {
        method: with_chiral_tags_from_structure_with_params,
        impl_fn: crate::ops::structure_tags::assign_chiral_tags_from_structure_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [coordinates],
            write: [topology, properties, derived_cache],
        },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, valence, aromaticity, coordinates],
            invalidate: [stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: clear,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::STEREO_FEATURE,
        parity: required_now,
        parity_profile: "assign_chiral_tags_from_structure_rdkit",
        io_roundtrip: true,
        invariant_profile: "weak_structure_tag_assignment",
        default_method: with_chiral_tags_from_structure,
        default_args: [&cosmolkit_core::StructureTagParams::default()],
        inplace: true,
        inplace_method: assign_chiral_tags_from_structure_with_params_,
        default_inplace_method: assign_chiral_tags_from_structure_,
    }

    #[cfg(feature = "cap-stereo")]
    op potential_stereo(params: &cosmolkit_core::PotentialStereoParams) {
        method: potential_stereo_with_params,
        impl_fn: crate::ops::potential_stereo::potential_stereo_impl,
        result_type: crate::PotentialStereoResult,
        domain: topology,
        kind: weak,
        access: {
            read: [],
            write: [topology, properties, derived_cache],
        },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, valence, aromaticity, coordinates],
            invalidate: [stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: clear,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::STEREO_FEATURE,
        parity: required_now,
        parity_profile: "find_potential_stereo_rdkit",
        io_roundtrip: true,
        invariant_profile: "weak_potential_stereo_cleanup",
        default_method: potential_stereo,
        default_args: [&cosmolkit_core::PotentialStereoParams::default()],
    }

    #[cfg(feature = "cap-stereo")]
    op with_cip_labels(options: &cosmolkit_stereo::CipLabelOptions) {
        method: with_cip_labels_with_options,
        impl_fn: crate::ops::cip_labels::assign_cip_labels_impl,
        domain: topology,
        kind: weak,
        access: {
            read: [],
            write: [topology, properties, derived_cache],
        },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, valence, aromaticity, coordinates],
            invalidate: [stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: recompute,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::STEREO_FEATURE,
        parity: required_now,
        parity_profile: "assign_cip_labels_rdkit",
        io_roundtrip: false,
        invariant_profile: "weak_cip_label_assignment",
        default_method: with_cip_labels,
        default_args: [&cosmolkit_stereo::CipLabelOptions::default()],
        inplace: true,
        inplace_method: assign_cip_labels_with_options_,
        default_inplace_method: assign_cip_labels_,
    }

    #[cfg(feature = "cap-hydrogens")]
    op with_hydrogens(params: &cosmolkit_core::AddHsParams) {
        method: with_hydrogens_with_params,
        impl_fn: crate::ops::hydrogens::add_hydrogens_impl,
        domain: topology,
        kind: strong,
        access: {
            read: [],
            write: [topology, coordinates, properties, derived_cache],
        },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families],
            invalidate: [aromaticity, stereo, drawing, fingerprint],
            operation_defined: [valence],
        },
        cip_state: clear,
        semantic_preconditions: [],
        requires_mapping: required,
        feature: crate::ops::runtime::registry::HYDROGENS_FEATURE,
        parity: required_now,
        parity_profile: "add_hydrogens_rdkit",
        io_roundtrip: false,
        invariant_profile: "strong_topology_with_coordinates",
        default_method: with_hydrogens,
        default_args: [&cosmolkit_core::AddHsParams::default()],
        inplace: true,
        inplace_method: add_hydrogens_with_params_,
        default_inplace_method: add_hydrogens_,
    }

    #[cfg(feature = "cap-hydrogens")]
    op without_hydrogens(params: &cosmolkit_core::RemoveHsParams) {
        method: without_hydrogens_with_params,
        impl_fn: crate::ops::hydrogens::remove_hydrogens_impl,
        domain: topology,
        kind: strong,
        access: {
            read: [],
            write: [topology, coordinates, properties, derived_cache],
        },
        derived_effects: {
            recompute: [rings],
            preserve: [],
            invalidate: [ring_families, aromaticity, stereo, drawing, fingerprint],
            operation_defined: [valence],
        },
        cip_state: clear,
        semantic_preconditions: [],
        requires_mapping: required,
        feature: crate::ops::runtime::registry::HYDROGENS_FEATURE,
        parity: required_now,
        parity_profile: "remove_hydrogens_rdkit",
        io_roundtrip: false,
        invariant_profile: "strong_topology_with_coordinates",
        default_method: without_hydrogens,
        default_args: [&cosmolkit_core::RemoveHsParams::default()],
        inplace: true,
        inplace_method: remove_hydrogens_with_params_,
        default_inplace_method: remove_hydrogens_,
    }

    #[cfg(feature = "cap-transforms")]
    op with_atom_position(
        atom: cosmolkit_model::AtomId,
        position: [f64; 3],
        params: &cosmolkit_core::AtomPositionParams,
    ) {
        method: with_atom_position_with_params,
        impl_fn: crate::ops::transforms::with_atom_position_impl,
        domain: coordinate,
        kind: weak,
        access: {
            read: [],
            write: [topology, coordinates, properties, derived_cache],
        },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, valence, aromaticity, fingerprint],
            invalidate: [stereo, drawing],
            operation_defined: [],
        },
        cip_state: clear,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        parity: required_now,
        parity_profile: "set_atom_position_rdkit",
        io_roundtrip: true,
        invariant_profile: "coordinate_atom_position",
        default_method: with_atom_position,
        default_args: [&cosmolkit_core::AtomPositionParams::default()],
        inplace: true,
        inplace_method: set_atom_position_with_params_,
        default_inplace_method: set_atom_position_,
    }

    #[cfg(feature = "cap-transforms")]
    op with_2d_coordinate_block(coordinates: Vec<Vec<f64>>, params: &cosmolkit_core::Coordinate2DInputParams) {
        method: with_2d_coordinate_block_with_params,
        impl_fn: crate::ops::coordinate_input::with_2d_coordinate_block_impl,
        domain: coordinate,
        kind: weak,
        access: { read: [topology], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, fingerprint], invalidate: [drawing], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        status: native,
        parity: not_applicable,
        io_roundtrip: true,
        invariant_profile: "manual_coordinate_input",
        default_method: with_2d_coordinate_block,
        default_args: [&cosmolkit_core::Coordinate2DInputParams::default()],
        inplace: true,
        inplace_method: set_2d_coordinates_with_params_,
        default_inplace_method: set_2d_coordinates_,
    }
    #[cfg(feature = "cap-transforms")]
    op with_3d_coordinates(coordinates: Vec<[f64; 3]>, params: &cosmolkit_core::Replace3DCoordinatesParams) {
        method: with_3d_coordinates_with_params,
        impl_fn: crate::ops::coordinate_input::with_3d_coordinates_impl,
        domain: coordinate,
        kind: weak,
        access: { read: [topology], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, fingerprint], invalidate: [drawing], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        status: native,
        parity: not_applicable,
        io_roundtrip: true,
        invariant_profile: "manual_coordinate_input",
        default_method: with_3d_coordinates,
        default_args: [&cosmolkit_core::Replace3DCoordinatesParams::default()],
        inplace: true,
        inplace_method: set_3d_coordinates_with_params_,
        default_inplace_method: set_3d_coordinates_,
    }
    #[cfg(feature = "cap-transforms")]
    op with_added_3d_conformer(coordinates: Vec<[f64; 3]>, params: &cosmolkit_core::Coordinate3DInputParams) {
        method: with_added_3d_conformer_with_params,
        impl_fn: crate::ops::coordinate_input::with_added_3d_conformer_impl,
        inplace_result_type: usize,
        domain: coordinate,
        kind: weak,
        access: { read: [topology], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, fingerprint], invalidate: [drawing], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        status: native,
        parity: not_applicable,
        io_roundtrip: true,
        invariant_profile: "manual_coordinate_input",
        default_method: with_added_3d_conformer,
        default_args: [&cosmolkit_core::Coordinate3DInputParams::default()],
        inplace: true,
        inplace_method: add_3d_conformer_with_params_,
        default_inplace_method: add_3d_conformer_,
    }
    #[cfg(feature = "cap-transforms")]
    op with_only_3d_conformer(coordinates: Vec<[f64; 3]>, params: &cosmolkit_core::Coordinate3DInputParams) {
        method: with_only_3d_conformer_with_params,
        impl_fn: crate::ops::coordinate_input::with_only_3d_conformer_impl,
        inplace_result_type: usize,
        domain: coordinate,
        kind: weak,
        access: { read: [topology], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, fingerprint], invalidate: [drawing], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        status: native,
        parity: not_applicable,
        io_roundtrip: true,
        invariant_profile: "manual_coordinate_input",
        default_method: with_only_3d_conformer,
        default_args: [&cosmolkit_core::Coordinate3DInputParams::default()],
        inplace: true,
        inplace_method: set_only_3d_conformer_with_params_,
        default_inplace_method: set_only_3d_conformer_,
    }
    #[cfg(feature = "cap-transforms")]
    op with_cleared_3d_conformers {
        method: with_cleared_3d_conformers,
        impl_fn: crate::ops::coordinate_input::with_cleared_3d_conformers_impl,
        domain: coordinate,
        kind: weak,
        access: { read: [topology], write: [coordinates, derived_cache] },
        derived_effects: { recompute: [], preserve: [rings, ring_families, valence, aromaticity, stereo, fingerprint], invalidate: [drawing], operation_defined: [] },
        cip_state: preserve,
        requires_mapping: none,
        feature: crate::ops::runtime::registry::TRANSFORMS_FEATURE,
        status: native,
        parity: not_applicable,
        io_roundtrip: true,
        invariant_profile: "manual_coordinate_input",
        inplace: true,
        inplace_method: clear_3d_conformers_,
    }

    #[cfg(feature = "cap-stereo")]
    op with_wedged_bonds(conformer_id: Option<usize>) {
        docs: "Return a new molecule with RDKit-default wedge/dash bond directions from the existing 2D conformer selected by ID, or the unique existing 2D conformer when None. Coordinates are unchanged and never generated. Atom and bond IDs remain stable; bond endpoints may reverse so the wedge begins at its stereocenter. Missing or ambiguous 2D coordinates produce OperationError::Wedge. Available with cap-stereo.",
        method: with_wedged_bonds,
        impl_fn: crate::ops::wedging::with_wedged_bonds_impl,
        domain: topology, kind: weak,
        access: { read: [coordinates], write: [topology, properties, derived_cache] },
        derived_effects: {
            recompute: [rings], preserve: [coordinates],
            invalidate: [ring_families, valence, aromaticity, stereo, drawing, fingerprint],
            operation_defined: [],
        },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::STEREO_FEATURE,
        parity: required_when_supported, parity_profile: "wedged_bonds",
        io_roundtrip: true, invariant_profile: "wedged_bond_directions",
        inplace: false,
    }

    #[cfg(feature = "cap-depict")]
    op with_2d_coordinates(params: &crate::Coordinate2DParams) {
        method: with_2d_coordinates_with_params,
        impl_fn: crate::ops::depict::with_2d_coordinates_impl,
        domain: coordinate,
        kind: weak,
        access: {
            read: [topology, properties],
            write: [coordinates, derived_cache],
        },
        derived_effects: {
            recompute: [],
            preserve: [rings, ring_families, valence, aromaticity, fingerprint],
            invalidate: [stereo, drawing],
            operation_defined: [],
        },
        cip_state: preserve,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::DEPICT_FEATURE,
        parity: required_when_supported,
        parity_profile: "compute_2d_coordinates_rdkit",
        io_roundtrip: true,
        invariant_profile: "coordinate_2d_layout",
        default_method: with_2d_coordinates,
        default_args: [&crate::Coordinate2DParams::default()],
        inplace: true,
        inplace_method: add_2d_coordinates_with_params_,
        default_inplace_method: add_2d_coordinates_,
    }

    #[cfg(test)]
    op reaction_apply_report_for_test(changed: bool, failure: u8) {
        method: reaction_apply_report_for_test,
        method_visibility: pub(crate),
        impl_fn: crate::ops::cow_tests::reaction_apply_report_for_test_impl,
        report_type: bool,
        report_result_type: crate::ops::cow_tests::MoleculeBoolReport,
        inplace_result_type: bool,
        domain: coordinate, kind: weak,
        access: { read: [], write: [coordinates] },
        derived_effects: { recompute: [], preserve: [], invalidate: [], operation_defined: [] },
        cip_state: preserve, requires_mapping: none,
        feature: crate::ops::runtime::registry::COW_TEST_FEATURE,
        parity: not_applicable,
        invariant_profile: "reaction-source-bool-result-runtime-test",
        inplace: true, inplace_method: reaction_apply_report_for_test_,
    }

    #[cfg(test)]
    op cow_coordinates_for_test {
        method: cow_coordinates_for_test,
        impl_fn: crate::ops::cow_tests::cow_coordinates_for_test_impl,
        domain: coordinate,
        kind: weak,
        access: { read: [], write: [coordinates] },
        derived_effects: {
            recompute: [], preserve: [], invalidate: [], operation_defined: [],
        },
        cip_state: preserve,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::COW_TEST_FEATURE,
        parity: not_applicable,
        io_roundtrip: false,
        invariant_profile: "cow-coordinate-write-test",
    }

    #[cfg(test)]
    op cow_coordinates_failure_for_test {
        method: cow_coordinates_failure_for_test,
        impl_fn: crate::ops::cow_tests::cow_coordinates_failure_for_test_impl,
        domain: coordinate,
        kind: weak,
        access: { read: [], write: [coordinates] },
        derived_effects: {
            recompute: [], preserve: [], invalidate: [], operation_defined: [],
        },
        cip_state: preserve,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::ops::runtime::registry::COW_TEST_FEATURE,
        parity: not_applicable,
        io_roundtrip: false,
        invariant_profile: "cow-coordinate-failure-test",
        inplace: true,
        inplace_method: cow_coordinates_failure_for_test_,
    }
}
