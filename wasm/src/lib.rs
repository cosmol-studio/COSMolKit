//! Binding protocol probe; chemistry remains in the public Rust facade.
use cosmolkit as ck;
use serde::{Deserialize, Serialize};
use tsify::{Ts, Tsify};
use wasm_bindgen::prelude::*;

#[cfg(feature = "registry-check")]
mod registry_snapshot;

#[wasm_bindgen]
pub fn version() -> String {
    ck::version().into()
}

#[cfg(feature = "cap-alignment")]
mod alignment_calls;
#[cfg(any(feature = "cap-alignment", feature = "cap-stereoisomers"))]
mod alignment_errors;
#[cfg(feature = "cap-alignment")]
mod alignment_values;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod aromaticity_errors;
mod assignment;
#[cfg(feature = "cap-fingerprints")]
mod atom_code;
mod atom_properties;
mod atoms;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod atropisomer_errors;
mod attachment_values;
#[cfg(feature = "cap-fingerprints")]
mod avalon;
#[cfg(feature = "cap-batch")]
mod batch;
#[cfg(all(feature = "cap-batch", feature = "cap-fingerprints"))]
mod batch_output;
#[cfg(feature = "cap-batch")]
mod batch_queries;
#[cfg(feature = "cap-bio")]
mod bio_assemblies;
#[cfg(all(feature = "cap-bio", feature = "cap-io"))]
mod bio_conversion_errors;
#[cfg(feature = "cap-bio")]
mod bio_entities;
#[cfg(feature = "cap-bio")]
mod bio_geometry;
#[cfg(feature = "cap-bio")]
mod bio_hierarchy;
#[cfg(feature = "cap-bio")]
mod bio_lookup;
#[cfg(feature = "cap-bio")]
mod bio_metadata;
#[cfg(all(feature = "cap-bio", feature = "cap-io"))]
mod bio_molecule;
#[cfg(feature = "cap-bio")]
mod bio_operations;
#[cfg(feature = "cap-bio")]
mod bio_parts;
#[cfg(feature = "cap-bio")]
mod bio_read_errors;
#[cfg(feature = "cap-bio")]
mod bio_relationships;
#[cfg(feature = "cap-bio")]
mod bio_rows;
#[cfg(feature = "cap-bio")]
mod bio_scalar_metadata;
#[cfg(feature = "cap-bio")]
mod bio_source_state;
#[cfg(feature = "cap-bio")]
mod bio_source_values;
#[cfg(feature = "cap-bio")]
mod bio_text;
#[cfg(feature = "cap-bio")]
mod bio_writers;
mod builder;
mod callback;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod canonical_errors;
#[cfg(feature = "cap-bio")]
mod ccd;
#[cfg(all(feature = "cap-bio", feature = "cap-io", feature = "cap-stereo"))]
mod ccd_errors;
#[cfg(all(feature = "cap-bio", feature = "cap-io", feature = "cap-stereo"))]
mod ccd_molecule;
mod chemistry;
#[cfg(feature = "cap-sanitize")]
mod chemistry_problems;
#[cfg(any(
    feature = "cap-stereo",
    feature = "cap-fingerprints",
    feature = "cap-descriptors"
))]
mod cip_labeler_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod cip_rank_errors;
#[cfg(feature = "cap-conformer")]
mod conformer_calls;
#[cfg(any(feature = "cap-conformer", feature = "cap-stereoisomers"))]
mod conformer_errors;
mod construction_values;
#[cfg(any(feature = "cap-depict", feature = "cap-fingerprints"))]
mod coordgen;
#[cfg(feature = "cap-transforms")]
mod coordinate_input;
mod coordinates;
#[cfg(any(feature = "cap-depict", feature = "cap-fingerprints"))]
mod depict_errors;
#[cfg(feature = "cap-descriptors")]
mod descriptor_calls;
#[cfg(feature = "cap-descriptors")]
mod descriptor_errors;
mod detached_coordinates;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod double_stereo_errors;
#[cfg(feature = "cap-depict")]
mod drawing;
mod enums;
mod errors;
mod external_errors;
mod fields;
#[cfg(feature = "cap-fingerprints")]
mod fingerprint_batch;
#[cfg(any(feature = "cap-fingerprints", feature = "cap-descriptors"))]
mod fingerprint_errors;
#[cfg(feature = "cap-fingerprints")]
mod fingerprint_output;
#[cfg(feature = "cap-fingerprints")]
mod fingerprint_values;
#[cfg(feature = "cap-forcefields")]
mod forcefield_calls;
#[cfg(feature = "cap-forcefields")]
mod forcefield_execution_errors;
#[cfg(any(feature = "cap-forcefields", feature = "cap-stereoisomers"))]
mod forcefield_kernel_errors;
#[cfg(feature = "cap-forcefields")]
mod forcefield_params;
#[cfg(feature = "cap-descriptors")]
mod fragment_descriptors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod fragment_errors;
#[cfg(feature = "cap-transforms")]
mod fragments;
#[cfg(feature = "cap-descriptors")]
mod graph_complexity;
#[cfg(feature = "cap-transforms")]
mod graph_queries;
mod group_values;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod hydrogen_errors;
#[cfg(feature = "cap-inchi")]
mod inchi;
#[cfg(feature = "cap-transforms")]
mod indexed_edits;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod indexed_graph_errors;
mod input;
#[cfg(feature = "cap-io")]
mod io_configuration;
#[cfg(feature = "cap-io")]
mod io_write_errors;
#[cfg(feature = "cap-descriptors")]
mod ipc;
mod iterator;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod kekulize_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod legacy_stereo_errors;
#[cfg(feature = "cap-fingerprints")]
mod maccs;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-forcefields",
    feature = "cap-descriptors",
    feature = "cap-depict"
))]
mod match_error;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-forcefields",
    feature = "cap-descriptors",
    feature = "cap-depict",
    feature = "cap-fragmentation",
    feature = "cap-standardization"
))]
mod match_errors;
#[cfg(any(feature = "cap-matrices", feature = "cap-descriptors"))]
mod matrix_calls;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod matrix_errors;
#[cfg(feature = "cap-search")]
mod mcs;
#[cfg(feature = "cap-search")]
mod mcs_errors;
mod metadata_queries;
mod metadata_values;
#[cfg(feature = "cap-forcefields")]
mod mmff_errors;
mod model_errors;
#[cfg(feature = "cap-io")]
mod mol2_errors;
#[cfg(feature = "cap-io")]
mod mol_post_errors;
#[cfg(feature = "cap-io")]
mod mol_post_support_errors;
#[cfg(feature = "cap-io")]
mod mol_write_errors;
#[cfg(feature = "cap-hashing")]
mod molecular_hash;
#[cfg(feature = "cap-io")]
mod molecular_io;
#[cfg(feature = "cap-io")]
mod molecular_io_errors;
#[cfg(feature = "cap-descriptors")]
mod molecular_scores;
#[cfg(feature = "cap-serialization")]
mod molecule_transfer;
#[cfg(feature = "cap-fingerprints")]
mod morgan_calls;
#[cfg(feature = "cap-fingerprints")]
mod morgan_configuration;
#[cfg(any(feature = "cap-fingerprints", feature = "cap-descriptors"))]
mod morgan_errors;
#[cfg(feature = "cap-fingerprints")]
mod morgan_reusable;
#[cfg(feature = "cap-smiles")]
mod notation;
mod operation_errors;
mod operation_metadata;
#[cfg(feature = "cap-search")]
mod pains;
#[cfg(feature = "cap-fingerprints")]
mod pair_torsion;
mod parameters;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod parser_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod path_errors;
#[cfg(feature = "cap-fingerprints")]
mod path_fingerprints;
#[cfg(feature = "cap-fingerprints")]
mod pattern;
#[cfg(feature = "cap-io")]
mod pdb_flags;
#[cfg(feature = "cap-bio")]
mod pdb_read_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod periodic_errors;
#[cfg(feature = "cap-forcefields")]
mod persistent_forcefields;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod potential_stereo_errors;
mod property_errors;
mod property_values;
#[cfg(feature = "cap-bio")]
mod protein;
#[cfg(all(feature = "cap-bio", feature = "cap-serialization"))]
mod protein_transfer;
#[cfg(feature = "cap-descriptors")]
mod qed;
#[cfg(feature = "cap-search")]
mod query_calls;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-forcefields",
    feature = "cap-descriptors",
    feature = "cap-depict",
    feature = "cap-standardization"
))]
mod query_compile_error;
mod query_errors;
#[cfg(feature = "cap-search")]
mod query_matches;
mod query_model_errors;
mod query_values;
#[cfg(feature = "cap-reaction")]
mod reaction;
#[cfg(feature = "cap-reaction")]
mod reaction_calls;
#[cfg(any(feature = "cap-reaction", feature = "cap-standardization"))]
mod reaction_errors;
#[cfg(any(
    feature = "cap-reaction",
    feature = "cap-fragmentation",
    feature = "cap-standardization"
))]
mod reaction_execution_errors;
#[cfg(any(
    feature = "cap-reaction",
    feature = "cap-fragmentation",
    feature = "cap-standardization"
))]
mod reaction_validation_errors;
#[cfg(any(
    feature = "cap-reaction",
    feature = "cap-fragmentation",
    feature = "cap-standardization"
))]
mod reaction_validation_values;
#[cfg(feature = "cap-reaction")]
mod reaction_values;
#[cfg(feature = "cap-bio")]
mod residue_values;
#[cfg(feature = "cap-resonance")]
mod resonance;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod ring_errors;
#[cfg(feature = "cap-sanitize")]
mod sanitize;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod sanitize_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod sanitize_leaf_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod sanitize_support_errors;
#[cfg(feature = "cap-hashing")]
mod scaffold_errors;
#[cfg(feature = "cap-io")]
mod sdf_errors;
#[cfg(feature = "cap-io")]
mod sdf_records;
#[cfg(feature = "cap-search")]
mod search_callbacks;
#[cfg(any(
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-descriptors"
))]
mod smarts_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-search",
    feature = "cap-fingerprints",
    feature = "cap-forcefields",
    feature = "cap-descriptors",
    feature = "cap-depict",
    feature = "cap-standardization"
))]
mod smarts_parse_errors;
#[cfg(any(feature = "cap-smiles", feature = "cap-standardization"))]
mod smiles_errors;
#[cfg(any(
    feature = "cap-fragmentation",
    feature = "cap-smiles",
    feature = "cap-standardization",
    feature = "cap-stereoisomers",
    feature = "cap-descriptors",
    feature = "cap-fingerprints",
    feature = "cap-conformer"
))]
mod smiles_parse_errors;
#[cfg(any(
    feature = "cap-fragmentation",
    feature = "cap-smiles",
    feature = "cap-standardization",
    feature = "cap-stereoisomers",
    feature = "cap-descriptors",
    feature = "cap-fingerprints",
    feature = "cap-conformer"
))]
mod smiles_stereo_errors;
#[cfg(feature = "cap-fingerprints")]
mod sparse_fingerprints;
#[cfg(feature = "cap-standardization")]
mod standardization;
#[cfg(feature = "cap-standardization")]
mod standardization_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod stereo_errors;
mod stereo_groups;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod stereo_order_errors;
mod stereo_reads;
#[cfg(feature = "cap-stereoisomers")]
mod stereoisomers;
mod storage;
#[cfg(feature = "cap-tautomer")]
mod tautomer_callbacks;
#[cfg(feature = "cap-tautomer")]
mod tautomer_calls;
#[cfg(feature = "cap-tautomer")]
mod tautomer_catalog;
#[cfg(feature = "cap-tautomer")]
mod tautomer_errors;
#[cfg(feature = "cap-tautomer")]
mod tautomer_score;
mod topology_errors;
mod topology_values;
#[cfg(feature = "cap-fingerprints")]
mod torsion_path;
#[cfg(feature = "cap-fingerprints")]
mod torsion_reusable;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod transform_errors;
#[cfg(any(feature = "cap-forcefields", feature = "cap-stereoisomers"))]
mod uff_errors;
mod valence_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-hydrogens",
    feature = "cap-depict",
    feature = "cap-descriptors",
    feature = "cap-forcefields",
    feature = "cap-hashing",
    feature = "cap-inchi",
    feature = "cap-io",
    feature = "cap-matrices",
    feature = "cap-transforms",
    feature = "cap-smiles",
    feature = "cap-valence",
    feature = "cap-radicals",
    feature = "cap-rings",
    feature = "cap-stereo",
    feature = "cap-kekulize",
    feature = "cap-aromaticity",
    feature = "cap-sanitize",
))]
mod wedge_errors;
#[cfg(any(
    feature = "cap-alignment",
    feature = "cap-stereoisomers",
    feature = "cap-fingerprints",
    feature = "cap-descriptors"
))]
mod worker_errors;
#[cfg(feature = "cap-io")]
mod xyz_errors;

// The field list and field types come from the native declaration, not a JS list.
#[cfg(feature = "cap-rings")]
ck::__ck_configuration_RingSearchParams!(crate::project_parameters, ck::RingSearchParams, {}, {
    RingSearchParams
});
#[cfg(feature = "cap-smiles")]
ck::__ck_configuration_SmilesParseParams!(crate::project_parameters, ck::SmilesParseParams, {}, {
    SmilesParseParams
});
#[cfg(feature = "cap-smiles")]
ck::__ck_configuration_SmilesWriteParams!(crate::project_parameters, ck::SmilesWriteParams, {}, {
    SmilesWriteParams
});
#[cfg(feature = "cap-smiles")]
ck::__ck_configuration_RandomSmilesWriteParams!(
    crate::project_parameters,
    ck::RandomSmilesWriteParams,
    {},
    { RandomSmilesWriteParams }
);
#[cfg(feature = "cap-smiles")]
ck::__ck_configuration_FragmentSmilesWriteParams!(
    crate::project_parameters,
    ck::FragmentSmilesWriteParams,
    {},
    { FragmentSmilesWriteParams }
);

#[wasm_bindgen]
pub struct Molecule(Option<ck::Molecule>);

impl From<ck::Molecule> for Molecule {
    fn from(value: ck::Molecule) -> Self {
        Self(Some(value))
    }
}
struct MoleculeEdit<'a> {
    slot: &'a mut Option<ck::Molecule>,
    value: ck::Molecule,
}
impl MoleculeEdit<'_> {
    fn apply<E>(self, call: impl FnOnce(ck::Molecule) -> Result<ck::Molecule, E>) -> Result<(), E> {
        self.run(|mol| call(mol).map(|next| (next, ())))
    }
    fn run<T, E>(
        self,
        call: impl FnOnce(ck::Molecule) -> Result<(ck::Molecule, T), E>,
    ) -> Result<T, E> {
        let (value, result) = call(self.value)?;
        *self.slot = Some(value);
        Ok(result)
    }
}
impl Molecule {
    fn unavailable() -> JsValue {
        js_sys::ReferenceError::new(
            "Molecule is no longer available after a failed in-place operation",
        )
        .into()
    }
    fn native(&self) -> Result<&ck::Molecule, JsValue> {
        self.0.as_ref().ok_or_else(Self::unavailable)
    }
    fn edit(&mut self) -> Result<MoleculeEdit<'_>, JsValue> {
        let value = self.0.take().ok_or_else(Self::unavailable)?;
        Ok(MoleculeEdit {
            slot: &mut self.0,
            value,
        })
    }
}
crate::fields::value_field!(
    ck::Molecule,
    Molecule,
    MoleculeInput,
    "Molecule",
    Molecule::from,
    |value| value.native()?
);
crate::fields::value_array!(ck::Molecule, Molecules, "ReadonlyArray<Molecule>");
crate::fields::optional_value_array!(
    ck::Molecule,
    Molecule,
    MoleculeArray,
    "ReadonlyArray<Molecule | null | undefined>",
    Molecule::from
);

#[cfg(feature = "cap-smiles")]
#[wasm_bindgen(js_name = molFromSmiles)]
pub fn mol_from_smiles(
    smiles: Ts<input::TextInput>,
    params: Option<SmilesParseParamsInput>,
) -> Result<Molecule, JsValue> {
    Molecule::from_smiles(smiles, params)
}

#[wasm_bindgen]
impl Molecule {
    #[cfg(not(feature = "cap-smiles"))]
    #[wasm_bindgen(constructor)]
    pub fn new() -> Molecule {
        Self::from(ck::Molecule::new())
    }

    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(constructor)]
    pub fn new(smiles: Ts<input::TextInput>) -> Result<Molecule, JsValue> {
        let smiles = input::read::<String>(smiles)?;
        ck::Molecule::from_smiles(&smiles)
            .map(Self::from)
            .map_err(smiles_errors::SmilesError::from_rust)
    }

    pub fn copy(&self) -> Result<Molecule, JsValue> {
        Ok(Self::from(self.native()?.copy()))
    }

    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = fromSmiles)]
    pub fn from_smiles(
        smiles: Ts<input::TextInput>,
        params: Option<SmilesParseParamsInput>,
    ) -> Result<Molecule, JsValue> {
        let smiles = input::read::<String>(smiles)?;
        SmilesParseParams::with_input(params.as_ref(), |params| {
            ck::Molecule::from_smiles_with_params(&smiles, params)
                .map(Self::from)
                .map_err(smiles_errors::SmilesError::from_rust)
        })
    }

    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = toSmiles)]
    pub fn to_smiles(&self, params: Option<SmilesWriteParamsInput>) -> Result<String, JsValue> {
        let native_mol = self.native()?;

        SmilesWriteParams::with_input(params.as_ref(), |params| {
            native_mol
                .to_smiles_with_params(params)
                .map_err(smiles_errors::SmilesWriteError::from_rust)
                .and_then(|text| property_errors::text(&text))
        })
    }

    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = toFragmentSmiles)]
    pub fn to_fragment_smiles(
        &self,
        params: FragmentSmilesWriteParamsInput,
    ) -> Result<String, JsValue> {
        let native_mol = self.native()?;

        FragmentSmilesWriteParams::with_input(Some(&params), |params| {
            native_mol
                .to_fragment_smiles_with_params(params)
                .map_err(smiles_errors::SmilesWriteError::from_rust)
                .and_then(|text| property_errors::text(&text))
        })
    }

    #[wasm_bindgen(getter, js_name = numAtoms)]
    pub fn num_atoms(&self) -> Result<usize, JsValue> {
        Ok(self.native()?.num_atoms())
    }

    #[wasm_bindgen(getter, js_name = numBonds)]
    pub fn num_bonds(&self) -> Result<usize, JsValue> {
        Ok(self.native()?.num_bonds())
    }

    pub fn atom(
        &self,
        index: Ts<input::IndexInput>,
    ) -> Result<Option<atoms::MoleculeAtom>, JsValue> {
        let native_mol = self.native()?;

        let index = input::read::<usize>(index)?;
        Ok(native_mol
            .atom(ck::AtomId::new(index))
            .map(atoms::MoleculeAtom))
    }

    /// Return an independent Uint8Array of atomic numbers in atom-index order.
    /// No atom handles are created; dummy atoms are zero. No free() is needed.
    #[wasm_bindgen(js_name = atomicNumbers)]
    pub fn atomic_numbers(&self) -> Result<Vec<u8>, JsValue> {
        Ok(self.native()?.atomic_numbers())
    }

    #[wasm_bindgen(getter)]
    pub fn atoms(&self) -> Result<Vec<atoms::MoleculeAtom>, JsValue> {
        Ok(self
            .native()?
            .atoms()
            .into_iter()
            .map(atoms::MoleculeAtom)
            .collect())
    }

    pub fn bond(&self, index: Ts<input::IndexInput>) -> Result<Option<atoms::Bond>, JsValue> {
        let native_mol = self.native()?;

        let index = input::read::<usize>(index)?;
        Ok(native_mol
            .bond(ck::BondId::new(index))
            .cloned()
            .map(atoms::Bond))
    }

    #[wasm_bindgen(getter)]
    pub fn bonds(&self) -> Result<Vec<atoms::Bond>, JsValue> {
        Ok(self
            .native()?
            .bonds()
            .iter()
            .cloned()
            .map(atoms::Bond)
            .collect())
    }

    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = toRandomSmiles)]
    pub fn to_random_smiles(
        &self,
        count: Ts<input::U32Input>,
        seed: Ts<input::U32Input>,
        params: Option<RandomSmilesWriteParamsInput>,
    ) -> Result<Vec<String>, JsValue> {
        let native_mol = self.native()?;

        let count = input::read::<u32>(count)?;
        let seed = input::read::<u32>(seed)?;
        RandomSmilesWriteParams::with_input(params.as_ref(), |params| {
            native_mol
                .to_random_smiles_with_params(count, seed, params)
                .map_err(smiles_errors::SmilesWriteError::from_rust)?
                .iter()
                .map(property_errors::text)
                .collect()
        })
    }

    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = toCxSmiles)]
    pub fn to_cx_smiles(
        &self,
        params: Option<notation::CxSmilesWriteParamsInput>,
    ) -> Result<String, JsValue> {
        let native_mol = self.native()?;

        notation::CxSmilesWriteParams::with_input(params.as_ref(), |params| {
            native_mol
                .to_cx_smiles_with_params(params)
                .map_err(smiles_errors::SmilesWriteError::from_rust)
                .and_then(|text| property_errors::text(&text))
        })
    }

    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = toFragmentCxSmiles)]
    pub fn to_fragment_cx_smiles(
        &self,
        params: notation::FragmentCxSmilesWriteParamsInput,
    ) -> Result<String, JsValue> {
        let native_mol = self.native()?;

        notation::FragmentCxSmilesWriteParams::with_input(Some(&params), |params| {
            native_mol
                .to_fragment_cx_smiles_with_params(params)
                .map_err(smiles_errors::SmilesWriteError::from_rust)
                .and_then(|text| property_errors::text(&text))
        })
    }

    #[cfg(feature = "cap-descriptors")]
    #[wasm_bindgen(js_name = numRings)]
    pub fn num_rings(&self) -> Result<u32, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .num_rings()
            .map_err(descriptor_errors::DescriptorReadError::from_rust)
    }

    /// Protocol probe: deliver an independently owned COW snapshot, not a borrow.
    #[cfg(feature = "protocol-tests")]
    pub fn inspect(&self, callback: &InspectCallback) -> Result<bool, JsValue> {
        let value = callback.call1(&JsValue::UNDEFINED, &JsValue::from(self.copy()?))?;
        input::read::<bool>(Ts::new_unchecked(value))
    }
}

#[cfg(feature = "protocol-tests")]
#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(extends = js_sys::Function, typescript_type = "((molecule: Molecule) => boolean)")]
    pub type InspectCallback;

}

#[cfg(feature = "protocol-tests")]
mod protocol_samples;
#[cfg(feature = "protocol-tests")]
pub use protocol_samples::{
    __configuration_ProtocolNested, __configuration_ProtocolSelection, ProtocolNested,
    ProtocolSelection,
};
#[wasm_bindgen]
impl Molecule {
    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = toSmilesWithParams)]
    pub fn to_smiles_with_params(&self, params: SmilesWriteParamsInput) -> Result<String, JsValue> {
        self.to_smiles(Some(params))
    }
    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name=toCxSmilesWithParams)]
    pub fn to_cx_smiles_with_params(
        &self,
        params: notation::CxSmilesWriteParamsInput,
    ) -> Result<String, JsValue> {
        self.to_cx_smiles(Some(params))
    }
    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name=toFragmentSmilesWithParams)]
    pub fn to_fragment_smiles_with_params(
        &self,
        params: FragmentSmilesWriteParamsInput,
    ) -> Result<String, JsValue> {
        self.to_fragment_smiles(params)
    }
    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name=toFragmentCxSmilesWithParams)]
    pub fn to_fragment_cx_smiles_with_params(
        &self,
        params: notation::FragmentCxSmilesWriteParamsInput,
    ) -> Result<String, JsValue> {
        self.to_fragment_cx_smiles(params)
    }
    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = toRandomSmilesWithParams)]
    pub fn to_random_smiles_with_params(
        &self,
        count: Ts<input::U32Input>,
        seed: Ts<input::U32Input>,
        params: RandomSmilesWriteParamsInput,
    ) -> Result<Vec<String>, JsValue> {
        self.to_random_smiles(count, seed, Some(params))
    }
    #[cfg(feature = "cap-smiles")]
    #[wasm_bindgen(js_name = fromSmilesWithParams)]
    pub fn from_smiles_with_params(
        smiles: Ts<input::TextInput>,
        params: SmilesParseParamsInput,
    ) -> Result<Molecule, JsValue> {
        Self::from_smiles(smiles, Some(params))
    }
}
