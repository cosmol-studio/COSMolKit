//! Detached 3D perception for RDKit 2026.09.3, revision 2b54009e0b381fa12447402412dd0701d16f8138.
//! Source paths in this module start at Code/GraphMol/.

use cosmolkit_model::{Conformer3D, MoleculeProperties, MoleculePropertyError, TopologyBlock};

use crate::{
    AtropisomerConformer, DoubleBondStereoError, LegacyStereoError, RingFindingError, RingInfo,
    StereoError, StructureTagParams, ValenceAssignment, ValenceError,
    assign_legacy_stereochemistry_with_conformer, set_double_bond_neighbor_directions,
    structure_tags::assign_selected_chiral_tags,
    symmetrized_sssr,
    valence::{source_atom_needs_cache_update, update_source_property_cache},
};

#[derive(Debug, thiserror::Error)]
pub enum StereoFrom3DError {
    #[error("Bad Conformer Id")]
    ConformerNotFound { requested: i32 },
    #[error(transparent)]
    Valence(#[from] ValenceError),
    #[error(transparent)]
    Rings(#[from] RingFindingError),
    #[error(transparent)]
    BondDirections(#[from] DoubleBondStereoError),
    #[error(transparent)]
    Tags(#[from] StereoError),
    #[error(transparent)]
    Legacy(#[from] LegacyStereoError),
    #[error(transparent)]
    Property(#[from] MoleculePropertyError),
}

fn refresh_if_stale(topology: &mut TopologyBlock) -> Result<bool, ValenceError> {
    // ROMol.cpp 627–635, Atom.cpp 762–765.
    // RDKit✔️✔️: bool ROMol::needsUpdatePropertyCache() const {
    // RDKit✔️✔️:   for (const auto atom : atoms()) {
    // RDKit✔️✔️:     if (atom->needsUpdatePropertyCache()) {
    // RDKit✔️✔️:       return true;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   // there is no test for bonds yet since they do not obtain a valence property
    // RDKit✔️✔️:   return false;
    // RDKit✔️✔️: }
    // RDKit✔️✔️: bool Atom::needsUpdatePropertyCache() const {
    // RDKit✔️✔️:   return !(this->d_explicitValence >= 0 &&
    // RDKit✔️✔️:            (this->df_noImplicit || this->d_implicitValence >= 0));
    // RDKit✔️✔️: }
    if !topology.atoms.iter().any(source_atom_needs_cache_update) {
        return Ok(false);
    }
    update_source_property_cache(topology, false)?;
    Ok(true)
}

/// Perceive stereochemistry from a selected member of the original conformer
/// sequence. The caller supplies all three-coordinate rows in insertion order,
/// including any rows marked non-3D. Both detached carriers belong to the
/// working molecule and may contain intermediate writes on a fatal error.
#[doc(hidden)]
pub fn assign_stereochemistry_from_3d(
    mut topology: TopologyBlock,
    conformers: &[Conformer3D],
    properties: &mut MoleculeProperties,
    rings: &mut Option<RingInfo>,
    params: &StructureTagParams,
) -> Result<TopologyBlock, StereoFrom3DError> {
    // Wrap/MolOps.cpp 2385–2389. StructureTagParams supplies these defaults.
    // RDKit✔️✔️:     python::def("AssignStereochemistryFrom3D",
    // RDKit✔️✔️:                 MolOps::assignStereochemistryFrom3D,
    // RDKit✔️✔️:                 (python::arg("mol"), python::arg("confId") = -1,
    // RDKit✔️✔️:                  python::arg("replaceExistingTags") = true),
    // RDKit✔️✔️:                 docString.c_str());
    // Chirality.cpp 3783–3798, ROMol.h 764–766, ROMol.cpp 643–667.
    // RDKit✔️✔️: void assignStereochemistryFrom3D(ROMol &mol, int confId,
    // RDKit✔️✔️:                                  bool replaceExistingTags) {
    // RDKit✔️✔️:   if (!mol.getNumConformers() || !mol.getConformer(confId).is3D()) {
    // RDKit✔️✔️:     return;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   inline unsigned int getNumConformers() const {
    // RDKit✔️✔️:     return rdcast<unsigned int>(d_confs.size());
    // RDKit✔️✔️:   }
    // RDKit✔️✔️: const Conformer &ROMol::getConformer(int id) const {
    // RDKit✔️✔️:   // make sure we have more than one conformation
    // RDKit✔️✔️:   if (d_confs.size() == 0) {
    // RDKit✔️✔️:     throw ConformerException("No conformations available on the molecule");
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   if (id < 0) {
    // RDKit✔️✔️:     return *(d_confs.front());
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   auto cid = (unsigned int)id;
    // RDKit✔️✔️:   for (auto conf : d_confs) {
    // RDKit✔️✔️:     if (conf->getId() == cid) {
    // RDKit✔️✔️:       return *conf;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   // we did not find a conformation with the specified ID
    // RDKit✔️✔️:   std::string mesg = "Can't find conformation with ID: ";
    // RDKit✔️✔️:   mesg += id;
    // RDKit✔️✔️:   throw ConformerException(mesg);
    // RDKit✔️✔️: }
    // RDKit✔️✔️:
    // RDKit✔️✔️: Conformer &ROMol::getConformer(int id) {
    // RDKit✔️✔️:   return const_cast<Conformer &>(
    // RDKit✔️✔️:       static_cast<const ROMol *>(this)->getConformer(id));
    // RDKit✔️✔️: }
    // RDKit✔️✔️:   inline unsigned int getId() const { return d_id; }
    // RDKit✔️✔️:   inline bool is3D() const { return df_is3D; }
    // Wrap/rdchem.cpp 57–59.
    // RDKit✔️✔️: void rdExceptionTranslator(RDKit::ConformerException const &) {
    // RDKit✔️✔️:   PyErr_SetString(PyExc_ValueError, "Bad Conformer Id");
    // RDKit✔️✔️: }
    // No operation below changes the conformer list. Keep both references
    // across the helper calls, preserving the first match even for repeated
    // IDs. One linear search, no coordinate copies or new index.
    let Some(first) = conformers.first() else {
        return Ok(topology);
    };
    let selected = if params.conformer_id < 0 {
        first
    } else {
        conformers
            .iter()
            .find(|c| c.id() == params.conformer_id as usize)
            .ok_or(StereoFrom3DError::ConformerNotFound {
                requested: params.conformer_id,
            })?
    };
    if !selected.is_3d() {
        return Ok(topology);
    }
    // RDKit✔️✔️:   if (mol.needsUpdatePropertyCache()) {
    // RDKit✔️✔️:     mol.updatePropertyCache(false);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   detectBondStereochemistry(mol, confId);
    refresh_if_stale(&mut topology)?;
    // Chirality.cpp 3701–3707 and 3611–3613. double_stereo.rs owns the
    // candidate inventory, ordering, dihedrals and all neighbor updates.
    // RDKit✔️✔️: void detectBondStereochemistry(ROMol &mol, int confId) {
    // RDKit✔️✔️:   if (!mol.getNumConformers()) {
    // RDKit✔️✔️:     return;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   const Conformer &conf = mol.getConformer(confId);
    // RDKit✔️✔️:   setDoubleBondNeighborDirections(mol, &conf);
    // RDKit✔️✔️: }
    // RDKit✔️✔️:   if (!mol.getRingInfo()->isSymmSssr()) {
    // RDKit✔️✔️:     RDKit::MolOps::symmetrizeSSSR(mol);
    // RDKit✔️✔️:   }
    let ring_state = match rings {
        Some(state) if state.is_symm_sssr() => state,
        other => other.insert(symmetrized_sssr(&topology, &Default::default())?),
    };
    let directions = set_double_bond_neighbor_directions(topology, ring_state, Some(selected))?;
    topology = directions.topology;
    // Chirality.cpp 929. The direction kernel reports the property write
    // separately from its topology. It already received SymmSSSR above.
    // RDKit✔️✔️:     mol.setProp("_needsDetectBondStereo", 1);
    if directions.needs_detect_bond_stereo {
        properties.set_prop("_needsDetectBondStereo", 1_i32)?;
    }
    // RDKit✔️❌:   assignChiralTypesFrom3D(mol, confId, replaceExistingTags);
    // Chirality.cpp 3408–3425. The same borrowed conformer passed both
    // guards above. The remaining geometry body is in structure_tags.rs.
    // RDKit✔️✔️: void assignChiralTypesFrom3D(ROMol &mol, int confId, bool replaceExistingTags) {
    // RDKit✔️✔️:   const double ZERO_VOLUME_TOL = 0.1;
    // RDKit✔️✔️:   if (!mol.getNumConformers()) {
    // RDKit✔️✔️:     return;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   const Conformer &conf = mol.getConformer(confId);
    // RDKit✔️✔️:   if (!conf.is3D()) {
    // RDKit✔️✔️:     return;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   // if the molecule already has stereochemistry
    // RDKit✔️✔️:   // perceived, remove the flags that indicate
    // RDKit✔️✔️:   // this... what we're about to do will require
    // RDKit✔️✔️:   // that we go again.
    // RDKit✔️✔️:   if (mol.hasProp(common_properties::_StereochemDone)) {
    // RDKit✔️✔️:     mol.clearProp(common_properties::_StereochemDone);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    if properties.prop("_StereochemDone").is_some() {
        properties.clear_prop("_StereochemDone")?;
    }
    // The detached owners consume two dense signed valence columns. Compared
    // with direct RDKit field reads this costs two additional O(V) buffers,
    // reused for the final assignment unless the atom cache needed refresh.
    let mut valence = ValenceAssignment::from_source_atoms(&topology.atoms);
    let cache_updated = assign_selected_chiral_tags(
        &mut topology,
        selected,
        &valence,
        params.replace_existing_tags,
    )?;

    // RDKit✔️✔️:   bool force = true;
    // RDKit✔️✔️:   bool flagPossibleStereoCenters = true;
    // RDKit✔️✔️:   assignStereochemistry(mol, replaceExistingTags, force,
    // RDKit✔️✔️:                         flagPossibleStereoCenters);
    // RDKit✔️✔️: }
    // Chirality.cpp 2922–2938. Force bypasses the done flag even when
    // existing tags are retained. The pinned default profile in Chirality.h
    // 39–40 selects the legacy owner. The alternate global mode is outside
    // this detached reader's reference profile.
    // RDKit✔️✔️: void assignStereochemistry(ROMol &mol, bool cleanIt, bool force,
    // RDKit✔️✔️:                            bool flagPossibleStereoCenters) {
    // RDKit✔️✔️:   if (!force && mol.hasProp(common_properties::_StereochemDone)) {
    // RDKit✔️✔️:     return;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   if (mol.needsUpdatePropertyCache()) {
    // RDKit✔️✔️:     mol.updatePropertyCache(false);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit❌❌:   if (!Chirality::getUseLegacyStereoPerception()) {
    // RDKit❌❌:     Chirality::stereoPerception(mol, cleanIt, flagPossibleStereoCenters);
    // RDKit✔️✔️:   } else {
    // RDKit✔️✔️:     Chirality::legacyStereoPerception(mol, cleanIt, flagPossibleStereoCenters);
    // RDKit✔️✔️:   }
    if refresh_if_stale(&mut topology)? || cache_updated {
        valence = ValenceAssignment::from_source_atoms(&topology.atoms);
    }
    // Chirality.cpp 2296–2298, 2265–2268. The post-sanitization call
    // resolves the default conformer independently of the geometry selector.
    // RDKit✔️✔️: void legacyStereoPerception(ROMol &mol, bool cleanIt,
    // RDKit✔️✔️:                             bool flagPossibleStereoCenters) {
    // RDKit✔️✔️:   mol.clearProp("_needsDetectBondStereo");
    // RDKit✔️✔️: void detectAtropisomersPostSanitization(ROMol &mol, bool cleanIt) {
    // RDKit✔️✔️:   const Conformer *conf =
    // RDKit✔️✔️:       mol.getNumConformers() ? &mol.getConformer() : nullptr;
    // RDKit✔️✔️:   Atropisomers::detectAtropisomerChirality(mol, conf, cleanIt);
    properties.clear_prop("_needsDetectBondStereo")?;
    let result = assign_legacy_stereochemistry_with_conformer(
        topology,
        &valence,
        ring_state,
        None,
        Some(AtropisomerConformer::ThreeD(first)),
        params.replace_existing_tags,
        true,
    )?;
    // Atom cache edits are already stored on the returned atoms. A detached
    // ring replacement, when present, supersedes the input carrier.
    if let Some(update) = result.ring_update {
        *ring_state = update;
    }
    // RDKit✔️✔️:   mol.setProp(common_properties::_StereochemDone, 1, true);
    // RDKit✔️✔️: }
    properties.set_computed_prop("_StereochemDone", 1_i32)?;
    Ok(result.topology)
}
