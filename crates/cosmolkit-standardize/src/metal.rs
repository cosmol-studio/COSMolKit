//! Default RDKit metal disconnection over detached molecule data.
//!
//! Source: RDKit Release_2026_09_3 `Code/GraphMol/MolStandardize/Metal.cpp`
//! and `Metal.h` (BSD-3-Clause, copyright 2018–2021 Susan H. Leung
//! and other RDKit contributors).

use std::{collections::BTreeMap, sync::OnceLock};

use cosmolkit_core::{
    RingInfo, ValenceAssignment, ValenceError, bond_type_as_double,
    cached_total_valence_from_assignment, rdkit_valence_list, update_source_atom_cache,
};
use cosmolkit_model::{
    Atom, AtomId, BondId, BondOrder, CoordinateBlock, PropertyValueError, TopologyBlock,
    TopologyEditError, TopologyMapping, remove_source_bond, source_bond_between_atoms,
};
use cosmolkit_search::{
    CompiledQuery, QueryCompileError, SearchTarget, SmartsParseError, SmartsParseParams,
    SubstructMatchError, SubstructMatchParams, build_query_match_context, parse_smarts,
    try_get_substruct_atom_matches_with_compiled_query_and_context,
};

const METAL_NOF_SMARTS: &str = "[Li,Na,K,Rb,Cs,Fr,Be,Mg,Ca,Sr,Ba,Ra,Sc,Ti,V,Cr,Mn,Fe,Co,Ni,Cu,Zn,Al,Ga,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,In,Sn,Hf,Ta,W,Re,Os,Ir,Pt,Au,Hg,Tl,Pb,Bi]~[#7,#8,F]";
const METAL_NON_SMARTS: &str = "[Al,Sc,Ti,V,Cr,Mn,Fe,Co,Ni,Cu,Zn,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,Hf,Ta,W,Re,Os,Ir,Pt,Au]~[B,C,Si,P,As,Sb,S,Se,Te,Cl,Br,I,At]";

/// The failed metal-disconnection step, including its indexed chemistry cause.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum MetalDisconnectionError {
    #[error("could not parse default metal rule {rule}: {source}")]
    ParseRule {
        rule: &'static str,
        source: SmartsParseError,
    },
    #[error("could not compile default metal rule {rule}: {source}")]
    CompileRule {
        rule: &'static str,
        source: QueryCompileError,
    },
    #[error("could not match default metal rule {rule}: {source}")]
    MatchRule {
        rule: &'static str,
        source: SubstructMatchError,
    },
    #[error("metal bond lookup or removal failed: {0}")]
    TopologyEdit(#[from] TopologyEditError),
    #[error("SubstanceGroup property could not be read as an unsigned integer: {0}")]
    PropertyValue(PropertyValueError),
    #[error(
        "default metal rule {rule} returned a mapping with {actual} atoms, expected {expected}"
    )]
    InvalidMatch {
        rule: &'static str,
        actual: usize,
        expected: usize,
    },
    #[error("matched metal-ligand pair {metal}-{ligand} has no bond")]
    MissingMatchedBond { metal: AtomId, ligand: AtomId },
    #[error("valence assignment field {field} has {actual} rows, expected {expected}")]
    ValenceAssignmentLength {
        field: &'static str,
        actual: usize,
        expected: usize,
    },
    #[error("{0}")]
    Valence(#[from] ValenceError),
    #[error("metal atom {atom} has no periodic-table valence list")]
    MissingMetalValenceList { atom: AtomId },
}

/// A completed source attempt and the indexed topology mapping it reached.
///
/// A strict property-cache failure remains in `result`; graph edits, changed
/// formal charges, radical state, and source cache fields before that failure
/// remain on the caller-owned detached blocks.
#[derive(Debug, Clone, PartialEq)]
pub struct MetalDisconnectionOutcome {
    pub mapping: TopologyMapping,
    /// Whether `removeBond` reached its source ring-reset point at least once.
    pub rings_invalidated: bool,
    pub result: Result<(), MetalDisconnectionError>,
}

struct MetalRule {
    name: &'static str,
    query: CompiledQuery,
}

impl MetalRule {
    fn compile(name: &'static str, smarts: &str) -> Result<Self, MetalDisconnectionError> {
        let parsed = parse_smarts(smarts, &SmartsParseParams::default())
            .map_err(|source| MetalDisconnectionError::ParseRule { rule: name, source })?;
        let query = CompiledQuery::compile(parsed)
            .map_err(|source| MetalDisconnectionError::CompileRule { rule: name, source })?;
        Ok(Self { name, query })
    }

    fn mappings(
        &self,
        topology: &TopologyBlock,
        coordinates: &CoordinateBlock,
        rings: Option<&RingInfo>,
        valence: Option<&ValenceAssignment>,
    ) -> Result<Vec<Vec<usize>>, MetalDisconnectionError> {
        let target = SearchTarget::new(
            topology,
            coordinates,
            &topology.stereo_groups,
            rings,
            valence,
        );
        let context = build_query_match_context(&target);
        try_get_substruct_atom_matches_with_compiled_query_and_context(
            &target,
            &self.query,
            &SubstructMatchParams::default(),
            &context,
        )
        .map_err(|source| MetalDisconnectionError::MatchRule {
            rule: self.name,
            source,
        })
    }
}

struct MetalRules {
    metal_nof: MetalRule,
    metal_non: MetalRule,
}

impl MetalRules {
    fn builtin() -> Result<&'static Self, MetalDisconnectionError> {
        // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Metal.cpp :: MetalDisconnector::MetalDisconnector
        // RDKit❗✔️: MetalDisconnector::MetalDisconnector(const MetalDisconnectorOptions &options)
        // RDKit❗✔️:     : dp_metal_nof(
        // RDKit❗✔️:           SmartsToMol("[Li,Na,K,Rb,Cs,Fr,Be,Mg,Ca,Sr,Ba,Ra,Sc,Ti,V,Cr,Mn,Fe,Co,"
        // RDKit❗✔️:                       "Ni,Cu,Zn,Al,Ga,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,In,Sn,Hf,Ta,"
        // RDKit❗✔️:                       "W,Re,Os,Ir,Pt,Au,Hg,Tl,Pb,Bi]~[#7,#8,F]")),
        // RDKit❗✔️:       d_options(options) {
        // RDKit❌❌:   BOOST_LOG(rdInfoLog) << "Initializing MetalDisconnector\n";
        // RDKit❗✔️:   std::string metalList =
        // RDKit❗✔️:       "Al,Sc,Ti,V,Cr,Mn,Fe,Co,Ni,Cu,Zn,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,Hf,Ta,"
        // RDKit❗✔️:       "W,Re,Os,Ir,Pt,Au]~";
        // RDKit❗✔️:   std::string nonMetalList = "Si,P,As,Sb,S,Se,Te,Cl,Br,I,At]";
        // RDKit❌❌:   if (d_options.splitGrignards) {
        // RDKit❌❌:     metalList = "[Li,Na,Mg,K," + metalList;
        // RDKit❗✔️:   } else {
        // RDKit❗✔️:     metalList = "[" + metalList;
        // RDKit❗✔️:   }
        // RDKit❌❌:   if (d_options.splitAromaticC) {
        // RDKit❌❌:     nonMetalList = "[B,#6," + nonMetalList;
        // RDKit❗✔️:   } else {
        // RDKit❗✔️:     nonMetalList = "[B,C," + nonMetalList;
        // RDKit❗✔️:   }
        // RDKit❗✔️:   std::string metal_non_smt = metalList + nonMetalList;
        // RDKit❗✔️:   dp_metal_non.reset(RDKit::SmartsToMol(metal_non_smt));
        // RDKit❌❌:   std::string metalDummySmt = metalList + "[*]";
        // RDKit❌❌:   dp_metalDummy.reset(RDKit::SmartsToMol(metalDummySmt));
        // RDKit❗✔️: };
        // END RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Metal.cpp :: MetalDisconnector::MetalDisconnector
        // Defaults are fixed here: splitGrignards=false and splitAromaticC=false.
        // The haptic-dummy query and all configurable-option behavior are outside
        // this detached default-only contract.
        static RULES: OnceLock<Result<MetalRules, MetalDisconnectionError>> = OnceLock::new();
        RULES
            .get_or_init(|| {
                Ok(Self {
                    metal_nof: MetalRule::compile("metal-nof", METAL_NOF_SMARTS)?,
                    metal_non: MetalRule::compile("metal-non", METAL_NON_SMARTS)?,
                })
            })
            .as_ref()
            .map_err(Clone::clone)
    }
}

#[derive(Default)]
struct NonMetal {
    cut_bonds: i32,
    bound_metal_indices: Vec<usize>,
}

/// Disconnect the pinned RDKit default metal rules on detached molecule data.
///
/// The two query catalogs execute in source order. This function does not
/// initialize or refresh any valence cache before a source getter reads it.
/// Ring information is consumed only by matching. Actual cuts set
/// `rings_invalidated` and appear as removed rows in the returned mapping.
pub fn disconnect_metals(
    topology: &mut impl cosmolkit_model::EditBlock<TopologyBlock>,
    coordinates: &CoordinateBlock,
    rings: Option<&RingInfo>,
    valence: &mut Option<ValenceAssignment>,
) -> MetalDisconnectionOutcome {
    let atom_count = topology.read().atoms.len();
    let bond_count = topology.read().bonds.len();
    let mut retained_bonds: Vec<_> = (0..bond_count).map(BondId::new).collect();
    let mut rings_invalidated = false;
    let result = disconnect_default_bonds(
        topology,
        coordinates,
        rings,
        valence,
        &mut retained_bonds,
        &mut rings_invalidated,
    );
    MetalDisconnectionOutcome {
        mapping: topology_mapping(atom_count, bond_count, &retained_bonds),
        rings_invalidated,
        result,
    }
}

fn disconnect_default_bonds(
    topology: &mut impl cosmolkit_model::EditBlock<TopologyBlock>,
    coordinates: &CoordinateBlock,
    rings: Option<&RingInfo>,
    valence: &mut Option<ValenceAssignment>,
    new_to_old_bonds: &mut Vec<BondId>,
    rings_invalidated: &mut bool,
) -> Result<(), MetalDisconnectionError> {
    // The live facade's valid cache is authoritative when supplied. Matchers
    // do not inspect valence for these rules, so only touched rows are mirrored
    // immediately before their source-ordered strict cache refresh.
    validate_valence_assignment(valence.as_ref(), topology.read().atoms.len())?;

    let rules = MetalRules::builtin()?;
    let mut current_rings = rings;
    let mut non_metals = BTreeMap::<usize, NonMetal>::new();
    let mut metal_charge_excess = BTreeMap::<usize, i32>::new();

    // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Metal.cpp :: MetalDisconnector::disconnect
    // RDKit❗❌: void MetalDisconnector::disconnect(RWMol &mol) {
    // RDKit❌❌:   BOOST_LOG(rdInfoLog) << "Running MetalDisconnector\n";
    // RDKit❗❌:   std::list<ROMOL_SPTR> metalList = {dp_metal_nof, dp_metal_non};
    // RDKit❗❌:   std::map<int, NonMetal> nonMetals;
    // RDKit❗❌:   std::map<int, int> metalChargeExcess;
    // RDKit❗❌:   for (auto &query : metalList) {
    // RDKit❗❌:     std::vector<MatchVectType> matches;
    // RDKit❗❌:     SubstructMatch(mol, *query, matches);
    // RDKit❗❌:
    // RDKit❗❌:     for (const auto &match : matches) {
    // RDKit❗❌:       int metal_idx = match[0].second;
    // RDKit❗❌:       metalChargeExcess[metal_idx] = 0;
    // RDKit❌❌:       auto metal = mol.getAtomWithIdx(metal_idx);
    // RDKit❗❌:       int non_idx = match[1].second;
    // RDKit❗❌:       auto nonMetal = mol.getAtomWithIdx(non_idx);
    // RDKit❗❌:
    // RDKit❗❌:       Bond *b = mol.getBondBetweenAtoms(metal_idx, non_idx);
    // RDKit❗❌:       int order = (b->getBondType() >= Bond::DATIVEONE &&
    // RDKit❗❌:                    b->getBondType() <= Bond::DATIVER)
    // RDKit❗❌:                       ? 0
    // RDKit❗❌:                       : static_cast<int>(b->getBondTypeAsDouble());
    // RDKit❗❌:       // disconnecting metal-R bond
    // RDKit❗❌:       mol.removeBond(metal_idx, non_idx);
    // RDKit❗❌:       // increment the cut bond count for this non-metal atom
    // RDKit❗❌:       // and store the metal it was bonded to. We will need this
    // RDKit❗❌:       // later to adjust the metal charge
    // RDKit❗❌:       auto &value = nonMetals[non_idx];
    // RDKit❗❌:       value.cutBonds += order;
    // RDKit❗❌:       auto it = std::lower_bound(value.boundMetalIndices.begin(),
    // RDKit❗❌:                                  value.boundMetalIndices.end(), metal_idx);
    // RDKit❗❌:       if (it == value.boundMetalIndices.end() || *it != metal_idx) {
    // RDKit❗❌:         value.boundMetalIndices.insert(it, metal_idx);
    // RDKit❗❌:       }
    // RDKit❗❌:
    // RDKit❌❌:       BOOST_LOG(rdInfoLog) << "Removed covalent bond between "
    // RDKit❗❌:                            << metal->getSymbol() << " and "
    // RDKit❗❌:                            << nonMetal->getSymbol() << "\n";
    // RDKit❗❌:     }
    // RDKit❗❌:     //	std::cout << "After removing bond and charge adjustment: " <<
    // RDKit❗❌:     // MolToSmiles(mol) << std::endl;
    // RDKit❗❌:   }
    // RDKit❗❌:   if (d_options.adjustCharges) {
    // RDKit❗❌:     adjust_charges(mol, nonMetals, metalChargeExcess);
    // RDKit❗❌:   }
    // RDKit❗❌:   if (d_options.removeHapticDummies) {
    // RDKit❌❌:     remove_haptic_dummies(mol);
    // RDKit❗❌:   }
    // RDKit❗❌: }
    // END RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Metal.cpp :: MetalDisconnector::disconnect
    for rule in [&rules.metal_nof, &rules.metal_non] {
        let matches = rule.mappings(
            topology.read(),
            coordinates,
            current_rings,
            valence.as_ref(),
        )?;
        for matched_atoms in matches {
            if matched_atoms.len() != 2 {
                return Err(MetalDisconnectionError::InvalidMatch {
                    rule: rule.name,
                    actual: matched_atoms.len(),
                    expected: 2,
                });
            }
            let metal_idx = matched_atoms[0];
            let non_idx = matched_atoms[1];
            let metal = AtomId::new(metal_idx);
            let non_metal = AtomId::new(non_idx);
            metal_charge_excess.insert(metal_idx, 0);

            let graph = topology.read();
            let bond_id = source_bond_between_atoms(graph.atoms.len(), metal, non_metal, || {
                graph.adjacency.neighbors_of(metal_idx)
            })?
            .ok_or(MetalDisconnectionError::MissingMatchedBond {
                metal,
                ligand: non_metal,
            })?;
            let bond =
                graph
                    .bonds
                    .get(bond_id.index())
                    .ok_or(TopologyEditError::BondOutOfRange {
                        bond: bond_id,
                        bond_count: topology.read().bonds.len(),
                    })?;
            let order = if matches!(
                bond.order(),
                BondOrder::DativeOne
                    | BondOrder::Dative
                    | BondOrder::DativeLeft
                    | BondOrder::DativeRight
            ) {
                0
            } else {
                bond_type_as_double(bond.order())? as i32
            };

            let mut uint_reader = |property: &cosmolkit_model::PropertyValue| {
                property
                    .as_uint()
                    .map_err(MetalDisconnectionError::PropertyValue)
            };
            let removed = remove_source_bond(
                topology.write(),
                metal,
                non_metal,
                || {
                    current_rings = None;
                    *rings_invalidated = true;
                },
                &mut uint_reader,
            )?;
            if !removed {
                return Err(MetalDisconnectionError::MissingMatchedBond {
                    metal,
                    ligand: non_metal,
                });
            }
            new_to_old_bonds.remove(bond_id.index());

            let value = non_metals.entry(non_idx).or_default();
            value.cut_bonds += order;
            match value.bound_metal_indices.binary_search(&metal_idx) {
                Ok(_) => {}
                Err(position) => value.bound_metal_indices.insert(position, metal_idx),
            }
        }
    }

    // Both charge loops are empty when neither query removed a bond.
    if non_metals.is_empty() && metal_charge_excess.is_empty() {
        return Ok(());
    }
    adjust_charges(
        topology.write(),
        &mut non_metals,
        &mut metal_charge_excess,
        valence,
    )
}

fn validate_valence_assignment(
    valence: Option<&ValenceAssignment>,
    atom_count: usize,
) -> Result<(), MetalDisconnectionError> {
    if let Some(valence) = valence {
        for (field, actual) in [
            ("explicit_valence", valence.explicit_valence.len()),
            ("implicit_hydrogens", valence.implicit_hydrogens.len()),
        ] {
            if actual != atom_count {
                return Err(MetalDisconnectionError::ValenceAssignmentLength {
                    field,
                    actual,
                    expected: atom_count,
                });
            }
        }
    }
    Ok(())
}

fn topology_mapping(
    atom_count: usize,
    source_bond_count: usize,
    new_to_old_bonds: &[BondId],
) -> TopologyMapping {
    let mut old_to_new_bonds = vec![None; source_bond_count];
    for (new_index, old) in new_to_old_bonds.iter().copied().enumerate() {
        old_to_new_bonds[old.index()] = Some(BondId::new(new_index));
    }
    TopologyMapping {
        atoms: cosmolkit_model::AtomMapping {
            old_to_new: (0..atom_count)
                .map(|index| Some(AtomId::new(index)))
                .collect(),
            new_to_old: (0..atom_count)
                .map(|index| Some(AtomId::new(index)))
                .collect(),
        },
        bonds: cosmolkit_model::BondMapping {
            old_to_new: old_to_new_bonds,
            new_to_old: new_to_old_bonds.iter().copied().map(Some).collect(),
        },
    }
}

fn total_valence(atom: &Atom, assignment: Option<&ValenceAssignment>) -> Result<i32, ValenceError> {
    if let Some(assignment) = assignment {
        return cached_total_valence_from_assignment(atom, Some(assignment));
    }

    // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/Atom.cpp :: Atom::getValence / Atom::getTotalValence
    // RDKit❗✔️: unsigned int Atom::getValence(ValenceType which) const {
    // RDKit❗✔️:   if (!dp_mol) {
    // RDKit❗✔️:     return 0;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   PRECONDITION(
    // RDKit❗✔️:       (which == ValenceType::IMPLICIT || d_explicitValence > -1),
    // RDKit❗✔️:       "getValence(ValenceType::EXPLICIT) called without call to calcExplicitValence()");
    // RDKit❗✔️:   PRECONDITION(
    // RDKit❗✔️:       (which == ValenceType::EXPLICIT || df_noImplicit ||
    // RDKit❗✔️:        d_implicitValence > -1),
    // RDKit❗✔️:       "getValence(ValenceType::IMPLICIT) called without call to calcImplicitValence()");
    // RDKit❗✔️:   if (which == ValenceType::EXPLICIT) {
    // RDKit❗✔️:     return d_explicitValence;
    // RDKit❗✔️:   } else {
    // RDKit❗✔️:     return df_noImplicit ? 0 : d_implicitValence;
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    // RDKit❗✔️:
    // RDKit❗✔️: unsigned int Atom::getTotalValence() const {
    // RDKit❗✔️:   return getValence(ValenceType::EXPLICIT) + getValence(ValenceType::IMPLICIT);
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/Atom.cpp :: Atom::getValence / Atom::getTotalValence
    let facts = atom.source_valence_facts();
    if facts.explicit_valence < 0 {
        return Err(ValenceError::ExplicitValenceCacheNotInitialized { atom: atom.id() });
    }
    let implicit = if atom.no_implicit() {
        0
    } else if facts.implicit_valence < 0 {
        return Err(ValenceError::ImplicitValenceCacheNotInitialized { atom: atom.id() });
    } else {
        i32::from(facts.implicit_valence)
    };
    Ok(i32::from(facts.explicit_valence) + implicit)
}

fn adjust_charges(
    topology: &mut TopologyBlock,
    non_metals: &mut BTreeMap<usize, NonMetal>,
    metal_charge_excess: &mut BTreeMap<usize, i32>,
    valence: &mut Option<ValenceAssignment>,
) -> Result<(), MetalDisconnectionError> {
    // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Metal.cpp :: MetalDisconnector::adjust_charges
    // RDKit❗✔️: void MetalDisconnector::adjust_charges(RDKit::RWMol &mol,
    // RDKit❗✔️:                                        std::map<int, NonMetal> &nonMetals,
    // RDKit❗✔️:                                        std::map<int, int> &metalChargeExcess) {
    // RDKit❗✔️:   for (auto it = nonMetals.begin(); it != nonMetals.end(); ++it) {
    // RDKit❗✔️:     auto a = mol.getAtomWithIdx(it->first);
    // RDKit❗✔️:     // do not blindly trust the original formal charge as it is often wrong
    // RDKit❗✔️:     // instead, find out the most appropriate formal charge based
    // RDKit❗✔️:     // on the allowed element valences and on its current valence/lone electrons
    // RDKit❗✔️:     // if there are no standard valences we assume the original
    // RDKit❗✔️:     // valence was correct and the non-metal element was neutral
    // RDKit❗✔️:     int valenceBeforeCut = a->getTotalValence();
    // RDKit❗✔️:     int radBeforeCut = a->getNumRadicalElectrons();
    // RDKit❗✔️:     int fcAfterCut = -it->second.cutBonds;
    // RDKit❗✔️:     int valenceAfterCut = 0;
    // RDKit❗✔️:     int loneElectrons = 0;
    // RDKit❗✔️:     const auto &valens =
    // RDKit❗✔️:         PeriodicTable::getTable()->getValenceList(a->getAtomicNum());
    // RDKit❗✔️:     if (!valens.empty() && valens.front() != -1) {
    // RDKit❗✔️:       for (auto v = valens.begin(); v != valens.end(); ++v) {
    // RDKit❗✔️:         valenceAfterCut = valenceBeforeCut + radBeforeCut - it->second.cutBonds;
    // RDKit❗✔️:         if (valenceAfterCut > *v) {
    // RDKit❗✔️:           if (v + 1 != valens.end()) {
    // RDKit❗✔️:             continue;
    // RDKit❗✔️:           }
    // RDKit❗✔️:           valenceAfterCut = *v;
    // RDKit❗✔️:           break;
    // RDKit❗✔️:         }
    // RDKit❗✔️:         fcAfterCut = valenceAfterCut - *v;
    // RDKit❗✔️:         // if there were radicals before and now we have
    // RDKit❗✔️:         // a negative formal charge, then it's a carbene-like
    // RDKit❗✔️:         // system (e.g., [Me]-[C]=O), or there was something silly
    // RDKit❗✔️:         // such as [Me]-[S]=X or [Me]-[P](X)(X)X
    // RDKit❗✔️:         if ((radBeforeCut % 2) && fcAfterCut < 0) {
    // RDKit❗✔️:           ++fcAfterCut;
    // RDKit❗✔️:           ++loneElectrons;
    // RDKit❗✔️:           // no radical doublets on N and higher
    // RDKit❗✔️:           a->setNumRadicalElectrons(a->getAtomicNum() < 7 ? radBeforeCut + 1
    // RDKit❗✔️:                                                           : 0);
    // RDKit❗✔️:         }
    // RDKit❗✔️:         break;
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:     // do not put a negative charge on sp2 carbon
    // RDKit❗✔️:     if (fcAfterCut == -1 &&
    // RDKit❗✔️:         valenceAfterCut == static_cast<int>(a->getTotalDegree()) + 1) {
    // RDKit❗✔️:       fcAfterCut = 0;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     a->setFormalCharge(fcAfterCut);
    // RDKit❗✔️:     if (!it->second.cutBonds ||
    // RDKit❗✔️:         (fcAfterCut == -1 && a->getAtomicNum() == 6 &&
    // RDKit❗✔️:          valenceAfterCut == static_cast<int>(a->getTotalDegree()) + 2)) {
    // RDKit❗✔️:       // do not take electrons from the metal if it was a dative bond
    // RDKit❗✔️:       // (e.g., [C-]#[O+] coordinated to metal)
    // RDKit❗✔️:       fcAfterCut = 0;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     std::sort(it->second.boundMetalIndices.begin(),
    // RDKit❗✔️:               it->second.boundMetalIndices.end(),
    // RDKit❗✔️:               [&metalChargeExcess](int a, int b) {
    // RDKit❗✔️:                 return (metalChargeExcess.at(a) < metalChargeExcess.at(b));
    // RDKit❗✔️:               });
    // RDKit❗✔️:     fcAfterCut += loneElectrons;
    // RDKit❗✔️:     while (fcAfterCut < 0) {
    // RDKit❗✔️:       for (auto i : it->second.boundMetalIndices) {
    // RDKit❗✔️:         // if the bond was not dative, the non-metal stole electrons
    // RDKit❗✔️:         // from the metal(s), so we need to take electrons from
    // RDKit❗✔️:         // once-bonded metal(s)
    // RDKit❗✔️:         if (fcAfterCut++ >= 0) {
    // RDKit❗✔️:           break;
    // RDKit❗✔️:         }
    // RDKit❗✔️:         ++metalChargeExcess[i];
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:     a->updatePropertyCache();
    // RDKit❗✔️:   }
    // RDKit❗✔️:   // adjust formal charges of metal atoms
    // RDKit❗✔️:   for (auto it = metalChargeExcess.begin(); it != metalChargeExcess.end();
    // RDKit❗✔️:        ++it) {
    // RDKit❗✔️:     auto a = mol.getAtomWithIdx(it->first);
    // RDKit❗✔️:     auto currentFc = a->getFormalCharge();
    // RDKit❗✔️:     const auto &valens =
    // RDKit❗✔️:         PeriodicTable::getTable()->getValenceList(a->getAtomicNum());
    // RDKit❗✔️:     // valens should have at least -1 in it, as the atom data is currently
    // RDKit❗✔️:     // configured, so max_element should never return valens.end().
    // RDKit❗✔️:     auto max_valence = *std::max_element(valens.begin(), valens.end());
    // RDKit❗✔️:     // Don't go over the maximum real valence.
    // RDKit❗✔️:     if (max_valence != -1 && currentFc >= max_valence) {
    // RDKit❗✔️:       continue;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     int fcAfterCut = it->second;
    // RDKit❗✔️:     if (currentFc > 0) {
    // RDKit❗✔️:       // if the original formal charge on the metal was positive, we trust it
    // RDKit❗✔️:       // and add it to the charge excess
    // RDKit❗✔️:       fcAfterCut += currentFc;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     if (!valens.empty() && valens.front() != -1) {
    // RDKit❗✔️:       for (auto v = valens.begin(); v != valens.end(); ++v) {
    // RDKit❗✔️:         // Some metals (e.g. Mg and Ba) have -1 as a final catchall, which
    // RDKit❗✔️:         // is unhelpful for this.
    // RDKit❗✔️:         if (*v == -1) {
    // RDKit❗✔️:           continue;
    // RDKit❗✔️:         }
    // RDKit❗✔️:         if (fcAfterCut > *v) {
    // RDKit❗✔️:           auto next = v + 1;
    // RDKit❗✔️:           if (next != valens.end() && fcAfterCut >= *v) {
    // RDKit❗✔️:             continue;
    // RDKit❗✔️:           }
    // RDKit❗✔️:           fcAfterCut = *v;
    // RDKit❗✔️:           break;
    // RDKit❗✔️:         }
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:     if (fcAfterCut > currentFc) {
    // RDKit❗✔️:       a->setFormalCharge(fcAfterCut);
    // RDKit❗✔️:     }
    // RDKit❗✔️:     // make sure that radical electrons on metals are 0
    // RDKit❗✔️:     // and are not added to metals by sanitization
    // RDKit❗✔️:     // by setting NoImplicit to false
    // RDKit❗✔️:     a->setNumRadicalElectrons(0);
    // RDKit❗✔️:     a->setNumExplicitHs(0);
    // RDKit❗✔️:     a->setNoImplicit(false);
    // RDKit❗✔️:     a->updatePropertyCache();
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Metal.cpp :: MetalDisconnector::adjust_charges
    for (&atom_index, non_metal) in non_metals.iter_mut() {
        let atom_id = AtomId::new(atom_index);
        let atom = &topology.atoms[atom_index];
        let valence_before_cut = total_valence(atom, valence.as_ref())?;
        // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/Atom.cpp :: Atom::getTotalDegree / Atom::getTotalNumHs
        // RDKit❗✔️: unsigned int Atom::getTotalDegree() const {
        // RDKit❗✔️:   unsigned int res = this->getTotalNumHs(false) + this->getDegree();
        // RDKit❗✔️:   return res;
        // RDKit❗✔️: }
        // RDKit❗✔️:
        // RDKit❗✔️: //
        // RDKit❗✔️: //  If includeNeighbors is set, we'll loop over our neighbors
        // RDKit❗✔️: //   and include any of them that are Hs in the count here
        // RDKit❗✔️: //
        // RDKit❗✔️: unsigned int Atom::getTotalNumHs(bool includeNeighbors) const {
        // RDKit❗✔️:   int res = getNumExplicitHs();
        // RDKit❗✔️:   // we add the implicit Hs if df_noImplicit isn't set and we either don't have
        // RDKit❗✔️:   // a query or the implicit valence on the query has been calculated.
        // RDKit❗✔️:   //
        // RDKit❗✔️:   // The idea is that getTotalNumHs() should fail on a normal atom that hasn't
        // RDKit❗✔️:   // had its implicit valence calculated yet, but pass for query atoms.
        // RDKit❗✔️:   if (!df_noImplicit && (!hasQuery() || d_implicitValence > -1)) {
        // RDKit❗✔️:     res += getNumImplicitHs();
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (includeNeighbors && dp_mol) {
        // RDKit❗✔️:     auto nbrs = dp_mol->atomNeighbors(this);
        // RDKit❗✔️:     res += std::count_if(nbrs.begin(), nbrs.end(), [](const auto nbr) {
        // RDKit❗✔️:       return (nbr->getAtomicNum() == 1);
        // RDKit❗✔️:     });
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return res;
        // RDKit❗✔️: }
        // END RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/Atom.cpp :: Atom::getTotalDegree / Atom::getTotalNumHs
        // getTotalValence above has already checked the same implicit field.
        let facts = valence.as_ref().map_or_else(
            || atom.source_valence_facts(),
            |assignment| assignment.source_atom_facts(atom_id),
        );
        let implicit = if atom.no_implicit() {
            0
        } else {
            i32::from(facts.implicit_valence)
        };
        let total_degree = topology.adjacency.neighbors_of(atom_index).len() as i32
            + i32::from(atom.explicit_hydrogens())
            + implicit;
        let rad_before_cut = i32::from(atom.radical_electrons());
        let atomic_number = atom.atomic_number();
        let radical_electrons = atom.radical_electrons();
        let mut charge_after_cut = -non_metal.cut_bonds;
        let mut valence_after_cut = 0_i32;
        let mut lone_electrons = 0_i32;
        let valences = rdkit_valence_list(atomic_number)?.unwrap_or(&[]);

        if !valences.is_empty() && valences[0] != -1 {
            for (position, &allowed_valence) in valences.iter().enumerate() {
                valence_after_cut = valence_before_cut + rad_before_cut - non_metal.cut_bonds;
                if valence_after_cut > allowed_valence {
                    if position + 1 != valences.len() {
                        continue;
                    }
                    valence_after_cut = allowed_valence;
                    break;
                }
                charge_after_cut = valence_after_cut - allowed_valence;
                if rad_before_cut % 2 != 0 && charge_after_cut < 0 {
                    charge_after_cut += 1;
                    lone_electrons += 1;
                    let radical_count = if atomic_number < 7 {
                        radical_electrons.wrapping_add(1)
                    } else {
                        0
                    };
                    topology.atoms[atom_index].set_radical_electrons(radical_count);
                }
                break;
            }
        }

        // RDKit's condition is not element-specific. The later degree-plus-two
        // condition in adjust_charges is the one restricted to carbon.
        if charge_after_cut == -1 && valence_after_cut == total_degree + 1 {
            charge_after_cut = 0;
        }
        // RDKit✔️✔️: void setFormalCharge(int what) { d_formalCharge = what; }
        topology.atoms[atom_index].set_formal_charge(charge_after_cut as i8);
        if non_metal.cut_bonds == 0
            || (charge_after_cut == -1
                && atomic_number == 6
                && valence_after_cut == total_degree + 2)
        {
            charge_after_cut = 0;
        }

        cosmolkit_core::source_sort_by(&mut non_metal.bound_metal_indices, |a, b| {
            metal_charge_excess[a] < metal_charge_excess[b]
        });
        charge_after_cut += lone_electrons;
        while charge_after_cut < 0 {
            for metal_index in &non_metal.bound_metal_indices {
                let prior = charge_after_cut;
                charge_after_cut += 1;
                if prior >= 0 {
                    break;
                }
                *metal_charge_excess
                    .get_mut(metal_index)
                    .expect("each matched metal has a charge-excess entry") += 1;
            }
        }
        update_atom_cache(topology, atom_id, valence)?;
    }

    for (&metal_index, &charge_excess) in metal_charge_excess.iter() {
        let atom_id = AtomId::new(metal_index);
        let atom = &topology.atoms[metal_index];
        let current_charge = i32::from(atom.formal_charge());
        let valences = rdkit_valence_list(atom.atomic_number())?
            .ok_or(MetalDisconnectionError::MissingMetalValenceList { atom: atom_id })?;
        let max_valence = valences
            .iter()
            .copied()
            .max()
            .ok_or(MetalDisconnectionError::MissingMetalValenceList { atom: atom_id })?;
        if max_valence != -1 && current_charge >= max_valence {
            continue;
        }
        let mut charge_after_cut = charge_excess;
        if current_charge > 0 {
            charge_after_cut += current_charge;
        }
        if !valences.is_empty() && valences[0] != -1 {
            for (position, &allowed_valence) in valences.iter().enumerate() {
                if allowed_valence == -1 {
                    continue;
                }
                if charge_after_cut > allowed_valence {
                    if position + 1 != valences.len() && charge_after_cut >= allowed_valence {
                        continue;
                    }
                    charge_after_cut = allowed_valence;
                    break;
                }
            }
        }
        if charge_after_cut > current_charge {
            topology.atoms[metal_index].set_formal_charge(charge_after_cut as i8);
        }
        topology.atoms[metal_index].set_radical_electrons(0);
        topology.atoms[metal_index].set_explicit_hydrogens(0);
        topology.atoms[metal_index].set_no_implicit(false);
        update_atom_cache(topology, atom_id, valence)?;
    }
    Ok(())
}

fn update_atom_cache(
    topology: &mut TopologyBlock,
    atom: AtomId,
    valence: &mut Option<ValenceAssignment>,
) -> Result<(), ValenceError> {
    if let Some(valence) = valence.as_ref() {
        let facts = valence.source_atom_facts(atom);
        topology.atoms[atom.index()].set_source_valence_facts(facts);
    }
    let result = update_source_atom_cache(topology, atom, true);
    if let Some(valence) = valence.as_mut() {
        let facts = topology.atoms[atom.index()].source_valence_facts();
        valence.explicit_valence[atom.index()] = i32::from(facts.explicit_valence);
        valence.implicit_hydrogens[atom.index()] = i32::from(facts.implicit_valence);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmolkit_core::{ValenceModel, assign_valence_with_options_for_topology, fast_find_rings};
    use cosmolkit_smiles::{SmilesParseParams, parse_smiles_complete_source};

    fn parsed(smiles: &str) -> cosmolkit_smiles::SmilesRecord {
        parse_smiles_complete_source(
            smiles,
            &SmilesParseParams {
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap()
    }

    fn disconnect(smiles: &str) -> (cosmolkit_smiles::SmilesRecord, MetalDisconnectionOutcome) {
        let mut record = parsed(smiles);
        let rings = fast_find_rings(&record.topology).unwrap();
        let mut valence = Some(
            assign_valence_with_options_for_topology(
                &record.topology,
                ValenceModel::RdkitLike,
                false,
            )
            .unwrap(),
        );
        let outcome = disconnect_metals(
            &mut record.topology,
            &record.coordinates,
            Some(&rings),
            &mut valence,
        );
        assert!(outcome.result.is_ok(), "{:?}", outcome.result);
        (record, outcome)
    }

    #[test]
    fn disconnects_degree_based_imine_and_neutralizes_sodium_methoxide() {
        let (imine, imine_outcome) = disconnect("C=N[Na]");
        assert_eq!(imine.topology.bonds.len(), 1);
        assert_eq!(imine.topology.atoms[1].formal_charge(), 0);
        assert_eq!(imine.topology.atoms[2].formal_charge(), 0);
        assert_eq!(imine_outcome.mapping.bonds().old_to_new[1], None);
        assert_eq!(
            imine_outcome.mapping.bonds().old_to_new[0],
            Some(BondId::new(0))
        );

        let (methoxide, _) = disconnect("CO[Na]");
        assert_eq!(methoxide.topology.atoms[1].formal_charge(), -1);
        assert_eq!(methoxide.topology.atoms[2].formal_charge(), 1);
        assert_eq!(methoxide.topology.bonds.len(), 1);
    }

    #[test]
    fn dative_cuts_have_zero_charge_order_and_grignards_are_not_split() {
        let (amine, _) = disconnect("[NH3]->[Fe]");
        assert_eq!(amine.topology.bonds.len(), 0);
        assert_eq!(amine.topology.atoms[0].formal_charge(), 0);
        assert_eq!(amine.topology.atoms[1].formal_charge(), 0);

        let (grignard, result) = disconnect("C[Mg]Br");
        assert_eq!(grignard.topology.bonds.len(), 2);
        assert!(
            result
                .mapping
                .bonds()
                .old_to_new
                .iter()
                .all(Option::is_some)
        );

        let (transition_metal, result) = disconnect("C[Fe]");
        assert!(transition_metal.topology.bonds.is_empty());
        assert_eq!(transition_metal.topology.atoms[0].formal_charge(), -1);
        assert_eq!(transition_metal.topology.atoms[1].formal_charge(), 1);
        assert!(result.rings_invalidated);
    }

    #[test]
    fn equally_charged_metals_receive_charge_in_reference_sort_order() {
        // RDKit 2026.09.3: one covalent cut supplies one unit of charge;
        // dative cuts add eligible metals without increasing that charge.
        for (count, charged_row) in [(16, 1), (17, 9)] {
            let smiles = format!("[OH]{}[Fe]", "(->[Fe])".repeat(count - 1));
            let (record, _) = disconnect(&smiles);
            assert!(record.topology.bonds.is_empty());
            let charged: Vec<_> = record
                .topology
                .atoms
                .iter()
                .filter(|a| a.formal_charge() != 0)
                .map(|a| (a.id().index(), a.formal_charge()))
                .collect();
            assert_eq!(charged, [(0, -1), (charged_row, 1)]);
        }
    }

    #[test]
    fn each_metal_ligand_match_is_cut_and_bond_indices_are_remapped() {
        let (record, outcome) = disconnect("[O-]([Na])[K]");
        assert_eq!(record.topology.bonds.len(), 0);
        assert_eq!(record.topology.atoms[0].formal_charge(), -2);
        assert_eq!(record.topology.atoms[1].formal_charge(), 1);
        assert_eq!(record.topology.atoms[2].formal_charge(), 1);
        assert_eq!(outcome.mapping.bonds().old_to_new, vec![None, None]);
        assert_eq!(
            outcome.mapping.bonds().new_to_old,
            Vec::<Option<BondId>>::new()
        );

        let (ordered_rules, outcome) = disconnect("C[O]([Na])[Fe]");
        assert_eq!(ordered_rules.topology.bonds.len(), 1);
        assert_eq!(ordered_rules.topology.atoms[1].formal_charge(), -1);
        assert_eq!(ordered_rules.topology.atoms[2].formal_charge(), 1);
        assert_eq!(ordered_rules.topology.atoms[3].formal_charge(), 0);
        assert_eq!(
            outcome.mapping.bonds().old_to_new,
            vec![Some(BondId::new(0)), None, None]
        );
    }

    #[test]
    fn actual_exocyclic_cut_and_zero_cuts_have_distinct_bond_mappings() {
        let (aromatic, outcome) = disconnect("c1ccccc1O[Na]");
        assert_eq!(aromatic.topology.bonds.len(), 7);
        assert!(outcome.rings_invalidated);
        assert_eq!(
            outcome
                .mapping
                .bonds()
                .old_to_new
                .iter()
                .filter(|row| row.is_none())
                .count(),
            1
        );
        let (_, unchanged) = disconnect("C[Mg]Br");
        assert!(!unchanged.rings_invalidated);
        assert!(
            unchanged
                .mapping
                .bonds()
                .old_to_new
                .iter()
                .all(Option::is_some)
        );
    }

    #[test]
    fn missing_cached_valence_retains_the_cut_without_eager_refresh() {
        let mut record = parse_smiles_complete_source(
            "CO[Na]",
            &SmilesParseParams {
                sanitize: false,
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap();
        let rings = fast_find_rings(&record.topology).unwrap();
        let mut valence = None;
        let outcome = disconnect_metals(
            &mut record.topology,
            &record.coordinates,
            Some(&rings),
            &mut valence,
        );
        assert!(matches!(
            outcome.result,
            Err(MetalDisconnectionError::Valence(ValenceError::ExplicitValenceCacheNotInitialized { atom }))
                if atom == AtomId::new(1)
        ));
        assert_eq!(record.topology.bonds.len(), 1);
        assert_eq!(record.topology.atoms[1].formal_charge(), 0);
        assert_eq!(outcome.mapping.bonds().old_to_new[1], None);
        assert!(valence.is_none());
    }

    #[test]
    fn strict_ligand_cache_failure_retains_the_cut_and_charge_edit() {
        let mut record = parsed("[C-]#[O+]->[Fe]");
        let rings = fast_find_rings(&record.topology).unwrap();
        let mut valence = Some(
            assign_valence_with_options_for_topology(
                &record.topology,
                ValenceModel::RdkitLike,
                false,
            )
            .unwrap(),
        );
        let outcome = disconnect_metals(
            &mut record.topology,
            &record.coordinates,
            Some(&rings),
            &mut valence,
        );
        assert!(matches!(
            outcome.result,
            Err(MetalDisconnectionError::Valence(ValenceError::InvalidValence { atom, .. })) if atom == AtomId::new(1)
        ));
        assert_eq!(record.topology.bonds.len(), 1);
        assert_eq!(record.topology.atoms[1].formal_charge(), 0);
    }
}
