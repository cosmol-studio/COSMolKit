//! Read state, complete transforms and matrix queries through public APIs.
use crate::{Result, tasks, value::Value};
use cosmolkit::{
    BatchErrorMode, BatchParams, BatchRecord, MetalDisconnectionError, Molecule, MoleculeBatch,
    MoleculeStandardizationError, StandardizationParentParams, ValenceError,
};
use rayon::prelude::*;
use serde_json::{Value as Json, json};

pub const TASKS: &[(&str, &str)] = &[
    ("smiles_read", "core"),
    ("pains", "search"),
    ("sanitize", "core"),
    ("kekulize", "core"),
    ("add_hs", "core"),
    ("remove_hs", "core"),
    ("potential_stereo", "core"),
    ("distance_matrix", "core"),
    ("find_brics_bonds", "fragmentation"),
    ("find_r_brics_bonds", "r_brics"),
    ("r_brics_cut_graph", "r_brics"),
    ("decompose_r_brics", "r_brics"),
    ("decompose_brics", "fragmentation"),
    ("decompose_recap", "fragmentation"),
    ("brics_fragment_occurrences", "fragmentation"),
    ("with_bonds_cut", "scaffolds"),
    ("fragments", "scaffolds"),
    ("fragments_with_atom_mapping", "scaffolds"),
    ("largest_fragment", "scaffolds"),
    ("choose_largest_fragment", "standardization"),
    ("remove_matched_fragments", "standardization"),
    ("disconnect_metals", "standardization"),
    ("normalize_functional_groups", "standardization"),
    ("normalize_by_fragment", "standardization"),
    ("cleanup", "standardization"),
    ("fragment_parent", "standardization"),
    ("charge_parent", "standardization"),
    ("reionize", "standardization"),
    ("uncharge", "standardization"),
    ("murcko_scaffold", "scaffolds"),
    ("net_scaffold", "scaffolds"),
    ("murcko_decompose", "scaffolds"),
];

pub fn profiles(task: &str) -> Result<Vec<Json>> {
    Ok(match task {
        "reionize" => vec![json!({})],
        "fragment_parent" | "charge_parent" => [false, true]
            .map(|skip_standardize| json!({"skip_standardize": skip_standardize}))
            .into(),
        "uncharge" => vec![json!({
            "canonical_order": true,
            "force": false,
            "protonation_only": false,
        })],
        "pains" => [
            json!({"families":["A","B","C"],"add_hs":false,"result":"ordered_rule_first_mapping_v1"}),
            json!({"families":["A","B","C"],"add_hs":true,"result":"ordered_rule_first_mapping_v1"}),
            json!({"families":[],"add_hs":false,"result":"ordered_rule_first_mapping_v1"}),
            json!({"families":["C","B","A"],"add_hs":false,"result":"ordered_rule_first_mapping_v1"}),
            json!({"families":["B","A","B"],"add_hs":false,"result":"ordered_rule_first_mapping_v1"}),
        ].into(),
        "smiles_read" => [false,true].into_iter().flat_map(|sanitize|[false,true].map(move|remove_hs|json!({"sanitize":sanitize,"remove_hs":remove_hs}))).collect(),
        "kekulize"=>[false,true].map(|clear|json!({"clear_aromatic_flags":clear})).into(),
        "add_hs"=>[false,true].into_iter().flat_map(|explicit|[false,true].map(move|first|json!({"explicit_only":explicit,"first_atom_only":first}))).collect(),
        "remove_hs"=>[false,true].into_iter().flat_map(|sanitize|[false,true].map(move|isotopes|json!({"sanitize":sanitize,"remove_isotopes":isotopes,"remove_mapped":true,"remove_hydrides":false}))).collect(),
        "potential_stereo"=>[false,true].into_iter().flat_map(|clean|[false,true].into_iter().flat_map(move|flag|[false,true].map(move|allow|json!({"clean":clean,"flag_possible":flag,"allow_nontetrahedral":allow})))).collect(),
        "distance_matrix"=>[false,true].into_iter().flat_map(|bo|[false,true].map(move|aw|json!({"use_bond_order":bo,"use_atom_weights":aw}))).collect(),
        "with_bonds_cut"=>[false,true].map(|explicit|json!({"explicit_labels":explicit})).into(),
        "fragments_with_atom_mapping"=>[false,true].map(|sanitize|json!({"sanitize":sanitize})).into(),
        task if TASKS.iter().any(|(name,_)|*name==task)=>vec![json!({})],
        _=>return Err(format!("unknown core task {task}").into()),
    })
}
pub fn normalize(task: &str, p: Json) -> Result<Json> {
    if task == "pains" {
        pains_profile(&p)?;
        return Ok(p);
    }
    let defaults = profiles(task)?;
    let fields = p.as_object().ok_or("core parameters must be an object")?;
    let expected = defaults[0].as_object().ok_or("invalid core defaults")?;
    if fields.len() != expected.len()
        || fields
            .iter()
            .any(|(key, value)| !expected.contains_key(key) || !value.is_boolean())
    {
        return Err(format!("invalid parameters for {task}").into());
    }
    Ok(p)
}
fn oriented_site(bond: cosmolkit::BondId, [(a, x), (b, y)]: [(cosmolkit::AtomId, u8); 2]) -> Value {
    Value::List(
        [bond.index(), a.index(), x as usize, b.index(), y as usize]
            .map(|n| Value::Int(n as i64))
            .to_vec(),
    )
}

fn flag(p: &Json, key: &str) -> Result<bool> {
    p[key]
        .as_bool()
        .ok_or_else(|| format!("missing boolean {key}").into())
}
fn add_params(p: &Json) -> Result<cosmolkit::AddHsParams> {
    Ok(cosmolkit::AddHsParams {
        explicit_only: flag(p, "explicit_only")?,
        only_on_atoms: if flag(p, "first_atom_only")? {
            Some(vec![cosmolkit::AtomId::new(0)])
        } else {
            None
        },
        ..Default::default()
    })
}
fn remove_params(p: &Json) -> Result<cosmolkit::RemoveHsParams> {
    Ok(cosmolkit::RemoveHsParams {
        sanitize: flag(p, "sanitize")?,
        remove_isotopes: flag(p, "remove_isotopes")?,
        remove_mapped: flag(p, "remove_mapped")?,
        remove_hydrides: flag(p, "remove_hydrides")?,
        ..Default::default()
    })
}
fn kekulize_params(p: &Json) -> Result<cosmolkit::KekulizeParams> {
    Ok(cosmolkit::KekulizeParams {
        mark_atoms_bonds: flag(p, "clear_aromatic_flags")?,
        ..Default::default()
    })
}

/// Stable source fields, in atom/bond order. No private cache access or derived guesses.
pub fn state(m: &Molecule) -> Value {
    Value::List(vec![
        Value::List(
            m.atoms()
                .iter()
                .map(|a| {
                    Value::List(vec![
                        Value::Int(a.atomic_number() as i64),
                        Value::Int(a.formal_charge() as i64),
                        Value::Int(a.isotope().unwrap_or(0) as i64),
                        Value::Int(a.explicit_hydrogens() as i64),
                        Value::Bool(a.no_implicit()),
                        Value::Bool(a.is_aromatic()),
                        Value::Int(a.chiral_tag().rdkit_code()),
                        Value::Int(a.hybridization().rdkit_code()),
                        Value::Int(a.radical_electrons() as i64),
                        Value::Int(a.atom_map().unwrap_or(0) as i64),
                        Value::Int(a.chiral_permutation().unwrap_or(0) as i64),
                    ])
                })
                .collect(),
        ),
        Value::List(
            m.bonds()
                .iter()
                .map(|b| {
                    Value::List(vec![
                        Value::Int(b.begin().index() as i64),
                        Value::Int(b.end().index() as i64),
                        Value::Int(b.order().rdkit_code()),
                        Value::Bool(b.is_aromatic()),
                        Value::Bool(b.is_conjugated()),
                        Value::Int(b.direction().rdkit_code()),
                        Value::Int(b.stereo().rdkit_code()),
                        Value::List(
                            b.stereo_atom_references()
                                .iter()
                                .map(|a| Value::Int(a.index() as i64))
                                .collect(),
                        ),
                    ])
                })
                .collect(),
        ),
    ])
}

/// State observable by charge-policy consumers, preserving source atom indices.
pub(crate) fn charge_state(m: &Molecule) -> Result<Value> {
    let atoms =
        (0..m.num_atoms())
            .map(|index| {
                let id = cosmolkit::AtomId::new(index);
                let atom = m.atom(id).ok_or("missing atom at source index")?;
                let explicit_valence =
                    match atom.explicit_valence() {
                        Ok(value) => Value::Int(value as i64),
                        Err(cosmolkit::ValenceError::ExplicitValenceCacheNotInitialized {
                            atom,
                        }) if atom == id => Value::Null,
                        Err(error) => return Err(error.into()),
                    };
                let implicit_hydrogens =
                    match atom.implicit_hydrogens() {
                        Ok(value) => Value::Int(value as i64),
                        Err(cosmolkit::ValenceError::ImplicitValenceCacheNotInitialized {
                            atom,
                        }) if atom == id => Value::Null,
                        Err(error) => return Err(error.into()),
                    };
                let total_valence = match atom.total_valence() {
                    Ok(value) => Value::Int(value as i64),
                    Err(
                        cosmolkit::ValenceError::ExplicitValenceCacheNotInitialized { atom }
                        | cosmolkit::ValenceError::ImplicitValenceCacheNotInitialized { atom },
                    ) if atom == id => Value::Null,
                    Err(error) => return Err(error.into()),
                };
                let total_hydrogens =
                    match atom.total_hydrogens() {
                        Ok(value) => Value::Int(value as i64),
                        Err(cosmolkit::ValenceError::ImplicitValenceCacheNotInitialized {
                            atom,
                        }) if atom == id => Value::Null,
                        Err(error) => return Err(error.into()),
                    };
                Ok(Value::List(vec![
                    Value::Int(index as i64),
                    explicit_valence,
                    implicit_hydrogens,
                    total_hydrogens,
                    total_valence,
                    m.atom_property_string(id, "_CIPCode")?
                        .map_or(Value::Null, Value::Text),
                ]))
            })
            .collect::<Result<Vec<_>>>()?;
    Ok(Value::List(vec![state(m), Value::List(atoms)]))
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct PainsProfile {
    families: Vec<String>,
    add_hs: bool,
    result: String,
}
fn pains_profile(p: &Json) -> Result<(cosmolkit::PainsParams, bool)> {
    let profile: PainsProfile = serde_json::from_value(p.clone())?;
    if profile.result != "ordered_rule_first_mapping_v1" {
        return Err("unknown PAINS result schema".into());
    }
    let families = profile
        .families
        .iter()
        .map(|family| match family.as_str() {
            "A" => Ok(cosmolkit::PainsFamily::A),
            "B" => Ok(cosmolkit::PainsFamily::B),
            "C" => Ok(cosmolkit::PainsFamily::C),
            _ => Err(format!("unknown PAINS family {family}").into()),
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((cosmolkit::PainsParams { families }, profile.add_hs))
}

pub(crate) fn pains(m: &Molecule, profile: &Json) -> Result<Value> {
    let (params, add_hs) = pains_profile(profile)?;
    let hydrogenated;
    let target = if add_hs {
        hydrogenated = m.with_hydrogens()?;
        &hydrogenated
    } else {
        m
    };
    Ok(Value::List(
        target
            .pains_matches_with_params(&params)?
            .into_iter()
            .map(|found| {
                Value::List(vec![
                    Value::Text(
                        match found.family() {
                            cosmolkit::PainsFamily::A => "A",
                            cosmolkit::PainsFamily::B => "B",
                            cosmolkit::PainsFamily::C => "C",
                        }
                        .into(),
                    ),
                    Value::Text(found.name().into()),
                    Value::List(
                        found
                            .atom_mapping()
                            .iter()
                            .map(|&atom| Value::Int(atom.index() as i64))
                            .collect(),
                    ),
                ])
            })
            .collect(),
    ))
}

pub fn scalar(m: &Molecule, task: &str, p: &Json) -> Result<Value> {
    Ok(match task {
        "pains" => pains(m, p)?,
        "normalize_by_fragment" => {
            charge_state(&m.with_functional_groups_normalized_by_fragment()?)?
        }
        "reionize" => charge_state(&m.with_reionized_sites()?)?,
        "uncharge" => charge_state(&m.with_uncharged_sites_with_params(
            &cosmolkit::UnchargerParams {
                canonical_order: flag(p, "canonical_order")?,
                force: flag(p, "force")?,
                protonation_only: flag(p, "protonation_only")?,
            },
        )?)?,
        "smiles_read" => state(m),
        "sanitize" => state(&m.sanitize()?),
        "kekulize" => state(&m.with_kekulized_bonds_with_params(&kekulize_params(p)?)?),
        "add_hs" => state(&m.with_hydrogens_with_params(&add_params(p)?)?),
        "remove_hs" => state(&m.without_hydrogens_with_params(&remove_params(p)?)?),
        "distance_matrix" => {
            let matrix = m.distance_matrix_with_params(&cosmolkit::DistanceMatrixParams {
                use_bond_order: flag(p, "use_bond_order")?,
                use_atom_weights: flag(p, "use_atom_weights")?,
            })?;
            Value::List(vec![
                Value::Int(matrix.dimension() as i64),
                Value::List(matrix.values().iter().map(|v| Value::float(*v)).collect()),
            ])
        }
        "potential_stereo" => {
            use cosmolkit::{
                PotentialStereoCenter as C, PotentialStereoDescriptor as D,
                PotentialStereoSpecified as S, PotentialStereoType as T,
            };
            let output = m.potential_stereo_with_params(&cosmolkit::PotentialStereoParams {
                clean: flag(p, "clean")?,
                flag_possible: flag(p, "flag_possible")?,
                allow_nontetrahedral: flag(p, "allow_nontetrahedral")?,
            })?;
            let rows = output
                .stereo
                .into_iter()
                .map(|s| {
                    Value::List(vec![
                        Value::Int(match s.stereo_type {
                            T::AtomTetrahedral => 1,
                            T::AtomSquarePlanar => 2,
                            T::AtomTrigonalBipyramidal => 3,
                            T::AtomOctahedral => 4,
                            T::BondDouble => 5,
                            T::BondCumuleneEven => 6,
                            T::BondAtropisomer => 7,
                        }),
                        Value::Int(match s.specified {
                            S::Unspecified => 0,
                            S::Specified => 1,
                            S::Unknown => 2,
                        }),
                        Value::Int(match s.centered_on {
                            C::Atom(a) => a.index(),
                            C::Bond(b) => b.index(),
                        } as i64),
                        Value::Int(match s.descriptor {
                            D::None => 0,
                            D::TetrahedralClockwise => 1,
                            D::TetrahedralCounterclockwise => 2,
                            D::BondCis => 3,
                            D::BondTrans => 4,
                            D::BondAtropCw => 5,
                            D::BondAtropCcw => 6,
                        }),
                        Value::Int(s.permutation as i64),
                        Value::List(
                            s.controlling_atoms
                                .into_iter()
                                .map(|a| {
                                    Value::Int(a.map_or(u32::MAX as usize, |a| a.index()) as i64)
                                })
                                .collect(),
                        ),
                    ])
                })
                .collect();
            Value::List(vec![
                Value::List(rows),
                output.cleaned_molecule.as_ref().map_or(Value::Null, state),
            ])
        }
        "decompose_recap" => {
            let graph = m.decompose_recap()?;
            let mut visited = std::collections::BTreeSet::new();
            let mut pending = vec![graph.root().to_owned()];
            while let Some(key) = pending.pop() {
                if !visited.contains(&key) {
                    pending.extend(graph.children(&key)?);
                    visited.insert(key);
                }
            }

            let indices: std::collections::HashMap<_, _> = visited
                .iter()
                .enumerate()
                .map(|(index, key)| (key.as_str(), index as i64))
                .collect();
            let ids = |keys: Vec<String>| -> Result<Value> {
                let mut values = keys
                    .iter()
                    .map(|key| {
                        indices
                            .get(key.as_str())
                            .copied()
                            .ok_or("RECAP traversal returned a nonreachable key")
                    })
                    .collect::<std::result::Result<Vec<_>, _>>()?;
                values.sort_unstable();
                Ok(Value::List(values.into_iter().map(Value::Int).collect()))
            };
            let mut rows = Vec::with_capacity(visited.len());
            for key in &visited {
                rows.push(Value::List(vec![
                    Value::Text(key.clone()),
                    ids(graph.parents(key)?)?,
                    ids(graph.children(key)?)?,
                ]));
            }
            Value::List(vec![
                Value::Text(graph.root().to_owned()),
                Value::List(rows),
                ids(graph.leaves())?,
            ])
        }
        "decompose_brics" | "decompose_r_brics" => {
            let mut keys = if task == "decompose_brics" {
                m.decompose_brics()?
            } else {
                m.decompose_r_brics()?
            };
            keys.sort_unstable();
            Value::List(keys.into_iter().map(Value::Text).collect())
        }
        "find_brics_bonds" => Value::List(
            m.find_brics_bonds()?
                .iter()
                .map(|s| oriented_site(s.bond(), s.ends()))
                .collect(),
        ),
        "find_r_brics_bonds" => Value::List(
            m.find_r_brics_bonds()?
                .iter()
                .map(|s| oriented_site(s.bond(), s.ends()))
                .collect(),
        ),
        "r_brics_cut_graph" => {
            let cuts: Vec<_> = m
                .find_r_brics_bonds()?
                .iter()
                .map(|s| s.to_bond_cut())
                .collect();
            let cut = if cuts.is_empty() {
                m.copy()
            } else {
                m.with_bonds_cut(&cuts)?
            };
            let endpoint = |id: cosmolkit::AtomId| {
                if id.index() < m.num_atoms() {
                    id.index() as i64
                } else {
                    -1 - i64::from(cut.atoms()[id.index()].isotope().unwrap_or(0))
                }
            };
            let mut edges: Vec<_> = cut
                .bonds()
                .iter()
                .map(|b| {
                    let (a, b) = (endpoint(b.begin()), endpoint(b.end()));
                    [a.min(b), a.max(b)]
                })
                .collect();
            edges.sort_unstable();
            Value::List(vec![
                Value::Int(cut.num_atoms() as i64),
                Value::List(
                    edges
                        .into_iter()
                        .map(|row| Value::List(row.map(Value::Int).to_vec()))
                        .collect(),
                ),
            ])
        }
        "brics_fragment_occurrences" => {
            let cuts: Vec<_> = m
                .find_brics_bonds()?
                .iter()
                .map(|s| s.to_bond_cut())
                .collect();
            let product = if cuts.is_empty() {
                m.copy()
            } else {
                m.with_bonds_cut(&cuts)?
            };
            Value::List(product.fragments()?.iter().map(state).collect())
        }
        "with_bonds_cut" => {
            let explicit = flag(p, "explicit_labels")?;
            let count = m.num_bonds();
            let ends = [
                (count > 0).then_some(0),
                count.checked_sub(1).filter(|&last| last > 0),
            ];
            let cuts = ends
                .into_iter()
                .flatten()
                .enumerate()
                .map(|(j, i)| {
                    cosmolkit::BondCut::at_bond(
                        cosmolkit::BondId::new(i),
                        explicit.then_some(101 + j * 2),
                        explicit.then_some(202 + j * 2),
                    )
                })
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let value = state(&m.with_bonds_cut(&cuts)?);
            let target = m.copy().cut_bonds_(&cuts)?;
            if state(&target) != value {
                return Err(
                    "in-place and value-returning cuts produced different atom/bond rows".into(),
                );
            }
            value
        }
        "fragments" => Value::List(m.fragments()?.iter().map(state).collect()),
        "fragments_with_atom_mapping" => {
            let params = cosmolkit::FragmentExtractionParams {
                sanitize: flag(p, "sanitize")?,
            };
            Value::List(
                m.fragments_with_atom_mapping_with_params(&params)?
                    .iter()
                    .map(|part| {
                        let indices = part
                            .source_atom_indices()
                            .iter()
                            .map(|id| Value::Int(id.index() as i64))
                            .collect();
                        Value::List(vec![state(part.molecule()), Value::List(indices)])
                    })
                    .collect(),
            )
        }
        "largest_fragment" => state(&m.largest_fragment()?),
        "choose_largest_fragment" => state(&m.with_largest_fragment_chosen(&Default::default())?),
        "murcko_scaffold" => Value::Bytes(m.murcko_scaffold()?.to_smiles()?.into_bytes()),
        "net_scaffold" => Value::Bytes(m.net_scaffold()?.to_smiles()?.into_bytes()),
        "murcko_decompose" => state(&m.murcko_decompose()?),
        _ => return Err(format!("unknown core task {task}").into()),
    })
}

fn scalar_outcome(m: &Molecule, task: &str, p: &Json) -> Result<Vec<u8>> {
    match task {
        "disconnect_metals" => paired_standardization(
            m,
            Molecule::with_disconnected_metals,
            Molecule::disconnect_metals_,
        ),
        "normalize_functional_groups" => paired_standardization(
            m,
            Molecule::with_normalized_functional_groups,
            Molecule::normalize_functional_groups_,
        ),
        "cleanup" => paired_standardization(
            m,
            Molecule::with_cleaned_structure,
            Molecule::clean_structure_,
        ),
        "fragment_parent" => {
            let params = StandardizationParentParams::new(flag(p, "skip_standardize")?);
            paired_standardization(
                m,
                |s| s.with_fragment_parent_with_params(&params),
                |r| r.fragment_parent_with_params_(&params),
            )
        }
        "charge_parent" => {
            let params = StandardizationParentParams::new(flag(p, "skip_standardize")?);
            paired_standardization(
                m,
                |s| s.with_charge_parent_with_params(&params),
                |r| r.charge_parent_with_params_(&params),
            )
        }
        _ => scalar(m, task, p).map(tasks::success),
    }
}

fn standardization_failure_state(molecule: &Molecule) -> Result<Value> {
    let rings = match molecule.num_rings() {
        Ok(count) => Value::Int(i64::from(count)),
        Err(cosmolkit::DescriptorReadError::MissingInitializedRings) => Value::Null,
        Err(error) => return Err(error.into()),
    };
    let mut state = vec![charge_state(molecule)?, rings];
    for key in [
        "_StereochemDone",
        "_smilesAtomOutputOrder",
        "_smilesBondOutputOrder",
    ] {
        let Some(prop) = molecule.property(key) else {
            state.push(Value::Null);
            continue;
        };
        let value = if key == "_StereochemDone" {
            Value::Int(i64::from(prop.as_int()?))
        } else {
            Value::List(
                prop.as_uint_vector()?
                    .iter()
                    .map(|&i| Value::Int(i64::from(i)))
                    .collect(),
            )
        };
        state.push(Value::List(vec![
            value,
            Value::Bool(molecule.properties().is_prop_computed(key)?),
        ]));
    }
    Ok(Value::List(state))
}

fn paired_standardization(
    source: &Molecule,
    value_call: impl FnOnce(&Molecule) -> std::result::Result<Molecule, MoleculeStandardizationError>,
    in_place_call: impl FnOnce(Molecule) -> std::result::Result<Molecule, MoleculeStandardizationError>,
) -> Result<Vec<u8>> {
    let value_source = source.copy();
    match (value_call(&value_source), in_place_call(source.copy())) {
        (Ok(product), Ok(receiver)) => Ok(tasks::success(Value::List(vec![
            charge_state(&product)?,
            charge_state(&receiver)?,
        ]))),
        (Err(value), Err(edited)) if value == edited => {
            let (kind, index, message) = match value {
                MoleculeStandardizationError::HydrogenRemoval(
                    cosmolkit::HydrogenError::Sanitize(cosmolkit::SanitizeError::Properties {
                        source:
                            cosmolkit::PropertyCacheError::Valence(ValenceError::InvalidValence {
                                atom,
                                message,
                                ..
                            }),
                        ..
                    }),
                )
                | MoleculeStandardizationError::MetalDisconnection(
                    MetalDisconnectionError::Valence(ValenceError::InvalidValence {
                        atom,
                        message,
                        ..
                    }),
                ) => ("AtomValenceException", atom, message),
                MoleculeStandardizationError::HydrogenRemoval(
                    cosmolkit::HydrogenError::Sanitize(cosmolkit::SanitizeError::Kekulize {
                        source: leaf @ cosmolkit::KekulizeError::AromaticAtomOutsideRing { atom },
                        ..
                    }),
                ) => ("AtomKekulizeException", atom, leaf.to_string()),
                error => return Err(error.into()),
            };
            Ok(tasks::outcome(
                1,
                Value::List(vec![
                    Value::Text(kind.into()),
                    Value::Int(index.index() as i64),
                    Value::Text(message),
                    standardization_failure_state(&value_source)?,
                    standardization_failure_state(source)?,
                ]),
            ))
        }
        (Err(value), Err(edited)) => Err(format!(
            "value call failed with {value}; in-place call failed with {edited}"
        )
        .into()),
        (Err(error), Ok(_)) => Err(format!("only the value call failed: {error}").into()),
        (Ok(_), Err(error)) => Err(format!("only the in-place call failed: {error}").into()),
    }
}

pub fn evaluate(
    task: &str,
    profiles: &[Json],
    rows: &[String],
    first_index: usize,
    threads: usize,
    pool: &rayon::ThreadPool,
) -> Result<Vec<Vec<Vec<u8>>>> {
    let ordinary = 10usize.saturating_sub(first_index).min(rows.len());
    let has_batch = matches!(
        task,
        "smiles_read" | "sanitize" | "kekulize" | "add_hs" | "remove_hs"
    );
    let mut results = vec![vec![Vec::new(); profiles.len()]; rows.len()];
    let remover = (task == "remove_matched_fragments")
        .then(cosmolkit::FragmentRemover::try_default)
        .transpose()?;
    for (pi, p) in profiles.iter().enumerate() {
        let params = cosmolkit::SmilesParseParams {
            sanitize: if task == "smiles_read" {
                flag(p, "sanitize")?
            } else {
                task != "sanitize"
            },
            remove_hs: if task == "smiles_read" {
                flag(p, "remove_hs")?
            } else {
                task != "sanitize" && task != "remove_hs"
            },
            ..Default::default()
        };
        let n = if has_batch { ordinary } else { rows.len() };
        let singles = pool.install(|| {
            rows[..n]
                .par_iter()
                .map(
                    |text| match Molecule::from_smiles_with_params(text, &params) {
                        Ok(m) => match &remover {
                            Some(remover) => m
                                .without_matched_fragments(remover)
                                .map(|product| tasks::success(state(&product)))
                                .map_err(Into::into),
                            None => scalar_outcome(&m, task, p),
                        }
                        .unwrap_or_else(|e| tasks::failed_error(e.as_ref())),
                        Err(e) => tasks::parse_failure(&e),
                    },
                )
                .collect::<Vec<_>>()
        });
        for (i, v) in singles.into_iter().enumerate() {
            results[i][pi] = v;
        }
        if n == rows.len() {
            continue;
        }
        let runtime = BatchParams {
            errors: Some(BatchErrorMode::KeepErrors),
            n_jobs: Some(threads),
            progress_bar: Some(false),
        };
        let parsed = MoleculeBatch::from_smiles_list_with_params(&rows[n..], &params, &runtime)?;
        let transformed = match task {
            "smiles_read" => parsed.clone(),
            "sanitize" => parsed.sanitize_with_params(&Default::default(), &runtime)?,
            "kekulize" => {
                parsed.with_kekulized_bonds_with_params(&kekulize_params(p)?, &runtime)?
            }
            "add_hs" => parsed.with_hydrogens_with_params(&add_params(p)?, &runtime)?,
            "remove_hs" => parsed.without_hydrogens_with_params(&remove_params(p)?, &runtime)?,
            _ => unreachable!(),
        };
        if transformed.len() != rows.len() - n {
            return Err("batch transform row count mismatch".into());
        }
        for (i, record) in transformed.records().iter().enumerate() {
            results[n + i][pi] = match record {
                BatchRecord::Molecule(m) => tasks::success(state(m)),
                BatchRecord::Error(e) => {
                    use std::error::Error;
                    if matches!(parsed.get(i), Some(BatchRecord::Error(_))) {
                        e.source()
                            .and_then(|e| e.downcast_ref::<cosmolkit::SmilesError>())
                            .map(tasks::parse_failure)
                            .unwrap_or_else(|| tasks::failed_error(e))
                    } else {
                        tasks::failed_error(e)
                    }
                }
            };
        }
    }
    Ok(results)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strict_valence_pair_checks_both_diagnostics_and_rejects_one_sided_failure() {
        let source = Molecule::from_smiles("[C-]#[O+]->[Fe]").unwrap();
        let value_call = Molecule::with_disconnected_metals;
        let reached =
            paired_standardization(&source, value_call, Molecule::disconnect_metals_).unwrap();
        assert_eq!(reached[0], 1);
        assert!(paired_standardization(&source, value_call, Ok).is_err());
        assert_eq!(source.num_bonds(), 2);
    }

    #[test]
    fn core_profiles_and_batch_split_are_explicit() {
        for (task, _) in TASKS {
            for p in profiles(task).unwrap() {
                assert_eq!(normalize(task, p.clone()).unwrap(), p);
            }
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let rows = vec!["CCO".into(); 12];
        let results = evaluate("add_hs", &profiles("add_hs").unwrap(), &rows, 0, 2, &pool).unwrap();
        assert_eq!(results.len(), 12);
        assert!(results.iter().all(|r| r == &results[0]));
    }
}
