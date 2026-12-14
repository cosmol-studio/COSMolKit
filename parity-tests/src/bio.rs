//! Structural file and component projections through the public BIO facade.
use crate::{Result, tasks, value::Value};
use cosmolkit::{BioPdbWriteParams, BioStructure};
use rayon::prelude::*;
use serde::Deserialize;
use serde_json::{Value as Json, json};

pub const TASKS: &[(&str, &str)] = &[
    ("bio_pdb_output", "bio"),
    ("ccd_entry", "bio"),
    ("ccd_component", "bio"),
    ("ccd_molecule", "bio"),
    ("ccd_molecule_sanitized", "bio"),
];

pub(crate) fn is_ccd(task: &str) -> bool {
    TASKS
        .iter()
        .any(|&(name, _)| name == task && name.starts_with("ccd_"))
}

pub(crate) fn evaluate_ccd(
    task: &str,
    profiles: &[Json],
    rows: &[String],
    pool: &rayon::ThreadPool,
) -> Result<Vec<Vec<Vec<u8>>>> {
    pool.install(|| {
        rows.par_iter()
            .map(|text| {
                let row = serde_json::from_str(text)?;
                Ok(profiles
                    .iter()
                    .map(|profile| {
                        ccd_observe(task, &row, Some(profile))
                            .unwrap_or_else(|error| tasks::failed_error(error.as_ref()))
                    })
                    .collect())
            })
            .collect()
    })
}
pub const GEMMI: &str = "0.7.5";
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    id: String,
    format: String,
    text: String,
}

pub fn profiles() -> Vec<Json> {
    (0..32)
        .map(|mask| {
            json!({
                "gemmi_version":GEMMI,"ter_records":mask&1!=0,"numbered_ter":mask&2!=0,
                "ter_ignores_type":mask&4!=0,"preserve_serial":mask&8!=0,"end_record":mask&16!=0
            })
        })
        .collect()
}
pub fn normalize(p: Json) -> Result<Json> {
    let fields = p.as_object().ok_or("BIO profile must be an object")?;
    if fields.len() != 6
        || p["gemmi_version"] != GEMMI
        || [
            "ter_records",
            "numbered_ter",
            "ter_ignores_type",
            "preserve_serial",
            "end_record",
        ]
        .iter()
        .any(|k| !p[*k].is_boolean())
    {
        return Err("invalid BIO profile or Gemmi version".into());
    }
    Ok(p)
}
pub fn evaluate(
    profiles: &[Json],
    rows: &[String],
    pool: &rayon::ThreadPool,
) -> Result<Vec<Vec<Vec<u8>>>> {
    pool.install(|| {
        rows.par_iter()
            .map(|text| -> Result<Vec<Vec<u8>>> {
                let row: Input = serde_json::from_str(text)?;
                if row.id.is_empty() {
                    return Err("BIO input needs an id".into());
                }
                let structure = match row.format.as_str() {
                    "pdb" => BioStructure::from_pdb(&row.text)
                        .map_err(|e| Box::new(e) as Box<dyn std::error::Error>),
                    "cif" => BioStructure::from_mmcif(&row.text)
                        .map_err(|e| Box::new(e) as Box<dyn std::error::Error>),
                    _ => return Err("BIO format must be pdb or cif".into()),
                };
                Ok(profiles
                    .iter()
                    .map(|p| match &structure {
                        Err(error) => tasks::failed_error(error.as_ref()),
                        Ok(s) => s
                            .to_pdb_with_params(&BioPdbWriteParams {
                                ter_records: p["ter_records"].as_bool().unwrap(),
                                numbered_ter: p["numbered_ter"].as_bool().unwrap(),
                                ter_ignores_type: p["ter_ignores_type"].as_bool().unwrap(),
                                preserve_serial: p["preserve_serial"].as_bool().unwrap(),
                                end_record: p["end_record"].as_bool().unwrap(),
                            })
                            .map(|text| tasks::success(Value::Bytes(text.into_bytes())))
                            .unwrap_or_else(|e| tasks::failed_error(&e)),
                    })
                    .collect())
            })
            .collect()
    })
}

/// Versions belong to the existing profile identity, including the fixed cases.
pub(crate) fn ccd_profile(task: &str) -> Json {
    let mut profile = json!({"result": "ccd_v1", "gemmi_version": GEMMI});
    if matches!(task, "ccd_component" | "ccd_cases") {
        profile["biotite"] = json!("2.0.0");
    }
    if matches!(
        task,
        "ccd_molecule" | "ccd_molecule_sanitized" | "ccd_cases"
    ) {
        profile["pdbeccdutils"] = json!("2.0.1");
    }
    profile
}

pub(crate) fn normalize_ccd(task: &str, profile: Json) -> Result<Json> {
    let mut expected = ccd_profile(task);
    if task == "ccd_component" && profile.get("use_ideal_coord").is_some() {
        for key in ["use_ideal_coord", "allow_missing_coord", "filter_by_block"] {
            expected[key] = json!(
                profile[key]
                    .as_bool()
                    .ok_or("CCD component switches must be booleans")?
            );
        }
    }
    if profile != expected {
        return Err("invalid CCD options or reference versions".into());
    }
    Ok(profile)
}

pub(crate) fn ccd_observe(task: &str, row: &Json, profile: Option<&Json>) -> Result<Vec<u8>> {
    let name = row["block"].as_str().ok_or("CCD block selector required")?;
    let text = row["text"].as_str().ok_or("CCD source text required")?;
    let dictionary = match cosmolkit::CcdDictionary::from_cif(text) {
        Ok(doc) => doc,
        Err(error) if error.kind() == cosmolkit::CifReadErrorKind::DuplicateName => {
            return Ok(tasks::outcome(
                1,
                Value::Text(format!("{}: {}", error.source(), error.message())),
            ));
        }
        Err(error) => return Err(error.into()),
    };
    let entry = dictionary.get(name);
    if task == "ccd_entry" {
        let codes = Value::List(
            dictionary
                .codes()
                .into_iter()
                .map(|s| Value::Text(s.to_owned()))
                .collect(),
        );
        let Some(entry) = entry else {
            return Ok(tasks::success(Value::List(vec![codes, Value::Null])));
        };
        let mut categories = Vec::new();
        for category in entry.category_names() {
            let mut columns = Vec::new();
            for tag in entry.column_names(&category)? {
                let raw = entry.raw_column(tag).ok_or("missing raw column")?;
                let decoded = entry.column(tag).ok_or("missing decoded column")?;
                columns.push(Value::List(vec![
                    Value::Text(tag.to_owned()),
                    Value::List(raw.into_iter().map(|v| Value::Text(v.to_owned())).collect()),
                    Value::List(
                        decoded
                            .into_iter()
                            .map(|v| v.map_or(Value::Null, Value::Text))
                            .collect(),
                    ),
                ]));
            }
            categories.push(Value::List(vec![
                Value::Text(category),
                Value::List(columns),
            ]));
        }
        return Ok(tasks::success(Value::List(vec![
            codes,
            Value::List(vec![
                Value::Text(entry.name().to_owned()),
                Value::List(categories),
            ]),
        ])));
    }
    let entry = entry.ok_or("CCD projection requires an existing entry")?;
    match task {
        "ccd_component" => {
            if let Some(p) = profile.filter(|p| p.get("use_ideal_coord").is_some()) {
                let select = p["filter_by_block"].as_bool().ok_or("missing CCD filter")?;
                ccd_component(
                    &entry,
                    &json!({
                        "use_ideal_coord":p["use_ideal_coord"],
                        "allow_missing_coord":p["allow_missing_coord"],
                        "res_name":select.then_some(name)
                    }),
                )
            } else {
                ccd_component(&entry, row.get("params").unwrap_or(&json!({})))
            }
        }
        "ccd_molecule" | "ccd_molecule_sanitized" => {
            ccd_molecule(&entry, task == "ccd_molecule_sanitized")
        }
        _ => Err(format!("unknown CCD projection {task}").into()),
    }
}

/// Compare Biotite's ordered annotation columns, binary32 positions, optional
/// ordered bonds and all warning messages, including warnings before a failure.
pub(crate) fn ccd_component(
    entry: &cosmolkit::CcdEntry,
    params: &serde_json::Value,
) -> crate::Result<Vec<u8>> {
    use cosmolkit::{CcdComponentErrorKind as Kind, CcdComponentParams};

    let fields = params
        .as_object()
        .ok_or("CCD component options must be an object")?;
    let mut options = CcdComponentParams::default();
    for (key, value) in fields {
        match key.as_str() {
            "use_ideal_coord" => {
                options.use_ideal_coord =
                    value.as_bool().ok_or("use_ideal_coord must be boolean")?;
            }
            "allow_missing_coord" => {
                options.allow_missing_coord = value
                    .as_bool()
                    .ok_or("allow_missing_coord must be boolean")?;
            }
            "res_name" => options.res_name = serde_json::from_value(value.clone())?,
            _ => return Err(format!("unknown CCD component option {key}").into()),
        }
    }
    let result = if fields.is_empty() {
        entry.component_atoms()
    } else {
        entry.component_atoms_with_params(&options)
    };
    let warnings =
        |messages: Vec<String>| Value::List(messages.into_iter().map(Value::Text).collect());
    let component = match result {
        Ok(component) => component,
        Err(error) => {
            let class = match error.kind {
                Kind::InvalidFile => "InvalidFileError",
                Kind::Deserialization => "DeserializationError",
                Kind::Key => "KeyError",
                Kind::Index => "IndexError",
                Kind::Value => "ValueError",
                Kind::Overflow => "OverflowError",
            };
            return Ok(tasks::outcome(
                1,
                Value::List(vec![
                    Value::Text(class.into()),
                    Value::Text(error.message),
                    warnings(error.warnings),
                ]),
            ));
        }
    };

    let count = component.atoms.len();
    let names = [
        "chain_id",
        "res_id",
        "ins_code",
        "res_name",
        "hetero",
        "atom_name",
        "element",
        "charge",
    ];
    let mut columns = names.map(|_| Vec::with_capacity(count));
    for atom in component.atoms {
        columns[0].push(Value::Text(atom.chain_id));
        columns[1].push(Value::Int(atom.res_id));
        columns[2].push(Value::Text(atom.ins_code));
        columns[3].push(Value::Text(atom.res_name));
        columns[4].push(Value::Bool(atom.hetero));
        columns[5].push(Value::Text(atom.atom_name));
        columns[6].push(Value::Text(atom.element));
        columns[7].push(Value::Int(atom.charge));
    }
    let annotations = names
        .into_iter()
        .zip(columns)
        .map(|(name, values)| Value::List(vec![Value::Text(name.into()), Value::List(values)]))
        .collect();
    // Exact widening lets the shared Float comparison apply its NaN rule.
    let coordinates = component
        .coordinates
        .into_iter()
        .map(|row| Value::List(row.map(|x| Value::float(f64::from(x))).into()))
        .collect();
    let bonds = component.bonds.map_or(Value::Null, |bonds| {
        let rows = bonds
            .into_iter()
            .map(|bond| {
                Value::List(vec![
                    Value::Int(i64::from(bond.atom1.value())),
                    Value::Int(i64::from(bond.atom2.value())),
                    Value::Int(i64::from(bond.bond_type as u8)),
                ])
            })
            .collect();
        Value::List(vec![
            Value::Int(count as i64),
            Value::Text("uint32".into()),
            Value::List(rows),
        ])
    });
    Ok(tasks::success(Value::List(vec![
        Value::List(annotations),
        Value::Text("float32".into()),
        Value::List(coordinates),
        bonds,
        warnings(component.warnings),
    ])))
}

/// Keep the public, ordered property dictionaries, including computed names
/// and the atom and bond stereo properties. Python exposes both RDKit integer
/// tags as int. Text is decoded strictly, with no auto-conversion of names.
fn ccd_molecule_properties<'a>(
    properties: impl Iterator<Item = (&'a cosmolkit::PropertyText, &'a cosmolkit::PropertyValue)>,
) -> Result<Value> {
    use cosmolkit::PropertyValue as P;
    let mut entries = Vec::with_capacity(properties.size_hint().0);
    for (key, value) in properties {
        let value = match value {
            P::String(s) => Value::Text(s.as_str()?.to_owned()),
            P::Int(n) => Value::Int(i64::from(*n)),
            P::UInt(n) => Value::Int(i64::from(*n)),
            P::Double(n) => Value::float(*n),
            P::Bool(b) => Value::Bool(*b),
            P::IntVector(v) => Value::List(v.iter().map(|&n| Value::Int(i64::from(n))).collect()),
            P::UIntVector(v) => Value::List(v.iter().map(|&n| Value::Int(i64::from(n))).collect()),
            P::StringVector(v) => Value::List(
                v.iter()
                    .map(|s| Ok(Value::Text(s.as_str()?.to_owned())))
                    .collect::<Result<Vec<_>>>()?,
            ),
        };
        entries.push(Value::List(vec![
            Value::Text(key.as_str()?.to_owned()),
            value,
        ]));
    }
    Ok(Value::List(entries))
}

fn ccd_molecule_failure(error: cosmolkit::CcdConversionError) -> Vec<u8> {
    use cosmolkit::{CcdConversionError::Reader, CcdMoleculeError as E, KekulizeError as K};
    let rejection = |kind: &str, message: String| {
        tasks::outcome(
            1,
            Value::List(vec![Value::Text(kind.into()), Value::Text(message)]),
        )
    };
    let Reader(ref failure) = error else {
        return tasks::failed_error(&error);
    };
    let kind = match failure {
        E::Macromolecule | E::MissingCategories(_) => "CCDUtilsError",
        E::EmptyElement { .. } | E::IncompleteModifiedDate => "IndexError",
        E::ChargeOverflow { .. } | E::ModifiedDateOverflow(_) => "OverflowError",
        E::MissingNullableProperty { .. } | E::MissingStringProperty { .. } => "TypeError",
        E::MissingReleaseStatus => "AttributeError",
        E::InvalidModifiedDate(_) => "ValueError",
        E::MissingAtomId => "RuntimeError",
        E::Element { .. } => "ElementLookup",
        E::Coordinate(cosmolkit::CoordinateValidationError::RowCount { .. }) => {
            return rejection("ConformerSize", "Number of atom mismatch".into());
        }
        E::Sanitize(cosmolkit::SanitizeError::Kekulize { source, .. }) => {
            let class = match source {
                K::NotKekulizable { .. } => "KekulizeException",
                K::AromaticAtomOutsideRing { .. } | K::PostconditionValenceMismatch { .. } => {
                    "AtomKekulizeException"
                }
                K::Valence(cosmolkit::ValenceError::InvalidValence { .. }) => {
                    "AtomValenceException"
                }
                _ => return tasks::failed_error(&error),
            };
            return rejection(class, source.to_string());
        }
        // A missing six-column table can crash the native reader. The typed
        // CK failure remains distinct from every comparable rejection.
        E::MissingConformerTable { .. } => "MissingConformerTable",
        _ => return tasks::failed_error(&error),
    };
    rejection(kind, failure.to_string())
}

pub(crate) fn ccd_molecule(entry: &cosmolkit::CcdEntry, sanitize: bool) -> Result<Vec<u8>> {
    let result = match entry.to_molecule_with_params(&cosmolkit::CcdMoleculeParams::new(sanitize)) {
        Ok(result) => result,
        Err(error) => return Ok(ccd_molecule_failure(error)),
    };
    let (mol, props, descriptors, warnings, errors, sanitized) = result.into_parts();
    // The non-strict recovery branch also has cached valence observations.
    // Never attempt a valence read on a graph built with sanitization off.
    let graph = if sanitize {
        crate::chemistry::charge_state(&mol)?
    } else {
        crate::chemistry::state(&mol)
    };
    let atom_properties = mol
        .topology()
        .atoms
        .iter()
        .map(|a| ccd_molecule_properties(cosmolkit::ordered_atom_properties(a)))
        .collect::<Result<Vec<_>>>()?;
    let bond_properties = mol
        .bonds()
        .iter()
        .map(|b| ccd_molecule_properties(cosmolkit::ordered_bond_properties(b)))
        .collect::<Result<Vec<_>>>()?;
    let mut conformer_properties = Vec::new();
    for conformer in mol.conformers_3d() {
        let mut fields = Vec::new();
        for (key, value) in conformer.props() {
            fields.push(Value::List(vec![
                Value::Text(key.as_str()?.to_owned()),
                Value::Text(value.as_str()?.to_owned()),
            ]));
        }
        conformer_properties.push(Value::List(fields));
    }
    let metadata = Value::List(vec![
        Value::Text(props.id),
        Value::Text(props.name),
        Value::Text(props.formula),
        Value::Text(props.modified_date.to_string()),
        Value::Int(props.pdbx_release_status as i64),
        Value::float(props.weight),
    ]);
    let records = descriptors.into_iter().map(|record| {
        Value::List(vec![
            Value::Text(record.descriptor_type),
            Value::Text(record.program),
            Value::Text(record.program_version),
            Value::Text(record.value),
        ])
    });
    Ok(tasks::success(Value::List(vec![
        Value::List(warnings.into_iter().map(Value::Text).collect()),
        Value::List(errors.into_iter().map(Value::Text).collect()),
        Value::Bool(sanitized),
        graph,
        ccd_molecule_properties(mol.properties().ordered_props())?,
        Value::List(atom_properties),
        Value::List(bond_properties),
        crate::geometry::coordinates(&mol),
        Value::List(conformer_properties),
        metadata,
        Value::List(records.collect()),
    ])))
}

pub(crate) fn assembly(row: &Json) -> Result<Value> {
    use Value::{Int, List, Text};
    let input = BioStructure::from_mmcif(row["text"].as_str().ok_or("missing mmCIF")?)?;
    let data = input
        .with_assembly(row["assembly"].as_str().ok_or("missing assembly")?)?
        .into_parts();
    let address = |a: &cosmolkit::AtomAddress| {
        let r = a.residue();
        List(vec![
            Text(a.chain_name().as_str().to_owned()),
            Text(r.name().as_str().to_owned()),
            r.sequence_number()
                .map_or(Value::Null, |n| Int(i64::from(n))),
            Int(i64::from(r.insertion_code().unwrap_or(b' '))),
            Text(r.segment().to_owned()),
            Text(a.logical_atom_name().to_owned()),
            Int(i64::from(a.altloc())),
        ])
    };
    let entity = |id: Option<cosmolkit::BioEntityId>| {
        id.map_or(Value::Null, |id| Int(i64::from(id.value())))
    };
    let xyz = |p: &[f64]| List(p.iter().copied().map(Value::float).collect());
    let crystal = data.crystal.as_ref().ok_or("missing expansion cell")?;
    let cell = crystal.cell();
    Ok(List(vec![
        List(
            data.models
                .iter()
                .map(|m| {
                    List(vec![
                        Int(i64::from(m.source_model_number().unwrap())),
                        Int(i64::from(m.chain_span().len())),
                    ])
                })
                .collect(),
        ),
        List(
            data.chains
                .iter()
                .map(|c| {
                    List(vec![
                        Text(c.source().auth_chain_id().unwrap().as_str().to_owned()),
                        Text(c.source().label_asym_id().unwrap_or_default().to_owned()),
                        entity(c.entity_id()),
                        Int(i64::from(c.residue_span().len())),
                    ])
                })
                .collect(),
        ),
        List(
            data.residues
                .iter()
                .map(|r| {
                    List(vec![
                        Text(r.name().as_str().to_owned()),
                        Text(r.source().subchain_id().unwrap_or_default().to_owned()),
                        Text(r.source().label_entity_id().unwrap_or_default().to_owned()),
                        entity(r.entity_id()),
                        Int(i64::from(r.atom_span().len())),
                    ])
                })
                .collect(),
        ),
        List(
            data.atoms
                .iter()
                .zip(data.coordinates.positions())
                .map(|(a, p)| {
                    List(vec![
                        Text(a.name().as_str().to_owned()),
                        Int(i64::from(a.source().serial().unwrap().value())),
                        Value::float(a.occupancy()),
                        Value::float(a.b_iso()),
                        xyz(p),
                        xyz(a.anisou()),
                    ])
                })
                .collect(),
        ),
        List(
            data.entities
                .iter()
                .map(|e| {
                    List(vec![
                        Text(e.source().source_entity_id().to_owned()),
                        List(e.subchains().iter().cloned().map(Text).collect()),
                    ])
                })
                .collect(),
        ),
        List(
            data.connections
                .iter()
                .map(|c| {
                    List(vec![
                        Text(c.name.clone()),
                        address(&c.partner1),
                        address(&c.partner2),
                    ])
                })
                .collect(),
        ),
        List(
            data.cispeps
                .iter()
                .map(|p| List(vec![address(&p.partner_c), address(&p.partner_n)]))
                .collect(),
        ),
        List(
            data.helices
                .iter()
                .map(|h| List(vec![address(&h.start), address(&h.end)]))
                .collect(),
        ),
        List(
            data.sheets
                .iter()
                .map(|sheet| {
                    List(
                        sheet
                            .strands
                            .iter()
                            .map(|s| {
                                List(vec![
                                    address(&s.start),
                                    address(&s.end),
                                    address(&s.hbond_atom1),
                                    address(&s.hbond_atom2),
                                ])
                            })
                            .collect(),
                    )
                })
                .collect(),
        ),
        Text(crystal.space_group_hm().unwrap_or_default().into()),
        xyz(&[cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma]),
        Int(data.assemblies.len() as i64),
    ]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ccd_unsigned_vectors_match_python_integer_lists() {
        use Value::{Int, List, Text};

        let key = cosmolkit::PropertyText::from("indices");
        let value = cosmolkit::PropertyValue::UIntVector(vec![u32::MAX, 0, 0]);
        let expected = List(vec![Int(4_294_967_295), Int(0), Int(0)]);

        assert_eq!(
            ccd_molecule_properties(std::iter::once((&key, &value))).unwrap(),
            List(vec![List(vec![Text("indices".into()), expected])])
        );
    }

    #[test]
    fn bio_fields_and_all_five_switches_are_explicit() {
        let p = profiles();
        assert_eq!(p.len(), 32);
        for profile in &p {
            assert_eq!(normalize(profile.clone()).unwrap(), *profile);
        }
        let rows = include_str!("../testdata/bio/small.jsonl")
            .lines()
            .map(str::to_owned)
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), 2);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let output = evaluate(&p, &rows, &pool).unwrap();
        assert_eq!(output.len(), 2);
        assert!(output.iter().flatten().all(|v| v[0] == 0));
    }
}
