//! Fixed regressions use explicit self-contained rows, not historical runners.
use crate::{Result, tasks, value::Value};
use cosmolkit::*;
use rayon::prelude::*;
use serde_json::{Value as Json, json};

pub const COORDGEN_TASK: (&str, &str) = ("coordgen_upstream", "special");
pub const TASKS: &[(&str, &str)] = &[
    COORDGEN_TASK,
    ("tetrahedral_geometry", "special"),
    ("pains_upstream", "special"),
    ("fragment_policy_cases", "special"),
    ("charge_policy_cases", "special"),
    ("structure_tags", "special"),
    ("forcefield_optimizers", "special"),
    ("molalign_focused", "special"),
    ("conformer_fixed19", "special"),
    ("conformer_library", "special"),
    ("tautomer_focused", "special"),
    ("tautomer_long_conjugated", "special"),
    ("resonance_supplier", "special"),
    ("mmff_builtin", "special"),
    ("forcefield_properties", "special"),
    ("mcs_upstream", "special"),
    ("mcs_jnk1", "special"),
    ("bio_mmcif_switches", "special"),
    ("bio_assembly", "special"),
    ("ccd_cases", "special"),
];
pub fn input(task: &str) -> Option<&'static str> {
    match task {
        "coordgen_upstream" => Some("testdata/special/coordgen_upstream.jsonl"),
        "pains_upstream" => Some("testdata/special/pains_upstream.jsonl"),
        "fragment_policy_cases" => Some("testdata/special/fragment_policy_cases.jsonl"),
        "charge_policy_cases" => Some("testdata/special/charge_policy_cases.jsonl"),
        "tetrahedral_geometry" => Some("testdata/special/tetrahedral_geometry.jsonl"),
        "structure_tags" => Some("testdata/special/structure_tags.jsonl"),
        "forcefield_optimizers" => Some("testdata/special/forcefield_optimizers.jsonl"),
        "molalign_focused" => Some("testdata/special/molalign_focused.jsonl"),
        "conformer_fixed19" => Some("testdata/special/conformer_fixed19.jsonl"),
        "conformer_library" => Some("testdata/special/conformer_library.jsonl"),
        "tautomer_focused" => Some("testdata/special/tautomer_focused.jsonl"),
        "tautomer_long_conjugated" => Some("testdata/special/tautomer_long_conjugated.jsonl"),
        "resonance_supplier" => Some("testdata/special/resonance_supplier.jsonl"),
        "mmff_builtin" => Some("testdata/special/mmff_builtin.jsonl"),
        "forcefield_properties" => Some("testdata/special/forcefield_properties.jsonl"),
        "mcs_upstream" => Some("testdata/special/mcs_upstream.jsonl"),
        "mcs_jnk1" => Some("testdata/special/mcs_jnk1.jsonl"),
        "bio_mmcif_switches" => Some("testdata/special/bio_mmcif_switches.jsonl"),
        "bio_assembly" => Some("testdata/special/bio_assembly.jsonl"),
        "ccd_cases" => Some("testdata/special/ccd_cases.jsonl"),
        _ => None,
    }
}
pub fn profiles(task: &str) -> Vec<Json> {
    vec![if task == "structure_tags" {
        json!({"result":"typed_structure_state_v1","error_result":"no_return_value","source_preservation":"cow_atomic"})
    } else if task == "bio_assembly" {
        json!({"result":"assembly_add_number_v2","gemmi_version":crate::bio::GEMMI})
    } else if task == "bio_mmcif_switches" {
        json!({"result":"complete_mmcif_switch_matrix_v1","gemmi_version":crate::bio::GEMMI})
    } else if task == "ccd_cases" {
        crate::bio::ccd_profile(task)
    } else if task == "charge_policy_cases" {
        json!({"result":"indexed_charge_outcome_v4"})
    } else if task == "resonance_supplier" {
        json!({"result":"ordered_indexed_slots_v1"})
    } else {
        json!({"result":"complete_fixed_case_v1"})
    }]
}
pub fn normalize(task: &str, p: Json) -> Result<Json> {
    if !profiles(task).contains(&p) {
        return Err("fixed regression parameters belong in its input rows".into());
    }
    Ok(p)
}
pub(crate) fn molecule(row: &Json) -> Result<Molecule> {
    let text = row["text"].as_str().ok_or("missing molecule text")?;
    let sanitize = row["sanitize"].as_bool().ok_or("missing sanitize")?;
    let remove_hs = row["remove_hs"].as_bool().ok_or("missing remove_hs")?;
    match row["format"].as_str() {
        Some("smiles") => Ok(Molecule::from_smiles_with_params(
            text,
            &SmilesParseParams {
                sanitize,
                remove_hs,
                ..Default::default()
            },
        )?),
        Some("mol") => Ok(Molecule::from_mol_with_params(
            text,
            &SdfReadParams {
                sanitize,
                remove_hs,
                ..Default::default()
            },
        )?),
        _ => Err("unknown fixed input format".into()),
    }
}
fn mmff(m: &Molecule, variant: &str) -> Result<Value> {
    let available = m.mmff_has_all_molecule_params()?;
    let p = m.mmff_properties_with_params(&MmffPropertiesParams {
        mmff_variant: match variant {
            "MMFF94" => MmffVariant::Mmff94,
            "MMFF94s" => MmffVariant::Mmff94s,
            _ => return Err(format!("unknown MMFF variant: {variant}").into()),
        },
    })?;
    let atoms = if p.is_valid() {
        Value::List(
            (0..m.num_atoms())
                .map(|i| {
                    Ok(Value::List(vec![
                        Value::Int(p.atom_type(i.into())? as i64),
                        Value::float(p.formal_charge(i.into())?),
                        Value::float(p.partial_charge(i.into())?),
                    ]))
                })
                .collect::<Result<_>>()?,
        )
    } else {
        Value::Null
    };
    Ok(Value::List(vec![
        Value::Int(m.num_atoms() as i64),
        Value::Bool(available),
        Value::Bool(p.is_valid()),
        atoms,
    ]))
}

fn mcs_params(values: &Json) -> Result<McsParameters> {
    let mut p = McsParameters::default();
    macro_rules! fields {($target:expr, $value:expr, $($name:ident),*) => {
        for (key,value) in $value.as_object().ok_or("MCS parameters must be an object")? {
            match key.as_str() {$(stringify!($name)=>$target.$name=serde_json::from_value(value.clone())?,)* _=>return Err(format!("unknown MCS field {key}").into())}
        }
    };}
    for (key, v) in values.as_object().ok_or("missing MCS parameters")? {
        match key.as_str() {
            "atom_comparator" => {
                p.atom_comparator = match v.as_str() {
                    Some("any") => McsAtomComparator::AtomCompareAny,
                    Some("elements") => McsAtomComparator::AtomCompareElements,
                    Some("isotopes") => McsAtomComparator::AtomCompareIsotopes,
                    Some("any_heavy_atom") => McsAtomComparator::AtomCompareAnyHeavyAtom,
                    _ => return Err("invalid MCS atom comparator".into()),
                }
            }
            "bond_comparator" => {
                p.bond_comparator = match v.as_str() {
                    Some("any") => McsBondComparator::BondCompareAny,
                    Some("order") => McsBondComparator::BondCompareOrder,
                    Some("order_exact") => McsBondComparator::BondCompareOrderExact,
                    _ => return Err("invalid MCS bond comparator".into()),
                }
            }
            "atom_compare_parameters" => fields!(
                p.atom_compare_parameters,
                v,
                match_valences,
                match_chiral_tag,
                match_formal_charge,
                ring_matches_ring_only,
                complete_rings_only,
                match_isotope,
                max_distance
            ),
            "bond_compare_parameters" => fields!(
                p.bond_compare_parameters,
                v,
                ring_matches_ring_only,
                complete_rings_only,
                match_fused_rings,
                match_fused_rings_strict,
                match_stereo
            ),
            _ => fields!(
                p,
                json!({key:v}),
                store_all,
                maximize_bonds,
                threshold,
                timeout,
                verbose,
                initial_seed
            ),
        }
    }
    Ok(p)
}
fn mcs(row: &Json) -> Result<Value> {
    let mols = row["molecules"]
        .as_array()
        .ok_or("missing MCS molecules")?
        .iter()
        .map(molecule)
        .collect::<Result<Vec<_>>>()?;
    let before = mols
        .iter()
        .map(Molecule::to_binary)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let result = maximum_common_substructure_with_params(
        &mols.iter().collect::<Vec<_>>(),
        &mcs_params(&row["case"]["parameters"])?,
    )?;
    if !result.completed {
        return Ok(Value::List(vec![Value::Bool(false)]));
    }
    let query = if let Some(q) = &result.query {
        Value::List(vec![
            Value::Int(q.num_atoms() as i64),
            Value::Int(q.num_bonds() as i64),
            Value::Bytes(write_smarts(q, &SmartsWriteParams::default())?.into_bytes()),
            Value::List(
                mols.iter()
                    .map(|m| m.has_substruct_match(q).map(Value::Bool))
                    .collect::<std::result::Result<_, _>>()?,
            ),
        ])
    } else {
        Value::Null
    };
    let mut alternatives = result
        .degenerate
        .keys()
        .map(|s| s.as_bytes().to_vec())
        .collect::<Vec<_>>();
    alternatives.sort(); // Unordered map keys only, not SMARTS normalization.
    if before
        != mols
            .iter()
            .map(Molecule::to_binary)
            .collect::<std::result::Result<Vec<_>, _>>()?
    {
        return Err("MCS modified an input".into());
    }
    Ok(Value::List(vec![
        Value::Bool(true),
        Value::Int(result.atom_count as i64),
        Value::Int(result.bond_count as i64),
        Value::Bytes(result.smarts.into_bytes()),
        Value::List(alternatives.into_iter().map(Value::Bytes).collect()),
        query,
    ]))
}

macro_rules! cif_switches {($($field:ident),*)=>{
    pub const CIF_FLAGS:&[&str]=&[$(stringify!($field),)*"auth_all"];
    fn cif_params(all:bool,flag:&str)->BioMmcifWriteParams { BioMmcifWriteParams {
        $($field:if flag==stringify!($field){!all}else{all},)*auth_all:flag=="auth_all",modres:all,..Default::default()
    }}
};}
cif_switches!(
    atoms,
    block_name,
    entry,
    database_status,
    author,
    cell,
    symmetry,
    entity,
    entity_poly,
    struct_ref,
    chem_comp,
    exptl,
    diffrn,
    reflns,
    refine,
    title_keywords,
    ncs,
    struct_asym,
    origx,
    struct_conf,
    struct_sheet,
    struct_biol,
    assembly,
    conn,
    cis,
    scale,
    atom_type,
    entity_poly_seq,
    tls,
    software,
    group_pdb
);
fn cif(row: &Json) -> Result<Value> {
    let folder = tempfile::tempdir()?;
    let filename = std::path::Path::new(
        row["case"]["input"]
            .as_str()
            .ok_or("missing BIO filename")?,
    )
    .file_name()
    .ok_or("missing filename")?;
    let path = folder.path().join(filename);
    std::fs::write(&path, row["text"].as_str().ok_or("missing BIO text")?)?;
    let s = BioStructure::read(&path).map_err(|e| format!("BIO fixed input read failed: {e}"))?;
    Ok(Value::List(
        [false, true]
            .into_iter()
            .flat_map(|all| CIF_FLAGS.iter().map(move |flag| (all, *flag)))
            .map(|(all, flag)| {
                s.to_mmcif_with_params(&cif_params(all, flag))
                    .map(|s| Value::Bytes(s.into_bytes()))
            })
            .collect::<std::result::Result<_, _>>()?,
    ))
}
#[derive(serde::Deserialize)]
#[serde(tag = "method", rename_all = "snake_case", deny_unknown_fields)]
enum FragmentPolicy {
    Choose {
        prefer_organic: bool,
        use_atom_count: bool,
        count_heavy_atoms_only: bool,
    },
    Remove {
        rules: Option<Vec<(String, String)>>,
        leave_last: bool,
        skip_if_all_match: bool,
    },
}

fn policy_input_failure(error: Box<dyn std::error::Error + Send + Sync>) -> Result<Vec<u8>> {
    if let Some(error) = error.downcast_ref::<SmilesError>() {
        return Ok(tasks::parse_failure(error));
    }
    if matches!(
        error.downcast_ref::<SdfError>(),
        Some(SdfError::Read(
            SdfReadError::Empty
                | SdfReadError::Counts
                | SdfReadError::Field { .. }
                | SdfReadError::Parse(_)
        ))
    ) {
        return Ok(tasks::rejected());
    }
    Err(error)
}

fn fragment_policy_case(row: &Json) -> Result<Vec<u8>> {
    const SOURCE_INDEX: &str = "sourceIndex";
    let mut mol = match molecule(row) {
        Ok(mol) => mol,
        Err(error) => return policy_input_failure(error),
    };
    if row["update_property_cache"] == true {
        mol = mol.with_assigned_valence_with_params(&ValenceParams {
            strict: false,
            ..Default::default()
        })?;
    }
    for index in 0..mol.num_atoms() {
        mol =
            mol.set_atom_property_int_(AtomId::new(index), SOURCE_INDEX, i32::try_from(index)?)?;
    }
    let in_place = row["in_place"].as_bool().ok_or("missing in_place")?;
    match serde_json::from_value(row["policy"].clone())? {
        FragmentPolicy::Choose {
            prefer_organic,
            use_atom_count,
            count_heavy_atoms_only,
        } => {
            let chooser = LargestFragmentChooser {
                prefer_organic,
                use_atom_count,
                count_heavy_atoms_only,
            };
            if in_place {
                mol = mol.choose_largest_fragment_(&chooser)?;
            } else {
                mol = mol.with_largest_fragment_chosen(&chooser)?;
            }
        }
        FragmentPolicy::Remove {
            rules,
            leave_last,
            skip_if_all_match,
        } => {
            let remover = match rules {
                Some(pairs) => {
                    FragmentRemover::from_rules(&pairs, leave_last, skip_if_all_match, false)?
                }
                None => FragmentRemover::new(leave_last, skip_if_all_match)?,
            };
            if in_place {
                mol = mol.remove_matched_fragments_(&remover)?;
            } else {
                mol = mol.without_matched_fragments(&remover)?;
            }
        }
    }
    let indices = (0..mol.num_atoms())
        .map(|index| {
            let source = mol
                .atom_property_int(AtomId::new(index), SOURCE_INDEX)?
                .ok_or("retained atom lost its source index")?;
            Ok(Value::Int(i64::from(source)))
        })
        .collect::<Result<_>>()?;
    Ok(tasks::success(Value::List(vec![
        crate::chemistry::state(&mol),
        Value::List(indices),
    ])))
}

fn charge_policy_case(row: &Json) -> Result<Vec<u8>> {
    let mol = match molecule(row) {
        Ok(mol) => mol,
        Err(error) => return policy_input_failure(error),
    };
    let before = crate::chemistry::state(&mol);
    let in_place = row["in_place"].as_bool().ok_or("missing in_place")?;
    let result = match row["method"].as_str() {
        Some("reionize") if in_place => mol.clone().reionize_(),
        Some("reionize") => mol.with_reionized_sites(),
        Some("uncharge") => {
            let params = cosmolkit::UnchargerParams {
                canonical_order: row["canonical_order"]
                    .as_bool()
                    .ok_or("missing canonical_order")?,
                force: row["force"].as_bool().ok_or("missing force")?,
                protonation_only: row["protonation_only"]
                    .as_bool()
                    .ok_or("missing protonation_only")?,
            };
            if in_place {
                mol.clone().uncharge_with_params_(&params)
            } else {
                mol.with_uncharged_sites_with_params(&params)
            }
        }
        _ => return Err("unknown charge policy".into()),
    };
    match result {
        Ok(product) => Ok(tasks::success(Value::List(vec![
            before,
            crate::chemistry::state(if in_place { &product } else { &mol }),
            crate::chemistry::charge_state(&product)?,
        ]))),
        Err(OperationError::ChargeStandardization(ChargePolicyError::PartialValence(
            ValenceError::InvalidValence { message, .. },
        ))) => Ok(tasks::outcome(
            1,
            Value::List(vec![
                Value::Text("AtomValenceException".into()),
                Value::Text(message),
                before,
                crate::chemistry::charge_state(&mol)?,
            ]),
        )),
        Err(error) => Err(error.into()),
    }
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ResonanceCaseParams {
    kekule_all: Option<bool>,
    max_structures: Option<u32>,
    allow_incomplete_octets: Option<bool>,
    allow_charge_separation: Option<bool>,
    unconstrained_cations: Option<bool>,
    unconstrained_anions: Option<bool>,
}

fn resonance_supplier(row: &Json) -> Result<Vec<u8>> {
    let smiles = row["smiles"].as_str().ok_or("missing resonance SMILES")?;
    let mut mol = match Molecule::from_smiles(smiles) {
        Ok(mol) => mol,
        Err(error) => return Ok(tasks::parse_failure(&error)),
    };
    if let Some(order) = row.get("atom_order") {
        let order: Vec<usize> = serde_json::from_value(order.clone())?;
        let order: Vec<_> = order.into_iter().map(AtomId::new).collect();
        mol = mol.with_atoms_renumbered(&order)?;
    }
    let supplier = match row.get("params") {
        Some(params) => {
            let case: ResonanceCaseParams = serde_json::from_value(params.clone())?;
            let defaults = ResonanceParams::default();
            mol.enumerate_resonance_with_params(&ResonanceParams {
                kekule_all: case.kekule_all.unwrap_or(defaults.kekule_all),
                max_structures: case.max_structures.unwrap_or(defaults.max_structures),
                allow_incomplete_octets: case.allow_incomplete_octets,
                allow_charge_separation: case.allow_charge_separation,
                unconstrained_cations: case.unconstrained_cations,
                unconstrained_anions: case.unconstrained_anions,
                ..defaults
            })?
        }
        None => mol.enumerate_resonance()?,
    };

    // Record holes at their original indices; an unexpected error is not a hole.
    let slots = (0..supplier.len())
        .map(|index| {
            Ok(supplier
                .get(index)?
                .as_ref()
                .map_or(Value::Null, crate::chemistry::state))
        })
        .collect::<Result<_>>()?;
    Ok(tasks::success(Value::List(slots)))
}

fn observe(task: &str, row: &Json) -> Result<Vec<u8>> {
    if task == "resonance_supplier" {
        return resonance_supplier(row);
    }
    if task == "ccd_cases" {
        return crate::bio::ccd_observe(row["case"].as_str().ok_or("missing CCD case")?, row, None);
    }
    if task == "fragment_policy_cases" {
        return fragment_policy_case(row);
    }
    if task == "charge_policy_cases" {
        return charge_policy_case(row);
    }
    if task == "pains_upstream" {
        let m = match molecule(row) {
            Ok(m) => m,
            Err(error) => return Ok(tasks::failed_error(error.as_ref())),
        };
        return crate::chemistry::pains(&m, &row["params"])
            .map(tasks::success)
            .or_else(|error| Ok(tasks::failed_error(error.as_ref())));
    }
    if task == "structure_tags" {
        return crate::structure_tags::observe(row);
    }
    if matches!(
        task,
        "coordgen_upstream"
            | "conformer_fixed19"
            | "conformer_library"
            | "molalign_focused"
            | "forcefield_optimizers"
    ) {
        return crate::special_geometry::observe(task, row);
    }
    let c = &row["case"];
    if task.starts_with("tautomer_") {
        let mol = Molecule::from_smiles_with_params(
            c["smiles"].as_str().ok_or("missing tautomer SMILES")?,
            &SmilesParseParams {
                sanitize: c["sanitize"].as_bool().ok_or("missing sanitize")?,
                remove_hs: c["remove_hs"].as_bool().ok_or("missing remove_hs")?,
                ..Default::default()
            },
        );
        let mol = match mol {
            Ok(m) => m,
            Err(e) => return Ok(tasks::parse_failure(&e)),
        };
        let values = row["branches"]
            .as_array()
            .ok_or("missing branches")?
            .iter()
            .map(|branch| -> Result<Value> {
                let mut branch = branch.clone();
                branch.as_object_mut().unwrap().remove("name");
                let p: crate::search_tautomer::TautomerProfile = serde_json::from_value(branch)?;
                crate::search_tautomer::tautomer(&mol, &p.params()?)
            })
            .collect::<Result<_>>()?;
        return Ok(tasks::success(Value::List(values)));
    }
    let value = match task {
        "mmff_builtin" => {
            let m = match Molecule::from_smiles(c["smiles"].as_str().ok_or("missing MMFF SMILES")?)
            {
                Ok(m) => m,
                Err(e) => return Ok(tasks::parse_failure(&e)),
            };
            mmff(&m, c["variant"].as_str().ok_or("missing MMFF variant")?)?
        }
        "forcefield_properties" => {
            let m = match Molecule::from_smiles(c.as_str().ok_or("missing properties SMILES")?) {
                Ok(m) => m,
                Err(e) => return Ok(tasks::parse_failure(&e)),
            };
            let h = m.with_hydrogens()?;
            Value::List(
                [&m, &h]
                    .into_iter()
                    .map(|m| {
                        Ok(Value::List(vec![
                            Value::Bool(m.uff_has_all_molecule_params()?),
                            mmff(m, "MMFF94")?,
                        ]))
                    })
                    .collect::<Result<_>>()?,
            )
        }
        "mcs_upstream" | "mcs_jnk1" => mcs(row)?,
        "bio_mmcif_switches" => cif(row)?,
        "bio_assembly" => crate::bio::assembly(row)?,
        _ => return Err("unknown special regression".into()),
    };
    Ok(tasks::success(value))
}
pub fn evaluate(
    task: &str,
    rows: &[String],
    pool: &rayon::ThreadPool,
) -> Result<Vec<Vec<Vec<u8>>>> {
    pool.install(|| {
        rows.par_iter()
            .map(|text| {
                let row: Json = serde_json::from_str(text)?;
                Ok(vec![
                    observe(task, &row).unwrap_or_else(|e| tasks::failed_error(e.as_ref())),
                ])
            })
            .collect()
    })
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strict_charge_failures_preserve_the_source_and_typed_error() {
        let observation = |in_place: bool| {
            charge_policy_case(&json!({
                "method": "reionize", "format": "smiles", "text": "[Na].C(=O)[OH](C)C",
                "sanitize": false, "remove_hs": false, "in_place": in_place,
            }))
            .unwrap()
        };
        let unchanged = observation(false);
        let consumed = observation(true);

        assert_eq!(unchanged[0], 1);
        assert_eq!(consumed[0], 1);
        assert_eq!(unchanged, consumed);
    }

    #[test]
    fn fragment_policy_results_include_source_identity_for_both_call_forms() {
        let task = "fragment_policy_cases";
        let choose = json!({"method":"choose","prefer_organic":false,"use_atom_count":true,"count_heavy_atoms_only":false});
        let mut remove =
            json!({"method":"remove","rules":null,"leave_last":true,"skip_if_all_match":false});
        let builtin = remove.clone();
        remove["rules"] = json!([["ethane", "CC"]]);

        for (policy, product, original) in [
            (choose, "CC", vec![2, 3]),
            (builtin, "CC.CC", vec![0, 1, 2, 3]),
            (remove, "[Na+]", vec![4]),
        ] {
            let expected = tasks::success(Value::List(vec![
                crate::chemistry::state(&Molecule::from_smiles(product).unwrap()),
                Value::List(original.into_iter().map(Value::Int).collect()),
            ]));
            for in_place in [false, true] {
                let row = json!({"format":"smiles","text":"CC.CC.[Na+]","sanitize":true,"remove_hs":true,
                                 "update_property_cache":true,"in_place":in_place,"policy":policy});
                assert_eq!(observe(task, &row).unwrap(), expected, "{row}");
            }
        }
    }

    #[test]
    fn fragment_policy_comparison_distinguishes_parse_rejection_and_matching_preconditions() {
        let task = "fragment_policy_cases";
        let row = |format, text, smarts| {
            json!({"format":format,"text":text,"sanitize":false,"remove_hs":false,
            "in_place":false,"policy":{"method":"remove","rules":[["test",smarts]],
                                       "leave_last":false,"skip_if_all_match":false}})
            .to_string()
        };
        let rows = [
            row("smiles", "C(", "C"),
            row("mol", "not a mol block", "C"),
            row("smiles", "CN.O", "[#6,R]~*"),
            row("smiles", "CN.O", "[CH3]~*"),
            row("unknown", "CN.O", "[CH3]~*"),
        ];
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let results = evaluate(task, &rows, &pool).unwrap();
        assert_eq!(results[0][0], tasks::rejected());
        assert_eq!(results[1][0], tasks::rejected());
        assert_eq!(results[4][0].first(), Some(&5));

        for (matching_row, message) in [
            (2, "RingInfo not initialized"),
            (
                3,
                "getNumImplicitHs() called without preceding call to calcImplicitValence()",
            ),
        ] {
            let native = tasks::outcome(
                5,
                Value::Text(format!(
                    "RuntimeError: Pre-condition Violation\n\t{message}\n"
                )),
            );
            for (index, result) in results.iter().enumerate() {
                assert_eq!(
                    tasks::matching_error(task, &native, &result[0]),
                    index == matching_row,
                    "{message}, row {index}"
                );
            }
        }
    }

    #[test]
    fn special_inputs_are_self_contained_and_have_complete_censuses() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
        for (task, count) in [
            ("tetrahedral_geometry", 34),
            ("structure_tags", 77),
            ("forcefield_optimizers", 24),
            ("molalign_focused", 8),
            ("conformer_fixed19", 19),
            ("conformer_library", 152),
            ("tautomer_focused", 18),
            ("tautomer_long_conjugated", 1),
            ("mmff_builtin", 2052),
            ("forcefield_properties", 152),
            ("mcs_upstream", 44),
            ("mcs_jnk1", 210),
            ("bio_mmcif_switches", 2),
            ("bio_assembly", 4),
            ("ccd_cases", 55),
        ] {
            let input = std::fs::read_to_string(root.join(input(task).unwrap())).unwrap();
            assert_eq!(input.lines().count(), count);
            for line in input.lines() {
                let row: Json = serde_json::from_str(line).unwrap();
                assert!(
                    row.get(
                        if matches!(task, "structure_tags" | "tetrahedral_geometry") {
                            "case_id"
                        } else {
                            "case"
                        }
                    )
                    .is_some()
                );
            }
        }
        assert_eq!(CIF_FLAGS.len(), 32);
        assert!(mcs_params(&json!({"made_up":true})).is_err());
    }
}
