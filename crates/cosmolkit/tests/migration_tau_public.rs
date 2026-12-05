#![cfg(all(feature = "cap-tautomer", feature = "cap-smiles"))]
use cosmolkit::*;
use std::sync::{Arc, Mutex};

#[test]
fn canonical_methods_return_ordered_source_values_and_keep_source_immutable() {
    let mut source = Molecule::from_smiles("CC(C)=O").unwrap();
    let before = source.clone();
    let result = source.enumerate_tautomers().unwrap();
    assert_eq!(
        result
            .canonical_smiles()
            .into_iter()
            .map(|text| text.as_bytes())
            .collect::<Vec<_>>(),
        ["C=C(C)O".as_bytes(), "CC(C)=O".as_bytes()]
    );
    assert_eq!(result.status(), TautomerEnumerationStatus::Completed);
    assert_eq!(
        result
            .iter()
            .map(|m| {
                let mut value = m.clone();
                value.tautomer_score().unwrap().total()
            })
            .collect::<Vec<_>>(),
        [1, 5]
    );
    assert_eq!(
        source.canonical_tautomer().unwrap().to_smiles().unwrap(),
        cosmolkit::PropertyText::from("CC(C)=O")
    );
    assert_eq!(source, before);
    assert!(result.get(2).is_none());
    assert_eq!(result[0], *result.get(0).unwrap());
    assert_eq!(result.clone(), result);
    let owned_keys: Vec<_> = result
        .clone()
        .into_entries()
        .into_iter()
        .map(|(key, _)| key)
        .collect();
    let owned_molecules: Vec<Molecule> = result.into_iter().collect();
    assert_eq!(owned_keys.len(), owned_molecules.len());
    assert_eq!(owned_molecules[0].to_smiles().unwrap(), owned_keys[0]);
    assert_eq!(owned_molecules[1].to_smiles().unwrap(), owned_keys[1]);
}
struct Cancel {
    calls: Mutex<Vec<(usize, Vec<PropertyText>)>>,
}
impl TautomerEnumerationCallback for Cancel {
    fn should_continue(
        &self,
        source: TautomerMoleculeView<'_>,
        mut result: TautomerProgress<'_>,
    ) -> Result<bool, TautomerRunError> {
        assert_eq!(source.num_atoms(), 4);
        assert_eq!(source.to_smiles()?, PropertyText::from("CC(C)=O"));
        self.calls.lock().unwrap().push((
            result.len(),
            result.entries().map(|(key, _)| key.to_owned()).collect(),
        ));
        Ok(false)
    }
}
#[test]
fn callback_inspects_borrowed_progress_and_cancels_before_apply() {
    let mut source = Molecule::from_smiles("CC(C)=O").unwrap();
    let before = source.clone();
    let callback = Arc::new(Cancel {
        calls: Mutex::new(Vec::new()),
    });
    let mut params = TautomerParams::default();
    params.set_callback(Some(callback.clone()));
    let result = source.enumerate_tautomers_with_params(&params).unwrap();
    assert_eq!(result.status(), TautomerEnumerationStatus::Canceled);
    assert_eq!(
        result
            .canonical_smiles()
            .into_iter()
            .map(|text| text.as_bytes())
            .collect::<Vec<_>>(),
        ["CC(C)=O".as_bytes()]
    );
    assert!(result.modified_atoms().is_empty());
    assert!(result.modified_bonds().is_empty());
    assert_eq!(
        callback.calls.lock().unwrap().as_slice(),
        [(1, vec![PropertyText::from("CC(C)=O")])]
    );
    assert_eq!(source, before);
    params.set_callback(None);
    assert_eq!(
        source
            .enumerate_tautomers_with_params(&params)
            .unwrap()
            .len(),
        2
    );
}
struct Failure;
impl TautomerEnumerationCallback for Failure {
    fn should_continue(
        &self,
        _: TautomerMoleculeView<'_>,
        _: TautomerProgress<'_>,
    ) -> Result<bool, TautomerRunError> {
        Err(TautomerRunError::Callback("callback failure".into()))
    }
}
impl TautomerScorer for Failure {
    fn score(&self, _: TautomerMoleculeView<'_>) -> Result<i32, TautomerRunError> {
        Err(TautomerRunError::Callback("scorer failure".into()))
    }
}
#[test]
fn callback_and_scorer_errors_preserve_source_and_structured_error() {
    let mut source = Molecule::from_smiles("CC(C)=O").unwrap();
    let before = source.clone();
    let mut params = TautomerParams::default();
    params.set_callback(Some(Arc::new(Failure)));
    for error in [
        source.enumerate_tautomers_with_params(&params).unwrap_err(),
        source.canonical_tautomer_with_params(&params).unwrap_err(),
    ] {
        assert!(
            matches!(error,OperationError::Tautomer(TautomerRunError::Callback(ref value)) if value=="callback failure")
        );
    }
    params.set_callback(None);
    params.set_scorer(Some(Arc::new(Failure)));
    assert!(
        matches!(source.canonical_tautomer_with_params(&params),Err(OperationError::Tautomer(TautomerRunError::Callback(ref value))) if value=="scorer failure")
    );
    assert_eq!(source, before);
}
struct FavorEnol;
impl TautomerScorer for FavorEnol {
    fn score(&self, m: TautomerMoleculeView<'_>) -> Result<i32, TautomerRunError> {
        Ok(if m.to_smiles()?.as_bytes() == b"C=C(C)O" {
            100
        } else {
            -100
        })
    }
}
#[test]
fn custom_scorer_and_terms_use_canonical_public_configuration() {
    let mut source = Molecule::from_smiles("CC(C)=O").unwrap();
    let mut params = TautomerParams::default();
    params.set_scorer(Some(Arc::new(FavorEnol)));
    assert_eq!(
        source
            .canonical_tautomer_with_params(&params)
            .unwrap()
            .to_smiles()
            .unwrap(),
        cosmolkit::PropertyText::from("C=C(C)O")
    );
    assert_eq!(default_tautomer_score_terms().len(), 12);
    let score = source
        .tautomer_score_with_params(&TautomerScoreParams {
            terms: Some(vec![TautomerScoreTerm::new("carbonyl", "C=O", -7)]),
        })
        .unwrap();
    assert_eq!(score.substructure(), -7);
}
#[test]
fn limits_and_current_v1_custom_catalogs_keep_source_defaults() {
    let mut source = Molecule::from_smiles("CC(C)=O").unwrap();
    let current = TautomerParams::default();
    let v1 = TautomerParams::v1().unwrap();
    assert_eq!(current.transform_count(), 37);
    assert_eq!(v1.transform_count(), 36);
    assert_eq!(current.max_tautomers(), 1000);
    assert_eq!(current.max_transforms(), 1000);
    assert!(
        current.remove_sp3_stereo()
            && current.remove_bond_stereo()
            && current.remove_isotopic_hydrogens()
            && current.reassign_stereo()
    );
    assert_eq!(
        source
            .canonical_tautomer_with_params(&v1)
            .unwrap()
            .to_smiles()
            .unwrap(),
        cosmolkit::PropertyText::from("CC(C)=O")
    );
    let limited = current.clone().with_max_transforms(0);
    assert_eq!(
        source
            .enumerate_tautomers_with_params(&limited)
            .unwrap()
            .status(),
        TautomerEnumerationStatus::MaxTransformsReached
    );
    assert_eq!(current.max_transforms(), 1000);
    let empty = TautomerParams::from_transform_data(&[]).unwrap();
    assert_eq!(
        source
            .enumerate_tautomers_with_params(&empty)
            .unwrap()
            .len(),
        1
    );
}

#[test]
fn rich_result_collection_projection_matches_every_molecule_and_modified_set() {
    // The deprecated vector overload delegated to Enumerate. Canonical callers
    // project the validated rich result rather than introducing a second API.
    for (text, params) in [
        ("C", TautomerParams::default()),
        ("CC(C)=O", TautomerParams::default()),
        ("CC(C)=O", TautomerParams::default().with_max_transforms(1)),
        (
            "OC(C)=C(C)C",
            TautomerParams::default().with_max_tautomers(2),
        ),
    ] {
        let mut source = Molecule::from_smiles(text).unwrap();
        let before = source.clone();
        let rich = source.enumerate_tautomers_with_params(&params).unwrap();
        let projected = rich.iter().cloned().collect::<Vec<_>>();
        let mut atoms = std::collections::BTreeSet::from([AtomId::new(source.num_atoms() + 7)]);
        let mut bonds = std::collections::BTreeSet::from([BondId::new(source.num_bonds() + 7)]);
        atoms.clone_from(rich.modified_atoms());
        bonds.clone_from(rich.modified_bonds());
        assert_eq!(
            projected,
            rich.entries().map(|(_, m)| m.clone()).collect::<Vec<_>>(),
            "molecules for {text}"
        );
        assert_eq!(atoms, *rich.modified_atoms(), "atoms for {text}");
        assert_eq!(bonds, *rich.modified_bonds(), "bonds for {text}");
        assert_eq!(source, before, "source for {text}");
    }
}
#[test]
fn rich_result_optional_projections_and_failed_operation_preserve_caller_values() {
    let mut source = Molecule::from_smiles("CC(C)=O").unwrap();
    let rich = source.enumerate_tautomers().unwrap();
    let molecules = rich.iter().cloned().collect::<Vec<_>>();
    let mut atoms_only = std::collections::BTreeSet::from([AtomId::new(99)]);
    atoms_only.clone_from(rich.modified_atoms());
    assert_eq!(atoms_only, *rich.modified_atoms());
    assert_eq!(molecules, rich.iter().cloned().collect::<Vec<_>>());
    let mut bonds_only = std::collections::BTreeSet::from([BondId::new(99)]);
    bonds_only.clone_from(rich.modified_bonds());
    assert_eq!(bonds_only, *rich.modified_bonds());
    assert_eq!(molecules, rich.iter().cloned().collect::<Vec<_>>());
    assert_eq!(molecules, (&rich).into_iter().cloned().collect::<Vec<_>>());
    let mut invalid = Molecule::from_smiles_with_params(
        "c1cccc1",
        &SmilesParseParams {
            sanitize: false,
            ..Default::default()
        },
    )
    .unwrap();
    let before = invalid.clone();
    let atoms = std::collections::BTreeSet::from([AtomId::new(17)]);
    let bonds = std::collections::BTreeSet::from([BondId::new(19)]);
    assert!(matches!(
        invalid.enumerate_tautomers(),
        Err(OperationError::Tautomer(TautomerRunError::Kekulize(_)))
    ));
    assert_eq!(atoms, std::collections::BTreeSet::from([AtomId::new(17)]));
    assert_eq!(bonds, std::collections::BTreeSet::from([BondId::new(19)]));
    assert_eq!(invalid, before);
}
