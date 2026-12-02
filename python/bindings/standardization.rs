//! Component selection and removal on the public molecule.
use crate::{
    error_framework::{ErrorObject, Source, error_projection},
    fragment_errors::MoleculeFragmentsError,
    match_errors::SubstructMatchError,
    native::Molecule,
    operation_errors::OperationError,
    path_errors::PathError,
    smarts_errors::SmartsParseError,
    smiles_writer::FragmentWriteInputError,
    string_errors::QueryCompileError,
    valence_errors::ValenceError,
};
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

ck::project_configuration!(ck::LargestFragmentChooser);

crate::configuration::type_projection! { value(eq)
    /// Reusable ordered catalog for removing whole components of a molecule.
    ///
    /// Parameters
    /// ----------
    /// leave_last : bool, optional
    ///     Keep the group remaining before the last matching rule would remove it.
    ///     Defaults to True.
    /// skip_if_all_match : bool, optional
    ///     Keep the original molecule if every component matches. Takes
    ///     precedence over leave_last. Defaults to False.
    pub struct FragmentRemover { pub(crate) inner: ck::FragmentRemover }
}

#[pymethods]
impl FragmentRemover {
    /// Use the built-in MolStandardize salt and solvent rules.
    #[new]
    #[pyo3(signature = (*, leave_last = true, skip_if_all_match = false))]
    fn new(py: Python<'_>, leave_last: bool, skip_if_all_match: bool) -> PyResult<Self> {
        py.detach(|| ck::FragmentRemover::new(leave_last, skip_if_all_match))
            .map(|inner| Self { inner })
            .map_err(FragmentPolicyError::from_rust)
    }

    /// Build a catalog of ordered custom rules in place of the built-in rules.
    ///
    /// Parameters
    /// ----------
    /// rules : sequence of tuple of (str, str)
    ///     Rule names and SMARTS in application order. An empty list removes nothing.
    /// leave_last : bool, optional
    ///     Keep the last surviving group if a rule matches all of it. Defaults to True.
    /// skip_if_all_match : bool, optional
    ///     Keep the original molecule if every component matches. Defaults to False.
    /// prepare_ring_info : bool, optional
    ///     Prepare symmetrized SSSR ring information on the components being
    ///     matched. Defaults to False, as in RDKit 2026.09.2.
    ///
    /// Returns
    /// -------
    /// FragmentRemover
    ///     Compiled catalog, reusable across molecules.
    ///
    /// Raises
    /// ------
    /// FragmentPolicyError
    ///     If a rule fails to parse or compile. Inspect rule_index, rule_name
    ///     and __cause__ to locate and diagnose it.
    #[staticmethod]
    #[pyo3(signature = (rules, *, leave_last = true, skip_if_all_match = false, prepare_ring_info = false))]
    fn from_rules(
        py: Python<'_>,
        rules: Vec<(String, String)>,
        leave_last: bool,
        skip_if_all_match: bool,
        prepare_ring_info: bool,
    ) -> PyResult<Self> {
        py.detach(|| {
            ck::FragmentRemover::from_rules(
                &rules,
                leave_last,
                skip_if_all_match,
                prepare_ring_info,
            )
        })
        .map(|inner| Self { inner })
        .map_err(FragmentPolicyError::from_rust)
    }

    /// Keep the group present before the last matching rule would empty the molecule.
    #[getter]
    fn leave_last(&self) -> bool {
        self.inner.leave_last()
    }

    /// Keep the original molecule when every component matches, overriding leave_last.
    #[getter]
    fn skip_if_all_match(&self) -> bool {
        self.inner.skip_if_all_match()
    }

    /// Prepare ring information on components used for matching.
    #[getter]
    fn prepare_ring_info(&self) -> bool {
        self.inner.prepare_ring_info()
    }
}

impl FragmentRemover {
    fn native_or_default(value: Option<&Self>) -> PyResult<ck::FragmentRemover> {
        match value {
            Some(remover) => Ok(remover.inner.clone()),
            None => ck::FragmentRemover::new(true, false).map_err(FragmentPolicyError::from_rust),
        }
    }
}

#[pymethods]
impl Molecule {
    /// Select the representative component and sanitize the returned molecule.
    ///
    /// Parameters
    /// ----------
    /// chooser : LargestFragmentChooser, optional
    ///     Ranking policy. Omit to use MolStandardize's defaults.
    ///
    /// Returns
    /// -------
    /// Molecule
    ///     Sanitized selection, independent of the source.
    ///
    /// Raises
    /// ------
    /// FragmentStandardizationError
    ///     If selection, graph editing or final sanitization fails.
    #[pyo3(signature = (chooser = None))]
    fn with_largest_fragment_chosen(
        &self,
        py: Python<'_>,
        chooser: Option<&LargestFragmentChooser>,
    ) -> PyResult<Self> {
        let chooser = chooser
            .map(|c| c.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        py.detach(|| self.inner.with_largest_fragment_chosen(&chooser))
            .map(|inner| Self { inner })
            .map_err(FragmentStandardizationError::from_rust)
    }

    /// Retain the representative component in this molecule without final sanitization.
    ///
    /// Parameters
    /// ----------
    /// chooser : LargestFragmentChooser, optional
    ///     Ranking policy. Omit to use MolStandardize's defaults.
    ///
    /// Raises
    /// ------
    /// FragmentStandardizationError
    ///     If selection or graph editing fails.
    #[pyo3(signature = (chooser = None))]
    fn choose_largest_fragment_(
        &mut self,
        py: Python<'_>,
        chooser: Option<&LargestFragmentChooser>,
    ) -> PyResult<()> {
        let chooser = chooser
            .map(|c| c.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        py.detach(|| self.inner.choose_largest_fragment_(&chooser))
            .map_err(FragmentStandardizationError::from_rust)
    }

    /// Return a molecule after applying the supplied or built-in removal catalog.
    ///
    /// Parameters
    /// ----------
    /// remover : FragmentRemover, optional
    ///     Compiled catalog. Omit to use the built-in salt and solvent rules.
    ///
    /// Returns
    /// -------
    /// Molecule
    ///     Surviving components, without final sanitization.
    ///
    /// Raises
    /// ------
    /// FragmentStandardizationError
    ///     If matching or graph editing fails.
    #[pyo3(signature = (remover = None))]
    fn without_matched_fragments(
        &self,
        py: Python<'_>,
        remover: Option<&FragmentRemover>,
    ) -> PyResult<Self> {
        let remover = FragmentRemover::native_or_default(remover)?;
        py.detach(|| self.inner.without_matched_fragments(&remover))
            .map(|inner| Self { inner })
            .map_err(FragmentStandardizationError::from_rust)
    }

    /// Remove whole matching components from this molecule without final sanitization.
    ///
    /// Parameters
    /// ----------
    /// remover : FragmentRemover, optional
    ///     Compiled catalog. Omit to use the built-in salt and solvent rules.
    ///
    /// Raises
    /// ------
    /// FragmentStandardizationError
    ///     If matching or graph editing fails.
    #[pyo3(signature = (remover = None))]
    fn remove_matched_fragments_(
        &mut self,
        py: Python<'_>,
        remover: Option<&FragmentRemover>,
    ) -> PyResult<()> {
        let remover = FragmentRemover::native_or_default(remover)?;
        py.detach(|| self.inner.remove_matched_fragments_(&remover))
            .map_err(FragmentStandardizationError::from_rust)
    }
}

type PolicySource = Source<
    Source<
        Source<ErrorObject<PathError>, ErrorObject<FragmentWriteInputError>>,
        Source<ErrorObject<ValenceError>, ErrorObject<MoleculeFragmentsError>>,
    >,
    Source<
        ErrorObject<SmartsParseError>,
        Source<ErrorObject<QueryCompileError>, ErrorObject<SubstructMatchError>>,
    >,
>;

error_projection!(FragmentPolicyError, FragmentPolicyErrorKind, ck::FragmentPolicyError, "standardization", {
    Components(_), FragmentSmiles(_), HydrogenCount(_), Fragments(_),
    ParseRule { index, name, source }, CompileRule { index, name, source }, MatchRule { index, name, source },
}, cause = |error: &ck::FragmentPolicyError| {
    use ck::FragmentPolicyError as E;
    Some(match error {
        E::Components(v) => PathError::from_rust(v.clone()),
        E::FragmentSmiles(v) => FragmentWriteInputError::from_rust(v.clone()),
        E::HydrogenCount(v) => ValenceError::from_rust(v.clone()),
        E::Fragments(v) => MoleculeFragmentsError::from_rust(v.clone()),
        E::ParseRule { source, .. } => SmartsParseError::from_rust(source.clone()),
        E::CompileRule { source, .. } => QueryCompileError::from_rust(source.clone()),
        E::MatchRule { source, .. } => SubstructMatchError::from_rust(source.clone()),
    })
}, source = Option<PolicySource>, methods = {
    /// Zero-based index of the failing catalog rule, or None for component preparation errors.
    #[getter]
    fn rule_index(&self) -> Option<usize> {
        use ck::FragmentPolicyError as E;
        match &self.inner {
            E::ParseRule { index, .. } | E::CompileRule { index, .. } | E::MatchRule { index, .. } => Some(*index),
            _ => None,
        }
    }

    /// Name supplied for the failing catalog rule, or None for component preparation errors.
    #[getter]
    fn rule_name(&self) -> Option<&str> {
        use ck::FragmentPolicyError as E;
        match &self.inner {
            E::ParseRule { name, .. } | E::CompileRule { name, .. } | E::MatchRule { name, .. } => Some(name),
            _ => None,
        }
    }
});

error_projection!(FragmentStandardizationError, FragmentStandardizationErrorKind, ck::FragmentStandardizationError, "standardization", {
    Policy(_), Operation(_),
}, cause = |error: &ck::FragmentStandardizationError| Some(match error {
    ck::FragmentStandardizationError::Policy(value) => FragmentPolicyError::from_rust(value.clone()),
    ck::FragmentStandardizationError::Operation(value) => OperationError::from_rust(value.clone()),
}), source = Option<Source<ErrorObject<FragmentPolicyError>, ErrorObject<OperationError>>>);
