//! Fragment and charge standardization on the public molecule.
use crate::{
    arguments::{Argument, configuration_arguments},
    canonical_errors::CanonicalRankError,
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
ck::project_configuration!(ck::UnchargerParams);

fn chooser_keywords(
    prefer_organic: Option<bool>,
    use_atom_count: Option<bool>,
    count_heavy_atoms_only: Option<bool>,
) -> ck::LargestFragmentChooser {
    let defaults = ck::LargestFragmentChooser::default();

    ck::LargestFragmentChooser {
        prefer_organic: prefer_organic.unwrap_or(defaults.prefer_organic),
        use_atom_count: use_atom_count.unwrap_or(defaults.use_atom_count),
        count_heavy_atoms_only: count_heavy_atoms_only.unwrap_or(defaults.count_heavy_atoms_only),
    }
}

fn uncharger_keywords(
    canonical_order: Option<bool>,
    force: Option<bool>,
    protonation_only: Option<bool>,
) -> ck::UnchargerParams {
    let defaults = ck::UnchargerParams::default();

    ck::UnchargerParams {
        canonical_order: canonical_order.unwrap_or(defaults.canonical_order),
        force: force.unwrap_or(defaults.force),
        protonation_only: protonation_only.unwrap_or(defaults.protonation_only),
    }
}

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
    ///     If a rule fails to parse or compile. Inspect index, name and source
    ///     to locate and diagnose it.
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
            None => ck::FragmentRemover::try_default().map_err(FragmentPolicyError::from_rust),
        }
    }
}

#[pymethods]
impl Molecule {
    /// Select the representative component using the defaults or a chooser policy.
    ///
    /// Parameters
    /// ----------
    /// chooser : LargestFragmentChooser, optional
    ///     Reusable ranking policy. Omit or pass None to use the defaults.
    /// prefer_organic : bool, optional
    ///     Prefer components containing carbon. Defaults to False.
    /// use_atom_count : bool, optional
    ///     Rank by atom count before reference weight. Defaults to True.
    /// count_heavy_atoms_only : bool, optional
    ///     Omit attached hydrogens from the count and weight. Explicit hydrogen
    ///     vertices still count. Defaults to False.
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
    /// TypeError
    ///     If a chooser and any field keyword are supplied together.
    #[pyo3(signature = (chooser=Argument::Missing, *, prefer_organic=Argument::Missing, use_atom_count=Argument::Missing, count_heavy_atoms_only=Argument::Missing))]
    fn with_largest_fragment_chosen(
        &self,
        py: Python<'_>,
        chooser: Argument<Option<PyRef<'_, LargestFragmentChooser>>>,
        prefer_organic: Argument<Option<bool>>,
        use_atom_count: Argument<Option<bool>>,
        count_heavy_atoms_only: Argument<Option<bool>>,
    ) -> PyResult<Self> {
        let keyword_form = prefer_organic.is_supplied()
            || use_atom_count.is_supplied()
            || count_heavy_atoms_only.is_supplied();
        configuration_arguments!(
            chooser;
            prefer_organic,
            use_atom_count,
            count_heavy_atoms_only
        );

        if keyword_form {
            self._with_largest_fragment_chosen_keywords(
                py,
                prefer_organic,
                use_atom_count,
                count_heavy_atoms_only,
            )
        } else {
            self._with_largest_fragment_chosen_params(py, chooser.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"Molecule.with_largest_fragment_chosen"}"#]
    /// Select the representative component using the defaults or a reusable chooser.
    ///
    /// Parameters
    /// ----------
    /// chooser : LargestFragmentChooser, optional
    ///     Reusable ranking policy. Omit or pass None to use the defaults.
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
    /// TypeError
    ///     If a chooser and field keywords are supplied together.
    #[pyo3(signature = (chooser=None))]
    fn _with_largest_fragment_chosen_params(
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

    #[doc = r#"{"role":"overload","target":"Molecule.with_largest_fragment_chosen"}"#]
    /// Select the representative component using individual ranking options.
    ///
    /// Parameters
    /// ----------
    /// prefer_organic : bool, optional
    ///     Prefer components containing carbon. Defaults to False.
    /// use_atom_count : bool, optional
    ///     Rank by atom count before reference weight. Defaults to True.
    /// count_heavy_atoms_only : bool, optional
    ///     Omit attached hydrogens from the count and weight. Explicit hydrogen
    ///     vertices still count. Defaults to False.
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
    /// TypeError
    ///     If a chooser and field keywords are supplied together.
    #[pyo3(signature = (*, prefer_organic=None, use_atom_count=None, count_heavy_atoms_only=None))]
    fn _with_largest_fragment_chosen_keywords(
        &self,
        py: Python<'_>,
        prefer_organic: Option<bool>,
        use_atom_count: Option<bool>,
        count_heavy_atoms_only: Option<bool>,
    ) -> PyResult<Self> {
        let chooser = chooser_keywords(prefer_organic, use_atom_count, count_heavy_atoms_only);
        py.detach(|| self.inner.with_largest_fragment_chosen(&chooser))
            .map(|inner| Self { inner })
            .map_err(FragmentStandardizationError::from_rust)
    }

    /// Retain the representative component using the defaults or a chooser policy.
    ///
    /// Parameters
    /// ----------
    /// chooser : LargestFragmentChooser, optional
    ///     Reusable ranking policy. Omit or pass None to use the defaults.
    /// prefer_organic : bool, optional
    ///     Prefer components containing carbon. Defaults to False.
    /// use_atom_count : bool, optional
    ///     Rank by atom count before reference weight. Defaults to True.
    /// count_heavy_atoms_only : bool, optional
    ///     Omit attached hydrogens from the count and weight. Explicit hydrogen
    ///     vertices still count. Defaults to False.
    ///
    /// Returns
    /// -------
    /// None
    ///     The molecule is modified in place.
    ///
    /// Raises
    /// ------
    /// FragmentStandardizationError
    ///     If selection or graph editing fails.
    /// TypeError
    ///     If a chooser and any field keyword are supplied together.
    #[pyo3(signature = (chooser=Argument::Missing, *, prefer_organic=Argument::Missing, use_atom_count=Argument::Missing, count_heavy_atoms_only=Argument::Missing))]
    fn choose_largest_fragment_(
        &mut self,
        py: Python<'_>,
        chooser: Argument<Option<PyRef<'_, LargestFragmentChooser>>>,
        prefer_organic: Argument<Option<bool>>,
        use_atom_count: Argument<Option<bool>>,
        count_heavy_atoms_only: Argument<Option<bool>>,
    ) -> PyResult<()> {
        let keyword_form = prefer_organic.is_supplied()
            || use_atom_count.is_supplied()
            || count_heavy_atoms_only.is_supplied();
        configuration_arguments!(
            chooser;
            prefer_organic,
            use_atom_count,
            count_heavy_atoms_only
        );

        if keyword_form {
            self._choose_largest_fragment_keywords(
                py,
                prefer_organic,
                use_atom_count,
                count_heavy_atoms_only,
            )
        } else {
            self._choose_largest_fragment_params(py, chooser.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"Molecule.choose_largest_fragment_"}"#]
    /// Retain the representative component without final sanitization.
    ///
    /// Parameters
    /// ----------
    /// chooser : LargestFragmentChooser, optional
    ///     Reusable ranking policy. Omit or pass None to use the defaults.
    ///
    /// Returns
    /// -------
    /// None
    ///     The molecule is modified in place.
    ///
    /// Raises
    /// ------
    /// FragmentStandardizationError
    ///     If selection or graph editing fails.
    /// TypeError
    ///     If a chooser and field keywords are supplied together.
    #[pyo3(signature = (chooser=None))]
    fn _choose_largest_fragment_params(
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

    #[doc = r#"{"role":"overload","target":"Molecule.choose_largest_fragment_"}"#]
    /// Retain the representative component using individual ranking options.
    ///
    /// Parameters
    /// ----------
    /// prefer_organic : bool, optional
    ///     Prefer components containing carbon. Defaults to False.
    /// use_atom_count : bool, optional
    ///     Rank by atom count before reference weight. Defaults to True.
    /// count_heavy_atoms_only : bool, optional
    ///     Omit attached hydrogens from the count and weight. Explicit hydrogen
    ///     vertices still count. Defaults to False.
    ///
    /// Returns
    /// -------
    /// None
    ///     The molecule is modified in place.
    ///
    /// Raises
    /// ------
    /// FragmentStandardizationError
    ///     If selection or graph editing fails.
    /// TypeError
    ///     If a chooser and field keywords are supplied together.
    #[pyo3(signature = (*, prefer_organic=None, use_atom_count=None, count_heavy_atoms_only=None))]
    fn _choose_largest_fragment_keywords(
        &mut self,
        py: Python<'_>,
        prefer_organic: Option<bool>,
        use_atom_count: Option<bool>,
        count_heavy_atoms_only: Option<bool>,
    ) -> PyResult<()> {
        let chooser = chooser_keywords(prefer_organic, use_atom_count, count_heavy_atoms_only);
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

    /// Return an independently owned molecule after reionizing its charge sites.
    ///
    /// Reionization normalizes charge placement and does not guarantee neutrality.
    ///
    /// Raises
    /// ------
    /// OperationError
    ///     If charge standardization fails.
    fn with_reionized_sites(&self, py: Python<'_>) -> PyResult<Self> {
        py.detach(|| self.inner.with_reionized_sites())
            .map(|inner| Self { inner })
            .map_err(OperationError::from_rust)
    }

    /// Reionize charge sites on this molecule in place.
    ///
    /// If a proton transfer fails strict valence assignment, edits reached
    /// before the error remain visible on this receiver.
    ///
    /// Raises
    /// ------
    /// OperationError
    ///     If charge standardization fails.
    fn reionize_(&mut self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| self.inner.reionize_())
            .map_err(OperationError::from_rust)
    }

    /// Return a copy with eligible charges removed.
    ///
    /// Parameters
    /// ----------
    /// params : UnchargerParams, optional
    ///     Reusable policy. Pass either this argument or field keywords.
    /// canonical_order : bool, optional
    ///     Use canonical rank when balancing permanent cations (default True).
    ///     False keeps match order within each anion group.
    /// force : bool, optional
    ///     Neutralize eligible sites regardless of charge balance (default False).
    /// protonation_only : bool, optional
    ///     Exclude edits requiring hydride exchange (default False).
    ///
    /// Returns
    /// -------
    /// Molecule
    ///     An independent molecule, which may still contain charged sites.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If params and a field keyword are both supplied, even as None.
    /// OperationError
    ///     If charge standardization fails.
    #[pyo3(signature = (params=Argument::Missing, *, canonical_order=Argument::Missing, force=Argument::Missing, protonation_only=Argument::Missing))]
    fn with_uncharged_sites(
        &self,
        py: Python<'_>,
        params: Argument<Option<PyRef<'_, UnchargerParams>>>,
        canonical_order: Argument<Option<bool>>,
        force: Argument<Option<bool>>,
        protonation_only: Argument<Option<bool>>,
    ) -> PyResult<Self> {
        let keywords =
            canonical_order.is_supplied() || force.is_supplied() || protonation_only.is_supplied();
        configuration_arguments!(params; canonical_order, force, protonation_only);
        if keywords {
            self._with_uncharged_sites_keywords(py, canonical_order, force, protonation_only)
        } else {
            self._with_uncharged_sites_params(py, params.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"Molecule.with_uncharged_sites"}"#]
    #[pyo3(signature = (params=None))]
    fn _with_uncharged_sites_params(
        &self,
        py: Python<'_>,
        params: Option<&UnchargerParams>,
    ) -> PyResult<Self> {
        let params = params
            .map(|p| p.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        self.with_uncharged_sites_configured(py, params)
    }

    #[doc = r#"{"role":"overload","target":"Molecule.with_uncharged_sites"}"#]
    #[pyo3(signature = (*, canonical_order=None, force=None, protonation_only=None))]
    fn _with_uncharged_sites_keywords(
        &self,
        py: Python<'_>,
        canonical_order: Option<bool>,
        force: Option<bool>,
        protonation_only: Option<bool>,
    ) -> PyResult<Self> {
        self.with_uncharged_sites_configured(
            py,
            uncharger_keywords(canonical_order, force, protonation_only),
        )
    }

    /// Return a copy with eligible charges removed. Use the supplied policy.
    fn with_uncharged_sites_with_params(
        &self,
        py: Python<'_>,
        params: &UnchargerParams,
    ) -> PyResult<Self> {
        self.with_uncharged_sites_configured(py, params.to_rust(py)?)
    }

    /// Remove eligible charges in place.
    ///
    /// Parameters
    /// ----------
    /// params : UnchargerParams, optional
    ///     Reusable policy. Pass either this argument or field keywords.
    /// canonical_order : bool, optional
    ///     Use canonical rank when balancing permanent cations (default True).
    ///     False keeps match order within each anion group.
    /// force : bool, optional
    ///     Neutralize eligible sites regardless of charge balance (default False).
    /// protonation_only : bool, optional
    ///     Exclude edits requiring hydride exchange (default False).
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If params and a field keyword are both supplied, even as None.
    /// OperationError
    ///     If charge standardization fails.
    #[pyo3(signature = (params=Argument::Missing, *, canonical_order=Argument::Missing, force=Argument::Missing, protonation_only=Argument::Missing))]
    fn uncharge_(
        &mut self,
        py: Python<'_>,
        params: Argument<Option<PyRef<'_, UnchargerParams>>>,
        canonical_order: Argument<Option<bool>>,
        force: Argument<Option<bool>>,
        protonation_only: Argument<Option<bool>>,
    ) -> PyResult<()> {
        let keywords =
            canonical_order.is_supplied() || force.is_supplied() || protonation_only.is_supplied();
        configuration_arguments!(params; canonical_order, force, protonation_only);
        if keywords {
            self._uncharge_keywords(py, canonical_order, force, protonation_only)
        } else {
            self._uncharge_params(py, params.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"Molecule.uncharge_"}"#]
    #[pyo3(signature = (params=None))]
    fn _uncharge_params(
        &mut self,
        py: Python<'_>,
        params: Option<&UnchargerParams>,
    ) -> PyResult<()> {
        let params = params
            .map(|p| p.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        self.uncharge_configured(py, params)
    }

    #[doc = r#"{"role":"overload","target":"Molecule.uncharge_"}"#]
    #[pyo3(signature = (*, canonical_order=None, force=None, protonation_only=None))]
    fn _uncharge_keywords(
        &mut self,
        py: Python<'_>,
        canonical_order: Option<bool>,
        force: Option<bool>,
        protonation_only: Option<bool>,
    ) -> PyResult<()> {
        self.uncharge_configured(
            py,
            uncharger_keywords(canonical_order, force, protonation_only),
        )
    }

    /// Remove eligible charges in place. Use the supplied policy.
    fn uncharge_with_params_(&mut self, py: Python<'_>, params: &UnchargerParams) -> PyResult<()> {
        self.uncharge_configured(py, params.to_rust(py)?)
    }
}

impl Molecule {
    fn with_uncharged_sites_configured(
        &self,
        py: Python<'_>,
        params: ck::UnchargerParams,
    ) -> PyResult<Self> {
        py.detach(|| self.inner.with_uncharged_sites_with_params(&params))
            .map(|inner| Self { inner })
            .map_err(OperationError::from_rust)
    }

    fn uncharge_configured(&mut self, py: Python<'_>, params: ck::UnchargerParams) -> PyResult<()> {
        py.detach(|| self.inner.uncharge_with_params_(&params))
            .map_err(OperationError::from_rust)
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

type ChargePolicySource = Source<
    Source<ErrorObject<SmartsParseError>, ErrorObject<QueryCompileError>>,
    Source<
        ErrorObject<SubstructMatchError>,
        Source<ErrorObject<CanonicalRankError>, ErrorObject<ValenceError>>,
    >,
>;

error_projection!(ChargePolicyError, ChargePolicyErrorKind, ck::ChargePolicyError, "standardization", {
    ParseRule { rule, source },
    CompileRule { rule, source },
    MatchRule { rule, source },
    CanonicalRank(_), Valence(_), PartialValence(_),
}, cause = |error: &ck::ChargePolicyError| {
    use ck::ChargePolicyError as E;
    Some(match error {
        E::ParseRule { source, .. } => SmartsParseError::from_rust(source.clone()),
        E::CompileRule { source, .. } => QueryCompileError::from_rust(source.clone()),
        E::MatchRule { source, .. } => SubstructMatchError::from_rust(source.clone()),
        E::CanonicalRank(value) => CanonicalRankError::from_rust(value.clone()),
        E::Valence(value) | E::PartialValence(value) => ValenceError::from_rust(value.clone()),
    })
}, source = Option<ChargePolicySource>, methods = {
    /// Built-in rule that failed during preparation or matching, if applicable.
    #[getter]
    fn rule(&self) -> Option<&'static str> {
        use ck::ChargePolicyError as E;
        match &self.inner {
            E::ParseRule { rule, .. } | E::CompileRule { rule, .. } | E::MatchRule { rule, .. } => Some(rule),
            _ => None,
        }
    }
});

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
    fn index(&self) -> Option<usize> {
        use ck::FragmentPolicyError as E;
        match &self.inner {
            E::ParseRule { index, .. } | E::CompileRule { index, .. } | E::MatchRule { index, .. } => Some(*index),
            _ => None,
        }
    }

    /// Name supplied for the failing catalog rule, or None for component preparation errors.
    #[getter]
    fn name(&self) -> Option<&str> {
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
