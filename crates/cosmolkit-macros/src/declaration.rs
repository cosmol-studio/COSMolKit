//! Private parsers and validators for operation declarations.
//!
//! This is native proc-macro infrastructure. Runtime values and domain
//! behavior remain owned by the crate in which generated tokens expand.

use crate::status::FunctionStatus;
use std::collections::HashSet;

use quote::format_ident;
use syn::{
    Attribute, Expr, Ident, LitBool, LitStr, Pat, PatType, Path, Token, Type, Visibility, braced,
    bracketed, parenthesized, parse::Parse, parse::ParseStream,
};

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) enum MoleculeBlock {
    Topology,
    Coordinates,
    Properties,
    DerivedCache,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) enum DerivedState {
    Rings,
    RingFamilies,
    Valence,
    Aromaticity,
    Stereo,
    Coordinates,
    Drawing,
    Fingerprint,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) enum SemanticPrecondition {
    TrustedBondTopology,
    HydrogenOwnershipRepresented,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum MoleculeOutput {
    Single,
    Multiple,
    LazyMultiple,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum MoleculeDomain {
    Topology,
    Coordinate,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum OperationKind {
    Weak,
    Strong,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum MappingRequirement {
    None,
    Identity,
    Required,
    Reconstruction,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum MoleculeParity {
    NotApplicable,
    RequiredWhenSupported,
    RequiredNow,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum CipStatePolicy {
    Preserve,
    Clear,
    Recompute,
    TautomerSourceTransition,
    StereoisomerSourceTransition,
    ReactionSourceTransition,
    ScaffoldSourceTransition,
    FragmentSourceTransition,
    IndexedGraphSourceTransition,
}

#[derive(Clone, Debug)]
pub(crate) struct AccessFields {
    pub(crate) read: Vec<MoleculeBlock>,
    pub(crate) write: Vec<MoleculeBlock>,
}

#[derive(Clone, Debug)]
pub(crate) struct DerivedEffectFields {
    pub(crate) recompute: Vec<DerivedState>,
    pub(crate) preserve: Vec<DerivedState>,
    pub(crate) invalidate: Vec<DerivedState>,
    pub(crate) operation_defined: Vec<DerivedState>,
}

#[derive(Clone)]
pub(crate) struct MoleculeFields {
    pub(crate) receiver_type: Option<Type>,
    pub(crate) method: Ident,
    pub(crate) method_visibility: Visibility,
    pub(crate) error_type: Type,
    pub(crate) docs: Option<LitStr>,
    pub(crate) impl_fn: Path,
    pub(crate) output: MoleculeOutput,
    pub(crate) result_type: Option<Type>,
    // Detached body metadata returned only after the runtime commits successfully.
    pub(crate) report_type: Option<Type>,
    // Infallible facade value conversion after the existing checked commit.
    pub(crate) report_result_type: Option<Type>,
    // The value transform returns Molecule; only its in-place form returns metadata.
    pub(crate) inplace_result_type: Option<Type>,
    pub(crate) assemble_fn: Option<Path>,
    pub(crate) domain: MoleculeDomain,
    pub(crate) kind: OperationKind,
    pub(crate) access: AccessFields,
    pub(crate) may_mutate: Vec<MoleculeBlock>,
    pub(crate) auto_remap: Vec<MoleculeBlock>,
    pub(crate) derived_effects: DerivedEffectFields,
    pub(crate) cip_state: CipStatePolicy,
    pub(crate) semantic_preconditions: Vec<SemanticPrecondition>,
    pub(crate) requires_mapping: MappingRequirement,
    pub(crate) feature: Path,
    pub(crate) status: FunctionStatus,
    pub(crate) parity: MoleculeParity,
    pub(crate) io_roundtrip: bool,
    pub(crate) invariant_profile: LitStr,
    pub(crate) parity_profile: Option<LitStr>,
    pub(crate) default_method: Option<Ident>,
    pub(crate) default_args: Vec<Expr>,
    pub(crate) inplace: bool,
    pub(crate) inplace_method: Option<Ident>,
    pub(crate) inplace_docs: Option<LitStr>,
    pub(crate) default_inplace_method: Option<Ident>,
}

#[derive(Clone)]
pub(crate) struct MoleculeOperation {
    pub(crate) cfg_attrs: Vec<Attribute>,
    pub(crate) name: Ident,
    pub(crate) params: Vec<PatType>,
    pub(crate) fields: MoleculeFields,
}

#[derive(Clone)]
pub(crate) struct MoleculeRegistry {
    pub(crate) operations: Vec<MoleculeOperation>,
    pub(crate) fragment_policies: Vec<FragmentPolicyRecipe>,
}

#[derive(Clone)]
pub(crate) struct FragmentPolicyRecipe {
    pub(crate) cfg_attrs: Vec<Attribute>,
    pub(crate) name: Ident,
    pub(crate) params: Vec<PatType>,
    pub(crate) value_method: Ident,
    pub(crate) inplace_method: Ident,
    pub(crate) select_fn: Path,
    pub(crate) status: FunctionStatus,
    pub(crate) error_type: Type,
    pub(crate) mapped_edit: Ident,
    pub(crate) value_finalizer: Option<Ident>,
    pub(crate) value_docs: Option<LitStr>,
    pub(crate) inplace_docs: Option<LitStr>,
}

#[derive(Default)]
struct RawFragmentPolicyRecipe {
    value_method: Option<Ident>,
    inplace_method: Option<Ident>,
    select_fn: Option<Path>,
    status: Option<FunctionStatus>,
    error_type: Option<Type>,
    mapped_edit: Option<Ident>,
    value_finalizer: Option<Ident>,
    value_docs: Option<LitStr>,
    inplace_docs: Option<LitStr>,
}

#[derive(Default)]
struct RawAccessFields {
    read: Option<Vec<Ident>>,
    write: Option<Vec<Ident>>,
}

#[derive(Default)]
struct RawDerivedEffectFields {
    recompute: Option<Vec<Ident>>,
    preserve: Option<Vec<Ident>>,
    invalidate: Option<Vec<Ident>>,
    operation_defined: Option<Vec<Ident>>,
}

#[derive(Default)]
struct RawMoleculeFields {
    receiver_type: Option<Type>,
    method: Option<Ident>,
    method_visibility: Option<Visibility>,
    error_type: Option<Type>,
    docs: Option<LitStr>,
    impl_fn: Option<Path>,
    output: Option<Ident>,
    result_type: Option<Type>,
    report_type: Option<Type>,
    report_result_type: Option<Type>,
    inplace_result_type: Option<Type>,
    assemble_fn: Option<Path>,
    domain: Option<Ident>,
    kind: Option<Ident>,
    access: Option<RawAccessFields>,
    may_mutate: Option<Vec<Ident>>,
    auto_remap: Option<Vec<Ident>>,
    derived_effects: Option<RawDerivedEffectFields>,
    cip_state: Option<Ident>,
    semantic_preconditions: Option<Vec<Ident>>,
    requires_mapping: Option<Ident>,
    feature: Option<Path>,
    status: Option<FunctionStatus>,
    parity: Option<Ident>,
    io_roundtrip: Option<LitBool>,
    invariant_profile: Option<LitStr>,
    parity_profile: Option<LitStr>,
    default_method: Option<Ident>,
    default_args: Option<Vec<Expr>>,
    inplace: Option<LitBool>,
    inplace_method: Option<Ident>,
    inplace_docs: Option<LitStr>,
    default_inplace_method: Option<Ident>,
}

impl Parse for MoleculeRegistry {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let mut operations = Vec::new();
        let mut fragment_policies = Vec::new();
        while !input.is_empty() {
            let cfg_attrs = parse_cfg_attributes(input)?;
            let first: Ident = input.fork().parse()?;
            if first == "fragment_policy" {
                input.parse::<Ident>()?;
                fragment_policies.push(parse_fragment_policy(input, cfg_attrs)?);
            } else {
                operations.push(parse_molecule_operation(input, cfg_attrs)?);
            }
        }
        validate_molecule_registry(&operations, &fragment_policies)?;
        Ok(Self {
            operations,
            fragment_policies,
        })
    }
}

impl Parse for MoleculeOperation {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let cfg_attrs = parse_cfg_attributes(input)?;
        parse_molecule_operation(input, cfg_attrs)
    }
}

fn parse_molecule_operation(
    input: ParseStream<'_>,
    cfg_attrs: Vec<Attribute>,
) -> syn::Result<MoleculeOperation> {
    let first: Ident = input.parse()?;
    let name = if first == "op" { input.parse()? } else { first };
    let params = if input.peek(syn::token::Paren) {
        let content;
        parenthesized!(content in input);
        content
            .parse_terminated(PatType::parse, Token![,])?
            .into_iter()
            .collect()
    } else {
        Vec::new()
    };
    validate_parameters(&name, &params)?;

    let content;
    braced!(content in input);
    let mut raw = RawMoleculeFields::default();
    let mut seen = HashSet::new();
    while !content.is_empty() {
        let key: Ident = content.parse()?;
        reject_duplicate_field(&mut seen, &key, "molecule_ops")?;
        content.parse::<Token![:]>()?;
        match key.to_string().as_str() {
            "method" => raw.method = Some(content.parse()?),
            "receiver_type" => raw.receiver_type = Some(content.parse()?),
            "method_visibility" => raw.method_visibility = Some(content.parse()?),
            "error_type" => raw.error_type = Some(content.parse()?),
            "docs" => raw.docs = Some(content.parse()?),
            "impl_fn" => raw.impl_fn = Some(content.parse()?),
            "output" => raw.output = Some(content.parse()?),
            "result_type" => raw.result_type = Some(content.parse()?),
            "report_type" => raw.report_type = Some(content.parse()?),
            "report_result_type" => raw.report_result_type = Some(content.parse()?),
            "inplace_result_type" => raw.inplace_result_type = Some(content.parse()?),
            "assemble_fn" => raw.assemble_fn = Some(content.parse()?),
            "domain" => raw.domain = Some(content.parse()?),
            "kind" => raw.kind = Some(content.parse()?),
            "access" => raw.access = Some(parse_access_fields(&content)?),
            "may_mutate" => raw.may_mutate = Some(parse_ident_list(&content, "may_mutate")?),
            "auto_remap" => raw.auto_remap = Some(parse_ident_list(&content, "auto_remap")?),
            "derived_effects" => raw.derived_effects = Some(parse_derived_effect_fields(&content)?),
            "cip_state" => raw.cip_state = Some(content.parse()?),
            "semantic_preconditions" => {
                raw.semantic_preconditions =
                    Some(parse_ident_list(&content, "semantic_preconditions")?)
            }
            "requires_mapping" => raw.requires_mapping = Some(content.parse()?),
            "status" => {
                raw.status = Some(content.parse()?);
            }
            "feature" => raw.feature = Some(content.parse()?),
            "parity" => raw.parity = Some(content.parse()?),
            "io_roundtrip" => raw.io_roundtrip = Some(content.parse()?),
            "invariant_profile" => raw.invariant_profile = Some(content.parse()?),
            "parity_profile" => raw.parity_profile = Some(content.parse()?),
            "default_method" => raw.default_method = Some(content.parse()?),
            "default_args" => raw.default_args = Some(parse_expr_list(&content)?),
            "inplace" => raw.inplace = Some(content.parse()?),
            "inplace_method" => raw.inplace_method = Some(content.parse()?),
            "inplace_docs" => raw.inplace_docs = Some(content.parse()?),
            "default_inplace_method" => raw.default_inplace_method = Some(content.parse()?),
            "must_handle" => {
                return Err(syn::Error::new(
                    key.span(),
                    "'must_handle' is BioStructure state and was removed from molecule_ops; use the current derived_effects categories",
                ));
            }
            "needs_update" => {
                return Err(syn::Error::new(
                    key.span(),
                    "use derived_effects invalidate/recompute; 'needs_update' is not a molecule declaration field",
                ));
            }
            "invalidates_old" | "invalidates" => {
                return Err(syn::Error::new(
                    key.span(),
                    "use derived_effects.invalidate to declare stale derived states",
                ));
            }
            "rdkit_parity" => {
                return Err(syn::Error::new(
                    key.span(),
                    "use the structured parity policy; 'rdkit_parity' is ambiguous",
                ));
            }
            "report" => {
                return Err(syn::Error::new(
                    key.span(),
                    "'report' was a discarded legacy field and is not canonical",
                ));
            }
            other => {
                return Err(syn::Error::new(
                    key.span(),
                    format!("unknown molecule_ops field '{other}'"),
                ));
            }
        }
        parse_optional_comma(&content)?;
    }

    let fields = finish_molecule_fields(&name, params.len(), raw)?;
    Ok(MoleculeOperation {
        cfg_attrs,
        name,
        params,
        fields,
    })
}

fn parse_fragment_policy(
    input: ParseStream<'_>,
    cfg_attrs: Vec<Attribute>,
) -> syn::Result<FragmentPolicyRecipe> {
    let name: Ident = input.parse()?;
    let params = if input.peek(syn::token::Paren) {
        let content;
        parenthesized!(content in input);
        content
            .parse_terminated(PatType::parse, Token![,])?
            .into_iter()
            .collect()
    } else {
        Vec::new()
    };
    validate_parameters(&name, &params)?;
    if params.len() != 1 {
        return Err(syn::Error::new_spanned(
            &name,
            "fragment policy recipes require exactly one policy parameter",
        ));
    }

    let content;
    braced!(content in input);
    let mut raw = RawFragmentPolicyRecipe::default();
    let mut seen = HashSet::new();
    while !content.is_empty() {
        let key: Ident = content.parse()?;
        reject_duplicate_field(&mut seen, &key, "fragment policy recipe")?;
        content.parse::<Token![:]>()?;
        match key.to_string().as_str() {
            "value_method" => raw.value_method = Some(content.parse()?),
            "inplace_method" => raw.inplace_method = Some(content.parse()?),
            "select_fn" => raw.select_fn = Some(content.parse()?),
            "status" => raw.status = Some(content.parse()?),
            "error_type" => raw.error_type = Some(content.parse()?),
            "mapped_edit" => raw.mapped_edit = Some(content.parse()?),
            "value_finalizer" => raw.value_finalizer = Some(content.parse()?),
            "value_docs" => raw.value_docs = Some(content.parse()?),
            "inplace_docs" => raw.inplace_docs = Some(content.parse()?),
            other => {
                return Err(syn::Error::new(
                    key.span(),
                    format!("unknown fragment policy recipe field '{other}'"),
                ));
            }
        }
        parse_optional_comma(&content)?;
    }

    let value_method = required(raw.value_method, &name, "value_method")?;
    let inplace_method = required(raw.inplace_method, &name, "inplace_method")?;
    let select_fn = required(raw.select_fn, &name, "select_fn")?;
    let error_type = required(raw.error_type, &name, "error_type")?;
    let mapped_edit = required(raw.mapped_edit, &name, "mapped_edit")?;

    reject_value_suffix(&value_method, "value_method")?;
    require_inplace_suffix(&inplace_method, "inplace_method")?;

    Ok(FragmentPolicyRecipe {
        cfg_attrs,
        name,
        params,
        value_method,
        inplace_method,
        select_fn,
        status: raw.status.unwrap_or_default(),
        error_type,
        mapped_edit,
        value_finalizer: raw.value_finalizer,
        value_docs: raw.value_docs,
        inplace_docs: raw.inplace_docs,
    })
}

fn finish_molecule_fields(
    operation: &Ident,
    parameter_count: usize,
    raw: RawMoleculeFields,
) -> syn::Result<MoleculeFields> {
    let method = required(raw.method, operation, "method")?;
    reject_value_suffix(&method, "method")?;
    let impl_fn = required(raw.impl_fn, operation, "impl_fn")?;
    let output = parse_molecule_output(raw.output.as_ref())?;
    let domain = parse_molecule_domain(raw.domain.as_ref())?;
    let kind = parse_operation_kind(required(raw.kind, operation, "kind")?)?;
    let access = finish_access(required(raw.access, operation, "access")?)?;
    let may_mutate = parse_molecule_blocks(raw.may_mutate.clone().unwrap_or_default())?;
    let auto_remap = parse_molecule_blocks(raw.auto_remap.clone().unwrap_or_default())?;
    let derived_effects =
        finish_derived_effects(required(raw.derived_effects, operation, "derived_effects")?)?;
    let cip_ident = required(raw.cip_state, operation, "cip_state")?;
    let cip_state = parse_cip_state(&cip_ident)?;
    let semantic_preconditions =
        parse_semantic_preconditions(raw.semantic_preconditions.clone().unwrap_or_default())?;
    let requires_mapping = parse_mapping_requirement(raw.requires_mapping.as_ref())?;
    let feature = required(raw.feature.clone(), operation, "feature")?;
    let parity_ident = required(raw.parity.clone(), operation, "parity")?;
    let parity = parse_molecule_parity(&parity_ident)?;
    let invariant_profile = required(
        raw.invariant_profile.clone(),
        operation,
        "invariant_profile",
    )?;
    let io_roundtrip = raw.io_roundtrip.as_ref().is_some_and(LitBool::value);
    let inplace = raw.inplace.as_ref().is_some_and(LitBool::value);

    if raw.receiver_type.is_some()
        && (output != MoleculeOutput::Multiple
            || requires_mapping != MappingRequirement::Reconstruction
            || inplace
            || raw.default_method.is_some()
            || raw.result_type.is_none()
            || raw.assemble_fn.is_none())
    {
        return Err(syn::Error::new_spanned(
            operation,
            "a non-Molecule receiver requires eager reconstruction outputs and an assembler; no in-place/default wrapper",
        ));
    }

    validate_molecule_relationships(
        operation,
        &method,
        parameter_count,
        output,
        raw.result_type.as_ref(),
        raw.report_type.as_ref(),
        raw.report_result_type.as_ref(),
        raw.inplace_result_type.as_ref(),
        raw.assemble_fn.as_ref(),
        kind,
        &access,
        &may_mutate,
        &auto_remap,
        &derived_effects,
        cip_state,
        requires_mapping,
        parity,
        raw.parity_profile.as_ref(),
        raw.default_method.as_ref(),
        raw.default_args.as_deref().unwrap_or_default(),
        inplace,
        raw.inplace_method.as_ref(),
        raw.inplace_docs.as_ref(),
        raw.default_inplace_method.as_ref(),
    )?;

    let inplace_method = inplace.then(|| {
        raw.inplace_method
            .clone()
            .unwrap_or_else(|| format_ident!("{}_", method))
    });
    let default_inplace_method = if inplace {
        raw.default_method.as_ref().map(|default_method| {
            raw.default_inplace_method
                .clone()
                .unwrap_or_else(|| format_ident!("{}_", default_method))
        })
    } else {
        None
    };

    Ok(MoleculeFields {
        receiver_type: raw.receiver_type,
        method,
        method_visibility: raw
            .method_visibility
            .unwrap_or_else(|| syn::parse_quote!(pub)),
        error_type: raw
            .error_type
            .unwrap_or_else(|| syn::parse_quote!(crate::ops::OperationError)),
        docs: raw.docs,
        impl_fn,
        output,
        result_type: raw.result_type,
        report_type: raw.report_type,
        report_result_type: raw.report_result_type,
        inplace_result_type: raw.inplace_result_type,
        assemble_fn: raw.assemble_fn,
        domain,
        kind,
        access,
        may_mutate,
        auto_remap,
        derived_effects,
        cip_state,
        semantic_preconditions,
        requires_mapping,
        feature,
        status: raw.status.unwrap_or_default(),
        parity,
        io_roundtrip,
        invariant_profile,
        parity_profile: raw.parity_profile,
        default_method: raw.default_method,
        default_args: raw.default_args.unwrap_or_default(),
        inplace,
        inplace_method,
        inplace_docs: raw.inplace_docs,
        default_inplace_method,
    })
}

#[allow(clippy::too_many_arguments)]
fn validate_molecule_relationships(
    operation: &Ident,
    method: &Ident,
    parameter_count: usize,
    output: MoleculeOutput,
    result_type: Option<&Type>,
    report_type: Option<&Type>,
    report_result_type: Option<&Type>,
    inplace_result_type: Option<&Type>,
    assemble_fn: Option<&Path>,
    kind: OperationKind,
    access: &AccessFields,
    may_mutate: &[MoleculeBlock],
    auto_remap: &[MoleculeBlock],
    derived_effects: &DerivedEffectFields,
    cip_state: CipStatePolicy,
    requires_mapping: MappingRequirement,
    parity: MoleculeParity,
    parity_profile: Option<&LitStr>,
    default_method: Option<&Ident>,
    default_args: &[Expr],
    inplace: bool,
    inplace_method: Option<&Ident>,
    inplace_docs: Option<&LitStr>,
    default_inplace_method: Option<&Ident>,
) -> syn::Result<()> {
    for block in may_mutate {
        if !access.write.contains(block) {
            return Err(syn::Error::new(
                operation.span(),
                "every may_mutate block must also appear in access.write",
            ));
        }
    }
    for block in auto_remap {
        if !access.write.contains(block) || !may_mutate.contains(block) {
            return Err(syn::Error::new(
                operation.span(),
                "every auto_remap block must appear in access.write and may_mutate",
            ));
        }
    }
    // Preservation is a proof obligation, not permission to mutate storage.
    // Only effects that actually update/clear cache state require block write
    // access. Cache borrows still come exclusively from access.read.
    let mutates_derived_state = !derived_effects.recompute.is_empty()
        || !derived_effects.invalidate.is_empty()
        || !derived_effects.operation_defined.is_empty();
    if mutates_derived_state && !access.write.contains(&MoleculeBlock::DerivedCache) {
        return Err(syn::Error::new(
            operation.span(),
            "declared derived effects require derived_cache write access",
        ));
    }
    validate_operation_defined(
        operation,
        method,
        output,
        cip_state,
        derived_effects,
        kind,
        access,
        requires_mapping,
    )?;
    validate_cip_transition(
        operation,
        method,
        output,
        access,
        cip_state,
        kind,
        requires_mapping,
        may_mutate,
        auto_remap,
    )?;

    if kind == OperationKind::Strong
        && !matches!(
            requires_mapping,
            MappingRequirement::Required | MappingRequirement::Reconstruction
        )
    {
        return Err(syn::Error::new(
            operation.span(),
            "strong molecule operations require a mapping",
        ));
    }
    if requires_mapping == MappingRequirement::Reconstruction
        && (output != MoleculeOutput::Multiple
            || kind != OperationKind::Strong
            || [
                MoleculeBlock::Topology,
                MoleculeBlock::Coordinates,
                MoleculeBlock::Properties,
                MoleculeBlock::DerivedCache,
            ]
            .iter()
            .any(|block| !access.write.contains(block)))
    {
        return Err(syn::Error::new(
            operation.span(),
            "reconstruction requires strong multiple output with all four blocks write-owned",
        ));
    }

    if output != MoleculeOutput::Single && inplace {
        return Err(syn::Error::new(
            operation.span(),
            "multiple-output molecule operations cannot generate an in-place wrapper",
        ));
    }
    if let Some(result) = report_result_type {
        if report_type.is_none() {
            return Err(syn::Error::new_spanned(
                result,
                "report_result_type requires report_type",
            ));
        }
    }
    if let Some(report) = report_type.or(inplace_result_type) {
        if report_type.is_some() && inplace_result_type.is_some() && report_result_type.is_none() {
            return Err(syn::Error::new_spanned(
                report,
                "report_type and inplace_result_type are mutually exclusive",
            ));
        }
        if result_type.is_some() || assemble_fn.is_some() {
            return Err(syn::Error::new_spanned(
                report,
                "detached report fields cannot be combined with pending result_type or assemble_fn",
            ));
        }
        if output != MoleculeOutput::Single {
            return Err(syn::Error::new_spanned(
                report,
                "detached report fields require single-output molecule operations",
            ));
        }
        if inplace_result_type.is_some() && !inplace {
            return Err(syn::Error::new_spanned(
                report,
                "inplace_result_type requires inplace: true",
            ));
        }
    }
    if output == MoleculeOutput::LazyMultiple && (result_type.is_some() || assemble_fn.is_some()) {
        return Err(syn::Error::new(
            operation.span(),
            "lazy_multiple owns per-next finalization and cannot declare result_type or assemble_fn",
        ));
    }
    match (output, result_type, assemble_fn) {
        (MoleculeOutput::Single, _, Some(path)) => {
            return Err(syn::Error::new_spanned(
                path,
                "assemble_fn is only valid for multiple-output molecule operations",
            ));
        }
        (MoleculeOutput::Single, Some(result), None) if inplace => {
            return Err(syn::Error::new_spanned(
                result,
                "pending result_type cannot generate an in-place wrapper",
            ));
        }
        (MoleculeOutput::Single, Some(result), None) => {
            if !matches!(result, Type::Path(path) if path.qself.is_none()
                && path.path.segments.iter().all(|segment| matches!(segment.arguments, syn::PathArguments::None)))
            {
                return Err(syn::Error::new_spanned(
                    result,
                    "pending result_type must be a plain type path without generic arguments",
                ));
            }
        }
        (MoleculeOutput::Multiple, Some(_), None) => {
            return Err(syn::Error::new(
                operation.span(),
                "a multiple-output result_type requires assemble_fn",
            ));
        }
        (MoleculeOutput::Multiple, None, Some(path)) => {
            return Err(syn::Error::new_spanned(
                path,
                "assemble_fn requires result_type",
            ));
        }
        _ => {}
    }

    if !inplace {
        if let Some(value) = inplace_method {
            return Err(syn::Error::new_spanned(
                value,
                "inplace_method requires inplace: true",
            ));
        }
        if let Some(value) = inplace_docs {
            return Err(syn::Error::new_spanned(
                value,
                "inplace_docs requires inplace: true",
            ));
        }
        if let Some(value) = default_inplace_method {
            return Err(syn::Error::new_spanned(
                value,
                "default_inplace_method requires inplace: true",
            ));
        }
    }
    if let Some(value) = inplace_method {
        require_inplace_suffix(value, "inplace_method")?;
    }
    if let Some(value) = default_method {
        reject_value_suffix(value, "default_method")?;
        // Default arguments replace a trailing parameter suffix. Any leading
        // parameters remain explicit on the generated short method. This
        // keeps one operation/spec for APIs such as `(atom, position,
        // params)` -> `(atom, position)` instead of manufacturing a second
        // operation row for the convenience projection.
        if default_args.len() > parameter_count {
            return Err(syn::Error::new_spanned(
                value,
                format!(
                    "default_args has {} entries but the operation has only {parameter_count} parameters",
                    default_args.len()
                ),
            ));
        }
    } else if !default_args.is_empty() {
        return Err(syn::Error::new(
            operation.span(),
            "default_args requires default_method",
        ));
    }
    if let Some(value) = default_inplace_method {
        if default_method.is_none() {
            return Err(syn::Error::new_spanned(
                value,
                "default_inplace_method requires default_method",
            ));
        }
        require_inplace_suffix(value, "default_inplace_method")?;
    }

    match (parity, parity_profile) {
        (MoleculeParity::NotApplicable, Some(profile)) => {
            return Err(syn::Error::new_spanned(
                profile,
                "parity: not_applicable must not declare parity_profile",
            ));
        }
        (MoleculeParity::RequiredWhenSupported | MoleculeParity::RequiredNow, None) => {
            return Err(syn::Error::new(
                operation.span(),
                "this parity policy requires parity_profile",
            ));
        }
        _ => {}
    }
    Ok(())
}

fn validate_operation_defined(
    operation: &Ident,
    method: &Ident,
    output: MoleculeOutput,
    cip_state: CipStatePolicy,
    effects: &DerivedEffectFields,
    kind: OperationKind,
    access: &AccessFields,
    mapping: MappingRequirement,
) -> syn::Result<()> {
    if effects.operation_defined.is_empty() {
        return Ok(());
    }
    let allowed_operation = matches!(
        operation.to_string().as_str(),
        "without_hydrogens" | "without_hydrogens_with_params"
    );
    let valence_only = effects.operation_defined == [DerivedState::Valence];
    // ROOT CK-474bdce explicitly approves this existing source cache transition.
    // Keep the canonical AddHs identity, cardinality, edit and authority exact.
    let add_hs = operation == "with_hydrogens"
        && method == "with_hydrogens_with_params"
        && output == MoleculeOutput::Single
        && cip_state == CipStatePolicy::Clear
        && kind == OperationKind::Strong
        && mapping == MappingRequirement::Required
        && access.read.is_empty()
        && access.write
            == [
                MoleculeBlock::Topology,
                MoleculeBlock::Coordinates,
                MoleculeBlock::Properties,
                MoleculeBlock::DerivedCache,
            ]
        && valence_only;
    // USER approval ROOT CK-4b988: these two exact Weak source transitions.
    // Every other identity, authority and effect shape remains forbidden.
    let weak_source = kind == OperationKind::Weak
        && output == MoleculeOutput::Single
        && mapping == MappingRequirement::None
        && access.read.is_empty()
        && access.write
            == [
                MoleculeBlock::Topology,
                MoleculeBlock::Properties,
                MoleculeBlock::DerivedCache,
            ]
        && valence_only
        && effects.recompute == [DerivedState::Rings]
        && ((operation == "with_kekulized_bonds"
            && method == "with_kekulized_bonds_with_params"
            && cip_state == CipStatePolicy::Preserve
            && effects.preserve == [DerivedState::RingFamilies, DerivedState::Coordinates]
            && effects.invalidate
                == [
                    DerivedState::Aromaticity,
                    DerivedState::Stereo,
                    DerivedState::Drawing,
                    DerivedState::Fingerprint,
                ])
            || (operation == "sanitize"
                && method == "sanitize_with_params"
                && cip_state == CipStatePolicy::Clear
                && effects.preserve == [DerivedState::Coordinates]
                && effects.invalidate
                    == [
                        DerivedState::RingFamilies,
                        DerivedState::Aromaticity,
                        DerivedState::Stereo,
                        DerivedState::Drawing,
                        DerivedState::Fingerprint,
                    ]));
    if (allowed_operation && valence_only) || add_hs || weak_source {
        return Ok(());
    }
    Err(syn::Error::new(
        operation.span(),
        "operation_defined is permitted only in the approved exact hydrogen and Weak source transitions; widening it requires explicit human-author approval",
    ))
}

fn validate_cip_transition(
    operation: &Ident,
    method: &Ident,
    output: MoleculeOutput,
    access: &AccessFields,
    cip_state: CipStatePolicy,
    kind: OperationKind,
    mapping: MappingRequirement,
    may_mutate: &[MoleculeBlock],
    auto_remap: &[MoleculeBlock],
) -> syn::Result<()> {
    if matches!(
        cip_state,
        CipStatePolicy::FragmentSourceTransition | CipStatePolicy::IndexedGraphSourceTransition
    ) {
        let blocks = [
            MoleculeBlock::Topology,
            MoleculeBlock::Coordinates,
            MoleculeBlock::Properties,
            MoleculeBlock::DerivedCache,
        ];
        let allowed = if cip_state == CipStatePolicy::IndexedGraphSourceTransition {
            output == MoleculeOutput::Single
                && matches!(
                    operation.to_string().as_str(),
                    "with_atoms_renumbered"
                        | "with_retained_fragment_atoms"
                        | "without_atom"
                        | "with_atom_replaced"
                        | "with_bond_replaced"
                        | "with_molecule_appended"
                        | "extract_subgraph_with_params"
                )
        } else {
            matches!(
                (operation.to_string().as_str(), output),
                (
                    "fragments" | "fragments_with_atom_mapping_with_params",
                    MoleculeOutput::Multiple
                ) | ("largest_fragment", MoleculeOutput::Single)
            )
        };
        let local_blocks = [MoleculeBlock::Topology, MoleculeBlock::DerivedCache];
        let local = cip_state == CipStatePolicy::IndexedGraphSourceTransition
            && kind == OperationKind::Weak
            && mapping == MappingRequirement::None
            && access.write.len() == local_blocks.len()
            && may_mutate.len() == local_blocks.len()
            && local_blocks
                .iter()
                .all(|b| access.write.contains(b) && may_mutate.contains(b));
        let mapped = kind == OperationKind::Strong
            && mapping == MappingRequirement::Required
            && access.write.len() == blocks.len()
            && may_mutate.len() == blocks.len()
            && blocks
                .iter()
                .all(|b| access.write.contains(b) && may_mutate.contains(b));
        let valid = allowed
            && operation == method
            && access.read.is_empty()
            && auto_remap.is_empty()
            && (local || mapped);
        return if valid {
            Ok(())
        } else {
            Err(syn::Error::new(
                operation.span(),
                "source transition requires either stable-row topology/cache authority or a mapped strong graph edit",
            ))
        };
    }
    if cip_state == CipStatePolicy::ScaffoldSourceTransition {
        let blocks = [
            MoleculeBlock::Topology,
            MoleculeBlock::Coordinates,
            MoleculeBlock::Properties,
            MoleculeBlock::DerivedCache,
        ];
        let valid = matches!(
            operation.to_string().as_str(),
            "murcko_scaffold" | "net_scaffold" | "murcko_decompose"
        ) && operation == method
            && output == MoleculeOutput::Single
            && kind == OperationKind::Strong
            && mapping == MappingRequirement::Required
            && access.read.is_empty()
            && access.write.len() == blocks.len()
            && may_mutate.len() == blocks.len()
            && blocks
                .iter()
                .all(|b| access.write.contains(b) && may_mutate.contains(b))
            && auto_remap.len() == 2
            && auto_remap.contains(&MoleculeBlock::Coordinates)
            && auto_remap.contains(&MoleculeBlock::Properties);
        return if valid {
            Ok(())
        } else {
            Err(syn::Error::new(
                operation.span(),
                "scaffold source transition requires an exact mapped strong scaffold operation and four write-owned blocks",
            ))
        };
    }
    if cip_state == CipStatePolicy::ReactionSourceTransition {
        let product = matches!(
            (operation.to_string().as_str(), method.to_string().as_str()),
            ("reaction_products", "reaction_products_with_params")
                | ("run", "run")
                | (
                    "reaction_products_from_inputs",
                    "reaction_products_from_inputs"
                )
        ) && output == MoleculeOutput::Multiple
            && mapping == MappingRequirement::Reconstruction
            && auto_remap.is_empty();
        let apply = operation == "apply_reaction"
            && method == "apply_reaction_with_params"
            && output == MoleculeOutput::Single
            && mapping == MappingRequirement::Required
            && auto_remap.len() == 2
            && auto_remap.contains(&MoleculeBlock::Coordinates)
            && auto_remap.contains(&MoleculeBlock::Properties);
        let blocks = [
            MoleculeBlock::Topology,
            MoleculeBlock::Coordinates,
            MoleculeBlock::Properties,
            MoleculeBlock::DerivedCache,
        ];
        let valid = (product || apply)
            && kind == OperationKind::Strong
            && access.read.is_empty()
            && access.write.len() == blocks.len()
            && may_mutate.len() == blocks.len()
            && blocks
                .iter()
                .all(|block| access.write.contains(block) && may_mutate.contains(block));
        return if valid {
            Ok(())
        } else {
            Err(syn::Error::new(
                operation.span(),
                "reaction source transition requires an exact strong reaction operation with reconstruction or required mapping and four write-owned blocks",
            ))
        };
    }
    if cip_state == CipStatePolicy::StereoisomerSourceTransition {
        let valid = matches!(
            (operation.to_string().as_str(), method.to_string().as_str()),
            (
                "enumerate_stereoisomers",
                "enumerate_stereoisomers_with_options"
            ) | (
                "enumerate_stereoisomers_with_random_bits",
                "enumerate_stereoisomers_with_random_bits"
            )
        ) && output == MoleculeOutput::LazyMultiple
            && kind == OperationKind::Weak
            && mapping == MappingRequirement::None
            && may_mutate.len() == 4
            && [
                MoleculeBlock::Topology,
                MoleculeBlock::Coordinates,
                MoleculeBlock::Properties,
                MoleculeBlock::DerivedCache,
            ]
            .iter()
            .all(|block| may_mutate.contains(block))
            && access.read.is_empty()
            && access.write
                == [
                    MoleculeBlock::Topology,
                    MoleculeBlock::Coordinates,
                    MoleculeBlock::Properties,
                    MoleculeBlock::DerivedCache,
                ];
        return if valid {
            Ok(())
        } else {
            Err(syn::Error::new(
                operation.span(),
                "stereoisomer source transition requires the exact lazy enumeration identity and four write-owned blocks",
            ))
        };
    }
    if cip_state != CipStatePolicy::TautomerSourceTransition {
        return Ok(());
    }
    let valid = ((operation == "enumerate_tautomers_with_params"
        && method == "enumerate_tautomers_with_params"
        && output == MoleculeOutput::Multiple)
        || (operation == "canonical_tautomer_with_params"
            && method == "canonical_tautomer_with_params"
            && output == MoleculeOutput::Single))
        && access.write.contains(&MoleculeBlock::Topology)
        && access.write.contains(&MoleculeBlock::Properties);
    if valid {
        Ok(())
    } else {
        Err(syn::Error::new(
            operation.span(),
            "tautomer_source_transition is permitted only for canonical tautomer operations with their exact cardinality and topology and properties write access",
        ))
    }
}

fn validate_molecule_registry(
    operations: &[MoleculeOperation],
    fragment_policies: &[FragmentPolicyRecipe],
) -> syn::Result<()> {
    let mut operation_names = HashSet::new();
    let mut recipe_names = HashSet::new();
    let mut method_names = HashSet::new();
    for operation in operations {
        let operation_name = operation.name.to_string();
        if !operation_names.insert(operation_name.clone()) {
            return Err(syn::Error::new_spanned(
                &operation.name,
                format!("duplicate molecule operation '{operation_name}'"),
            ));
        }
        for method in operation.generated_methods() {
            let name = method.to_string();
            if !method_names.insert(name.clone()) {
                return Err(syn::Error::new_spanned(
                    method,
                    format!("duplicate generated molecule method '{name}'"),
                ));
            }
        }
    }

    for recipe in fragment_policies {
        let recipe_name = recipe.name.to_string();
        if !recipe_names.insert(recipe_name.clone()) {
            return Err(syn::Error::new_spanned(
                &recipe.name,
                format!("duplicate fragment policy recipe '{recipe_name}'"),
            ));
        }

        for method in [&recipe.value_method, &recipe.inplace_method] {
            let name = method.to_string();
            if !method_names.insert(name.clone()) {
                return Err(syn::Error::new_spanned(
                    method,
                    format!("duplicate generated molecule method '{name}'"),
                ));
            }
        }

        let edit = operations
            .iter()
            .find(|operation| operation.fields.method == recipe.mapped_edit)
            .ok_or_else(|| {
                syn::Error::new_spanned(
                    &recipe.mapped_edit,
                    "fragment policy mapped_edit must name a registered operation method",
                )
            })?;
        if !edit.fields.inplace {
            return Err(syn::Error::new_spanned(
                &recipe.mapped_edit,
                "fragment policy mapped_edit requires a registered in-place form",
            ));
        }

        if let Some(finalizer) = &recipe.value_finalizer {
            let operation = operations.iter().find(|operation| {
                operation.fields.inplace_method.as_ref() == Some(finalizer)
                    || operation.fields.default_inplace_method.as_ref() == Some(finalizer)
            });
            if operation.is_none() {
                return Err(syn::Error::new_spanned(
                    finalizer,
                    "fragment policy value_finalizer must name a registered in-place operation method",
                ));
            }
        }
    }
    Ok(())
}

impl MoleculeOperation {
    fn generated_methods(&self) -> Vec<&Ident> {
        let mut methods = vec![&self.fields.method];
        if let Some(method) = self.fields.default_method.as_ref() {
            methods.push(method);
        }
        if let Some(method) = self.fields.inplace_method.as_ref() {
            methods.push(method);
        }
        if let Some(method) = self.fields.default_inplace_method.as_ref() {
            methods.push(method);
        }
        methods
    }
}

fn parse_access_fields(input: ParseStream<'_>) -> syn::Result<RawAccessFields> {
    let content;
    braced!(content in input);
    let mut fields = RawAccessFields::default();
    let mut seen = HashSet::new();
    while !content.is_empty() {
        let key: Ident = content.parse()?;
        reject_duplicate_field(&mut seen, &key, "access")?;
        content.parse::<Token![:]>()?;
        match key.to_string().as_str() {
            "read" => fields.read = Some(parse_ident_list(&content, "access.read")?),
            "write" => fields.write = Some(parse_ident_list(&content, "access.write")?),
            other => {
                return Err(syn::Error::new(
                    key.span(),
                    format!("unknown access field '{other}'"),
                ));
            }
        }
        parse_optional_comma(&content)?;
    }
    Ok(fields)
}

fn finish_access(raw: RawAccessFields) -> syn::Result<AccessFields> {
    let read = parse_molecule_blocks(raw.read.unwrap_or_default())?;
    let write = parse_molecule_blocks(raw.write.unwrap_or_default())?;
    if let Some(block) = read.iter().find(|block| write.contains(block)) {
        return Err(syn::Error::new(
            proc_macro2::Span::call_site(),
            format!("block '{block:?}' cannot appear in access.read and access.write"),
        ));
    }
    Ok(AccessFields { read, write })
}

fn parse_derived_effect_fields(input: ParseStream<'_>) -> syn::Result<RawDerivedEffectFields> {
    let content;
    braced!(content in input);
    let mut fields = RawDerivedEffectFields::default();
    let mut seen = HashSet::new();
    while !content.is_empty() {
        let key: Ident = content.parse()?;
        reject_duplicate_field(&mut seen, &key, "derived_effects")?;
        content.parse::<Token![:]>()?;
        match key.to_string().as_str() {
            "recompute" => {
                fields.recompute = Some(parse_ident_list(&content, "derived_effects.recompute")?)
            }
            "preserve" => {
                fields.preserve = Some(parse_ident_list(&content, "derived_effects.preserve")?)
            }
            "invalidate" => {
                fields.invalidate = Some(parse_ident_list(&content, "derived_effects.invalidate")?)
            }
            "operation_defined" => {
                fields.operation_defined = Some(parse_ident_list(
                    &content,
                    "derived_effects.operation_defined",
                )?)
            }
            "requires" => {
                return Err(syn::Error::new(
                    key.span(),
                    "derived_effects.requires was removed; use recompute, preserve, or invalidate",
                ));
            }
            "unsupported" => {
                return Err(syn::Error::new(
                    key.span(),
                    "derived_effects.unsupported was removed; unsupported capabilities return structured errors",
                ));
            }
            "require_handle" => {
                return Err(syn::Error::new(
                    key.span(),
                    "require_handle was removed with derived_effects.requires",
                ));
            }
            other => {
                return Err(syn::Error::new(
                    key.span(),
                    format!("unknown derived_effects field '{other}'"),
                ));
            }
        }
        parse_optional_comma(&content)?;
    }
    Ok(fields)
}

fn finish_derived_effects(raw: RawDerivedEffectFields) -> syn::Result<DerivedEffectFields> {
    let recompute = parse_derived_states(raw.recompute.unwrap_or_default())?;
    let preserve = parse_derived_states(raw.preserve.unwrap_or_default())?;
    let invalidate = parse_derived_states(raw.invalidate.unwrap_or_default())?;
    let operation_defined = parse_derived_states(raw.operation_defined.unwrap_or_default())?;
    let groups = [&recompute, &preserve, &invalidate, &operation_defined];
    let mut seen = HashSet::new();
    for group in groups {
        for state in group {
            if !seen.insert(*state) {
                return Err(syn::Error::new(
                    proc_macro2::Span::call_site(),
                    format!("derived state '{state:?}' appears in more than one effect category"),
                ));
            }
        }
    }
    Ok(DerivedEffectFields {
        recompute,
        preserve,
        invalidate,
        operation_defined,
    })
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) enum BioBlock {
    Atoms,
    Residues,
    Chains,
    Entities,
    Models,
    Coordinates,
    Bonds,
    Assemblies,
    Annotations,
    DerivedCache,
    Properties,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) enum BioState {
    Hierarchy,
    ResidueSpans,
    ChainSpans,
    ModelSpans,
    CoordinateAlignment,
    EntityMapping,
    AltlocGroups,
    AssemblyReferences,
    BondReferences,
    SelectionProvenance,
    PolymerAnnotation,
    SecondaryStructure,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) enum BioDerivedState {
    AtomIndex,
    ResidueIndex,
    ChainIndex,
    EntityIndex,
    SequenceCache,
    PolymerCache,
    AltlocCache,
    AssemblyCache,
    BondCache,
    BackboneGeometry,
    SidechainGeometry,
    NucleicGeometry,
    SecondaryStructure,
    ContactMap,
    GraphCache,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum BioDomain {
    Selection,
    Hierarchy,
    Coordinate,
    Assembly,
    Annotation,
    Bonding,
    Polymer,
    ChemistryBridge,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum BioEditKind {
    None,
    Local,
    Compacting,
    Expanding,
    Renumbering,
    Splitting,
    Merging,
    Transforming,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum BioParity {
    NotApplicable,
    GemmiWhenApplicable,
    BiopythonWhenApplicable,
    PdbSpecRequired,
    RequiredNow,
}

#[derive(Clone)]
pub(crate) struct BioFields {
    pub(crate) method: Ident,
    pub(crate) impl_fn: Path,
    pub(crate) domain: BioDomain,
    pub(crate) kind: OperationKind,
    pub(crate) edit_kind: BioEditKind,
    pub(crate) may_mutate: Vec<BioBlock>,
    pub(crate) auto_remap: Vec<BioBlock>,
    pub(crate) must_handle: Vec<BioState>,
    pub(crate) needs_update: Vec<BioDerivedState>,
    pub(crate) requires_mapping: MappingRequirement,
    pub(crate) feature: Path,
    pub(crate) parity: BioParity,
    pub(crate) io_roundtrip: bool,
    pub(crate) invariant_profile: LitStr,
    pub(crate) parity_profile: Option<LitStr>,
}

#[derive(Clone)]
pub(crate) struct BioOperation {
    pub(crate) cfg_attrs: Vec<Attribute>,
    pub(crate) name: Ident,
    pub(crate) params: Vec<PatType>,
    pub(crate) fields: BioFields,
}

#[derive(Clone)]
pub(crate) struct BioRegistry {
    pub(crate) operations: Vec<BioOperation>,
}

#[derive(Default)]
struct RawBioFields {
    method: Option<Ident>,
    impl_fn: Option<Path>,
    domain: Option<Ident>,
    kind: Option<Ident>,
    edit_kind: Option<Ident>,
    may_mutate: Option<Vec<Ident>>,
    auto_remap: Option<Vec<Ident>>,
    must_handle: Option<Vec<Ident>>,
    needs_update: Option<Vec<Ident>>,
    requires_mapping: Option<Ident>,
    feature: Option<Path>,
    parity: Option<Ident>,
    io_roundtrip: Option<LitBool>,
    invariant_profile: Option<LitStr>,
    parity_profile: Option<LitStr>,
}

impl Parse for BioRegistry {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let mut operations = Vec::new();
        while !input.is_empty() {
            operations.push(input.parse()?);
        }
        validate_bio_registry(&operations)?;
        Ok(Self { operations })
    }
}

impl Parse for BioOperation {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let cfg_attrs = parse_cfg_attributes(input)?;
        let first: Ident = input.parse()?;
        let name = if first == "op" { input.parse()? } else { first };
        let params = if input.peek(syn::token::Paren) {
            let content;
            parenthesized!(content in input);
            content
                .parse_terminated(PatType::parse, Token![,])?
                .into_iter()
                .collect()
        } else {
            Vec::new()
        };
        validate_parameters(&name, &params)?;

        let content;
        braced!(content in input);
        let mut raw = RawBioFields::default();
        let mut seen = HashSet::new();
        while !content.is_empty() {
            let key: Ident = content.parse()?;
            reject_duplicate_field(&mut seen, &key, "bio_structure_ops")?;
            content.parse::<Token![:]>()?;
            match key.to_string().as_str() {
                "method" => raw.method = Some(content.parse()?),
                "impl_fn" => raw.impl_fn = Some(content.parse()?),
                "domain" => raw.domain = Some(content.parse()?),
                "kind" => raw.kind = Some(content.parse()?),
                "edit_kind" => raw.edit_kind = Some(content.parse()?),
                "may_mutate" => raw.may_mutate = Some(parse_ident_list(&content, "may_mutate")?),
                "auto_remap" => raw.auto_remap = Some(parse_ident_list(&content, "auto_remap")?),
                "must_handle" => raw.must_handle = Some(parse_ident_list(&content, "must_handle")?),
                "needs_update" => {
                    raw.needs_update = Some(parse_ident_list(&content, "needs_update")?)
                }
                "requires_mapping" => raw.requires_mapping = Some(content.parse()?),
                "feature" => raw.feature = Some(content.parse()?),
                "parity" => raw.parity = Some(content.parse()?),
                "io_roundtrip" => raw.io_roundtrip = Some(content.parse()?),
                "invariant_profile" => raw.invariant_profile = Some(content.parse()?),
                "parity_profile" => raw.parity_profile = Some(content.parse()?),
                other => {
                    return Err(syn::Error::new(
                        key.span(),
                        format!("unknown bio_structure_ops field '{other}'"),
                    ));
                }
            }
            parse_optional_comma(&content)?;
        }

        let method = required(raw.method, &name, "method")?;
        reject_value_suffix(&method, "method")?;
        let impl_fn = required(raw.impl_fn, &name, "impl_fn")?;
        let domain = parse_bio_domain(raw.domain.as_ref())?;
        let kind = parse_operation_kind(required(raw.kind, &name, "kind")?)?;
        let edit_kind = parse_bio_edit_kind(raw.edit_kind.as_ref())?;
        let may_mutate = parse_bio_blocks(raw.may_mutate.unwrap_or_default())?;
        let auto_remap = parse_bio_blocks(raw.auto_remap.unwrap_or_default())?;
        let must_handle = parse_bio_states(raw.must_handle.unwrap_or_default())?;
        let needs_update = parse_bio_derived_states(raw.needs_update.unwrap_or_default())?;
        let requires_mapping = parse_mapping_requirement(raw.requires_mapping.as_ref())?;
        let feature = required(raw.feature, &name, "feature")?;
        let parity_ident = required(raw.parity, &name, "parity")?;
        let parity = parse_bio_parity(&parity_ident)?;
        let invariant_profile = required(raw.invariant_profile, &name, "invariant_profile")?;
        validate_bio_relationships(
            &name,
            kind,
            edit_kind,
            &may_mutate,
            &auto_remap,
            requires_mapping,
            parity,
            raw.parity_profile.as_ref(),
        )?;

        Ok(Self {
            cfg_attrs,
            name,
            params,
            fields: BioFields {
                method,
                impl_fn,
                domain,
                kind,
                edit_kind,
                may_mutate,
                auto_remap,
                must_handle,
                needs_update,
                requires_mapping,
                feature,
                parity,
                io_roundtrip: raw.io_roundtrip.as_ref().is_some_and(LitBool::value),
                invariant_profile,
                parity_profile: raw.parity_profile,
            },
        })
    }
}

fn parse_cfg_attributes(input: ParseStream<'_>) -> syn::Result<Vec<Attribute>> {
    let attributes = input.call(Attribute::parse_outer)?;
    for attribute in &attributes {
        if !attribute.path().is_ident("cfg") {
            return Err(syn::Error::new_spanned(
                attribute,
                "operation declarations accept only outer #[cfg(...)] attributes",
            ));
        }
    }
    Ok(attributes)
}

fn validate_bio_relationships(
    operation: &Ident,
    kind: OperationKind,
    edit_kind: BioEditKind,
    may_mutate: &[BioBlock],
    auto_remap: &[BioBlock],
    mapping: MappingRequirement,
    parity: BioParity,
    parity_profile: Option<&LitStr>,
) -> syn::Result<()> {
    if mapping == MappingRequirement::Reconstruction {
        return Err(syn::Error::new(
            operation.span(),
            "reconstruction mapping is only available to molecule multiple-output operations",
        ));
    }
    for block in auto_remap {
        if !may_mutate.contains(block) {
            return Err(syn::Error::new(
                operation.span(),
                "every Bio auto_remap block must also appear in may_mutate",
            ));
        }
    }
    if matches!(
        edit_kind,
        BioEditKind::Expanding | BioEditKind::Splitting | BioEditKind::Merging
    ) {
        return Err(syn::Error::new(
            operation.span(),
            "Bio expanding, splitting, and merging declarations require the unresolved source-indexed/per-output mapping contract",
        ));
    }
    let changes_indices = matches!(
        edit_kind,
        BioEditKind::Compacting | BioEditKind::Renumbering
    );
    if changes_indices && (kind != OperationKind::Strong || mapping != MappingRequirement::Required)
    {
        return Err(syn::Error::new(
            operation.span(),
            "index-changing Bio operations must be strong and require a mapping",
        ));
    }
    if kind == OperationKind::Strong && !changes_indices {
        return Err(syn::Error::new(
            operation.span(),
            "strong Bio operations currently require compacting or renumbering edits",
        ));
    }
    if kind == OperationKind::Weak && changes_indices {
        return Err(syn::Error::new(
            operation.span(),
            "weak Bio operations cannot compact or renumber hierarchy rows",
        ));
    }
    match (parity, parity_profile) {
        (BioParity::RequiredNow, None) => {
            return Err(syn::Error::new(
                operation.span(),
                "parity: required_now requires parity_profile",
            ));
        }
        (BioParity::RequiredNow, Some(_)) => {}
        (_, Some(profile)) => {
            return Err(syn::Error::new_spanned(
                profile,
                "only parity: required_now may declare a current Bio parity_profile",
            ));
        }
        (_, None) => {}
    }
    Ok(())
}

fn validate_bio_registry(operations: &[BioOperation]) -> syn::Result<()> {
    let mut operation_names = HashSet::new();
    let mut method_names = HashSet::new();
    for operation in operations {
        let operation_name = operation.name.to_string();
        if !operation_names.insert(operation_name.clone()) {
            return Err(syn::Error::new_spanned(
                &operation.name,
                format!("duplicate Bio operation '{operation_name}'"),
            ));
        }
        let method_name = operation.fields.method.to_string();
        if !method_names.insert(method_name.clone()) {
            return Err(syn::Error::new_spanned(
                &operation.fields.method,
                format!("duplicate generated Bio method '{method_name}'"),
            ));
        }
    }
    Ok(())
}

fn validate_parameters(operation: &Ident, params: &[PatType]) -> syn::Result<()> {
    let mut names = HashSet::new();
    for parameter in params {
        let Pat::Ident(pattern) = parameter.pat.as_ref() else {
            return Err(syn::Error::new_spanned(
                &parameter.pat,
                format!("operation '{operation}' parameters must use simple identifiers"),
            ));
        };
        if pattern.subpat.is_some() {
            return Err(syn::Error::new_spanned(
                pattern,
                format!("operation '{operation}' parameters must not use subpatterns"),
            ));
        }
        let name = pattern.ident.to_string();
        if !names.insert(name.clone()) {
            return Err(syn::Error::new_spanned(
                &pattern.ident,
                format!("operation '{operation}' has duplicate parameter '{name}'"),
            ));
        }
    }
    Ok(())
}

fn parse_ident_list(input: ParseStream<'_>, field: &str) -> syn::Result<Vec<Ident>> {
    let content;
    bracketed!(content in input);
    let values = content.parse_terminated(Ident::parse, Token![,])?;
    let mut seen = HashSet::new();
    let mut result = Vec::new();
    for value in values {
        let name = value.to_string();
        if !seen.insert(name.clone()) {
            return Err(syn::Error::new_spanned(
                value,
                format!("duplicate '{name}' in '{field}'"),
            ));
        }
        result.push(value);
    }
    Ok(result)
}

fn parse_expr_list(input: ParseStream<'_>) -> syn::Result<Vec<Expr>> {
    let content;
    bracketed!(content in input);
    Ok(content
        .parse_terminated(Expr::parse, Token![,])?
        .into_iter()
        .collect())
}

fn parse_optional_comma(input: ParseStream<'_>) -> syn::Result<()> {
    if input.peek(Token![,]) {
        input.parse::<Token![,]>()?;
    }
    Ok(())
}

fn reject_duplicate_field(seen: &mut HashSet<String>, key: &Ident, owner: &str) -> syn::Result<()> {
    let value = key.to_string();
    if seen.insert(value.clone()) {
        Ok(())
    } else {
        Err(syn::Error::new_spanned(
            key,
            format!("duplicate {owner} field '{value}'"),
        ))
    }
}

fn required<T>(value: Option<T>, operation: &Ident, field: &str) -> syn::Result<T> {
    value.ok_or_else(|| {
        syn::Error::new(
            operation.span(),
            format!("operation '{operation}' is missing '{field}'"),
        )
    })
}

fn reject_value_suffix(method: &Ident, field: &str) -> syn::Result<()> {
    if method.to_string().ends_with('_') {
        Err(syn::Error::new_spanned(
            method,
            format!("value-style '{field}' must not end with '_'"),
        ))
    } else {
        Ok(())
    }
}

fn require_inplace_suffix(method: &Ident, field: &str) -> syn::Result<()> {
    if method.to_string().ends_with('_') {
        Ok(())
    } else {
        Err(syn::Error::new_spanned(
            method,
            format!("in-place '{field}' must end with '_'"),
        ))
    }
}

fn parse_molecule_blocks(values: Vec<Ident>) -> syn::Result<Vec<MoleculeBlock>> {
    values
        .into_iter()
        .map(|value| match value.to_string().as_str() {
            "topology" => Ok(MoleculeBlock::Topology),
            "coordinates" => Ok(MoleculeBlock::Coordinates),
            "properties" => Ok(MoleculeBlock::Properties),
            "derived_cache" => Ok(MoleculeBlock::DerivedCache),
            other => Err(syn::Error::new_spanned(
                value,
                format!("unknown molecule block '{other}'"),
            )),
        })
        .collect()
}

fn parse_derived_states(values: Vec<Ident>) -> syn::Result<Vec<DerivedState>> {
    values
        .into_iter()
        .map(|value| match value.to_string().as_str() {
            "rings" => Ok(DerivedState::Rings),
            "ring_families" => Ok(DerivedState::RingFamilies),
            "valence" => Ok(DerivedState::Valence),
            "aromaticity" => Ok(DerivedState::Aromaticity),
            "stereo" => Ok(DerivedState::Stereo),
            "coordinates" => Ok(DerivedState::Coordinates),
            "drawing" => Ok(DerivedState::Drawing),
            "fingerprint" => Ok(DerivedState::Fingerprint),
            other => Err(syn::Error::new_spanned(
                value,
                format!("unknown derived state '{other}'"),
            )),
        })
        .collect()
}

fn parse_semantic_preconditions(values: Vec<Ident>) -> syn::Result<Vec<SemanticPrecondition>> {
    values
        .into_iter()
        .map(|value| match value.to_string().as_str() {
            "trusted_bond_topology" => Ok(SemanticPrecondition::TrustedBondTopology),
            "hydrogen_ownership_represented" => {
                Ok(SemanticPrecondition::HydrogenOwnershipRepresented)
            }
            other => Err(syn::Error::new_spanned(
                value,
                format!("unknown semantic precondition '{other}'"),
            )),
        })
        .collect()
}

fn parse_molecule_output(value: Option<&Ident>) -> syn::Result<MoleculeOutput> {
    match value.map(ToString::to_string).as_deref() {
        None | Some("single") => Ok(MoleculeOutput::Single),
        Some("multiple") => Ok(MoleculeOutput::Multiple),
        Some("lazy_multiple") => Ok(MoleculeOutput::LazyMultiple),
        Some(other) => Err(syn::Error::new_spanned(
            value.expect("present value"),
            format!("unknown molecule output '{other}'"),
        )),
    }
}

fn parse_molecule_domain(value: Option<&Ident>) -> syn::Result<MoleculeDomain> {
    match value.map(ToString::to_string).as_deref() {
        None | Some("topology") => Ok(MoleculeDomain::Topology),
        Some("coordinate") => Ok(MoleculeDomain::Coordinate),
        Some(other) => Err(syn::Error::new_spanned(
            value.expect("present value"),
            format!("unknown operation domain '{other}'"),
        )),
    }
}

fn parse_operation_kind(value: Ident) -> syn::Result<OperationKind> {
    match value.to_string().as_str() {
        "weak" => Ok(OperationKind::Weak),
        "strong" => Ok(OperationKind::Strong),
        other => Err(syn::Error::new_spanned(
            value,
            format!("unknown operation kind '{other}'"),
        )),
    }
}

fn parse_mapping_requirement(value: Option<&Ident>) -> syn::Result<MappingRequirement> {
    match value.map(ToString::to_string).as_deref() {
        None | Some("none") => Ok(MappingRequirement::None),
        Some("identity") => Ok(MappingRequirement::Identity),
        Some("required") => Ok(MappingRequirement::Required),
        Some("reconstruction") => Ok(MappingRequirement::Reconstruction),
        Some(other) => Err(syn::Error::new_spanned(
            value.expect("present value"),
            format!("unknown mapping requirement '{other}'"),
        )),
    }
}

fn parse_molecule_parity(value: &Ident) -> syn::Result<MoleculeParity> {
    match value.to_string().as_str() {
        "not_applicable" => Ok(MoleculeParity::NotApplicable),
        "required_when_supported" => Ok(MoleculeParity::RequiredWhenSupported),
        "required_now" => Ok(MoleculeParity::RequiredNow),
        other => Err(syn::Error::new_spanned(
            value,
            format!("unknown molecule parity policy '{other}'"),
        )),
    }
}

fn parse_cip_state(value: &Ident) -> syn::Result<CipStatePolicy> {
    match value.to_string().as_str() {
        "preserve" => Ok(CipStatePolicy::Preserve),
        "clear" => Ok(CipStatePolicy::Clear),
        "recompute" => Ok(CipStatePolicy::Recompute),
        "tautomer_source_transition" => Ok(CipStatePolicy::TautomerSourceTransition),
        "stereoisomer_source_transition" => Ok(CipStatePolicy::StereoisomerSourceTransition),
        "reaction_source_transition" => Ok(CipStatePolicy::ReactionSourceTransition),
        "scaffold_source_transition" => Ok(CipStatePolicy::ScaffoldSourceTransition),
        "fragment_source_transition" => Ok(CipStatePolicy::FragmentSourceTransition),
        "indexed_graph_source_transition" => Ok(CipStatePolicy::IndexedGraphSourceTransition),
        other => Err(syn::Error::new_spanned(
            value,
            format!("unknown CIP state policy '{other}'"),
        )),
    }
}

fn parse_bio_blocks(values: Vec<Ident>) -> syn::Result<Vec<BioBlock>> {
    values
        .into_iter()
        .map(|value| match value.to_string().as_str() {
            "atoms" => Ok(BioBlock::Atoms),
            "residues" => Ok(BioBlock::Residues),
            "chains" => Ok(BioBlock::Chains),
            "entities" => Ok(BioBlock::Entities),
            "models" => Ok(BioBlock::Models),
            "coordinates" => Ok(BioBlock::Coordinates),
            "bonds" => Ok(BioBlock::Bonds),
            "assemblies" => Ok(BioBlock::Assemblies),
            "annotations" => Ok(BioBlock::Annotations),
            "derived_cache" => Ok(BioBlock::DerivedCache),
            "properties" => Ok(BioBlock::Properties),
            other => Err(syn::Error::new_spanned(
                value,
                format!("unknown Bio block '{other}'"),
            )),
        })
        .collect()
}

fn parse_bio_states(values: Vec<Ident>) -> syn::Result<Vec<BioState>> {
    values
        .into_iter()
        .map(|value| match value.to_string().as_str() {
            "hierarchy" => Ok(BioState::Hierarchy),
            "residue_spans" => Ok(BioState::ResidueSpans),
            "chain_spans" => Ok(BioState::ChainSpans),
            "model_spans" => Ok(BioState::ModelSpans),
            "coordinate_alignment" => Ok(BioState::CoordinateAlignment),
            "entity_mapping" => Ok(BioState::EntityMapping),
            "altloc_groups" => Ok(BioState::AltlocGroups),
            "assembly_references" => Ok(BioState::AssemblyReferences),
            "bond_references" => Ok(BioState::BondReferences),
            "selection_provenance" => Ok(BioState::SelectionProvenance),
            "polymer_annotation" => Ok(BioState::PolymerAnnotation),
            "secondary_structure" => Ok(BioState::SecondaryStructure),
            other => Err(syn::Error::new_spanned(
                value,
                format!("unknown Bio handled state '{other}'"),
            )),
        })
        .collect()
}

fn parse_bio_derived_states(values: Vec<Ident>) -> syn::Result<Vec<BioDerivedState>> {
    values
        .into_iter()
        .map(|value| match value.to_string().as_str() {
            "atom_index" => Ok(BioDerivedState::AtomIndex),
            "residue_index" => Ok(BioDerivedState::ResidueIndex),
            "chain_index" => Ok(BioDerivedState::ChainIndex),
            "entity_index" => Ok(BioDerivedState::EntityIndex),
            "sequence_cache" => Ok(BioDerivedState::SequenceCache),
            "polymer_cache" => Ok(BioDerivedState::PolymerCache),
            "altloc_cache" => Ok(BioDerivedState::AltlocCache),
            "assembly_cache" => Ok(BioDerivedState::AssemblyCache),
            "bond_cache" => Ok(BioDerivedState::BondCache),
            "backbone_geometry" => Ok(BioDerivedState::BackboneGeometry),
            "sidechain_geometry" => Ok(BioDerivedState::SidechainGeometry),
            "nucleic_geometry" => Ok(BioDerivedState::NucleicGeometry),
            "secondary_structure" => Ok(BioDerivedState::SecondaryStructure),
            "contact_map" => Ok(BioDerivedState::ContactMap),
            "graph_cache" => Ok(BioDerivedState::GraphCache),
            other => Err(syn::Error::new_spanned(
                value,
                format!("unknown Bio derived state '{other}'"),
            )),
        })
        .collect()
}

fn parse_bio_domain(value: Option<&Ident>) -> syn::Result<BioDomain> {
    match value.map(ToString::to_string).as_deref() {
        None | Some("hierarchy") => Ok(BioDomain::Hierarchy),
        Some("selection") => Ok(BioDomain::Selection),
        Some("coordinate") => Ok(BioDomain::Coordinate),
        Some("assembly") => Ok(BioDomain::Assembly),
        Some("annotation") => Ok(BioDomain::Annotation),
        Some("bonding") => Ok(BioDomain::Bonding),
        Some("polymer") => Ok(BioDomain::Polymer),
        Some("chemistry_bridge") => Ok(BioDomain::ChemistryBridge),
        Some(other) => Err(syn::Error::new_spanned(
            value.expect("present value"),
            format!("unknown Bio operation domain '{other}'"),
        )),
    }
}

fn parse_bio_edit_kind(value: Option<&Ident>) -> syn::Result<BioEditKind> {
    match value.map(ToString::to_string).as_deref() {
        None | Some("none") => Ok(BioEditKind::None),
        Some("local") => Ok(BioEditKind::Local),
        Some("compacting") => Ok(BioEditKind::Compacting),
        Some("expanding") => Ok(BioEditKind::Expanding),
        Some("renumbering") => Ok(BioEditKind::Renumbering),
        Some("splitting") => Ok(BioEditKind::Splitting),
        Some("merging") => Ok(BioEditKind::Merging),
        Some("transforming") => Ok(BioEditKind::Transforming),
        Some(other) => Err(syn::Error::new_spanned(
            value.expect("present value"),
            format!("unknown Bio edit kind '{other}'"),
        )),
    }
}

fn parse_bio_parity(value: &Ident) -> syn::Result<BioParity> {
    match value.to_string().as_str() {
        "not_applicable" => Ok(BioParity::NotApplicable),
        "gemmi_when_applicable" => Ok(BioParity::GemmiWhenApplicable),
        "biopython_when_applicable" => Ok(BioParity::BiopythonWhenApplicable),
        "pdb_spec_required" => Ok(BioParity::PdbSpecRequired),
        "required_now" => Ok(BioParity::RequiredNow),
        other => Err(syn::Error::new_spanned(
            value,
            format!("unknown Bio parity policy '{other}'"),
        )),
    }
}

#[cfg(test)]
mod fragment_policy_contract_tests {
    use super::*;

    #[test]
    fn recipes_require_distinct_methods_and_callable_edit_and_finalizer() {
        let edit = r#"op edit {
            method: apply, impl_fn: crate::apply, inplace: true,
            kind: weak, access: {}, derived_effects: {}, cip_state: preserve,
            feature: crate::FEATURE, parity: not_applicable, invariant_profile: "edit",
        }"#;
        let recipe = r#"fragment_policy retain(policy: &Policy) {
            value_method: with_retained, inplace_method: retain_,
            select_fn: crate::select, error_type: crate::Error,
            mapped_edit: apply, value_finalizer: apply_, status: native,
        }"#;
        let parse =
            |op: &str, policy: &str| syn::parse_str::<MoleculeRegistry>(&format!("{op}{policy}"));
        let registry = parse(edit, recipe).unwrap();
        assert!(matches!(
            registry.fragment_policies[0].status,
            FunctionStatus::Native
        ));

        for (from, to) in [
            ("(policy: &Policy)", ""),
            ("(policy: &Policy)", "(a: A, b: B)"),
            ("status: native", "statu: native"),
            ("with_retained,", "apply,"),
            ("retain_,", "apply_,"),
            ("mapped_edit: apply", "mapped_edit: absent"),
            ("value_finalizer: apply_", "value_finalizer: apply"),
        ] {
            let policy = recipe.replace(from, to);
            assert!(parse(edit, &policy).is_err(), "accepted {policy}");
        }

        let other_pair = recipe
            .replace("with_retained,", "with_chosen,")
            .replace("retain_,", "choose_,");
        assert!(parse(edit, &format!("{recipe}{other_pair}")).is_err());

        let without_finalizer = recipe.replace("value_finalizer: apply_,", "");
        assert!(parse(edit, &without_finalizer).is_ok());
        assert!(
            parse(
                &edit.replace("inplace: true", "inplace: false"),
                &without_finalizer
            )
            .is_err()
        );
    }
}

#[cfg(test)]
mod scaffold_contract_tests {
    use super::*;

    #[test]
    fn scaffold_transition_requires_exact_name_and_mapping_authority() {
        let blocks = vec![
            MoleculeBlock::Topology,
            MoleculeBlock::Coordinates,
            MoleculeBlock::Properties,
            MoleculeBlock::DerivedCache,
        ];
        let access = AccessFields {
            read: vec![],
            write: blocks.clone(),
        };
        let remap = [MoleculeBlock::Coordinates, MoleculeBlock::Properties];
        let check = |name: &str,
                     method: &str,
                     output,
                     kind,
                     mapping,
                     access: &AccessFields,
                     mutated: &[MoleculeBlock],
                     remap: &[MoleculeBlock]| {
            validate_cip_transition(
                &format_ident!("{name}"),
                &format_ident!("{method}"),
                output,
                access,
                CipStatePolicy::ScaffoldSourceTransition,
                kind,
                mapping,
                mutated,
                remap,
            )
        };
        for name in ["murcko_scaffold", "net_scaffold", "murcko_decompose"] {
            assert!(
                check(
                    name,
                    name,
                    MoleculeOutput::Single,
                    OperationKind::Strong,
                    MappingRequirement::Required,
                    &access,
                    &blocks,
                    &remap
                )
                .is_ok()
            );
        }
        for (name, method, output, kind, mapping) in [
            (
                "other",
                "other",
                MoleculeOutput::Single,
                OperationKind::Strong,
                MappingRequirement::Required,
            ),
            (
                "net_scaffold",
                "other",
                MoleculeOutput::Single,
                OperationKind::Strong,
                MappingRequirement::Required,
            ),
            (
                "net_scaffold",
                "net_scaffold",
                MoleculeOutput::Multiple,
                OperationKind::Strong,
                MappingRequirement::Required,
            ),
            (
                "net_scaffold",
                "net_scaffold",
                MoleculeOutput::Single,
                OperationKind::Weak,
                MappingRequirement::Required,
            ),
            (
                "net_scaffold",
                "net_scaffold",
                MoleculeOutput::Single,
                OperationKind::Strong,
                MappingRequirement::Reconstruction,
            ),
            (
                "net_scaffold",
                "net_scaffold",
                MoleculeOutput::Single,
                OperationKind::Strong,
                MappingRequirement::None,
            ),
        ] {
            assert!(
                check(
                    name, method, output, kind, mapping, &access, &blocks, &remap
                )
                .is_err()
            );
        }
        let mut borrowed = access.clone();
        borrowed.read.push(MoleculeBlock::Topology);
        let mut missing = access.clone();
        missing.write.pop();
        for (access, mutated, remap) in [
            (&borrowed, blocks.as_slice(), remap.as_slice()),
            (&missing, blocks.as_slice(), remap.as_slice()),
            (&access, &blocks[..3], remap.as_slice()),
            (&access, blocks.as_slice(), &remap[..1]),
        ] {
            assert!(
                check(
                    "net_scaffold",
                    "net_scaffold",
                    MoleculeOutput::Single,
                    OperationKind::Strong,
                    MappingRequirement::Required,
                    access,
                    mutated,
                    remap
                )
                .is_err()
            );
        }
    }

    #[test]
    fn fragment_transition_requires_exact_name_output_and_mapping() {
        assert_eq!(
            parse_cip_state(&format_ident!("fragment_source_transition")).unwrap(),
            CipStatePolicy::FragmentSourceTransition
        );
        let blocks = vec![
            MoleculeBlock::Topology,
            MoleculeBlock::Coordinates,
            MoleculeBlock::Properties,
            MoleculeBlock::DerivedCache,
        ];
        let access = AccessFields {
            read: vec![],
            write: blocks.clone(),
        };
        let check = |name: &str, output, mapping| {
            validate_cip_transition(
                &format_ident!("{name}"),
                &format_ident!("{name}"),
                output,
                &access,
                CipStatePolicy::FragmentSourceTransition,
                OperationKind::Strong,
                mapping,
                &blocks,
                &[],
            )
        };
        assert!(
            check(
                "fragments",
                MoleculeOutput::Multiple,
                MappingRequirement::Required
            )
            .is_ok()
        );
        assert!(
            check(
                "largest_fragment",
                MoleculeOutput::Single,
                MappingRequirement::Required
            )
            .is_ok()
        );
        assert!(
            check(
                "unrelated",
                MoleculeOutput::Multiple,
                MappingRequirement::Required
            )
            .is_err()
        );
        assert!(
            check(
                "fragments",
                MoleculeOutput::Single,
                MappingRequirement::Required
            )
            .is_err()
        );
        assert!(
            check(
                "fragments",
                MoleculeOutput::Multiple,
                MappingRequirement::None
            )
            .is_err()
        );
    }
}
