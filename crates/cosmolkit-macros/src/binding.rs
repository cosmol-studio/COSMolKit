//! Private parser and generator for the canonical binding-contract registry.
//!
//! This module emits metadata, type assertions and declared constructor
//! conveniences. Generated conveniences only forward to existing public APIs.

use std::collections::{HashMap, HashSet};

use crate::status::FunctionStatus;

use quote::{ToTokens, format_ident, quote};
use syn::{
    Attribute, Expr, Ident, LitStr, Meta, Path, ReturnType, Token, Type, TypeFnPtr, Visibility,
    braced, bracketed,
    ext::IdentExt,
    parse::{Parse, ParseStream},
    punctuated::Punctuated,
    visit_mut::{self, VisitMut},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ItemClass {
    Callable,
    Type,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Owner {
    Molecule,
    Module,
    Type,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum CallableKind {
    Instance,
    Static,
    Module,
    Constructor,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Receiver {
    Shared,
    Mutable,
    Owned,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum StateModel {
    ValueReturning,
    InPlace,
    ReadOnly,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum TypeRole {
    Value,
    Parameter,
    ParameterSelector,
    Result,
    Error,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum PropertyAccess {
    Getter,
    Setter,
}

#[derive(Clone)]
enum ParameterDefault {
    Required,
    Value(Expr),
}

#[derive(Clone)]
struct BindingParameter {
    name: Ident,
    ty: Type,
    default: ParameterDefault,
}

impl Parse for BindingParameter {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let content;
        braced!(content in input);
        let mut name = None;
        let mut ty = None;
        let mut default = None;
        while !content.is_empty() {
            let key = content.call(Ident::parse_any)?;
            content.parse::<Token![:]>()?;
            match key.to_string().as_str() {
                "name" => set_once(&mut name, content.parse()?, &key)?,
                "type" => set_once(&mut ty, content.parse()?, &key)?,
                "default" => {
                    let value = if content.peek(Ident) {
                        let fork = content.fork();
                        let candidate: Ident = fork.parse()?;
                        if candidate == "required" && (fork.is_empty() || fork.peek(Token![,])) {
                            content.parse::<Ident>()?;
                            ParameterDefault::Required
                        } else {
                            ParameterDefault::Value(content.parse()?)
                        }
                    } else {
                        ParameterDefault::Value(content.parse()?)
                    };
                    set_once(&mut default, value, &key)?;
                }
                other => return Err(unknown_field(&key, "parameter", other)),
            }
            consume_comma(&content)?;
        }
        Ok(Self {
            name: required(name, "parameter.name")?,
            ty: required(ty, "parameter.type")?,
            default: required(default, "parameter.default")?,
        })
    }
}

#[derive(Clone)]
enum ErrorType {
    None,
    Typed(Type),
}
#[derive(Clone)]
enum OperationLink {
    None,
    Id(LitStr),
}

struct BindingRegistry {
    visibility: Visibility,
    name: Ident,
    entries: Vec<BindingEntry>,
}

struct BindingProperty {
    name: Ident,
    rust: Path,
    signature: TypeFnPtr,
}
impl Parse for BindingProperty {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let content;
        braced!(content in input);
        let mut name = None;
        let mut rust = None;
        let mut signature = None;
        while !content.is_empty() {
            let key = content.call(Ident::parse_any)?;
            content.parse::<Token![:]>()?;
            match key.to_string().as_str() {
                "name" => set_once(&mut name, content.parse()?, &key)?,
                "rust" => set_once(&mut rust, content.parse()?, &key)?,
                "signature" => set_once(&mut signature, content.parse()?, &key)?,
                other => return Err(unknown_field(&key, "read-only property", other)),
            }
            consume_comma(&content)?;
        }
        Ok(Self {
            name: required(name, "property.name")?,
            rust: required(rust, "property.rust")?,
            signature: required(signature, "property.signature")?,
        })
    }
}
struct BindingKeywordProjection {
    parameters: LitStr,
    target: LitStr,
}
impl Parse for BindingKeywordProjection {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let content;
        braced!(content in input);
        let mut parameters = None;
        let mut target = None;
        while !content.is_empty() {
            let key = content.call(Ident::parse_any)?;
            content.parse::<Token![:]>()?;
            match key.to_string().as_str() {
                "parameters" => set_once(&mut parameters, content.parse()?, &key)?,
                "target" => set_once(&mut target, content.parse()?, &key)?,
                other => return Err(unknown_field(&key, "Python keyword projection", other)),
            }
            consume_comma(&content)?;
        }
        Ok(Self {
            parameters: required(parameters, "python_keywords.parameters")?,
            target: required(target, "python_keywords.target")?,
        })
    }
}

enum JavascriptProjection {
    Runtime,
    ModuleFunction(LitStr),
    TypeOnly,
    Native(LitStr),
    ErrorDetails,
    HostFilesystem,
}

impl Parse for JavascriptProjection {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let name: Ident = input.parse()?;
        match name.to_string().as_str() {
            "runtime" => Ok(Self::Runtime),
            "type_only" => Ok(Self::TypeOnly),
            "error_details" => Ok(Self::ErrorDetails),
            "host_filesystem" => Ok(Self::HostFilesystem),
            "module_function" => {
                let content;
                syn::parenthesized!(content in input);
                let value: LitStr = content.parse()?;
                let identifier: Ident = syn::parse_str(&value.value())?;
                if identifier.to_string() != value.value() || !content.is_empty() {
                    return Err(content.error("expected one module function identifier"));
                }
                Ok(Self::ModuleFunction(value))
            }
            "native" => {
                let content;
                syn::parenthesized!(content in input);
                let value: LitStr = content.parse()?;
                require_nonempty(&value, "javascript_projection.native")?;
                if !content.is_empty() {
                    return Err(content.error("expected one native TypeScript type"));
                }
                Ok(Self::Native(value))
            }
            _ => Err(syn::Error::new_spanned(
                name,
                "unknown JavaScript projection",
            )),
        }
    }
}

struct BindingEntry {
    cfg_attrs: Vec<Attribute>,
    semantic_id: LitStr,
    item: ItemClass,
    owner: Owner,
    rust: Path,
    python: LitStr,
    python_native: Option<LitStr>,
    python_configuration: Option<Vec<PythonConfigurationField>>,
    exhaustive_configuration: bool,
    python_property: Option<PropertyAccess>,
    javascript_property: Option<PropertyAccess>,
    javascript_setter: Option<LitStr>,
    javascript: LitStr,
    javascript_projection: JavascriptProjection,
    feature: LitStr,
    requires: Vec<LitStr>,
    status: Option<FunctionStatus>,
    callable: Option<CallablePayload>,
    type_role: Option<TypeRole>,
    properties: Vec<BindingProperty>,
    python_keywords: Option<BindingKeywordProjection>,
    python_adapters: Vec<PythonAdapter>,
    convenience: Option<Ident>,
}

struct PythonConfigurationField {
    name: Ident,
    rust_field: Ident,
    aliases: Vec<Ident>,
    callback: Option<LitStr>,
    python_type: LitStr,
    default: Option<LitStr>,
}
impl Parse for PythonConfigurationField {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let content;
        braced!(content in input);
        let mut name: Option<Ident> = None;
        let mut rust_field = None;
        let mut aliases = None;
        let mut callback = None;
        let mut python_type = None;
        let mut default = None;
        while !content.is_empty() {
            let key = content.call(Ident::parse_any)?;
            content.parse::<Token![:]>()?;
            match key.to_string().as_str() {
                "name" => set_once(&mut name, content.parse()?, &key)?,
                "rust_field" => set_once(&mut rust_field, content.parse()?, &key)?,
                "aliases" => {
                    let values;
                    bracketed!(values in content);
                    set_once(
                        &mut aliases,
                        Punctuated::<Ident, Token![,]>::parse_terminated(&values)?
                            .into_iter()
                            .collect(),
                        &key,
                    )?;
                }
                "callback" => set_once(&mut callback, content.parse()?, &key)?,
                "python_type" => set_once(&mut python_type, content.parse()?, &key)?,
                "default" => {
                    let value = if content.peek(LitStr) {
                        Some(content.parse()?)
                    } else {
                        let value: Ident = content.parse()?;
                        if value != "required" {
                            return Err(syn::Error::new_spanned(
                                value,
                                "expected required or a Python default expression string",
                            ));
                        }
                        None
                    };
                    set_once(&mut default, value, &key)?;
                }
                other => return Err(unknown_field(&key, "Python configuration field", other)),
            }
            consume_comma(&content)?;
        }
        let name = required(name, "configuration.name")?;
        Ok(Self {
            rust_field: rust_field.unwrap_or_else(|| name.clone()),
            aliases: aliases.unwrap_or_default(),
            callback,
            name,
            python_type: required(python_type, "configuration.python_type")?,
            default: required(default, "configuration.default")?,
        })
    }
}

/// Language-object ingress composes registered Rust APIs; it is not a fake
/// Rust callable accepting a Python object or a second chemistry registry.
struct PythonAdapter {
    name: Ident,
    targets: Vec<LitStr>,
    convenience: Option<Ident>,
}
impl Parse for PythonAdapter {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let content;
        braced!(content in input);
        let mut name = None;
        let mut targets = None;
        let mut convenience = None;
        while !content.is_empty() {
            let key = content.call(Ident::parse_any)?;
            content.parse::<Token![:]>()?;
            match key.to_string().as_str() {
                "name" => set_once(&mut name, content.parse()?, &key)?,
                "convenience" => set_once(&mut convenience, content.parse()?, &key)?,
                "targets" => {
                    let values;
                    bracketed!(values in content);
                    set_once(
                        &mut targets,
                        Punctuated::<LitStr, Token![,]>::parse_terminated(&values)?
                            .into_iter()
                            .collect(),
                        &key,
                    )?;
                }
                other => return Err(unknown_field(&key, "Python adapter", other)),
            }
            consume_comma(&content)?;
        }
        Ok(Self {
            name: required(name, "adapter.name")?,
            targets: required(targets, "adapter.targets")?,
            convenience,
        })
    }
}

struct CallablePayload {
    kind: CallableKind,
    receiver: Option<Receiver>,
    parameters: Vec<BindingParameter>,
    output: Type,
    error: ErrorType,
    state: StateModel,
    operation: OperationLink,
    signature: TypeFnPtr,
}

#[derive(Default)]
struct BindingEntryDraft {
    semantic_id: Option<LitStr>,
    item: Option<Ident>,
    owner: Option<Ident>,
    rust: Option<Path>,
    python: Option<LitStr>,
    python_native: Option<LitStr>,
    python_configuration: Option<Vec<PythonConfigurationField>>,
    exhaustive_configuration: Option<syn::LitBool>,
    python_property: Option<Ident>,
    javascript_property: Option<Ident>,
    javascript_setter: Option<LitStr>,
    javascript: Option<LitStr>,
    javascript_projection: Option<JavascriptProjection>,
    feature: Option<LitStr>,
    requires: Option<Vec<LitStr>>,
    status: Option<FunctionStatus>,
    kind: Option<Ident>,
    receiver: Option<Ident>,
    parameters: Option<Vec<BindingParameter>>,
    output: Option<Type>,
    error: Option<ErrorType>,
    state: Option<Ident>,
    operation: Option<OperationLink>,
    signature: Option<TypeFnPtr>,
    role: Option<Ident>,
    properties: Option<Vec<BindingProperty>>,
    python_keywords: Option<BindingKeywordProjection>,
    python_adapters: Option<Vec<PythonAdapter>>,
    convenience: Option<Ident>,
}

impl Parse for BindingRegistry {
    fn parse(input: ParseStream<'_>) -> syn::Result<Self> {
        let visibility = input.parse()?;
        input.parse::<Token![static]>()?;
        let name = input.parse()?;
        input.parse::<Token![=]>()?;
        let content;
        bracketed!(content in input);
        let mut entries = Vec::new();
        while !content.is_empty() {
            let cfg_attrs = content.call(Attribute::parse_outer)?;
            let entry_content;
            braced!(entry_content in content);
            entries.push(parse_binding_entry(cfg_attrs, &entry_content)?);
            consume_comma(&content)?;
        }
        if input.peek(Token![;]) {
            input.parse::<Token![;]>()?;
        }
        if !input.is_empty() {
            return Err(input.error("unexpected tokens after binding registry"));
        }
        validate_registry(&entries)?;
        Ok(Self {
            visibility,
            name,
            entries,
        })
    }
}

fn parse_binding_entry(
    cfg_attrs: Vec<Attribute>,
    input: ParseStream<'_>,
) -> syn::Result<BindingEntry> {
    let mut draft = BindingEntryDraft::default();
    while !input.is_empty() {
        let key = input.call(Ident::parse_any)?;
        input.parse::<Token![:]>()?;
        match key.to_string().as_str() {
            "semantic_id" => set_once(&mut draft.semantic_id, input.parse()?, &key)?,
            "item" => set_once(&mut draft.item, input.call(Ident::parse_any)?, &key)?,
            "owner" => set_once(&mut draft.owner, input.parse()?, &key)?,
            "rust" => set_once(&mut draft.rust, input.parse()?, &key)?,
            "python" => set_once(&mut draft.python, input.parse()?, &key)?,
            "python_native" => set_once(&mut draft.python_native, input.parse()?, &key)?,
            "python_configuration" => {
                let values;
                bracketed!(values in input);
                set_once(
                    &mut draft.python_configuration,
                    Punctuated::<PythonConfigurationField, Token![,]>::parse_terminated(&values)?
                        .into_iter()
                        .collect(),
                    &key,
                )?;
            }
            "python_property" => set_once(&mut draft.python_property, input.parse()?, &key)?,
            "javascript_property" => {
                set_once(&mut draft.javascript_property, input.parse()?, &key)?
            }
            "javascript_setter" => set_once(&mut draft.javascript_setter, input.parse()?, &key)?,
            "exhaustive_configuration" => {
                set_once(&mut draft.exhaustive_configuration, input.parse()?, &key)?
            }
            "javascript" => set_once(&mut draft.javascript, input.parse()?, &key)?,
            "javascript_projection" => {
                set_once(&mut draft.javascript_projection, input.parse()?, &key)?
            }
            "feature" => set_once(&mut draft.feature, input.parse()?, &key)?,
            "requires" => {
                let values;
                bracketed!(values in input);
                let required = Punctuated::<LitStr, Token![,]>::parse_terminated(&values)?
                    .into_iter()
                    .collect();
                set_once(&mut draft.requires, required, &key)?;
            }
            "status" => set_once(&mut draft.status, input.parse()?, &key)?,
            "kind" => set_once(&mut draft.kind, input.parse()?, &key)?,
            "receiver" => set_once(&mut draft.receiver, input.parse()?, &key)?,
            "parameters" => {
                let values;
                bracketed!(values in input);
                let parameters =
                    Punctuated::<BindingParameter, Token![,]>::parse_terminated(&values)?
                        .into_iter()
                        .collect();
                set_once(&mut draft.parameters, parameters, &key)?;
            }
            "output" => set_once(&mut draft.output, input.parse()?, &key)?,
            "error" => {
                let value = parse_none_or_type(input)?;
                set_once(&mut draft.error, value, &key)?;
            }
            "state" => set_once(&mut draft.state, input.parse()?, &key)?,
            "operation" => {
                let value = parse_none_or_string(input)?;
                set_once(&mut draft.operation, value, &key)?;
            }
            "signature" => set_once(&mut draft.signature, input.parse()?, &key)?,
            "role" => set_once(&mut draft.role, input.parse()?, &key)?,
            "properties" => {
                let values;
                bracketed!(values in input);
                set_once(
                    &mut draft.properties,
                    Punctuated::<BindingProperty, Token![,]>::parse_terminated(&values)?
                        .into_iter()
                        .collect(),
                    &key,
                )?;
            }
            "python_keywords" => set_once(&mut draft.python_keywords, input.parse()?, &key)?,
            "python_adapters" => {
                let values;
                bracketed!(values in input);
                set_once(
                    &mut draft.python_adapters,
                    Punctuated::<PythonAdapter, Token![,]>::parse_terminated(&values)?
                        .into_iter()
                        .collect(),
                    &key,
                )?;
            }
            "convenience" => set_once(&mut draft.convenience, input.parse()?, &key)?,
            other => return Err(unknown_field(&key, "binding entry", other)),
        }
        consume_comma(input)?;
    }
    finish_entry(cfg_attrs, draft)
}

fn finish_entry(cfg_attrs: Vec<Attribute>, draft: BindingEntryDraft) -> syn::Result<BindingEntry> {
    let semantic_id = required(draft.semantic_id, "semantic_id")?;
    let item_ident = required(draft.item, "item")?;
    let item = parse_item(&item_ident)?;
    let owner_ident = required(draft.owner, "owner")?;
    let owner = parse_owner(&owner_ident)?;
    let rust = required(draft.rust, "rust")?;
    let python = required(draft.python, "python")?;
    let python_property = draft
        .python_property
        .map(|value| match value.to_string().as_str() {
            "getter" => Ok(PropertyAccess::Getter),
            "setter" => Ok(PropertyAccess::Setter),
            _ => Err(syn::Error::new_spanned(
                value,
                "python_property must be getter or setter",
            )),
        })
        .transpose()?;
    if python_property.is_some() && item != ItemClass::Callable {
        return Err(syn::Error::new_spanned(
            &python,
            "python_property requires a callable accessor",
        ));
    }
    let javascript_property = draft
        .javascript_property
        .map(|value| match value.to_string().as_str() {
            "getter" => Ok(PropertyAccess::Getter),
            "setter" => Ok(PropertyAccess::Setter),
            _ => Err(syn::Error::new_spanned(
                value,
                "javascript_property must be getter or setter",
            )),
        })
        .transpose()?;
    if javascript_property.is_some() && item != ItemClass::Callable {
        return Err(syn::Error::new_spanned(
            &semantic_id,
            "javascript_property requires a callable accessor",
        ));
    }
    let javascript = required(draft.javascript, "javascript")?;
    let javascript_projection = draft
        .javascript_projection
        .unwrap_or(JavascriptProjection::Runtime);
    if javascript_property.is_some()
        && !matches!(
            javascript_projection,
            JavascriptProjection::Runtime | JavascriptProjection::ErrorDetails
        )
    {
        return Err(syn::Error::new_spanned(
            &javascript,
            "javascript_property requires a runtime or error_details accessor",
        ));
    }
    if matches!(
        javascript_projection,
        JavascriptProjection::ModuleFunction(_)
    ) && item != ItemClass::Callable
    {
        return Err(syn::Error::new_spanned(
            &javascript,
            "module_function projection requires a callable",
        ));
    }
    if matches!(
        javascript_projection,
        JavascriptProjection::Native(_) | JavascriptProjection::TypeOnly
    ) && item != ItemClass::Type
    {
        return Err(syn::Error::new_spanned(
            &javascript,
            "native/type_only projection requires a type",
        ));
    }
    if matches!(javascript_projection, JavascriptProjection::ErrorDetails)
        && item != ItemClass::Callable
    {
        return Err(syn::Error::new_spanned(
            &javascript,
            "error_details projection requires an accessor",
        ));
    }
    let feature = required(draft.feature, "feature")?;
    require_nonempty(&semantic_id, "semantic_id")?;
    require_nonempty(&python, "python")?;
    require_nonempty(&javascript, "javascript")?;
    require_nonempty(&feature, "feature")?;
    validate_cfg(&cfg_attrs, &feature)?;
    let requires = match draft.requires {
        None => Vec::new(),
        Some(values) => {
            validate_required_capabilities(&feature, &values)?;
            values
        }
    };

    let (callable, type_role) = match item {
        ItemClass::Callable => {
            if draft.role.is_some() {
                return Err(syn::Error::new_spanned(
                    draft.role,
                    "callable binding entry cannot declare `role`",
                ));
            }
            let kind_ident = required(draft.kind, "kind")?;
            let state_ident = required(draft.state, "state")?;
            let kind = parse_kind(&kind_ident)?;
            let state = parse_state(&state_ident)?;
            let receiver = match draft.receiver {
                Some(value) => Some(match value.to_string().as_str() {
                    "shared" => Receiver::Shared,
                    "mutable" => Receiver::Mutable,
                    "owned" => Receiver::Owned,
                    _ => {
                        return Err(syn::Error::new_spanned(
                            value,
                            "receiver must be shared, mutable or owned",
                        ));
                    }
                }),
                None if kind == CallableKind::Instance => Some(if state == StateModel::InPlace {
                    Receiver::Mutable
                } else {
                    Receiver::Shared
                }),
                None => None,
            };
            let payload = CallablePayload {
                receiver,
                kind: parse_kind(&kind_ident)?,
                parameters: required(draft.parameters, "parameters")?,
                output: required(draft.output, "output")?,
                error: required(draft.error, "error")?,
                state: parse_state(&state_ident)?,
                operation: required(draft.operation, "operation")?,
                signature: required(draft.signature, "signature")?,
            };
            (Some(payload), None)
        }
        ItemClass::Type => {
            reject_present(draft.kind, "kind", "type", &item_ident)?;
            reject_present(draft.receiver, "receiver", "type", &item_ident)?;
            reject_present(draft.parameters, "parameters", "type", &item_ident)?;
            reject_present(draft.output, "output", "type", &item_ident)?;
            reject_present(draft.error, "error", "type", &item_ident)?;
            reject_present(draft.state, "state", "type", &item_ident)?;
            reject_present(draft.operation, "operation", "type", &item_ident)?;
            reject_present(draft.signature, "signature", "type", &item_ident)?;
            if owner != Owner::Type {
                return Err(syn::Error::new_spanned(
                    owner_ident,
                    "type binding entry requires `owner: type_`",
                ));
            }
            let role_ident = required(draft.role, "role")?;
            (None, Some(parse_type_role(&role_ident)?))
        }
    };
    if matches!(javascript_projection, JavascriptProjection::ErrorDetails)
        && !callable.as_ref().is_some_and(|call| {
            call.kind == CallableKind::Instance
                && call.parameters.is_empty()
                && matches!(
                    (call.receiver, call.state),
                    (Some(Receiver::Shared), StateModel::ReadOnly)
                        | (Some(Receiver::Owned), StateModel::ValueReturning)
                )
        })
    {
        return Err(syn::Error::new_spanned(
            &javascript,
            "error_details requires a shared or Copy-owned read accessor",
        ));
    }
    Ok(BindingEntry {
        cfg_attrs,
        semantic_id,
        item,
        owner,
        rust,
        python,
        python_native: draft.python_native,
        python_configuration: draft.python_configuration,
        exhaustive_configuration: draft
            .exhaustive_configuration
            .is_some_and(|flag| flag.value),
        python_property,
        javascript_property,
        javascript_setter: draft.javascript_setter,
        javascript,
        javascript_projection,
        feature,
        requires,
        status: draft.status,
        callable,
        type_role,
        properties: draft.properties.unwrap_or_default(),
        python_keywords: draft.python_keywords,
        python_adapters: draft.python_adapters.unwrap_or_default(),
        convenience: draft.convenience,
    })
}

fn validate_registry(entries: &[BindingEntry]) -> syn::Result<()> {
    let mut conveniences = HashSet::new();
    for entry in entries {
        if let Some(name) = &entry.convenience {
            if entry.owner == Owner::Module
                || !entry.callable.as_ref().is_some_and(|callable| {
                    callable.kind == CallableKind::Static
                        && callable.receiver.is_none()
                        && callable.state == StateModel::ValueReturning
                })
            {
                return Err(syn::Error::new_spanned(
                    name,
                    "convenience requires a static value-returning factory",
                ));
            }
        }
        for name in entry.convenience.iter().chain(
            entry
                .python_adapters
                .iter()
                .filter_map(|adapter| adapter.convenience.as_ref()),
        ) {
            let value = name.to_string();
            if value.starts_with('_')
                || value.ends_with('_')
                || value.chars().any(char::is_uppercase)
            {
                return Err(syn::Error::new_spanned(
                    name,
                    "convenience must be a public snake_case name without a mutation suffix",
                ));
            }
            insert_unique(
                &mut conveniences,
                value.clone(),
                name,
                "duplicate constructor convenience",
            )?;
            if entries.iter().any(|other| {
                other.owner == Owner::Module
                    && (other.python.value() == value
                        || other.javascript.value() == snake_to_camel(&value))
            }) {
                return Err(syn::Error::new_spanned(
                    name,
                    "constructor convenience conflicts with a module callable",
                ));
            }
        }
        if entry.exhaustive_configuration && entry.python_configuration.is_none() {
            return Err(syn::Error::new_spanned(
                &entry.semantic_id,
                "exhaustive_configuration requires python_configuration",
            ));
        }
        if let Some(fields) = &entry.python_configuration {
            if entry.item != ItemClass::Type || entry.type_role != Some(TypeRole::Parameter) {
                return Err(syn::Error::new_spanned(
                    &entry.semantic_id,
                    "python_configuration requires a parameter type",
                ));
            }
            let mut names = HashSet::new();
            let mut rust_fields = HashSet::new();
            for field in fields {
                if !names.insert(field.name.to_string()) {
                    return Err(syn::Error::new_spanned(
                        &field.name,
                        "duplicate configuration field",
                    ));
                }
                require_nonempty(&field.python_type, "configuration.python_type")?;
                if field.python_type.value().contains("Callable[") && field.callback.is_none() {
                    return Err(syn::Error::new_spanned(
                        &field.python_type,
                        "callable configuration requires an executable callback contract",
                    ));
                }
                if !rust_fields.insert(field.rust_field.to_string()) {
                    return Err(syn::Error::new_spanned(
                        &field.rust_field,
                        "duplicate Rust configuration field",
                    ));
                }
                for alias in &field.aliases {
                    if !names.insert(alias.to_string()) {
                        return Err(syn::Error::new_spanned(
                            alias,
                            "duplicate configuration alias",
                        ));
                    }
                }
                if let Some(callback) = &field.callback
                    && !matches!(
                        callback.value().as_str(),
                        "final_match" | "atom_match" | "bond_match"
                    )
                {
                    return Err(syn::Error::new_spanned(
                        callback,
                        "unknown callback binding probe",
                    ));
                }
            }
        }
        if let Some(native) = &entry.python_native {
            let projection = native.value();
            let list = projection
                .strip_prefix("list[")
                .and_then(|value| value.strip_suffix(']'))
                .is_some_and(|name| {
                    entries.iter().any(|candidate| {
                        candidate.item == ItemClass::Type && candidate.python.value() == name
                    })
                });
            let union = projection.contains('|')
                && projection.split('|').all(|name| {
                    let name = name.trim();
                    native_projection_component(name, &entries)
                });
            if entry.item != ItemClass::Type
                || entry.type_role != Some(TypeRole::Value)
                || !entry.properties.is_empty()
                || !entry.python_adapters.is_empty()
                || !matches!(
                    native.value().as_str(),
                    "builtins.int"
                        | "builtins.str"
                        | "builtins.float"
                        | "builtins.bool"
                        | "builtins.bytes"
                ) && !union
                    && !list
            {
                return Err(syn::Error::new_spanned(
                    native,
                    "python_native requires a native value projection without properties or object adapters",
                ));
            }
        }
        if !entry.python_adapters.is_empty() && entry.item != ItemClass::Type {
            return Err(syn::Error::new_spanned(
                &entry.semantic_id,
                "Python adapters require a type declaration",
            ));
        }
        let mut adapter_names = HashSet::new();
        let type_name = rust_last_name(&entry.rust)?;
        for adapter in &entry.python_adapters {
            let name = adapter.name.to_string();
            if !adapter_names.insert(name.clone()) {
                return Err(syn::Error::new_spanned(
                    &adapter.name,
                    "duplicate Python adapter",
                ));
            }
            if entries.iter().any(|candidate| {
                candidate.item == ItemClass::Callable
                    && candidate.semantic_id.value() == format!("{}.{}", type_name, name)
            }) {
                return Err(syn::Error::new_spanned(
                    &adapter.name,
                    "Python adapter duplicates a canonical Rust callable",
                ));
            }
            if adapter.targets.is_empty() {
                return Err(syn::Error::new_spanned(
                    &adapter.name,
                    "Python adapter requires registered Rust targets",
                ));
            }
            let mut targets = HashSet::new();
            for target in &adapter.targets {
                if !targets.insert(target.value()) {
                    return Err(syn::Error::new_spanned(
                        target,
                        "duplicate Python adapter target",
                    ));
                }
                if !entries.iter().any(|candidate| {
                    candidate.item == ItemClass::Callable
                        && candidate.semantic_id.value() == target.value()
                }) {
                    return Err(syn::Error::new_spanned(
                        target,
                        "Python adapter target is not a registered Rust callable",
                    ));
                }
            }
        }
        if !entry.properties.is_empty() && entry.item != ItemClass::Type {
            return Err(syn::Error::new_spanned(
                &entry.semantic_id,
                "properties require a type declaration",
            ));
        }
        if entry.type_role == Some(TypeRole::ParameterSelector) && !entry.properties.is_empty() {
            return Err(syn::Error::new_spanned(
                &entry.semantic_id,
                "parameter_selector cannot declare configuration record properties; use parameter",
            ));
        }
        let mut property_names = HashSet::new();
        for property in &entry.properties {
            if !property_names.insert(property.name.to_string()) {
                return Err(syn::Error::new_spanned(
                    &property.name,
                    "duplicate read-only property",
                ));
            }
            if property.signature.inputs.len() != 1
                || property.signature.unsafety.is_some()
                || property.signature.variadic.is_some()
            {
                return Err(syn::Error::new_spanned(
                    &property.signature,
                    "property requires a safe unary getter signature",
                ));
            }
            let syn::Type::Reference(receiver) = &property.signature.inputs[0].ty else {
                return Err(syn::Error::new_spanned(
                    &property.signature,
                    "property requires a shared receiver",
                ));
            };
            let expected = &entry.rust;
            let element = &receiver.elem;
            if receiver.mutability.is_some()
                || quote!(#expected).to_string() != quote!(#element).to_string()
            {
                return Err(syn::Error::new_spanned(
                    &property.signature,
                    "property receiver must match its declared type",
                ));
            }
        }
        if let Some(projection) = &entry.python_keywords {
            if entry.item != ItemClass::Callable {
                return Err(syn::Error::new_spanned(
                    &entry.semantic_id,
                    "python_keywords require a callable",
                ));
            }
            let constructor = entries
                .iter()
                .find(|candidate| candidate.semantic_id.value() == projection.parameters.value())
                .ok_or_else(|| {
                    syn::Error::new_spanned(
                        &projection.parameters,
                        "keyword parameter constructor is not registered",
                    )
                })?;
            let Some(constructor) = &constructor.callable else {
                return Err(syn::Error::new_spanned(
                    &projection.parameters,
                    "keyword parameters must reference a callable constructor",
                ));
            };
            if !matches!(
                constructor.kind,
                CallableKind::Static | CallableKind::Constructor
            ) {
                return Err(syn::Error::new_spanned(
                    &projection.parameters,
                    "keyword constructor must be static or a constructor",
                ));
            }
            let target = entries
                .iter()
                .find(|candidate| candidate.semantic_id.value() == projection.target.value())
                .ok_or_else(|| {
                    syn::Error::new_spanned(&projection.target, "keyword target is not registered")
                })?;
            let Some(target) = &target.callable else {
                return Err(syn::Error::new_spanned(
                    &projection.target,
                    "keyword target must be callable",
                ));
            };
            let output = &constructor.output;
            // Data inputs (reactants, filenames, etc.) are independent of the
            // single configuration object constructed by this projection.
            let configurations = target
                .parameters
                .iter()
                .filter(|parameter| {
                    let syn::Type::Reference(reference) = &parameter.ty else {
                        return false;
                    };
                    let element = &reference.elem;
                    reference.mutability.is_none()
                        && quote!(#element).to_string() == quote!(#output).to_string()
                })
                .count();
            if configurations != 1 {
                return Err(syn::Error::new_spanned(
                    &projection.target,
                    "keyword constructor output must match exactly one immutably borrowed target parameter",
                ));
            }
        }
    }
    let mut ids = HashSet::new();
    let mut rust = HashSet::new();
    for entry in entries {
        let owner = owner_key(entry.owner);
        insert_unique(
            &mut ids,
            entry.semantic_id.value(),
            &entry.semantic_id,
            "duplicate binding semantic_id",
        )?;
        insert_unique(
            &mut rust,
            format!("{owner}:{}", tokens(&entry.rust)),
            &entry.rust,
            "duplicate Rust binding projection in one owner scope",
        )?;
    }
    for entry in entries {
        if matches!(
            entry.javascript_projection,
            JavascriptProjection::ErrorDetails
        ) {
            let type_id = format!(
                "types.{}",
                entry
                    .semantic_id
                    .value()
                    .rsplit_once('.')
                    .map_or("", |(owner, _)| owner)
            );
            if !entries.iter().any(|owner| {
                owner.semantic_id.value() == type_id && owner.type_role == Some(TypeRole::Error)
            }) {
                return Err(syn::Error::new_spanned(
                    &entry.semantic_id,
                    "error_details requires a registered error owner",
                ));
            }
        }
        if let Some(payload) = &entry.callable {
            validate_callable(
                &entry.semantic_id,
                entry.owner,
                &entry.rust,
                &entry.python,
                &entry.javascript,
                payload,
                entry.python_property,
                entry.javascript_property,
            )?;
        } else {
            validate_type_names(
                &entry.semantic_id,
                &entry.rust,
                &entry.python,
                &entry.javascript,
            )?;
        }
    }
    let mut python = HashMap::new();
    let mut javascript = HashMap::new();
    for entry in entries {
        if let Some(setter_id) = &entry.javascript_setter {
            let setter = entries
                .iter()
                .find(|candidate| candidate.semantic_id.value() == setter_id.value());
            let valid = setter
                .and_then(|setter| setter.callable.as_ref().map(|call| (setter, call)))
                .is_some_and(|(setter, call)| {
                    entry.javascript_property == Some(PropertyAccess::Getter)
                        && projection_owner_key(entry) == projection_owner_key(setter)
                        && entry.feature.value() == setter.feature.value()
                        && entry
                            .requires
                            .iter()
                            .map(LitStr::value)
                            .eq(setter.requires.iter().map(LitStr::value))
                        && setter.rust.segments.last().is_some_and(|segment| {
                            segment.ident
                                == format!(
                                    "set_{}",
                                    entry.rust.segments.last().expect("accessor path").ident
                                )
                        })
                        && call.kind == CallableKind::Instance
                        && call.receiver == Some(Receiver::Mutable)
                        && call.state == StateModel::InPlace
                        && call.parameters.len() == 1
                        && matches!(&call.output, Type::Tuple(tuple) if tuple.elems.is_empty())
                        && matches!(setter.javascript_projection, JavascriptProjection::Runtime)
                        && setter.javascript_property.is_none()
                });
            if !valid {
                return Err(syn::Error::new_spanned(
                    setter_id,
                    "javascript_setter must link a registered mutable single-argument unit method in the same owner and feature",
                ));
            }
        }
        let owner = projection_owner_key(entry);
        let key = format!("{owner}:{}", entry.python.value());
        if let Some(previous) = python.insert(key, entry.python_property) {
            if !matches!(
                (previous, entry.python_property),
                (Some(PropertyAccess::Getter), Some(PropertyAccess::Setter))
                    | (Some(PropertyAccess::Setter), Some(PropertyAccess::Getter))
            ) {
                return Err(syn::Error::new_spanned(
                    &entry.python,
                    "duplicate Python binding projection in one owner scope",
                ));
            }
        }
        let (javascript_owner, javascript_name) = match &entry.javascript_projection {
            JavascriptProjection::ModuleFunction(name) => {
                (owner_key(Owner::Module).to_owned(), name)
            }
            _ => (owner, &entry.javascript),
        };
        let key = format!("{javascript_owner}:{}", javascript_name.value());
        let access = match entry.javascript_property {
            Some(PropertyAccess::Getter) => 1,
            Some(PropertyAccess::Setter) => 2,
            None => 4,
        };
        let previous = javascript.entry(key).or_insert(0);
        if *previous != 0 && (*previous & access != 0 || (*previous | access) & 4 != 0) {
            return Err(syn::Error::new_spanned(
                javascript_name,
                "duplicate JavaScript binding projection in one owner scope",
            ));
        }
        *previous |= access;
    }
    Ok(())
}

fn accessor_name<'a>(
    access: Option<PropertyAccess>,
    rust_name: &'a str,
    name: &LitStr,
    payload: &CallablePayload,
) -> syn::Result<&'a str> {
    Ok(match access {
        Some(PropertyAccess::Getter) => {
            if payload.kind != CallableKind::Instance
                || !matches!(
                    (payload.receiver, payload.state),
                    (Some(Receiver::Shared), StateModel::ReadOnly)
                        | (Some(Receiver::Owned), StateModel::ValueReturning)
                )
                || !payload.parameters.is_empty()
            {
                return Err(syn::Error::new_spanned(
                    name,
                    "Property getter requires a shared or Copy-owned, zero-argument read-only accessor",
                ));
            }
            rust_name
        }
        Some(PropertyAccess::Setter) => {
            if payload.kind != CallableKind::Instance
                || payload.receiver != Some(Receiver::Mutable)
                || payload.state != StateModel::InPlace
                || payload.parameters.len() != 1
                || !matches!(&payload.output, Type::Tuple(tuple) if tuple.elems.is_empty())
            {
                return Err(syn::Error::new_spanned(
                    name,
                    "Property setter requires a mutable, single-argument unit accessor",
                ));
            }
            rust_name.strip_prefix("set_").ok_or_else(|| {
                syn::Error::new_spanned(name, "Property setter requires a Rust set_ accessor")
            })?
        }
        None => rust_name,
    })
}

fn validate_callable(
    semantic_id: &LitStr,
    owner: Owner,
    rust: &Path,
    python: &LitStr,
    javascript: &LitStr,
    payload: &CallablePayload,
    python_property: Option<PropertyAccess>,
    javascript_property: Option<PropertyAccess>,
) -> syn::Result<()> {
    if (payload.kind == CallableKind::Instance) != payload.receiver.is_some() {
        return Err(syn::Error::new_spanned(
            rust,
            "receiver is only valid on an instance callable",
        ));
    }
    if let Some(receiver) = payload.receiver {
        let valid = match receiver {
            Receiver::Shared => payload.state != StateModel::InPlace,
            Receiver::Mutable => owner != Owner::Molecule && payload.state == StateModel::InPlace,
            Receiver::Owned => {
                (owner == Owner::Molecule && payload.state == StateModel::InPlace)
                    || (payload.state == StateModel::ValueReturning
                        && matches!(payload.operation, OperationLink::None))
            }
        };
        if !valid {
            return Err(syn::Error::new_spanned(
                rust,
                "receiver conflicts with state or operation lifecycle",
            ));
        }
    }
    match (owner, payload.kind) {
        (Owner::Molecule, CallableKind::Instance | CallableKind::Static)
        | (
            Owner::Type,
            CallableKind::Instance | CallableKind::Static | CallableKind::Constructor,
        )
        | (Owner::Module, CallableKind::Module) => {}
        _ => {
            return Err(syn::Error::new_spanned(
                rust,
                "invalid callable owner/kind combination",
            ));
        }
    }
    if payload.state == StateModel::InPlace && payload.kind != CallableKind::Instance {
        return Err(syn::Error::new_spanned(
            rust,
            "in-place binding requires an instance receiver",
        ));
    }
    let rust_name = rust_last_name(rust)?;
    let logical_name = logical_name(semantic_id)?;
    if rust_name != logical_name {
        return Err(syn::Error::new_spanned(
            rust,
            "Rust callable name must equal the semantic_id final component",
        ));
    }
    for forbidden in ["calc_", "mol_to_", "mol_from_", "get_"] {
        if rust_name.starts_with(forbidden) {
            return Err(syn::Error::new_spanned(
                rust,
                format!("non-canonical public prefix `{forbidden}` is forbidden"),
            ));
        }
    }
    if payload.kind == CallableKind::Constructor
        && (rust_name != "new"
            || python.value() != "__new__"
            || payload.state != StateModel::ValueReturning)
    {
        return Err(syn::Error::new_spanned(
            python,
            "constructor projection requires canonical Rust new, Python __new__, and value_returning",
        ));
    }
    let expected_python = match python_property {
        None if owner == Owner::Type
            && matches!(
                payload.kind,
                CallableKind::Static | CallableKind::Constructor
            )
            && rust_name == "new"
            && python.value() == "__new__" =>
        {
            "__new__"
        }
        access => accessor_name(access, &rust_name, python, payload)?,
    };
    if python.value() != expected_python {
        return Err(syn::Error::new_spanned(
            python,
            "Python callable name must equal the canonical Rust name",
        ));
    }
    let structural_object = owner == Owner::Type
        && rust.segments.iter().rev().nth(1).is_some_and(|segment| {
            segment.ident == "BioStructure"
                || segment.ident == "Protein"
                || segment.ident == "MolecularForceField"
        });
    let requires_trailing_underscore =
        (owner == Owner::Molecule || structural_object) && payload.state == StateModel::InPlace;
    if rust_name.ends_with('_') != requires_trailing_underscore {
        return Err(syn::Error::new_spanned(
            rust,
            "only in-place callable names may end in `_`",
        ));
    }
    let js_accessor_name = accessor_name(javascript_property, &rust_name, javascript, payload)?;
    let mut canonical_js = snake_to_camel(js_accessor_name.trim_end_matches('_'));
    if requires_trailing_underscore {
        canonical_js.push('_');
    }
    if javascript.value() != canonical_js {
        return Err(syn::Error::new_spanned(
            javascript,
            format!("JavaScript callable name must be `{canonical_js}`"),
        ));
    }
    let mut names = HashSet::new();
    let mut saw_default = false;
    for parameter in &payload.parameters {
        if !names.insert(parameter.name.to_string()) {
            return Err(syn::Error::new_spanned(
                &parameter.name,
                "duplicate binding parameter name",
            ));
        }
        match parameter.default {
            ParameterDefault::Required if saw_default => {
                return Err(syn::Error::new_spanned(
                    &parameter.name,
                    "required parameter cannot follow a defaulted parameter",
                ));
            }
            ParameterDefault::Required => {}
            ParameterDefault::Value(_) => saw_default = true,
        }
    }
    if let OperationLink::Id(operation) = &payload.operation {
        require_nonempty(operation, "operation")?;
        if operation.value() != logical_name {
            return Err(syn::Error::new_spanned(
                operation,
                "operation id must equal the callable semantic_id final component",
            ));
        }
    }
    validate_signature(owner, rust, payload)
}

fn validate_signature(owner: Owner, rust: &Path, payload: &CallablePayload) -> syn::Result<()> {
    if payload.signature.unsafety.is_some()
        || payload.signature.abi.is_some()
        || payload.signature.variadic.is_some()
    {
        return Err(syn::Error::new_spanned(
            &payload.signature,
            "binding signature must be a safe non-variadic Rust fn with the default ABI",
        ));
    }
    let inputs: Vec<&Type> = payload.signature.inputs.iter().map(|arg| &arg.ty).collect();
    let receiver_count = usize::from(payload.kind == CallableKind::Instance);
    if inputs.len() != receiver_count + payload.parameters.len() {
        return Err(syn::Error::new_spanned(
            &payload.signature,
            "binding signature argument count disagrees with receiver and parameters",
        ));
    }
    if payload.kind == CallableKind::Instance {
        let receiver_path: Path = match owner {
            Owner::Molecule => syn::parse_quote!(crate::Molecule),
            Owner::Type => {
                let mut path = rust.clone();
                path.segments.pop();
                path.segments.pop_punct();
                if path.segments.is_empty() {
                    return Err(syn::Error::new_spanned(
                        rust,
                        "type-owned callable needs a receiver type",
                    ));
                }
                path
            }
            Owner::Module => {
                return Err(syn::Error::new_spanned(
                    rust,
                    "module callable cannot have an instance receiver",
                ));
            }
        };
        let expected: Type = match payload.receiver.expect("validated instance receiver") {
            Receiver::Shared => syn::parse_quote!(&#receiver_path),
            Receiver::Mutable => syn::parse_quote!(&mut #receiver_path),
            Receiver::Owned => syn::parse_quote!(#receiver_path),
        };
        if receiver_metadata_tokens(inputs[0]) != receiver_metadata_tokens(&expected) {
            return Err(syn::Error::new_spanned(
                inputs[0],
                "binding signature has the wrong instance receiver",
            ));
        }
    } else if owner == Owner::Molecule && payload.state == StateModel::InPlace {
        return Err(syn::Error::new_spanned(
            &payload.signature,
            "static Molecule callable cannot be in-place",
        ));
    }
    for (actual, parameter) in inputs[receiver_count..].iter().zip(&payload.parameters) {
        if signature_metadata_tokens(actual) != signature_metadata_tokens(&parameter.ty) {
            return Err(syn::Error::new_spanned(
                *actual,
                format!(
                    "signature type disagrees with parameter `{}`",
                    parameter.name
                ),
            ));
        }
    }
    let actual_output = match &payload.signature.output {
        ReturnType::Default => syn::parse_quote!(()),
        ReturnType::Type(_, ty) => ty.clone(),
    };
    let expected_output: Type = match &payload.error {
        ErrorType::None => payload.output.clone(),
        ErrorType::Typed(error) => {
            let output = &payload.output;
            syn::parse_quote!(Result<#output, #error>)
        }
    };
    if signature_metadata_tokens(&actual_output) != signature_metadata_tokens(&expected_output) {
        return Err(syn::Error::new_spanned(
            &payload.signature.output,
            "binding signature return type disagrees with output/error metadata",
        ));
    }
    Ok(())
}

/// Binding metadata records public value types, while an explicit bare-fn
/// binder records which borrowed input owns a borrowed output. Erase lifetime
/// spellings (including lifetime arguments on borrowed view types) only for
/// metadata agreement; the generated const assertion retains the complete
/// declared signature and asks rustc to verify the exact higher-ranked
/// relationship against the public item. Type and const arguments remain
/// exact.
fn signature_metadata_tokens(ty: &Type) -> String {
    struct ElideReferenceLifetimes;

    impl VisitMut for ElideReferenceLifetimes {
        fn visit_type_reference_mut(&mut self, reference: &mut syn::TypeReference) {
            reference.lifetime = None;
            visit_mut::visit_type_reference_mut(self, reference);
        }

        fn visit_lifetime_mut(&mut self, lifetime: &mut syn::Lifetime) {
            *lifetime = syn::parse_quote!('_);
        }
    }

    let mut normalized = ty.clone();
    ElideReferenceLifetimes.visit_type_mut(&mut normalized);
    tokens(&normalized)
}

/// A type-owned method path names its receiver as `path::Type::method` and
/// therefore cannot carry the receiver type's generic arguments. Compare the
/// receiver's ownership/reference shape and canonical base path here; keep
/// the complete declared type for the generated public signature assertion.
fn receiver_metadata_tokens(ty: &Type) -> String {
    fn erase_terminal_path_arguments(ty: &mut Type) {
        match ty {
            Type::Reference(reference) => erase_terminal_path_arguments(&mut reference.elem),
            Type::Paren(paren) => erase_terminal_path_arguments(&mut paren.elem),
            Type::Group(group) => erase_terminal_path_arguments(&mut group.elem),
            Type::Path(path) if path.qself.is_none() => {
                if let Some(segment) = path.path.segments.last_mut() {
                    segment.arguments = syn::PathArguments::None;
                }
            }
            _ => {}
        }
    }

    let mut normalized = ty.clone();
    erase_terminal_path_arguments(&mut normalized);
    signature_metadata_tokens(&normalized)
}

fn validate_type_names(
    semantic_id: &LitStr,
    rust: &Path,
    python: &LitStr,
    javascript: &LitStr,
) -> syn::Result<()> {
    let rust_name = rust_last_name(rust)?;
    if logical_name(semantic_id)? != rust_name {
        return Err(syn::Error::new_spanned(
            rust,
            "Rust type name must equal the semantic_id final component",
        ));
    }
    if python.value() != rust_name || javascript.value() != rust_name {
        return Err(syn::Error::new_spanned(
            rust,
            "type projections must preserve the canonical Rust type name",
        ));
    }
    Ok(())
}

fn validate_required_capabilities(owner: &LitStr, requires: &[LitStr]) -> syn::Result<()> {
    fn is_capability(value: &str) -> bool {
        value.strip_prefix("cap-").is_some_and(|tail| {
            !tail.is_empty()
                && tail.split('-').all(|part| {
                    !part.is_empty()
                        && part
                            .bytes()
                            .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit())
                })
        })
    }
    if requires.is_empty() {
        return Err(syn::Error::new_spanned(
            owner,
            "requires must contain at least one capability",
        ));
    }
    if !is_capability(&owner.value()) {
        return Err(syn::Error::new_spanned(
            owner,
            "requires owner must use a cap- capability spelling",
        ));
    }
    let mut seen = HashSet::new();
    for requirement in requires {
        let value = requirement.value();
        if !is_capability(&value) {
            return Err(syn::Error::new_spanned(
                requirement,
                "requires must use nonempty cap- capability spelling",
            ));
        }
        if value == owner.value() {
            return Err(syn::Error::new_spanned(
                requirement,
                "requires must not repeat its owner capability",
            ));
        }
        if !seen.insert(value) {
            return Err(syn::Error::new_spanned(
                requirement,
                "duplicate required capability",
            ));
        }
    }
    Ok(())
}

fn validate_cfg(attrs: &[Attribute], feature: &LitStr) -> syn::Result<()> {
    if attrs.len() > 1 {
        return Err(syn::Error::new_spanned(
            &attrs[1],
            "binding entry accepts at most one cfg attribute",
        ));
    }
    let Some(attribute) = attrs.first() else {
        return Ok(());
    };
    // Native archives are deliberately absent from wasm32, including under
    // `full`. This one platform boundary is not a second capability selector.
    let native_archive: Attribute = syn::parse_quote!(
        #[cfg(all(feature = "cap-serialization", not(target_arch = "wasm32")))]
    );
    if feature.value() == "cap-serialization"
        && attribute.to_token_stream().to_string() == native_archive.to_token_stream().to_string()
    {
        return Ok(());
    }
    if !attribute.path().is_ident("cfg") {
        return Err(syn::Error::new_spanned(
            attribute,
            "binding entry accepts only cfg(feature = \"...\")",
        ));
    }
    let Meta::List(list) = &attribute.meta else {
        return Err(syn::Error::new_spanned(
            attribute,
            "binding cfg must be cfg(feature = \"...\")",
        ));
    };
    let values = list.parse_args_with(Punctuated::<Meta, Token![,]>::parse_terminated)?;
    let Some(Meta::NameValue(value)) = values.first() else {
        return Err(syn::Error::new_spanned(
            list,
            "compound or non-feature binding cfg is forbidden",
        ));
    };
    if values.len() != 1 || !value.path.is_ident("feature") {
        return Err(syn::Error::new_spanned(
            list,
            "compound or non-feature binding cfg is forbidden",
        ));
    }
    let Expr::Lit(expression) = &value.value else {
        return Err(syn::Error::new_spanned(
            &value.value,
            "binding cfg feature must be a string literal",
        ));
    };
    let syn::Lit::Str(cfg_feature) = &expression.lit else {
        return Err(syn::Error::new_spanned(
            &expression.lit,
            "binding cfg feature must be a string literal",
        ));
    };
    if cfg_feature.value() != feature.value() {
        return Err(syn::Error::new_spanned(
            cfg_feature,
            "binding cfg feature disagrees with the feature field",
        ));
    }
    Ok(())
}

pub(crate) fn expand_binding_contract(
    input: proc_macro2::TokenStream,
) -> syn::Result<proc_macro2::TokenStream> {
    expand_registry(syn::parse2::<BindingRegistry>(input)?)
}

fn expand_registry(registry: BindingRegistry) -> syn::Result<proc_macro2::TokenStream> {
    let BindingRegistry {
        visibility,
        name,
        entries,
    } = registry;
    let mut values = Vec::with_capacity(entries.len());
    let mut assertions = Vec::new();
    let mut property_values = Vec::new();
    let mut keyword_values = Vec::new();
    let mut adapter_values = Vec::new();
    let mut convenience_values = Vec::new();
    let mut convenience_functions = Vec::new();
    for (index, entry) in entries.iter().enumerate() {
        // The effective gate is generated once from the owning declaration;
        // registry rows and every signature/type assertion use the same value.
        let requires = &entry.requires;
        let cfg = if requires.is_empty() {
            entry.cfg_attrs.clone()
        } else {
            let owner = &entry.feature;
            let mut attrs = entry.cfg_attrs.clone();
            attrs.push(syn::parse_quote!(#[cfg(all(feature = #owner, #(feature = #requires),*))]));
            attrs
        };
        let semantic_id = &entry.semantic_id;
        for adapter in &entry.python_adapters {
            let name = adapter.name.to_string();
            let targets = &adapter.targets;
            let mut adapter_cfg = cfg.clone();
            for target in targets {
                let target = entries
                    .iter()
                    .find(|row| row.semantic_id.value() == target.value())
                    .expect("validated adapter target");
                adapter_cfg.extend(target.cfg_attrs.clone());
                if !target.requires.is_empty() {
                    let requires = &target.requires;
                    adapter_cfg.push(syn::parse_quote!(#[cfg(all(#(feature = #requires),*))]));
                }
            }
            adapter_values.push(
                quote! { #(#adapter_cfg)* crate::BindingPythonAdapterContract {
                    type_semantic_id: #semantic_id, name: #name, targets: &[#(#targets),*],
                }},
            );
            if let Some(convenience) = &adapter.convenience {
                let convenience = convenience.to_string();
                let target = format!(
                    "{}.{}",
                    entry.semantic_id.value().trim_start_matches("types."),
                    name
                );
                let python_target = format!("{}.{}", entry.python.value(), name);
                convenience_values.push(
                    quote! { #(#adapter_cfg)* crate::BindingConvenienceContract {
                        name: #convenience, target: #target, python_target: #python_target,
                        javascript_target: None,
                    }},
                );
            }
        }
        for property in &entry.properties {
            let property_name = property.name.to_string();
            let getter = &property.rust;
            let signature = &property.signature;
            let output = match &signature.output {
                ReturnType::Type(_, ty) => quote!(#ty),
                ReturnType::Default => quote!(()),
            };
            property_values.push(quote! { #(#cfg)* crate::BindingPropertyContract {
                type_semantic_id: #semantic_id, name: #property_name, rust_path: stringify!(#getter), output_type: stringify!(#output),
            }});
            assertions
                .push(quote! { #(#cfg)* const _: fn() = || { let _: #signature = #getter; }; });
        }
        if let Some(projection) = &entry.python_keywords {
            let parameters = &projection.parameters;
            let target = &projection.target;
            keyword_values.push(quote! { #(#cfg)* crate::BindingKeywordContract {
                semantic_id: #semantic_id, parameters_semantic_id: #parameters, target_semantic_id: #target,
            }});
        }
        let item = item_tokens(entry.item);
        let owner = owner_tokens(entry.owner);
        let rust = &entry.rust;
        if let Some(convenience) = &entry.convenience {
            let payload = entry
                .callable
                .as_ref()
                .expect("validated convenience factory");
            let names = payload
                .parameters
                .iter()
                .map(|parameter| &parameter.name)
                .collect::<Vec<_>>();
            let types = payload.signature.inputs.iter().map(|input| &input.ty);
            let lifetimes = payload.signature.lifetimes.as_ref().map(|bound| {
                let parameters = &bound.lifetimes;
                quote!(<#parameters>)
            });
            let output = &payload.signature.output;
            let target_path = rust.to_token_stream().to_string().replace(' ', "");
            let doc = format!(
                "Convenience entry point for [`{target_path}`].\n\nInputs, defaults, results and errors are unchanged."
            );
            convenience_functions.push(quote! {
                #(#cfg)* #[doc = #doc] #[inline]
                pub fn #convenience #lifetimes (#(#names: #types),*) #output {
                    #rust(#(#names),*)
                }
            });
            let owner_id = if entry.owner == Owner::Molecule {
                "Molecule".to_owned()
            } else {
                entry
                    .semantic_id
                    .value()
                    .rsplit_once('.')
                    .expect("factory owner")
                    .0
                    .to_owned()
            };
            let owner = entries
                .iter()
                .find(|candidate| candidate.semantic_id.value() == format!("types.{owner_id}"));
            let python_owner = owner
                .map(|row| row.python.value())
                .unwrap_or_else(|| owner_id.clone());
            let javascript_owner = owner
                .map(|row| row.javascript.value())
                .unwrap_or_else(|| owner_id.clone());
            let name = convenience.to_string();
            let python_target = format!("{python_owner}.{}", entry.python.value());
            let javascript_target = format!("{javascript_owner}.{}", entry.javascript.value());
            convenience_values.push(quote! { #(#cfg)* crate::BindingConvenienceContract {
                name: #name, target: #semantic_id, python_target: #python_target,
                javascript_target: Some(#javascript_target),
            }});
        }
        let python = &entry.python;
        let python_native = match &entry.python_native {
            Some(value) => quote!(Some(#value)),
            None => quote!(None),
        };
        let python_configuration = match &entry.python_configuration {
            None => quote!(None),
            Some(fields) => {
                let fields = fields.iter().map(|field| {
                    let name = field.name.to_string();
                    let rust_field = field.rust_field.to_string();
                    let aliases = field.aliases.iter().map(ToString::to_string);
                    let callback = match &field.callback {
                        Some(value) => quote!(Some(#value)),
                        None => quote!(None),
                    };
                    let ty = &field.python_type;
                    let default = match &field.default {
                        Some(default) => quote!(crate::BindingDefault::Value(#default)),
                        None => quote!(crate::BindingDefault::Required),
                    };
                    quote!(crate::BindingConfigurationField {name: #name, rust_field: #rust_field, type_name: #ty, default: #default, aliases: &[#(#aliases),*], callback: #callback})
                });
                quote!(Some(&[#(#fields),*]))
            }
        };
        let python_property = match entry.python_property {
            None => quote!(None),
            Some(PropertyAccess::Getter) => quote!(Some(crate::BindingPropertyAccess::Getter)),
            Some(PropertyAccess::Setter) => quote!(Some(crate::BindingPropertyAccess::Setter)),
        };
        let javascript_property = match entry.javascript_property {
            None => quote!(None),
            Some(PropertyAccess::Getter) => quote!(Some(crate::BindingPropertyAccess::Getter)),
            Some(PropertyAccess::Setter) => quote!(Some(crate::BindingPropertyAccess::Setter)),
        };
        let javascript_setter = match &entry.javascript_setter {
            Some(id) => quote!(Some(#id)),
            None => quote!(None),
        };
        let javascript = &entry.javascript;
        let javascript_projection = match &entry.javascript_projection {
            JavascriptProjection::Runtime => quote!(crate::BindingJavascriptProjection::Runtime),
            JavascriptProjection::ModuleFunction(name) => {
                quote!(crate::BindingJavascriptProjection::ModuleFunction(#name))
            }
            JavascriptProjection::TypeOnly => quote!(crate::BindingJavascriptProjection::TypeOnly),
            JavascriptProjection::Native(value) => {
                quote!(crate::BindingJavascriptProjection::NativeValue(#value))
            }
            JavascriptProjection::ErrorDetails => {
                quote!(crate::BindingJavascriptProjection::ErrorDetails)
            }
            JavascriptProjection::HostFilesystem => {
                quote!(crate::BindingJavascriptProjection::HostFilesystem)
            }
        };
        let feature = &entry.feature;
        let status = match (&entry.callable, &entry.status) {
            (Some(payload), status)
                if entry.owner == Owner::Molecule
                    && matches!(payload.operation, OperationLink::Id(_)) =>
            {
                if status.is_some() {
                    return Err(syn::Error::new_spanned(
                        semantic_id,
                        "linked molecule status is inherited from its operation declaration",
                    ));
                }
                let OperationLink::Id(operation) = &payload.operation else {
                    unreachable!()
                };
                let constant = format_ident!(
                    "__FUNCTION_STATUS_{}",
                    operation.value().to_ascii_uppercase()
                );
                quote!(crate::Molecule::#constant)
            }
            (_, Some(status)) => status.tokens(),
            (_, None) => quote!(crate::FunctionStatus::Experimental),
        };
        let (callable, role) = match (&entry.callable, entry.type_role) {
            (Some(payload), None) => {
                let kind = kind_tokens(payload.kind);
                let state = state_tokens(payload.state);
                let parameters = payload.parameters.iter().map(|parameter| {
                    let name = parameter.name.to_string();
                    let ty = &parameter.ty;
                    let default = match &parameter.default {
                        ParameterDefault::Required => quote!(crate::BindingDefault::Required),
                        ParameterDefault::Value(value) => quote!(crate::BindingDefault::Value(stringify!(#value))),
                    };
                    quote!(crate::BindingParameterContract { name: #name, type_name: stringify!(#ty), default: #default })
                });
                let output = &payload.output;
                let error = match &payload.error {
                    ErrorType::None => quote!(None),
                    ErrorType::Typed(error) => quote!(Some(stringify!(#error))),
                };
                let operation = match &payload.operation {
                    OperationLink::None => quote!(None),
                    OperationLink::Id(id) => quote!(Some(#id)),
                };
                let receiver = match payload.receiver {
                    Some(Receiver::Shared) => quote!(Some(crate::BindingReceiver::Shared)),
                    Some(Receiver::Mutable) => quote!(Some(crate::BindingReceiver::Mutable)),
                    Some(Receiver::Owned) => quote!(Some(crate::BindingReceiver::Owned)),
                    None => quote!(None),
                };
                (
                    quote!(Some(crate::BindingCallableContract {
                        kind: #kind, receiver: #receiver, parameters: &[#(#parameters),*], output_type: stringify!(#output),
                        error_type: #error, state_model: #state, operation_semantic_id: #operation,
                    })),
                    quote!(None),
                )
            }
            (None, Some(role)) => {
                let role = type_role_tokens(role);
                (quote!(None), quote!(Some(#role)))
            }
            _ => {
                return Err(syn::Error::new_spanned(
                    semantic_id,
                    "validated binding entry lost its payload",
                ));
            }
        };
        values.push(quote! {
            #(#cfg)*
            crate::BindingContractEntry {
                semantic_id: #semantic_id, item: #item, owner: #owner,
                rust_path: stringify!(#rust), python_name: #python, python_native: #python_native, python_configuration: #python_configuration, python_property: #python_property, javascript_name: #javascript, javascript_property: #javascript_property, javascript_setter: #javascript_setter,
                javascript_projection: #javascript_projection,
                feature: #feature, required_capabilities: &[#(#requires),*], status: #status,
                callable: #callable, type_role: #role,
            }
        });
        {
            let assertion = format_ident!("__BINDING_ASSERT_{}_{}", name, index);
            if let Some(payload) = &entry.callable {
                let signature = &payload.signature;
                // By-value vocabulary accessors are valid properties only when
                // the compiler proves reading cannot consume the Python value.
                let copy_check = if (entry.python_property == Some(PropertyAccess::Getter)
                    || entry.javascript_property == Some(PropertyAccess::Getter)
                    || matches!(
                        entry.javascript_projection,
                        JavascriptProjection::ErrorDetails
                    ))
                    && payload.receiver == Some(Receiver::Owned)
                {
                    let receiver = &signature.inputs.first().expect("instance receiver").ty;
                    quote! { fn assert_copy<T: Copy>() {} assert_copy::<#receiver>(); }
                } else {
                    quote! {}
                };
                if let Some(bound_lifetimes) = &signature.lifetimes {
                    let parameters = &bound_lifetimes.lifetimes;
                    let mut instantiated_signature = signature.clone();
                    instantiated_signature.lifetimes = None;
                    assertions.push(quote! {
                        #(#cfg)* const #assertion: fn() = || {
                            fn assert_signature<#parameters>() {
                                let _: #instantiated_signature = #rust;
                                #copy_check
                            }
                        };
                    });
                } else if copy_check.is_empty() {
                    assertions.push(quote! { #(#cfg)* const #assertion: #signature = #rust; });
                } else {
                    assertions.push(quote! { #(#cfg)* const #assertion: fn() = || {
                        let _: #signature = #rust;
                        #copy_check
                    }; });
                }
            } else {
                let exhaustive = if entry.exhaustive_configuration {
                    let fields = entry
                        .python_configuration
                        .as_ref()
                        .expect("validated configuration")
                        .iter()
                        .map(|field| &field.rust_field);
                    // No `..`: missing Rust field projections are compiler errors.
                    quote! { fn assert_fields(value: #rust) { let #rust { #(#fields: _),* } = value; } }
                } else {
                    quote! {}
                };
                assertions.push(quote! { #(#cfg)* const #assertion: fn() = || {
                    fn assert_public_type<T>() {} assert_public_type::<#rust>();
                    #exhaustive
                }; });
            }
        }
    }
    let properties_name = format_ident!("{}_PROPERTIES", name);
    let keywords_name = format_ident!("{}_KEYWORDS", name);
    let adapters_name = format_ident!("{}_PYTHON_ADAPTERS", name);
    let conveniences_name = format_ident!("{}_CONVENIENCES", name);
    let conveniences = if convenience_values.is_empty() {
        quote! {}
    } else {
        quote! {
            #visibility static #conveniences_name: &[crate::BindingConvenienceContract] = &[#(#convenience_values),*];
            #visibility mod conveniences { #(#convenience_functions)* }
        }
    };
    let adapters = if adapter_values.is_empty() {
        quote! {}
    } else {
        quote! { #visibility static #adapters_name: &[crate::BindingPythonAdapterContract] = &[#(#adapter_values),*]; }
    };
    let properties = if property_values.is_empty() {
        quote! {}
    } else {
        quote! { #visibility static #properties_name: &[crate::BindingPropertyContract] = &[#(#property_values),*]; }
    };
    let keywords = if keyword_values.is_empty() {
        quote! {}
    } else {
        quote! { #visibility static #keywords_name: &[crate::BindingKeywordContract] = &[#(#keyword_values),*]; }
    };
    Ok(quote! {
        #properties
        #keywords
        #adapters
        #conveniences
        #visibility static #name: &[crate::BindingContractEntry] = &[#(#values),*];
        #(#assertions)*
    })
}

fn parse_none_or_type(input: ParseStream<'_>) -> syn::Result<ErrorType> {
    if input.peek(Ident) {
        let fork = input.fork();
        let candidate: Ident = fork.parse()?;
        if candidate == "none" && (fork.is_empty() || fork.peek(Token![,])) {
            input.parse::<Ident>()?;
            return Ok(ErrorType::None);
        }
    }
    Ok(ErrorType::Typed(input.parse()?))
}

fn parse_none_or_string(input: ParseStream<'_>) -> syn::Result<OperationLink> {
    if input.peek(Ident) {
        let fork = input.fork();
        let candidate: Ident = fork.parse()?;
        if candidate == "none" && (fork.is_empty() || fork.peek(Token![,])) {
            input.parse::<Ident>()?;
            return Ok(OperationLink::None);
        }
    }
    Ok(OperationLink::Id(input.parse()?))
}

fn parse_item(v: &Ident) -> syn::Result<ItemClass> {
    parse_enum(
        v,
        &["callable", "type"],
        |n| {
            if n == "callable" {
                ItemClass::Callable
            } else {
                ItemClass::Type
            }
        },
        "item must be `callable` or `type`",
    )
}
fn parse_owner(v: &Ident) -> syn::Result<Owner> {
    parse_enum(
        v,
        &["molecule", "module", "type_"],
        |n| match n {
            "molecule" => Owner::Molecule,
            "module" => Owner::Module,
            _ => Owner::Type,
        },
        "owner must be `molecule`, `module`, or `type_`",
    )
}

fn parse_kind(v: &Ident) -> syn::Result<CallableKind> {
    parse_enum(
        v,
        &["instance", "static_", "module", "constructor"],
        |n| match n {
            "instance" => CallableKind::Instance,
            "static_" => CallableKind::Static,
            "constructor" => CallableKind::Constructor,
            _ => CallableKind::Module,
        },
        "kind must be `instance`, `static_`, or `module`",
    )
}
fn parse_state(v: &Ident) -> syn::Result<StateModel> {
    parse_enum(
        v,
        &["value_returning", "in_place", "read_only"],
        |n| match n {
            "value_returning" => StateModel::ValueReturning,
            "in_place" => StateModel::InPlace,
            _ => StateModel::ReadOnly,
        },
        "state must be `value_returning`, `in_place`, or `read_only`",
    )
}
fn parse_type_role(v: &Ident) -> syn::Result<TypeRole> {
    parse_enum(
        v,
        &[
            "value",
            "parameter",
            "parameter_selector",
            "result",
            "error",
        ],
        |n| match n {
            "value" => TypeRole::Value,
            "parameter" => TypeRole::Parameter,
            "parameter_selector" => TypeRole::ParameterSelector,
            "result" => TypeRole::Result,
            _ => TypeRole::Error,
        },
        "role must be `value`, `parameter`, `parameter_selector`, `result`, or `error`",
    )
}

fn parse_enum<T>(
    value: &Ident,
    allowed: &[&str],
    convert: impl FnOnce(&str) -> T,
    message: &str,
) -> syn::Result<T> {
    let name = value.to_string();
    if allowed.contains(&name.as_str()) {
        Ok(convert(&name))
    } else {
        Err(syn::Error::new_spanned(value, message))
    }
}

fn item_tokens(v: ItemClass) -> proc_macro2::TokenStream {
    match v {
        ItemClass::Callable => quote!(crate::BindingItem::Callable),
        ItemClass::Type => quote!(crate::BindingItem::Type),
    }
}
fn owner_tokens(v: Owner) -> proc_macro2::TokenStream {
    match v {
        Owner::Molecule => quote!(crate::BindingOwner::Molecule),
        Owner::Module => quote!(crate::BindingOwner::Module),
        Owner::Type => quote!(crate::BindingOwner::Type),
    }
}

fn kind_tokens(v: CallableKind) -> proc_macro2::TokenStream {
    match v {
        CallableKind::Instance => quote!(crate::BindingKind::Instance),
        CallableKind::Static | CallableKind::Constructor => quote!(crate::BindingKind::Static),
        CallableKind::Module => quote!(crate::BindingKind::Module),
    }
}
fn state_tokens(v: StateModel) -> proc_macro2::TokenStream {
    match v {
        StateModel::ValueReturning => quote!(crate::StateModel::ValueReturning),
        StateModel::InPlace => quote!(crate::StateModel::InPlace),
        StateModel::ReadOnly => quote!(crate::StateModel::ReadOnly),
    }
}
fn type_role_tokens(v: TypeRole) -> proc_macro2::TokenStream {
    match v {
        TypeRole::Value => quote!(crate::BindingTypeRole::Value),
        TypeRole::Parameter => quote!(crate::BindingTypeRole::Parameter),
        TypeRole::ParameterSelector => quote!(crate::BindingTypeRole::ParameterSelector),
        TypeRole::Result => quote!(crate::BindingTypeRole::Result),
        TypeRole::Error => quote!(crate::BindingTypeRole::Error),
    }
}

fn set_once<T>(slot: &mut Option<T>, value: T, key: &Ident) -> syn::Result<()> {
    if slot.replace(value).is_some() {
        Err(syn::Error::new_spanned(
            key,
            format!("duplicate binding field `{key}`"),
        ))
    } else {
        Ok(())
    }
}
fn required<T>(value: Option<T>, field: &str) -> syn::Result<T> {
    value.ok_or_else(|| {
        syn::Error::new(
            proc_macro2::Span::call_site(),
            format!("binding entry is missing `{field}`"),
        )
    })
}
fn reject_present<T>(
    value: Option<T>,
    field: &str,
    item: &str,
    span: &impl ToTokens,
) -> syn::Result<()> {
    if value.is_some() {
        Err(syn::Error::new_spanned(
            span,
            format!("{item} binding entry cannot declare `{field}`"),
        ))
    } else {
        Ok(())
    }
}
fn require_nonempty(value: &LitStr, field: &str) -> syn::Result<()> {
    if value.value().is_empty() {
        Err(syn::Error::new_spanned(
            value,
            format!("binding `{field}` cannot be empty"),
        ))
    } else {
        Ok(())
    }
}
fn insert_unique<T: ToTokens>(
    set: &mut HashSet<String>,
    key: String,
    span: &T,
    message: &str,
) -> syn::Result<()> {
    if set.insert(key) {
        Ok(())
    } else {
        Err(syn::Error::new_spanned(span, message))
    }
}
fn consume_comma(input: ParseStream<'_>) -> syn::Result<()> {
    if input.peek(Token![,]) {
        input.parse::<Token![,]>()?;
    }
    Ok(())
}
fn unknown_field(key: &Ident, context: &str, field: &str) -> syn::Error {
    syn::Error::new_spanned(key, format!("unknown {context} field `{field}`"))
}
fn rust_last_name(path: &Path) -> syn::Result<String> {
    path.segments
        .last()
        .map(|s| s.ident.to_string())
        .ok_or_else(|| syn::Error::new_spanned(path, "Rust binding path cannot be empty"))
}
fn logical_name(id: &LitStr) -> syn::Result<String> {
    id.value()
        .rsplit('.')
        .next()
        .filter(|n| !n.is_empty())
        .map(ToOwned::to_owned)
        .ok_or_else(|| syn::Error::new_spanned(id, "semantic_id has no logical name"))
}
fn snake_to_camel(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    let mut upper = false;
    for c in value.chars() {
        if c == '_' {
            upper = true;
        } else if upper {
            out.extend(c.to_uppercase());
            upper = false;
        } else {
            out.push(c);
        }
    }
    out
}
fn owner_key(owner: Owner) -> &'static str {
    match owner {
        Owner::Molecule => "molecule",
        Owner::Module => "module",
        Owner::Type => "type",
    }
}
fn projection_owner_key(entry: &BindingEntry) -> String {
    match entry.owner {
        Owner::Molecule | Owner::Module => owner_key(entry.owner).to_owned(),
        Owner::Type => {
            if entry.callable.is_none() {
                // Type declarations share the language-level exported type
                // namespace; distinct Rust paths do not create distinct
                // Python or JavaScript declaration scopes.
                return owner_key(Owner::Type).to_owned();
            }
            let mut owner = entry.rust.clone();
            owner.segments.pop();
            owner.segments.pop_punct();
            format!("type:{}", tokens(&owner))
        }
    }
}
fn tokens(value: &impl ToTokens) -> String {
    value.to_token_stream().to_string()
}

// Compose sequence elements from primitive types and registered classes.
fn native_projection_component(name: &str, entries: &[BindingEntry]) -> bool {
    let name = name.trim();
    if let Some(element) = name
        .strip_prefix("typing.Sequence[")
        .and_then(|s| s.strip_suffix(']'))
    {
        return native_projection_component(element, entries);
    }
    matches!(name, "int" | "str" | "float" | "bool" | "bytes")
        || entries
            .iter()
            .any(|candidate| candidate.item == ItemClass::Type && candidate.python.value() == name)
}
