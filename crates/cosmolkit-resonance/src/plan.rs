use crate::{Error, fixed_h, limits::Limits, rdkit};
use cosmolkit_model::TopologyBlock;
use std::{str::FromStr, sync::Arc};

/// Selection rules for fixed-connectivity resonance drawings.
#[derive(Debug, Clone, Copy, Default, Eq, PartialEq)]
pub enum ResonanceMethod {
    /// Reproduce the pinned RDKit supplier, including atom-order and search-limit effects.
    #[default]
    RdkitCompatible,
    /// Select drawings independently of traversal order before applying the cap.
    /// RDKit-style preferences apply to the input too, with radical sites fixed.
    /// By default an incomplete heteroatom octet and an anion in the same
    /// region can leave no admissible drawing.
    RdkitLike,
    /// Select fixed-H contributors by octet deviation, charge span and radical/bond sites.
    /// This uses RMG-inspired rules, not an RMG compatibility promise.
    RmgLike,
}

impl FromStr for ResonanceMethod {
    type Err = &'static str;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "rdkit_compatible" => Ok(Self::RdkitCompatible),
            "rdkit_like" => Ok(Self::RdkitLike),
            "rmg_like" => Ok(Self::RmgLike),
            _ => Err("expected rdkit_compatible, rdkit_like or rmg_like"),
        }
    }
}

/// Options for resonance enumeration.
///
/// The four charge and octet flags are unset by default. `RdkitCompatible`
/// and `RdkitLike` treat an unset flag the same as `false`. For `RmgLike`,
/// leave all four unset: enumeration rejects even an explicit `false`.
#[derive(Debug, Clone, Copy, Eq, PartialEq, cosmolkit_macros::Configuration)]
pub struct ResonanceParams {
    /// Selection method. Defaults to the RDKit-compatible supplier.
    pub method: ResonanceMethod,
    /// Keep distinct selected Kekulé placements instead of merging equivalents.
    pub kekule_all: bool,
    /// Maximum candidate slots (default 1000; zero returns no slots). RDKit
    /// also uses this during search and clamps it to one million. For the two
    /// native methods, a capped subset can depend on atom numbering.
    pub max_structures: u32,
    /// Cooperative search timeout in seconds. Zero disables the deadline.
    pub timeout: u32,
    /// Permit contributors beyond the minimum octet deficit.
    pub allow_incomplete_octets: Option<bool>,
    /// Allow charge-separated forms alongside unseparated ones.
    pub allow_charge_separation: Option<bool>,
    /// Relax cation placement; implies both incomplete octets and charge separation.
    pub unconstrained_cations: Option<bool>,
    /// Relax anion placement; implies charge separation.
    pub unconstrained_anions: Option<bool>,
}

impl Default for ResonanceParams {
    fn default() -> Self {
        Self::new(ResonanceMethod::default())
    }
}

// Common inputs after method validation, defaults and flag implications.
#[derive(Clone, Copy)]
pub(crate) struct SearchOptions {
    pub kekule_all: bool,
    pub max_structures: usize,
    pub allow_incomplete_octets: bool,
    pub allow_charge_separation: bool,
    pub unconstrained_cations: bool,
    pub unconstrained_anions: bool,
}

impl SearchOptions {
    pub(crate) fn permits_left_cation(self, net: i32, negative: bool, nitrogen: bool) -> bool {
        self.unconstrained_cations || (net > 0 && !negative && !nitrogen)
    }

    pub(crate) fn permits_left_anion(self, net: i32, positive: bool) -> bool {
        self.unconstrained_anions || (net < 0 && !positive)
    }
}

impl ResonanceParams {
    /// Use the selected method with its default search options.
    pub const fn new(method: ResonanceMethod) -> Self {
        Self {
            method,
            kekule_all: false,
            max_structures: 1000,
            timeout: 0,
            allow_incomplete_octets: None,
            allow_charge_separation: None,
            unconstrained_cations: None,
            unconstrained_anions: None,
        }
    }

    pub(crate) fn search_options(&self) -> Result<SearchOptions, Error> {
        if self.method == ResonanceMethod::RmgLike
            && [
                self.allow_incomplete_octets,
                self.allow_charge_separation,
                self.unconstrained_cations,
                self.unconstrained_anions,
            ]
            .iter()
            .any(Option::is_some)
        {
            return Err(Error::InvalidOptions(
                "RMG-like selection does not accept RDKit charge or octet flags",
            ));
        }

        // RDKit ResonanceMolSupplier constructor, also used by RdkitLike.
        // RDKit❗✔️:   if (d_flags & UNCONSTRAINED_CATIONS) {
        // RDKit❗✔️:     d_flags |= (ALLOW_CHARGE_SEPARATION | ALLOW_INCOMPLETE_OCTETS);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (d_flags & UNCONSTRAINED_ANIONS) {
        // RDKit❗✔️:     d_flags |= ALLOW_CHARGE_SEPARATION;
        // RDKit❗✔️:   }
        let unconstrained_cations = self.unconstrained_cations.unwrap_or_default();
        let unconstrained_anions = self.unconstrained_anions.unwrap_or_default();
        Ok(SearchOptions {
            kekule_all: self.kekule_all,
            max_structures: self.max_structures as usize,
            allow_incomplete_octets: self.allow_incomplete_octets.unwrap_or_default()
                || unconstrained_cations,
            allow_charge_separation: self.allow_charge_separation.unwrap_or_default()
                || unconstrained_cations
                || unconstrained_anions,
            unconstrained_cations,
            unconstrained_anions,
        })
    }
}

/// An immutable, indexable plan over one sanitized topology snapshot.
pub struct ResonancePlan(Selection);

enum Selection {
    Compatible(rdkit::Structures),
    Native(fixed_h::Family),
}

impl ResonancePlan {
    /// Select candidate slots on a sanitized, non-query topology without
    /// materializing molecules.
    pub fn prepare(input: Arc<TopologyBlock>, params: &ResonanceParams) -> Result<Self, Error> {
        Self::search(input, params, &Limits::new(params.timeout))
    }

    pub(crate) fn search(
        input: Arc<TopologyBlock>,
        params: &ResonanceParams,
        limits: &Limits,
    ) -> Result<Self, Error> {
        let options = params.search_options()?;
        limits.check()?;
        let selection = match params.method {
            ResonanceMethod::RdkitCompatible => {
                Selection::Compatible(rdkit::search(&input, options, limits)?)
            }
            ResonanceMethod::RdkitLike => Selection::Native(fixed_h::search(
                input,
                fixed_h::Policy::RdkitLike,
                options,
                limits,
            )?),
            ResonanceMethod::RmgLike => Selection::Native(fixed_h::search(
                input,
                fixed_h::Policy::RmgLike,
                options,
                limits,
            )?),
        };
        limits.check()?;
        Ok(Self(selection))
    }

    /// Number of addressable slots, including supplier failures.
    pub fn len(&self) -> usize {
        match &self.0 {
            Selection::Compatible(forms) => forms.len(),
            Selection::Native(forms) => forms.formal_count(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Native output truncation is exact. The RDKit limit also changes search,
    /// so the number of additional structures cannot be inferred from the length.
    pub fn truncated(&self) -> Option<bool> {
        match &self.0 {
            Selection::Compatible(_) => None,
            Selection::Native(forms) => Some(forms.truncated()),
        }
    }

    /// Only source supplier failures occupy an empty, in-range slot.
    pub fn get(&self, index: usize) -> Result<Option<TopologyBlock>, Error> {
        match &self.0 {
            Selection::Compatible(forms) => match forms.get(index) {
                Err(
                    Error::EmptyDepth
                    | Error::Valence(cosmolkit_core::ValenceError::InvalidValence { .. }),
                ) => Ok(None),
                result => result.map(Some),
            },
            Selection::Native(forms) => forms.get(index).map(Some),
        }
    }
}
