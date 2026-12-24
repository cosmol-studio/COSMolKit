//! One cooperative search deadline and storage budget per request.
//! Neither applies to the lifetime of a completed supplier.
use crate::Error;
use std::{cell::Cell, time::Duration};
use web_time::Instant;

// Bound variable-size search records independently of the output cap. The
// accounting includes generated forms even when later filtered. It is not
// an RSS limit: input topology, allocator overhead and core workspaces vary.
const SEARCH_BYTES: usize = 256 * 1024 * 1024;

pub(crate) struct Limits {
    deadline: Option<(Instant, Duration)>,
    remaining: Cell<usize>,
}

// Unlike generated candidates, temporary records count only while their
// owner is alive. All concurrent workspaces draw from the same allowance.
#[must_use]
pub(crate) struct Workspace<'a> {
    limits: &'a Limits,
    bytes: usize,
}

impl Workspace<'_> {
    pub fn try_grow(&mut self, bytes: usize) -> Option<()> {
        self.limits.take(bytes)?;
        self.bytes += bytes;
        Some(())
    }

    pub fn limits(&self) -> &Limits {
        self.limits
    }
}

impl Drop for Workspace<'_> {
    fn drop(&mut self) {
        let remaining = &self.limits.remaining;
        remaining.set(remaining.get() + self.bytes);
    }
}

impl Limits {
    pub fn new(seconds: u32) -> Self {
        Self {
            deadline: (seconds != 0).then(|| (Instant::now(), Duration::from_secs(seconds.into()))),
            remaining: Cell::new(SEARCH_BYTES),
        }
    }

    #[inline]
    pub fn check(&self) -> Result<(), Error> {
        if let Some((start, timeout)) = self.deadline
            && start.elapsed() >= timeout
        {
            return Err(Error::Timeout);
        }
        Ok(())
    }

    fn take(&self, bytes: usize) -> Option<()> {
        let left = self.remaining.get().checked_sub(bytes)?;
        self.remaining.set(left);
        Some(())
    }

    pub fn charge(&self, bytes: usize, what: &'static str) -> Result<(), Error> {
        self.take(bytes).ok_or(Error::ResourceLimit(what))
    }

    pub fn workspace(&self) -> Workspace<'_> {
        Workspace {
            limits: self,
            bytes: 0,
        }
    }

    pub fn reserve(&self, bytes: usize, what: &'static str) -> Result<Workspace<'_>, Error> {
        self.charge(bytes, what)?;
        Ok(Workspace {
            limits: self,
            bytes,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ResonanceMethod, ResonanceParams, ResonancePlan};
    use std::sync::Arc;

    #[test]
    fn a_single_drawing_does_not_require_dense_region_tables() {
        // A linear polyene has one neutral drawing and a narrow frontier.
        // 8 KiB leaves room for its records, but not a 64 x 64 distance table.
        let graph = Arc::new(
            cosmolkit_smiles::parse_smiles_complete_source(&"C=C".repeat(32), &Default::default())
                .unwrap()
                .topology,
        );
        for method in [
            ResonanceMethod::RdkitCompatible,
            ResonanceMethod::RdkitLike,
            ResonanceMethod::RmgLike,
        ] {
            let params = ResonanceParams {
                method,
                max_structures: 1,
                ..Default::default()
            };
            let mut limits = Limits::new(0);
            limits.remaining.set(8 * 1024);
            let plan = ResonancePlan::search(graph.clone(), &params, &limits).unwrap();
            assert_eq!(plan.len(), 1);
            // RDKit's depth trimming leaves an empty slot at a cap of one.
            assert_eq!(
                plan.get(0).unwrap().is_none(),
                method == ResonanceMethod::RdkitCompatible
            );

            limits.remaining.set(0);
            assert!(matches!(
                ResonancePlan::search(graph.clone(), &params, &limits),
                Err(Error::ResourceLimit(_))
            ));
            limits.deadline = Some((Instant::now(), Duration::ZERO));
            assert!(matches!(
                ResonancePlan::search(graph.clone(), &params, &limits),
                Err(Error::Timeout)
            ));
        }
    }
}
