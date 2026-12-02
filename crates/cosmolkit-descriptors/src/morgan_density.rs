//! RDKit Descriptors.py FpDensityMorgan1/2/3.

use cosmolkit_fingerprints::{
    MorganAtomInvariants, MorganCall, MorganError, MorganGeneratorParams, MorganPreparedInput,
    SparseCountFingerprint, morgan_sparse_count,
};

use crate::{DescriptorError, DescriptorInput};

/// Failure computing a sparse Morgan density.
#[derive(Debug, thiserror::Error)]
pub enum MorganDensityError {
    #[error("cannot count heavy atoms: {0}")]
    HeavyAtoms(#[from] DescriptorError),
    #[error("cannot compute Morgan density: {0}")]
    Fingerprint(#[from] MorganError),
}

pub(crate) fn sparse_morgan_counts(
    input: &DescriptorInput<'_>,
    radius: u32,
) -> Result<SparseCountFingerprint, MorganError> {
    let input = MorganPreparedInput {
        topology: input.topology(),
        coordinates: input.coordinates(),
        properties: input.properties(),
        valence: input.valence(),
        rings: Some(input.ring_info()),
    };
    let params = MorganGeneratorParams {
        radius,
        ..Default::default()
    };
    morgan_sparse_count(
        &input,
        &params,
        &MorganCall::default(),
        MorganAtomInvariants::Connectivity,
        None,
    )
}

/// Distinct sparse Morgan environments per heavy atom at the supplied radius.
pub fn morgan_density(input: &DescriptorInput<'_>, radius: u32) -> Result<f64, MorganDensityError> {
    // RDKit❗✔️: if mol.GetNumHeavyAtoms() == 0:
    // RDKit❗✔️:   return 0.0
    let heavy = crate::counts::num_heavy_atoms_kernel(input.topology())?;
    if heavy == 0 {
        return Ok(0.0);
    }
    // RDKit❗✔️: if hasattr(fp, 'GetNumOnBits'):
    // RDKit❗✔️:   val = fp.GetNumOnBits()
    // RDKit❗✔️: else:
    // RDKit❗✔️:   val = len(fp.GetNonzeroElements())
    // RDKit❗✔️: return float(val) / mol.GetNumHeavyAtoms()
    let counts = sparse_morgan_counts(input, radius)?;
    Ok(counts.nonzero_elements().len() as f64 / f64::from(heavy))
}
