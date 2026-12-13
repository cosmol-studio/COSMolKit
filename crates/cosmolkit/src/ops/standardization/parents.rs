//! Fragment and charge parents share the same preliminary cleanup and fragment choice.
use crate::{
    FragmentStandardizationError, LargestFragmentChooser, Molecule, MoleculeStandardizationError,
    OperationError, UnchargerParams,
};

/// Control the preliminary cleanup used by fragment and charge parent standardization.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, cosmolkit_macros::Configuration)]
#[configuration(scalar)]
pub struct StandardizationParentParams {
    /// Skip cleanup before fragment selection. Charge parent still cleans up after uncharging.
    pub skip_standardize: bool,
}

impl StandardizationParentParams {
    pub const fn new(skip_standardize: bool) -> Self {
        Self { skip_standardize }
    }
}

impl Molecule {
    /// Clean a copy and retain its representative fragment without further sanitization.
    pub fn with_fragment_parent(&self) -> Result<Molecule, MoleculeStandardizationError> {
        self.with_fragment_parent_with_params(&StandardizationParentParams::default())
    }

    /// Return the fragment parent, optionally skipping preliminary cleanup.
    pub fn with_fragment_parent_with_params(
        &self,
        params: &StandardizationParentParams,
    ) -> Result<Molecule, MoleculeStandardizationError> {
        // RDKit✔️✔️: RWMol *fragmentParent(const RWMol &mol, const CleanupParameters &params,
        // RDKit✔️✔️:                       bool skip_standardize) {
        // RDKit✔️🔝:   std::unique_ptr<RWMol> res{new RWMol(mol)};
        // RDKit✔️✔️:   fragmentParentInPlace(*res, params, skip_standardize);
        // RDKit✔️✔️:   return res.release();
        // RDKit✔️✔️: }
        let mut molecule = self.clone();
        molecule.fragment_parent_with_params_(params)?;
        Ok(molecule)
    }

    /// Clean this molecule and retain its representative fragment.
    pub fn fragment_parent_(&mut self) -> Result<(), MoleculeStandardizationError> {
        self.fragment_parent_with_params_(&StandardizationParentParams::default())
    }

    /// Retain the representative fragment, optionally skipping preliminary cleanup.
    pub fn fragment_parent_with_params_(
        &mut self,
        params: &StandardizationParentParams,
    ) -> Result<(), MoleculeStandardizationError> {
        // RDKit✔️✔️: void fragmentParentInPlace(RWMol &mol, const CleanupParameters &params,
        // RDKit✔️✔️:                            bool skip_standardize) {
        // RDKit✔️✔️:   if (!skip_standardize) {
        // RDKit✔️❌:     cleanupInPlace(mol, params);
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   LargestFragmentChooser lfragchooser(params.preferOrganic);
        // RDKit✔️❌:   lfragchooser.chooseInPlace(mol);
        // RDKit✔️✔️: }
        if !params.skip_standardize {
            self.clean_structure_()?;
        }
        self.choose_largest_fragment_(&LargestFragmentChooser::default())
            .map_err(|error| match error {
                FragmentStandardizationError::Operation(runtime)
                    if !matches!(runtime, OperationError::FragmentRetention(_)) =>
                {
                    MoleculeStandardizationError::Runtime(runtime)
                }
                selection => MoleculeStandardizationError::FragmentSelection(selection),
            })
    }

    /// Return a cleaned, uncharged fragment parent. Permanent charges may remain.
    pub fn with_charge_parent(&self) -> Result<Molecule, MoleculeStandardizationError> {
        self.with_charge_parent_with_params(&StandardizationParentParams::default())
    }

    /// Return the charge parent, optionally skipping only the preliminary cleanup.
    pub fn with_charge_parent_with_params(
        &self,
        params: &StandardizationParentParams,
    ) -> Result<Molecule, MoleculeStandardizationError> {
        // RDKit✔️✔️: RWMol *chargeParent(const RWMol &mol, const CleanupParameters &params,
        // RDKit✔️✔️:                     bool skip_standardize) {
        // RDKit✔️✔️:   // Return the charge parent of a given molecule.
        // RDKit✔️✔️:   // The charge parent is the uncharged version of the fragment parent.
        // RDKit✔️🔝:   std::unique_ptr<RWMol> res{new RWMol(mol)};
        // RDKit✔️✔️:   chargeParentInPlace(*res, params, skip_standardize);
        // RDKit✔️✔️:   return res.release();
        // RDKit✔️✔️: }
        let mut molecule = self.clone();
        molecule.charge_parent_with_params_(params)?;
        Ok(molecule)
    }

    /// Select the fragment parent, uncharge eligible sites and run final cleanup.
    pub fn charge_parent_(&mut self) -> Result<(), MoleculeStandardizationError> {
        self.charge_parent_with_params_(&StandardizationParentParams::default())
    }

    /// Uncharge and clean the selected parent. Only preliminary cleanup can be skipped.
    pub fn charge_parent_with_params_(
        &mut self,
        params: &StandardizationParentParams,
    ) -> Result<(), MoleculeStandardizationError> {
        // RDKit✔️✔️: void chargeParentInPlace(RWMol &mol, const CleanupParameters &params,
        // RDKit✔️✔️:                          bool skip_standardize) {
        // RDKit✔️❌:   fragmentParentInPlace(mol, params, skip_standardize);
        // RDKit✔️✔️:   Uncharger uncharger(params.doCanonical);
        // RDKit✔️❌:   uncharger.unchargeInPlace(mol);
        // RDKit✔️❌:   cleanupInPlace(mol, params);
        // RDKit✔️✔️: }
        self.fragment_parent_with_params_(params)?;
        self.uncharge_report_(&UnchargerParams::default())?
            .map_err(MoleculeStandardizationError::Uncharging)?;
        self.clean_structure_()
    }
}

#[cfg(all(test, feature = "cap-smiles"))]
mod tests {
    use super::*;
    use crate::{CipDescriptor, PropertyValue};

    #[test]
    fn parent_ring_state_depends_on_fragment_deletion_and_final_cleanup() {
        for (smiles, fragment_rings) in [
            ("C[C@H](F)c1ccccc1.O", None),
            ("C[C@H](F)c1ccccc1", Some(1)),
        ] {
            let source = Molecule::from_smiles(smiles).unwrap();
            let fragment = source.with_fragment_parent().unwrap();
            let charge = source.with_charge_parent().unwrap();

            for (parent, rings) in [(&fragment, fragment_rings), (&charge, Some(1))] {
                assert_eq!(
                    parent.atoms()[1].cip_descriptor().unwrap(),
                    Some(CipDescriptor::S)
                );
                assert_eq!(
                    parent
                        .derived_cache_runtime()
                        .valid_ring_info()
                        .map(|info| info.num_rings()),
                    rings,
                    "{smiles}",
                );
                assert_eq!(
                    parent.property("_StereochemDone"),
                    rings.map(|_| &PropertyValue::Int(1))
                );
            }
        }
    }
}
