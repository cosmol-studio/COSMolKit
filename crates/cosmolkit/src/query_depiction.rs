//! Public query drawing operations over the canonical detached query value.

/// Drawing behavior for the canonical model value; import this trait in Rust.
/// Algorithms remain in their domain owners, without model-to-algorithm dependencies.
pub trait QueryGraphDepiction {
    /// Format one query atom's full predicate with the existing SMARTS writer.
    #[cfg(feature = "cap-search")]
    fn atom_to_smarts(
        &self,
        atom: crate::AtomId,
        params: &crate::SmartsWriteParams,
    ) -> Result<crate::PropertyText, crate::SmartsWriteError>;
    /// Format one query bond's full predicate with the existing SMARTS writer.
    #[cfg(feature = "cap-search")]
    fn bond_to_smarts(
        &self,
        bond: crate::BondId,
    ) -> Result<crate::PropertyText, crate::SmartsWriteError>;
    /// Generate a new 2D layout with explicit options, preserving predicates and 3D data.
    #[cfg(feature = "cap-depict")]
    fn with_2d_coordinates(
        &self,
        params: &crate::Coordinate2DParams,
    ) -> Result<crate::QueryGraph, crate::Coordinate2DError>;
    /// Return a query with wedges from an existing unique or explicitly selected 2D layout.
    #[cfg(feature = "cap-stereo")]
    fn with_wedged_bonds(
        &self,
        conformer_id: Option<usize>,
    ) -> Result<crate::QueryGraph, crate::WedgeError>;
}

impl QueryGraphDepiction for crate::QueryGraph {
    #[cfg(feature = "cap-search")]
    fn atom_to_smarts(
        &self,
        atom: crate::AtomId,
        params: &crate::SmartsWriteParams,
    ) -> Result<crate::PropertyText, crate::SmartsWriteError> {
        cosmolkit_search::QueryGraphOperator::new(self).atom_to_smarts(atom, params)
    }
    #[cfg(feature = "cap-search")]
    fn bond_to_smarts(
        &self,
        bond: crate::BondId,
    ) -> Result<crate::PropertyText, crate::SmartsWriteError> {
        cosmolkit_search::QueryGraphOperator::new(self).bond_to_smarts(bond)
    }
    /// Generate a new query layout while preserving predicates and all 3D rows.
    #[cfg(feature = "cap-depict")]
    fn with_2d_coordinates(
        &self,
        params: &crate::Coordinate2DParams,
    ) -> Result<crate::QueryGraph, crate::Coordinate2DError> {
        let query = self;
        use crate::Coordinate2DError as E;
        let conformer = cosmolkit_depict::compute_query_2d_coordinates(
            query,
            &query.source_molecule_properties(),
            params,
        )?;
        let id = if params.clear_existing_2d {
            0
        } else {
            query
                .conformers_2d()
                .iter()
                .map(|c| c.id())
                .max()
                .map(|id| {
                    id.checked_add(1)
                        .ok_or(E::ConformerIdOverflow { max_id: id })
                })
                .transpose()?
                .unwrap_or(0)
        };
        let mut output = query.clone();
        if params.clear_existing_2d {
            output.clear_2d_conformers();
        }
        output
            .add_conformer_2d(conformer.with_id(id))
            .map_err(E::QueryGraph)?;
        Ok(output)
    }

    /// Assign default wedges using an existing 2D ID, or the unique 2D layout.
    /// This value operation preserves the input and never generates coordinates.
    #[cfg(feature = "cap-stereo")]
    fn with_wedged_bonds(
        &self,
        conformer_id: Option<usize>,
    ) -> Result<crate::QueryGraph, crate::WedgeError> {
        let query = self;
        let layout = cosmolkit_core::select_wedge_conformer(query.conformers_2d(), conformer_id)?;
        let mut output = query.clone();
        let mut rings = cosmolkit_core::RingInfo::from_source_snapshot(query.source_ring_info())?;
        let mut properties = query.source_molecule_properties();
        cosmolkit_core::wedge_query_bonds(
            &mut output,
            cosmolkit_core::AtropisomerConformer::TwoD(layout),
            &mut rings,
            Some(&mut properties),
        )?;
        output.replace_source_molecule_properties(&properties);
        output.replace_source_ring_info(rings.into_source_snapshot());
        Ok(output)
    }
}
