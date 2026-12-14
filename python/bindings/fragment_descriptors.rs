use crate::{descriptor_errors::DescriptorReadError, native::Molecule};
use pyo3::prelude::*;

macro_rules! fragment_methods {
    ($($name:ident, $configured:ident, $js:ident, $upstream:literal, $pattern:literal, $description:literal;)+) => {
        #[pymethods]
        impl Molecule {$(
            #[doc = concat!($description, " (RDKit `", $upstream, "`). Count unique target atom sets by default.")]
            #[pyo3(signature = (count_unique=true))]
            fn $name(&self, py: Python<'_>, count_unique: bool) -> PyResult<u32> {
                let mol=self.native()?;py.detach(|| mol.$configured(count_unique)).map_err(DescriptorReadError::from_rust)
            }
        )+}
    };
}

cosmolkit::for_each_rdkit_fragment_descriptor!(fragment_methods);
