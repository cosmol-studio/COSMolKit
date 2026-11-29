//! RDKit functional-group counts over the molecule's current search target.
use crate::{DescriptorReadError, Molecule};

macro_rules! fragment_methods {
    ($($name:ident, $configured:ident, $js:ident, $upstream:literal, $pattern:literal, $description:literal;)+) => {
        impl Molecule {$(
            #[doc = concat!($description, " (RDKit `", $upstream, "`). Matches covering the same set of atoms count once.")]
            pub fn $name(&self) -> Result<u32, DescriptorReadError> {
                self.$configured(true)
            }

            #[doc = concat!("Count matches to RDKit `", $upstream, "`. Pass `false` to count distinct mappings instead of unique atom sets.")]
            pub fn $configured(&self, count_unique: bool) -> Result<u32, DescriptorReadError> {
                cosmolkit_descriptors::fragments::$name(&self.detached_search_target(), count_unique)
                    .map_err(|source| DescriptorReadError::Algorithm { source })
            }
        )+}
    };
}

cosmolkit_descriptors::for_each_rdkit_fragment_descriptor!(fragment_methods);
