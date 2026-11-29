use crate::{Molecule, descriptor_errors::DescriptorReadError, input};
use wasm_bindgen::prelude::*;

macro_rules! fragment_methods {
    ($($name:ident, $configured:ident, $js:ident, $upstream:literal, $pattern:literal, $description:literal;)+) => { paste::paste! {
        #[wasm_bindgen]
        impl Molecule {$(
            #[doc = $description]
            #[doc = ""]
            #[doc = "RDKit name:"]
            #[doc = $upstream]
            #[doc = ""]
            #[doc = "With `true` (the default), matches covering the same set of atoms count once."]
            #[doc = "Pass `false` to count distinct mappings. Both modes return at most 1,000."]
            #[wasm_bindgen(js_name = $js)]
            pub fn $name(&self, count_unique: Option<tsify::Ts<input::BoolInput>>) -> Result<u32, JsValue> {
                let unique = count_unique.map(input::read::<bool>).transpose()?.unwrap_or(true);
                self.0.$configured(unique).map_err(DescriptorReadError::from_rust)
            }

            #[doc = "Count unique target atom sets (`true`) or distinct mappings (`false`)."]
            #[wasm_bindgen(js_name = [<$js WithParams>])]
            pub fn $configured(&self, count_unique: tsify::Ts<input::BoolInput>) -> Result<u32, JsValue> {
                self.$name(Some(count_unique))
            }
        )+}
    }};
}

cosmolkit::for_each_rdkit_fragment_descriptor!(fragment_methods);
