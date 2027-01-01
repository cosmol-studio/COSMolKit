use dioxus::prelude::*;

pub const MDI_SEARCH: &str = "M9.5 3a6.5 6.5 0 1 0 4.54 11.15L20 20.11 21.41 18.7 15.32 12.6A6.5 6.5 0 0 0 9.5 3Zm0 2a4.5 4.5 0 1 1 0 9 4.5 4.5 0 0 1 0-9Z";

pub const MDI_OPEN_IN_NEW: &str = r#"M14,3V5H17.59L7.76,14.83L9.17,16.24L19,6.41V10H21V3M19,19H5V5H12V3H5C3.89,3 3,3.9 3,5V19A2,2 0,0,0 5,21H19A2,2 0,0,0 21,19V12H19V19Z"#;

#[component]
pub fn MdiIcon(path: &'static str, #[props(default = 24)] size: u32) -> Element {
    rsx! {
        svg {
            width: "{size}",
            height: "{size}",
            view_box: "0 0 24 24",
            fill: "currentColor",
            path { d: "{path}" }
        }
    }
}
