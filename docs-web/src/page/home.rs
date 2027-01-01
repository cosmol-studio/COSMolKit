use dioxus::prelude::*;

use crate::{
    component::{MDI_SEARCH, MdiIcon, Seo},
    route::Route,
};

#[component]
pub fn Home() -> Element {
    rsx! {
        Seo {
            title: "COSMolKit Documentation | Rust, Python and JavaScript Cheminformatics",
            description: "Build molecular workflows with COSMolKit. Find Python and JavaScript examples, the Rust API and validation results against RDKit.",
        }
        main { role: "main", class: "docs-home",
            section { class: "docs-intro", aria_label: "Documentation overview",
                img { class: "docs-structure", src: asset!("/assets/6e6w.webp"), alt: "", width: 1320, height: 1040 }
                div { class: "docs-intro-copy",
                    p { class: "docs-kicker", "Documentation" }
                    h1 { "COSMol" span { "Kit" } }
                    p { class: "docs-intro-description",
                        "A Rust-native toolkit for cheminformatics and structural biology, with Python and JavaScript bindings."
                    }
                    form { class: "docs-home-search", role: "search", method: "get",
                        action: Route::SearchPage { q: String::new(), fragment: String::new() }.path(),
                        MdiIcon { path: MDI_SEARCH, size: 21 }
                        input { name: "q", r#type: "search", aria_label: "Search documentation", placeholder: "Search the docs", maxlength: "512", required: true }
                        button { class: "docs-button", r#type: "submit", "Search" }
                    }
                    div { class: "docs-intro-actions",
                        Link { to: Route::Quickstart { fragment: String::new() }, "Python" span { " quick start" } " →" }
                        Link { to: Route::JavaScript { fragment: String::new() }, "JavaScript" span { " quick start" } " →" }
                        a { href: "https://docs.rs/cosmolkit/latest/cosmolkit/", "Rust API ↗" }
                    }
                }
            }
            section { class: "docs-guide-section", aria_label: "Explore the documentation",
                div { class: "docs-section-heading",
                    h2 { "Python guides" }
                    Link { class: "docs-text-action", to: Route::JavaScriptWorkflows { fragment: String::new() }, "JavaScript workflows →" }
                }
                div { class: "docs-topic-grid",
                    TopicGroup { number: "01", title: "Molecules & data",
                        TopicLink { title: "Install COSMolKit", to: Route::Quickstart { fragment: "installation".into() } }
                        TopicLink { title: "Molecule values", to: Route::Molecule { fragment: String::new() } }
                        TopicLink { title: "File I/O and arrays", to: Route::Io { fragment: String::new() } }
                        TopicLink { title: "Batch workflows", to: Route::Batch { fragment: String::new() } }
                    }
                    TopicGroup { number: "02", title: "Chemical workflows",
                        TopicLink { title: "Fingerprints", to: Route::Fingerprints { fragment: String::new() } }
                        TopicLink { title: "Molecular descriptors", to: Route::Descriptors { fragment: String::new() } }
                        TopicLink { title: "Maximum common substructure", to: Route::Mcs { fragment: String::new() } }
                        TopicLink { title: "Reactions", to: Route::Reaction { fragment: String::new() } }
                    }
                    TopicGroup { number: "03", title: "Structures & 3D",
                        TopicLink { title: "Generate conformers", to: Route::Quickstart { fragment: "conformers-and-force-fields".into() } }
                        TopicLink { title: "Force fields", to: Route::Forcefields { fragment: String::new() } }
                        TopicLink { title: "Protein structures", to: Route::Protein { fragment: String::new() } }
                        TopicLink { title: "Drawing and coordinates", to: Route::Quickstart { fragment: "drawing-coordinates-and-files".into() } }
                    }
                }
                nav { class: "docs-references", aria_label: "Reference",
                    strong { "Reference" }
                    Link { to: Route::Api { fragment: String::new() }, "Python API" }
                    Link { to: Route::JavaScriptApi { fragment: String::new() }, "JavaScript API" }
                    Link { to: Route::Genindex { fragment: String::new() }, "Python index" }
                    Link { to: Route::JavaScriptGenindex { fragment: String::new() }, "JavaScript index" }
                    Link { to: Route::Validation {}, "Validation" }
                }
            }
            section { class: "docs-related", aria_label: "Related COSMolKit websites",
                h2 { "Explore COSMol Ecosystem" }
                div { class: "docs-related-grid",
                    a { href: "https://tools.cosmol.org/tools", target: "_blank", rel: "noreferrer",
                        h3 { "Web tools ↗" }
                        p { "Convert molecular files and draw structures in your browser." }
                    }
                    a { href: "https://platform.cosmol.net/", target: "_blank", rel: "noopener",
                        h3 { "COSMol Platform ↗" }
                        p { "Online protein–ligand docking powered by COSMolKit." }
                    }
                    a { href: "https://tools.cosmol.org/blog", target: "_blank", rel: "noreferrer",
                        h3 { "Blog ↗" }
                        p { "Read about chemistry algorithms and how COSMolKit implements them." }
                    }
                }
            }
            section { class: "docs-related", aria_labelledby: "projects-using-cosmolkit",
                h2 { id: "projects-using-cosmolkit", "Projects using COSMolKit" }
                div { class: "docs-related-grid docs-projects",
                    a { href: "https://github.com/Ameyanagi/ReShiki", target: "_blank", rel: "noopener",
                        h3 { "ReShiki ↗" }
                        p { "ReShiki generates 3D conformers with ETKDGv3 and optimizes their geometry with MMFF or UFF." }
                    }
                    a { href: "https://github.com/SergeiNikolenko/Burette", target: "_blank", rel: "noopener",
                        h3 { "Burette ↗" }
                        p { "Burette’s Molecular Frame editor exports SMILES and assigns CIP labels to atoms and bonds." }
                    }
                }
            }
        }
    }
}

#[component]
fn TopicGroup(number: &'static str, title: &'static str, children: Element) -> Element {
    rsx! {
        div { class: "docs-topic-group",
            h3 { span { class: "docs-topic-number", "{number}" } "{title}" }
            div { class: "docs-topic-links", {children} }
        }
    }
}

#[component]
fn TopicLink(title: &'static str, to: Route) -> Element {
    rsx! {
        Link { class: "docs-topic-link", to, "{title}", span { aria_hidden: "true", "→" } }
    }
}
