use dioxus::prelude::*;

use crate::{
    component::{MDI_OPEN_IN_NEW, MDI_SEARCH, MdiIcon, VersionSwitch},
    route::Route,
};

#[component]
pub fn Navbar() -> Element {
    let current = use_route::<Route>();
    let is_javascript = current.metadata().binding == "javascript";

    let links = rsx! {
        Link { to: if is_javascript { Route::JavaScript { fragment: String::new() } } else { Route::Python {} }, "Guides" }
        Link { to: if is_javascript { Route::JavaScriptApi { fragment: String::new() } } else { Route::Api { fragment: String::new() } }, "API reference" }
        Link { to: Route::Validation {}, "Validation" }
        a {
            href: "https://github.com/cosmol-studio/COSMolKit",
            target: "_blank",
            rel: "noreferrer",
            "GitHub"
            MdiIcon { size: 13, path: MDI_OPEN_IN_NEW }
        }
    };

    rsx! {
        header {
            class: "docs-masthead",
            nav {
                class: "docs-masthead-inner",
                aria_label: "Main navigation",
                Link {
                    class: "docs-brand",
                    to: Route::Home {},
                    img { class: "docs-brand-ring", src: crate::LOGO, width: 26, height: 26, alt: "" }
                    "COSMolKit"
                    span { class: "docs-brand-badge", "DOCS" }
                }
                div { class: "docs-language-switch", role: "group", aria_label: "Programming language",
                    for (binding, label, short) in [("python", "Python", "Py"), ("javascript", "JavaScript", "JS")] {
                        {
                            let counterpart = current.counterpart(binding);
                            let missing_topic = counterpart.is_none();
                            let target = counterpart.unwrap_or_else(|| if binding == "python" { Route::Python {} } else { Route::JavaScript { fragment: String::new() } });
                            rsx! { a {
                                class: if current.metadata().binding == binding { "docs-language-option is-active" } else { "docs-language-option" },
                                href: target.path(),
                                aria_current: if current.metadata().binding == binding { Some("page") } else { None },
                                title: if missing_topic { Some("Open this language's documentation overview; this topic is not yet available") } else { None },
                                aria_label: label,
                                span { "{label}" }
                                span { class: "docs-language-short", "{short}" }
                            } }
                        }
                    }
                }
                VersionSwitch {}
                Link { class: "docs-search-link", aria_label: "Search documentation",
                    to: Route::SearchPage { q: String::new(), fragment: String::new() },
                    MdiIcon { path: MDI_SEARCH, size: 20 }
                    span { "Search" }
                }
                div { class: "docs-top-links", {links.clone()} }
                details { class: "docs-menu", "name": "docs-header",
                    summary { aria_label: "Navigation menu",
                        svg { view_box: "0 0 24 24", width: 22, height: 22, fill: "none",
                            stroke: "currentColor", stroke_width: "2", stroke_linecap: "round",
                            path { d: "M3 5h18M3 12h18M3 19h18" }
                        }
                    }
                    div { class: "docs-menu-panel",
                        {links}
                        a { href: "https://docs.rs/cosmolkit/latest/cosmolkit/", "Rust API ↗" }
                    }
                }
            }
        }
        SuspenseBoundary {
            fallback: |_| rsx! {
                main { class: "grid min-h-[calc(100vh-74px)] place-items-center docs-backdrop px-6 pt-[74px] font-sans", span { class: "text-sm font-semibold docs-muted", "Loading documentation" } }
            },
            Outlet::<Route> {}
        }
        footer {
            class: "docs-footer border-t px-6 py-5 font-sans text-xs max-[640px]:px-3.5",
            div {
                class: "mx-auto flex w-full max-w-6xl flex-wrap items-center gap-x-5 gap-y-2",
                span { class: "font-semibold docs-muted", "COSMolKit documentation" }
                nav { class: "cosmolkit-project-links flex flex-wrap gap-x-5 gap-y-2", aria_label: "Project and Rust crates",
                    for (label, href) in [
                        ("GitHub", "https://github.com/cosmol-studio/COSMolKit"),
                        ("Python package", "https://pypi.org/project/cosmolkit/"),
                        ("cosmolkit", "https://crates.io/crates/cosmolkit"),
                        ("cosmolkit-core", "https://crates.io/crates/cosmolkit-core"),
                        ("cosmolkit-inchi", "https://crates.io/crates/cosmolkit-inchi"),
                        ("cosmolkit-ringdecomposer", "https://crates.io/crates/cosmolkit-ringdecomposer"),
                        ("Rust API", "https://docs.rs/cosmolkit/latest/cosmolkit/"),
                        ("Documentation", "/"),
                        ("Web tools", "https://tools.cosmol.org/"),
                        ("Platform", "https://platform.cosmol.net/"),
                    ] {
                        a { class: "no-underline", href, target: "_blank", rel: "noreferrer", "{label}" }
                    }
                }
            }
        }
    }
}
