use dioxus::prelude::*;

use crate::{component::Seo, route::Route};

include!(concat!(env!("OUT_DIR"), "/sphinx_docs.rs"));
include!(concat!(env!("OUT_DIR"), "/search_asset.rs"));

#[component]
pub fn Python() -> Element {
    rsx! {
        Seo { title: "Python Cheminformatics Guides and Examples | COSMolKit", description: "Learn to read SMILES and SDF, search molecules, compute descriptors and work with protein structures using the COSMolKit Python package." }
        div { class: "min-h-screen docs-backdrop m-0 pt-[74px]",
            main { role: "main", class: "mx-auto w-full max-w-6xl px-6 py-10 font-sans max-[640px]:px-3.5 max-[640px]:py-7",
                div { class: "border-b border-white/10 pb-7",
                    span { class: "docs-kicker", "PYTHON API" }
                    h1 { class: "mb-3 mt-2 text-[28px] leading-[1.35] font-bold text-white", "Python documentation" }
                    p { class: "m-0 max-w-[760px] text-[15px] leading-6 docs-muted", "Explore Python guides, examples, and the complete COSMolKit API reference." }
                    Link { class: "docs-text-action", to: Route::SearchPage { q: String::new(), fragment: String::new() }, "Search documentation" }
                }
                section { class: "mt-8 grid grid-cols-2 gap-4 max-[760px]:grid-cols-1", aria_label: "Python documentation sections",
                    for route in Route::navigation("python").into_iter().filter(|r| !r.metadata().summary.is_empty()) {
                        PythonCard { title: route.metadata().label, summary: route.metadata().summary, to: route }
                    }
                }
            }
        }
    }
}

#[component]
fn PythonCard(to: Route, title: &'static str, summary: &'static str) -> Element {
    rsx! {
        Link { to,
            class: "group flex flex-col rounded-lg border docs-panel p-5 no-underline transition-colors",
            h2 { class: "m-0 text-lg font-bold text-white", "{title}" }
            p { class: "mt-3 text-[13px] leading-5 docs-muted", "{summary}" }
            div { class: "mt-auto flex items-center justify-between border-t border-white/8 pt-4 text-xs font-semibold docs-link",
                span { "Open section" }
                span { class: "text-base transition-transform group-hover:translate-x-1", ">" }
            }
        }
    }
}

#[component]
fn DocumentationNavigation(
    current: &'static str,
    language: &'static str,
    landing: Route,
) -> Element {
    let pages = Route::navigation(landing.metadata().binding);
    rsx! {
        nav { class: "docs-navigation", aria_label: "{language} documentation",
            Link { class: "docs-sidebar-brand", to: landing,
                span { class: "docs-eyebrow", "COSMOLKIT" }
                span { "{language} documentation" }
            }
            p { class: "docs-nav-label", "USER GUIDE & REFERENCE" }
            for route in pages {
                Link {
                    to: route.clone(),
                    class: if current == route.metadata().docname { "docs-nav-link is-active" } else { "docs-nav-link" },
                    "{route.metadata().label}"
                }
            }
        }
    }
}

macro_rules! sphinx_page {
    ($name:ident, $constant:ident, $source:literal, $title:literal, $binding:literal $(, $parameter:ident)*) => {
        #[component]
        pub fn $name($($parameter: String),*) -> Element {
            $(let _ = &$parameter;)*
            #[cfg(all(target_arch = "wasm32", feature = "web"))]
            super::anchor::use_fragment_scroll();
            let description = sphinx_metadata($source);
            let language = if $binding == "javascript" { "JavaScript" } else { "Python" };
            let landing = if $binding == "javascript" { Route::JavaScript { fragment: String::new() } } else { Route::Python {} };
            let navigation = rsx! {
                DocumentationNavigation { current: $source, language, landing: landing.clone() }
            };
            rsx! {
                Seo { title: $title.to_string(), description, }
                div { class: "min-h-screen docs-backdrop m-0 pt-[74px]",
                    div { class: "docs-layout",
                        a { class: "docs-skip-link", href: "#docs-article", "Skip to content" }
                        aside { class: "docs-sidebar",
                            {navigation.clone()}
                        }
                        details { class: "docs-mobile-navigation",
                            summary { "Browse {language} documentation" }
                            {navigation}
                        }
                        main { role: "main", class: "docs-main", id: "docs-article", tabindex: "-1",
                            div { class: "docs-article-toolbar",
                                Link { to: landing, "{language} documentation" }
                                if !matches!($source, "search" | "genindex") {
                                    a { href: concat!("https://github.com/cosmol-studio/COSMolKit/blob/main/docs/source/", $source, ".rst"), target: "_blank", rel: "noreferrer", "View source ↗" }
                                }
                            }
                            if !sphinx_toc($source).is_empty() {
                                details { class: "docs-mobile-toc",
                                    summary { "On this page" }
                                    nav { class: "docs-toc-tree", aria_label: "On this page", dangerous_inner_html: sphinx_toc($source) }
                                }
                            }
                            article { class: "sphinx-content docs-article",
                                if $source == "search" {
                                    h1 { "Search documentation" }
                                    form { id: "docs-search-form", action: Route::SearchPage { q: String::new(), fragment: String::new() }.path(), method: "get", role: "search",
                                        label { r#for: "docs-query", "Search guides and API reference" }
                                        input { id: "docs-query", name: "q", r#type: "search", placeholder: "Type to search: Molecule, fingerprint, from_smiles…", autocomplete: "off", maxlength: "512" }
                                        button { r#type: "reset", "Clear" }
                                    }
                                    p { id: "docs-search-status", role: "status", aria_live: "polite", "Loading search… If this message remains, reload the page to retry." }
                                    noscript { p { "Enable JavaScript to search, or browse the documentation using the navigation links." } }
                                }
                                div { dangerous_inner_html: $constant }
                            }
                        }
                        if !sphinx_toc($source).is_empty() {
                            aside { class: "docs-toc",
                                p { class: "docs-nav-label", "ON THIS PAGE" }
                                nav { class: "docs-toc-tree", aria_label: "On this page", dangerous_inner_html: sphinx_toc($source) }
                            }
                        }
                    }
                }
                if $source == "search" {
                    SearchScripts {}
                }
            }
        }
    };
}

#[component]
fn SearchScripts() -> Element {
    // wasm-bindgen generates the bindings. This small loader runs only when the
    // search component mounts; module imports and init reuse the loaded engine.
    let loader = format!(
        r#"try {{
            const {{ default: init, mount_search }} = await import("{SEARCH_BINDINGS}");
            await init({{ module_or_path: "{SEARCH_WASM}" }});
            mount_search();
        }} catch (error) {{
            const status = document.getElementById("docs-search-status");
            if (status) status.textContent = "Search could not load. Reload the page to retry.";
            console.error(error);
        }}"#
    );
    rsx! {
        document::Script {
            id: "docs-search-loader", r#type: "module",
            "data-search-bindings": SEARCH_BINDINGS,
            "data-search-wasm": SEARCH_WASM,
            "{loader}"
        }
    }
}

include!(concat!(env!("OUT_DIR"), "/sphinx_pages.rs"));
