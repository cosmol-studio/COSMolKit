use crate::route::Route;
use dioxus::prelude::*;
use serde_json::json;

fn structured_data(route: &Route, title: &str, description: &str) -> String {
    let home = Route::Home {}.canonical();
    let software = format!("{home}#softwareapplication");
    let url = route.canonical();
    let data = if url == home {
        json!({
            "@context": "https://schema.org",
            "@type": "WebSite",
            "name": "COSMolKit",
            "alternateName": "COSMolKit Documentation",
            "url": home,
            "description": description,
            "publisher": {
                "@type": "Organization",
                "name": "COSMol Studio",
                "url": "https://github.com/cosmol-studio"
            },
            "about": {
                "@type": "SoftwareApplication",
                "@id": software,
                "name": "COSMolKit",
                "applicationCategory": "DeveloperApplication",
                "url": home,
                "isBasedOn": {
                    "@type": "SoftwareSourceCode",
                    "codeRepository": "https://github.com/cosmol-studio/COSMolKit",
                    "programmingLanguage": "Rust"
                }
            }
        })
    } else {
        let mut trail = vec![("COSMolKit", home)];
        let landing = match route.metadata().binding {
            "python" => Some(("Python", Route::Python {})),
            "javascript" => Some((
                "JavaScript",
                Route::JavaScript {
                    fragment: String::new(),
                },
            )),
            _ => None,
        };
        if let Some((name, parent)) = landing {
            if parent.path() != route.path() {
                trail.push((name, parent.canonical()));
            }
        }
        trail.push((route.metadata().label, url.clone()));
        let items: Vec<_> = trail.into_iter().enumerate().map(|(i, (name, item))| {
            json!({"@type": "ListItem", "position": i + 1, "name": name, "item": item})
        }).collect();
        let page_type = match route {
            Route::Python {} => "CollectionPage",
            Route::Api { .. } | Route::JavaScriptApi { .. } => "APIReference",
            _ => "TechArticle",
        };
        json!({
            "@context": "https://schema.org",
            "@graph": [
                {
                    "@type": page_type, "name": title, "description": description, "url": url,
                    "about": {"@id": software}, "inLanguage": "en"
                },
                {"@type": "BreadcrumbList", "itemListElement": items}
            ]
        })
    };
    // Script contents are raw text in HTML, including any markup in an authored description.
    data.to_string().replace('<', "\\u003c")
}

#[component]
pub fn Seo(title: String, description: String) -> Element {
    let route = use_route::<Route>();
    let canonical = route.canonical();
    let indexable = route.metadata().indexable;
    let robots = if !indexable {
        "noindex, follow"
    } else {
        "index, follow"
    };
    let image = crate::route::SOCIAL_IMAGE_URL;
    let image_alt = "COSMolKit documentation — Rust, Python and JavaScript";
    rsx! {
        if indexable {
            document::Script { r#type: "application/ld+json", {structured_data(&route, &title, &description)} }
        }
        document::Title { "{title}" }
        document::Meta { name: "description", content: "{description}" }
        document::Link { rel: "canonical", href: "{canonical}" }
        document::Meta { name: "robots", content: robots }
        document::Meta { property: "og:type", content: "website" }
        document::Meta { property: "og:site_name", content: "COSMolKit Documentation" }
        document::Meta { property: "og:title", content: "{title}" }
        document::Meta { property: "og:description", content: "{description}" }
        document::Meta { property: "og:url", content: "{canonical}" }
        document::Meta { property: "og:image", content: image }
        document::Meta { property: "og:image:type", content: "image/png" }
        document::Meta { property: "og:image:width", content: "1200" }
        document::Meta { property: "og:image:height", content: "630" }
        document::Meta { property: "og:image:alt", content: image_alt }
        document::Meta { name: "twitter:card", content: "summary_large_image" }
        document::Meta { name: "twitter:title", content: "{title}" }
        document::Meta { name: "twitter:description", content: "{description}" }
        document::Meta { name: "twitter:image", content: image }
        document::Meta { name: "twitter:image:alt", content: image_alt }
    }
}
