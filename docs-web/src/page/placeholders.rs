use dioxus::prelude::*;

use crate::{component::Seo, route::Route};

#[component]
pub fn Benchmarks() -> Element {
    const DESCRIPTION: &str = "Reproducible benchmark reports will be published here as browser and native measurements are promoted into the maintained documentation surface.";
    rsx! {
        Seo { title: "Benchmark reports are reserved | COSMolKit", description: DESCRIPTION }
        div { class: "min-h-screen docs-backdrop m-0 pt-[74px]",
            main { role: "main", class: "mx-auto w-full max-w-4xl px-6 py-10 font-sans max-[640px]:px-3.5 max-[640px]:py-7",
                Link { class: "text-[13px] font-semibold docs-link no-underline", to: Route::Home {}, "Back to documentation" }
                span { class: "mt-8 docs-kicker", "BENCHMARKS" }
                h1 { class: "mb-4 mt-3 text-[28px] leading-[1.35] font-bold text-white", "Benchmark reports are reserved" }
                p { class: "max-w-[680px] leading-7 docs-body", "{DESCRIPTION}" }
            }
        }
    }
}

#[component]
pub fn Validation() -> Element {
    rsx! {
        Seo {
            title: "RDKit Compatibility Tests on ChEMBL 37 | COSMolKit",
            description: "Compare COSMolKit with RDKit 2026.09.3 on 5,000 and one million inputs. See which tasks ran, how errors matched and which comparisons timed out.",
        }
        div { class: "min-h-screen docs-backdrop m-0 pt-[74px]",
            main { role: "main", class: "docs-validation mx-auto w-full max-w-4xl px-6 py-10 font-sans max-[640px]:px-3.5 max-[640px]:py-7",
                span { class: "docs-kicker", "Validation" }
                h1 { "How closely does COSMolKit match RDKit?" }
                p { "During the RDKit 2026.09.3 upgrade, COSMolKit matched all comparable results across 93 selected tasks on one million ChEMBL 37 inputs. A separate 5,000-input run covered more tasks and recorded 48 timeouts." }
                h2 { "Comparison results" }
                table {
                    caption { "RDKit 2026.09.3 · Fixed Haswell reference" }
                    thead { tr {
                        th { scope: "col", "Measure" }
                        th { scope: "col", "5,000 inputs" }
                        th { scope: "col", "1 million inputs" }
                    } }
                    tbody {
                        for (measure, small, large) in [
                            ("Tasks compared", "150", "93"),
                            ("Matching values", "6,415,505", "1,178,631,324"),
                            ("Matching errors", "8,230", "1,368,676"),
                            ("Mismatches", "0", "0"),
                            ("Timeouts", "48", "0"),
                            ("Crashes", "0", "0"),
                            ("Undefined results", "0", "0"),
                        ] {
                            tr {
                                th { scope: "row", "{measure}" }
                                td { "{small}" }
                                td { "{large}" }
                            }
                        }
                    }
                }
                p { "A task can compare many values per molecule. The smaller run also included fixed structural biology and regression cases. The million-input run used ten batches of 100,000 and the default profiles for the selected tasks." }
                h2 { "How to interpret the counts" }
                p {
                    "A matching error means both implementations reported the expected failure. Timeouts are unavailable comparisons and count separately. Of the 48 timeouts, 40 occurred during "
                    Link { to: Route::Quickstart { fragment: "conformers-and-force-fields".into() }, "conformer embedding" }
                    " and eight during BRICS or r-BRICS decomposition."
                }
                p {
                    "The reference runs compared non-NaN numeric results exactly. The CoordGen layout tasks are exempt because upstream address ordering can change the coordinates. "
                    a { href: "https://github.com/cosmol-studio/COSMolKit/blob/main/dev/source_provenance/coordgen_3_0_2_known_differences.md", "Read the CoordGen investigation." }
                }
                h2 { "Scope and reproducibility" }
                p {
                    "The million-input run finished on December 3, 2026, using a frozen comparison binary. Later API changes were tested separately. These figures apply to that recorded run and cannot establish parity for every release or feature."
                }
                p {
                    a { href: "https://github.com/cosmol-studio/COSMolKit/blob/main/VALIDATION.md#rdkit-2026093-source-upgrade", "Validation record and binary checksum" }
                    " · "
                    a { href: "https://github.com/cosmol-studio/COSMolKit/blob/main/parity-tests/README.md", "Run the comparisons" }
                    " · "
                    a { href: "https://tools.cosmol.org/rust-cheminformatics-source-porting", "How the Rust port works" }
                }
            }
        }
    }
}
