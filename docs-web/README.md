# COSMolKit Documentation Web

This is the Dioxus presentation layer for `https://kit.cosmol.org/`. It renders
Sphinx articles inside the same navigation and footer as the native pages.
The content lives in the shared [`docs/`](../docs/README.md) project, with
separate `source/python/` and `source/javascript/` trees. The
build script invokes Sphinx when the compiled HTML is not available and embeds
the article bodies into the application at build time.

## Styles

`assets/main.css` defines the shared palette and navigation. `assets/docs.css`
styles Sphinx article markup, including syntax highlighting and API members.
The standalone Sphinx theme stays with the standalone build.

Refresh the checked-in Tailwind utilities only when the Rust views change their
utility classes. From the repository root:

```sh
npm install --prefix target/docs-css --no-save tailwindcss@4.1.5 @tailwindcss/cli@4.1.5
(cd target/docs-css && node_modules/.bin/tailwindcss --cwd ../../docs-web/src -o ../assets/tailwind.css)
```

## Routes

- `/` — COSMolKit documentation home
- `/python` — Python documentation landing page
- `/python/...` — Python guides, API reference, search, and indexes
- `/javascript` — JavaScript/WebAssembly getting started
- `/javascript/workflows` — detailed IO, search, drawing, 3D and BIO workflows
- `/javascript/api` — API extracted from the generated TypeScript declarations
- `/benchmarks` — reserved benchmark page
- `/validation` — validation evidence entry point

`routes.toml` is the route contract. Each page declares its component, canonical
path, binding, stable topic, publication status, indexing policy, and optional
Sphinx source, navigation label/order, card summary, and legacy paths. Edit this
manifest to add or move a page; do not maintain route lists in Rust or Python.
Native page bodies still belong in `src/page/`; the shared Sphinx
renderer generates its page wrappers automatically.

The validated contract generates the typed Rust router, Sphinx source mapping,
navigation/cards, topic counterparts, canonical URLs, and indexing policy.
Dioxus obtains SSG pages from that generated router. Deployment preparation
generates `_redirects`; the build embeds the search docname map. The final validator derives
expected pages and sitemap membership from the same contract, then checks the
actual HTML and files independently.

Old `/api`, `/api.html`, and `/api/` URLs redirect directly to `/python/api`
with 301; the same applies to every declared legacy Python path. Canonical
`.html` and slash variants also redirect directly to the clean URL. The layout
keeps `python.html` beside `python/api.html`, with no `python/index.html`.
Sphinx assets and inventories live under `/python/` and `/javascript/`;
Python module-source views stay under `/python/`. The Sphinx
search index is a build input only; search records are embedded in the WASM.

Language switching pairs pages by `(binding, topic)`, not by URL spelling.
A missing or placeholder counterpart links to that language's overview. The
language switch uses native HTML links and CSS, with no click handlers. Shared
pages have no active language and link to each language landing. JavaScript's
getting-started and generated API pages are indexable content. Python and
JavaScript are API bindings, not translations; no cross-language canonical or
`hreflang` is generated.

## Documentation versions

`versions.json` is the manually maintained version catalog. `latest` always
points to `https://kit.cosmol.org/`; the initial archive is `0.3.0` at
`https://c6862989.cosmolkit-docs-web.pages.dev/`. Add an entry only after its
archive is published, keeping `latest` first. No Cargo/package version bump or
automatic GitHub release lookup is involved.

The navbar uses native `<details>`/links and a small standalone module, not
Dioxus hydration. The current site defaults to `latest`; recognized archive
origins show their own version without redirecting. Selecting a version opens
its overview, since older releases may not contain the same topic paths.

Each build embeds its catalog as a no-JavaScript/offline fallback. The module
also fetches **only** `https://kit.cosmol.org/versions.json` with no cache or
credentials, so archives can see newer manually added versions without being
rebuilt. Deployment preparation publishes that JSON and its narrowly scoped
Cloudflare CORS/no-store headers. Failed or pending requests and invalid JSON
leave the embedded menu usable. Catalog labels are text, never injected HTML.

Normal documentation navigation, stylesheets, search assets and the footer's
Documentation link use same-origin relative URLs (`/python/...`, `/assets/...`,
`/`), not latest-domain URLs. The archive therefore keeps serving its own pages
and resources after a new release. Absolute links in the version menu are
intentional; canonical/social metadata is separate from navigation.

Existing immutable deployments do not acquire the selector retroactively.
To give a pre-selector archive the live catalog, backport the selector and
publish that archive, then update its manually maintained snapshot URL. Merely
listing the existing 0.3.0 snapshot makes it selectable from the new site; it
does not modify that already published snapshot.

Validation uses the existing deployment-script suite, including real module
execution through Node's DOM/fetch test boundary when Node is installed:

```sh
.venv/bin/python -m unittest discover -s docs-web/scripts -p 'test_*.py' -v
cargo test --manifest-path docs-web/Cargo.toml --bin cosmolkit-docs-web version_switch
```

## Local development

Python autodoc and JavaScript API extraction share one Sphinx build. JavaScript
signatures come from the full preset's generated public `.d.ts` entry point,
using TypeDoc and sphinx-js; no signatures are copied from the Python API.
The pages are served at `/javascript`, `/javascript/workflows` and `/javascript/api`.

Prepare both bindings before building the documentation:

```sh
uv sync --group dev
cargo install pyo3-introspection --version 0.30.1 --locked
cargo install wasm-pack --version 0.15.1 --locked
uv run --group dev python python/build_stubs.py
npm ci --prefix docs --no-audit --no-fund
wasm-pack build wasm --dev --target web --out-dir ../target/docs-js-package \
    -- --locked --no-default-features --features full
cp wasm/js/index.d.ts target/docs-js-package/
uv run --group dev python -m sphinx --keep-going -E -b html docs/source docs/build/html
cargo check --manifest-path docs-web/Cargo.toml
```

Reuse `target/docs-js-package` for documentation-only edits; generate it again
after changing bindings. This wasm-pack command builds the documentation's
JavaScript package and declarations. Run binding checks separately as described
in [wasm/dev.md](../wasm/dev.md).

With the Dioxus CLI installed, run the web app from this directory:

```sh
python scripts/build_search_bundle.py --install-tools
dx serve --web
```

The search tool installer uses `cargo-binstall` and keeps the matching
`wasm-bindgen-cli` under `target/search-tools`. Its version comes from this
package's `Cargo.toml`; `COSMOLKIT_WASM_BINDGEN` can select an existing matching
binary. The `wasm32-unknown-unknown` Rust target must also be installed.

The production deployment renders static HTML with native Dioxus and uploads
it to Cloudflare Pages. It does not compile the site's browser WASM; only the
independent search engine uses WASM. Pushes to
`main` build and deploy through `.github/workflows/docs-web.yml`, using the
checkout's Python extension and generated WASM declarations. URLs omit `.html` and trailing
slashes; legacy addresses redirect to the canonical pages.

Before rebuilding, the workflow moves any cached `public` directory into the
runner's temporary directory. Compiler caches stay available, while old flat
HTML files cannot conflict with the newly generated SSG routes. Likewise,
local rebuilds should preserve the previous prepared `public` directory
elsewhere before invoking `dx build` again.

From `docs-web/`, generate the static pages without a browser application:

```sh
dx build --release --server --no-default-features --features server --inject-loading-scripts false --locked
../.venv/bin/python scripts/render_static.py target/dx/cosmolkit-docs-web/release/web/server
```

The native renderer runs only during generation and exits afterwards. Deploy
only its `public/` directory, not the native executable.

## SEO deployment artifacts

- `deployment/public/404.html` supplies the Cloudflare Pages error page. It
  includes `noindex` and a link back to the documentation homepage.
- `docs/source/robots.txt` is the shared crawler policy. Sphinx copies
  it into its HTML output, and the workflow copies it to the deployed site root.
- `scripts/generate_sitemap.py` generates the deployed `sitemap.xml` from the
  final Dioxus canonical URLs. Error pages, search/index utility pages,
  benchmark placeholders, pages marked `noindex`, and Sphinx
  source-module pages are excluded. Do not maintain a second static sitemap or
  robots policy in this directory.
- `scripts/extract_sphinx_metadata.py` carries each guide's authored description
  into Dioxus. Utility and placeholder pages have `noindex, follow` metadata.
- `src/component/seo.rs` describes the site and software on the homepage.
  Other indexable pages include their page type and breadcrumb trail as JSON-LD.
- `scripts/prepare_deployment.py` generates `/llms.txt` from the indexable
  routes in `routes.toml`. Update labels and summaries there. The static site
  check compares the documentation links against the sitemap.
- `routes.toml` declares the HTTPS `social_image_source` in Cloudflare object storage.
  During CI, `prepare_deployment.py` downloads the complete PNG into the artifact
  as `/social-card.png`. Open Graph and Twitter reference this site-local image.
  The PNG is included in deployment but excluded from Git. Its editable source is
  `assets/social-card.svg`; regenerate `target/social-card.png` for upload with
  `uv run --no-project --with playwright python docs-web/scripts/render_social_card.py`
  from the repository root (install Playwright Chromium first, or add
  `--channel msedge` to use an installed Edge browser).
  Preparation requires HTTP 200, PNG content type, and 1200 x 630 dimensions;
  download failures stop deployment. `check_ssg_output.py PUBLIC_DIR` checks the
  downloaded image and every page's site-local image URL entirely offline.
- The workflow copies the public IndexNow verification file from the Sphinx
  output to the deployment root. No automatic IndexNow submission is performed.

Search is an optional library target in this same Cargo package, enabled by
`search-engine`; it adds no workspace member or separate package. Rust owns
matching, ranking, a 120 ms input debounce, pagination, history, and DOM updates.
Sphinx content and symbols supply the data through `generate_search_index.py`;
the Sphinx JavaScript search engine is not used. Matching is case-insensitive,
supports partial names and multiple terms, and prioritizes exact API symbols.

`build.rs` builds the library for WASM in a separate `target/search-engine`
directory. The library's build-script branch generates only its index, avoiding
recursive website builds. `wasm-bindgen` automatically generates JavaScript
bindings, and Dioxus packages those bindings and the WASM as hashed assets.
Only the search component includes their module loader. Entering search loads
them once per client session, and later client visits reuse the module and index.
Leaving search releases its DOM references and event listeners.
This works in both `dx serve` and final static HTML without the Dioxus runtime.

Typing updates results without a Search button. Results appear 30 at a time,
with a Show more button, and require no per-result HTML fetch. Query support is
declared in the manifest; Sphinx routes also accept fragment IDs for API-symbol
links. Canonical URLs and the SSG page list contain neither queries nor fragments.

The workflow runs `scripts/check_ssg_output.py` on the prepared artifact to
check titles, descriptions, canonical URLs, indexing policy, homepage structured
data, social cards, shared project links, redirects, sitemap, 404 page, crawler
policy, IndexNow verification, and search dependencies. This is the sole SEO
validation entry point; the old Sphinx-only checker has been removed. Run it
after preparing the output of a fresh SSG build:

```sh
.venv/bin/python docs-web/scripts/prepare_deployment.py docs-web/target/dx/cosmolkit-docs-web/release/web/public docs/build/html
.venv/bin/python docs-web/scripts/check_ssg_output.py docs-web/target/dx/cosmolkit-docs-web/release/web/public
```

For an end-to-end search check against the same final artifact, run:

```sh
uv run --no-project --with playwright python docs-web/scripts/check_search_browser.py docs-web/target/dx/cosmolkit-docs-web/release/web/public
```

With `dx serve --web --port 8080` running, test development mode too:

```sh
uv run --no-project --with playwright python docs-web/scripts/check_search_browser.py --url http://127.0.0.1:8080
```

This requires Playwright Chromium (or `--channel msedge`) and serves the
artifact on localhost. It verifies real form submissions, matching and empty
results, lazy WASM requests, live input, pagination, direct query URLs, clearing, history navigation, re-entering
search, JavaScript errors, result URLs, and binding navigation without contacting
the live site. Its local server exercises emitted redirect rules and verifies
query/fragment retention; this is not a Cloudflare production routing test.

Run the offline deployment regression tests from the repository root with:

```sh
.venv/bin/python -m unittest discover -s docs-web/scripts -p 'test_*.py' -v
cargo test --manifest-path docs-web/Cargo.toml --lib --no-default-features --features search-engine --release --target-dir docs-web/target/search-engine
```
