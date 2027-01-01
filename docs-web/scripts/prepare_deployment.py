"""Prepare the final static artifact using the documentation route contract."""

from pathlib import Path
from html import escape, unescape
import re
import shutil
import struct
import sys
from urllib.parse import urljoin, urlsplit, urlunsplit
from urllib.request import Request, urlopen

from flatten_html_routes import flatten_html_routes
from strip_client_runtime import strip_client_runtime
from generate_sitemap import write_sitemap
from route_contract import BASE_URL, PAGES, SOCIAL_IMAGE_SOURCE, redirect_rules
from version_catalog import write_version_assets


def validate_social_image(image):
    if len(image) < 24 or image[:16] != b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR" or struct.unpack(
        ">II", image[16:24]
    ) != (1200, 630):
        raise ValueError("social-card.png must be a 1200 x 630 PNG")


def download_social_image(public):
    request = Request(SOCIAL_IMAGE_SOURCE, headers={"User-Agent": "COSMolKit-Docs-CI/1.0"})
    with urlopen(request, timeout=30) as response:
        if response.status != 200 or response.headers.get_content_type() != "image/png":
            raise ValueError("social image must return HTTP 200 and image/png")
        if urlsplit(response.url).scheme != "https":
            raise ValueError("social image must remain HTTPS after redirects")
        image = response.read()
    validate_social_image(image)
    (public / "social-card.png").write_bytes(image)


def write_route_assets(public):
    write_version_assets(public)
    lines = [
        "# COSMolKit",
        "",
        "> Rust-native cheminformatics and structural biology with Python and JavaScript bindings.",
        "",
        f"- [Documentation]({BASE_URL})",
        "- [Rust API](https://docs.rs/cosmolkit/latest/cosmolkit/)",
        "- [Source code](https://github.com/cosmol-studio/COSMolKit)",
    ]
    for binding, section in (("python", "Python"), ("javascript", "JavaScript and TypeScript"),
                             ("common", "Validation")):
        lines.extend(["", f"## {section}", ""])
        for page in sorted(PAGES, key=lambda p: p.get("order", -1)):
            if page["binding"] != binding or not page["indexable"] or page["path"] == "/":
                continue
            url = urljoin(BASE_URL, page["path"])
            lines.append(f'- [{page["label"]}]({url}): {page["summary"]}')
    (public / "llms.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    rules = redirect_rules(PAGES)
    (public / "_redirects").write_text(
        "# Generated from routes.toml; do not edit.\n" + "".join(
            f"{source} {destination} {status}\n" for source, (destination, status) in sorted(rules.items())
        ), encoding="utf-8")


def rewrite_module_navigation(html, docname):
    """Keep Sphinx module-source navigation on the public documentation routes."""
    routes = {p["docname"]: p["path"] for p in PAGES if "docname" in p}

    def anchor(match):
        def href(attribute):
            value = unescape(attribute[1])
            if value.startswith(("#", "?")) or urlsplit(value).scheme or urlsplit(value).netloc:
                return attribute[0]
            target = urlsplit(urljoin("https://sphinx.invalid/" + docname + ".html", value))
            page = target.path.lstrip("/").removesuffix(".html")
            if page not in routes:
                return attribute[0]
            destination = urlunsplit(("", "", routes[page], target.query, target.fragment))
            return 'href="' + escape(destination, quote=True) + '"'

        return re.sub(r'(?<![\w:-])href="([^"]*)"', href, match[0])

    return re.sub(r"<a\b[^>]*>", anchor, html)


def prepare(public, sphinx):
    docs_web = Path(__file__).resolve().parents[1]
    # Fetch before changing the SSG layout; failures stop artifact preparation.
    download_social_image(public)
    print(f"Flattened {flatten_html_routes(public)} routes")
    print(f"Stripped runtime from {strip_client_runtime(public)} pages")
    shutil.copytree(docs_web / "deployment/public", public, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("social-card.png"))
    for binding in ("python", "javascript"):
        namespace = public / binding
        namespace.mkdir(exist_ok=True)
        assets = ["_static", "_sources", "_images", "_downloads"]
        if binding == "python":
            assets.append("_modules")
        for name in assets:
            if (sphinx / name).is_dir():
                shutil.copytree(sphinx / name, namespace / name, dirs_exist_ok=True)
        if binding == "python" and (sphinx / "_modules").is_dir():
            for source in (sphinx / "_modules").rglob("*.html"):
                relative = source.relative_to(sphinx)
                html = source.read_text(encoding="utf-8")
                (namespace / relative).write_text(
                    rewrite_module_navigation(html, relative.with_suffix("").as_posix()),
                    encoding="utf-8")
        shutil.copyfile(sphinx / "objects.inv", namespace / "objects.inv")
    for name in ("robots.txt", "283f8e40-25ad-4213-b83b-e5c6d3b3c5e0.txt"):
        shutil.copyfile(sphinx / name, public / name)
    write_route_assets(public)
    print(f"Generated sitemap with {write_sitemap(public)} pages")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: prepare_deployment.py PUBLIC_DIR SPHINX_HTML_DIR")
    prepare(Path(sys.argv[1]), Path(sys.argv[2]))
