# /// script
# requires-python = ">=3.11"
# dependencies = ["cosmolkit==0.7.0rc1", "cosmol-viewer==0.7.0rc1", "playwright==1.63.0"]
# ///
"""Render the COSMolKit banner from the COSMol Studio 6E6W example.

The wordmark and input structures come from COSMol-burn2.0/assets/official_banner.
The ligand is COSMol's top-ranked blind docking pose (seed 43, 40 poses).
"""

import os
from base64 import b64encode
from pathlib import Path
from string import Template

import cosmolkit as ck
from cosmol_viewer import Cartoon, MoleculeColors, Scene, StickStyle
from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parents[2] / "target" / "banner"


def render_layer(structure, style) -> str:
    # Use the same orthographic camera for both layers so the entire ligand
    # stays visible in front of the ribbon without moving any atoms.
    scene = Scene()
    scene.set_camera_view(
        azimuth=160, elevation=-75, distance=62, fov=20,
        target=[-23.0549584619618, 17.923943296577175, 135.80925841809918],
    )
    scene.set_orthographic(True, height=25.70037776)
    scene.set_transparent_background(True)
    scene.set_background_color("#111532")
    scene.set_lighting(1, 0, 0, color="#ffffff")
    scene.set("structure", structure, style)
    png = scene.to_png(width=1800, height=1800)
    return "data:image/png;base64," + b64encode(png).decode("ascii")


def banner() -> str:
    protein = ck.Protein.from_pdb((HERE / "6e6w_protein.pdb").read_text())
    ligand = ck.Molecule.from_sdf((HERE / "6e6w_ligand.sdf").read_text())
    ribbon = Cartoon().color("#303565").silhouettes("#0b1031", 3.5)
    colors = MoleculeColors({"C": "#ae99ff", "N": "#39ceff", "O": "#ff8261", "S": "#ffc561"})
    sticks = StickStyle().colors(colors).scale(1.57).show_bond_order(False).silhouettes("#090e2e", 6)
    template = Template((HERE / "banner.svg.in").read_text())
    return template.substitute(
        protein=render_layer(protein, ribbon),
        ligand=render_layer(ligand, sticks),
    )


def main() -> None:
    os.environ.setdefault("LIBGL_ALWAYS_SOFTWARE", "1")
    os.environ.setdefault("EGL_PLATFORM", "surfaceless")
    OUTPUT.mkdir(exist_ok=True, parents=True)
    svg = banner()
    (OUTPUT / "cosmolkit.svg").write_text(svg)
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=os.getenv("CHROME_BIN"))
        page = browser.new_page(viewport={"width": 3200, "height": 1040})
        data = b64encode(svg.encode()).decode("ascii")
        page.set_content(f'<body style="margin:0"><img src="data:image/svg+xml;base64,{data}">')
        page.locator("img").evaluate("image => image.decode()")
        page.screenshot(path=OUTPUT / "cosmolkit.png")
        browser.close()
    print(f"Saved cosmolkit.svg and cosmolkit.png in {OUTPUT}")


if __name__ == "__main__":
    main()
