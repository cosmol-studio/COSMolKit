![COSMolKit — Rust-native cheminformatics for Rust, Python and JavaScript](https://obj.cosmol.net/cosmol/readme/cosmolkit.png)

# COSMolKit for JavaScript and TypeScript

WebAssembly bindings to the public Rust API, with generated TypeScript declarations.

```bash
npm install @cosmol-studio/cosmolkit
```

```typescript
import { molFromSmiles } from "@cosmol-studio/cosmolkit";

const mol = molFromSmiles("CCO");
console.log(mol.toSmiles());
console.log(mol.numAtoms);
mol.free();
```

Use the full package above or select a smaller
[feature package](https://kit.cosmol.org/javascript/).
Importing the package initializes WASM automatically in browsers and Node.js.
Native objects retain Rust ownership and copy-on-write behavior.
Params accept typed options or parameter instances; invalid inputs throw typed errors.

Charge parent normally disconnects metals before choosing a fragment and neutralizing it.
With `skipStandardize: true`, sodium in this example stays attached until the final cleanup:

```typescript
import { molFromSmiles } from "@cosmol-studio/cosmolkit";

const salt = molFromSmiles("CO[Na]");
const parent = salt.withChargeParent();
const lateCut = salt.withChargeParent({ skipStandardize: true });
console.log(parent.toSmiles());  // CO
console.log(lateCut.toSmiles()); // C[O-].[Na+]
lateCut.free();
parent.free();
salt.free();
```

Choose CoordGen explicitly for a stored 2D layout; the default remains RDKit:

```typescript
import { molFromSmiles, Coordinate2DBackend, Coordinate2DParams, CoordGenParams } from "@cosmol-studio/cosmolkit";

const source = molFromSmiles("CCO");
const coordgen = new CoordGenParams();
const options = new Coordinate2DParams({
  backend: Coordinate2DBackend.CoordGen,
  coordgen,
});
const drawn = source.with2dCoordinates(options);
drawn.free();
options.free();
coordgen.free();
source.free();
```

`forceRdkit` takes priority over backend selection. `coordgenTemplate()` captures
an immutable template from exactly one stored coordinate set; use
`CoordGenTemplateSelection.twoD(id)` or `.threeD(id)` for an explicit dimension
and conformer ID. Three-dimensional templates supply x/y to this adapter.
`CoordGenTemplate.fromQueryGraph(query, selection)` captures an existing query
graph with stored coordinates, retaining its atom and bond predicates.

[API and examples](https://kit.cosmol.org/javascript/api) ·
[Build and development](https://github.com/cosmol-studio/COSMolKit/blob/main/wasm/dev.md) · [Binding contract](https://github.com/cosmol-studio/COSMolKit/blob/main/wasm/BINDING_CONTRACT.md)

## COSMol Ecosystem

Explore [COSMol Viewer](https://github.com/cosmol-studio/COSMol-viewer) for 3D molecular visualization,
[COSMol](https://github.com/cosmol-studio/COSMol) for protein–ligand docking and virtual screening,
and [COSMol Platform](https://platform.cosmol.net/) for online docking powered by COSMolKit.
