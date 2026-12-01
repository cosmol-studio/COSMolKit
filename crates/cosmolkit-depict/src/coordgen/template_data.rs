//! Embedded CoordGen 3.0.2 templates, BSD-3-Clause; see LICENSE.
use super::graph::{ComponentIndex, Graph};
use super::maths::Point;

pub(super) struct Template {
    pub graph: Graph,
    pub component: ComponentIndex,
}

fn add_atoms(graph: &mut Graph, component: ComponentIndex, atoms: &[(i32, f32, f32)]) {
    // CoordGen✔️✔️: template <typename T>
    // CoordGen✔️✔️: void add_atoms(sketcherMinimizerMolecule* molecule, const T& atoms)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (const auto& a: atoms) {
    // CoordGen✔️✔️:         auto atom = molecule->addNewAtom();
    // CoordGen✔️✔️:         atom->setAtomicNumber(std::get<0>(a));
    // CoordGen✔️✔️:         atom->setCoordinates(sketcherMinimizerPointF(std::get<1>(a), std::get<2>(a)));
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: exact source order and rounded setter; cost: O(atoms) appends.
    for &(number, x, y) in atoms {
        let atom = graph.add_atom(component);
        graph.atoms[atom.0].atomic_number = number;
        graph.atoms[atom.0].set_coordinates(Point::new(x, y));
    }
}

fn add_bonds(graph: &mut Graph, component: ComponentIndex, bonds: &[[usize; 3]]) {
    // CoordGen✔️✔️: template <typename T>
    // CoordGen✔️✔️: void add_bonds(sketcherMinimizerMolecule* molecule, const T& bonds)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (const auto& b: bonds) {
    // CoordGen✔️✔️:         auto* from_atom = molecule->getAtoms().at(b[0]);
    // CoordGen✔️✔️:         auto* to_atom = molecule->getAtoms().at(b[1]);
    // CoordGen✔️✔️:         auto bond = molecule->addNewBond(from_atom, to_atom);
    // CoordGen✔️✔️:         bond->setBondOrder(b[2]);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: exact source endpoint lookup/order; cost: O(bonds) appends.
    for &[start, end, order] in bonds {
        let start = graph.components[component.0].atoms[start];
        let end = graph.components[component.0].atoms[end];
        let bond = graph.add_bond(component, start, end);
        graph.bonds[bond.0].order = order as i32;
    }
}

pub(super) fn coordgen_templates() -> Vec<Template> {
    // CoordGen✔️✔️: std::vector<sketcherMinimizerMolecule*> coordgen_templates()
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerMolecule*> molecules(82);
    // CoordGen✔️✔️:     size_t i = 0;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 36> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 5.4331f, -5.9998f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.1959f, -5.2856f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.1959f, -3.857f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 5.4331f, -3.1427f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 6.6703f, -3.857f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 6.6703f, -5.2856f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2084f, -6.993f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9704f, -7.7058f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9686f, -9.1343f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.205f, -9.8501f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.443f, -9.1373f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.4447f, -7.7087f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0072f, -7.7056f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2451f, -6.9926f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4815f, -7.7081f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.48f, -9.1367f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2421f, -9.8497f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0057f, -9.1341f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.4698f, -5.9991f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2326f, -5.2849f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2325f, -3.8563f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.4697f, -3.142f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.7069f, -3.8562f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.7069f, -5.2848f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4796f, -0.0045f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4813f, -1.4331f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2449f, -2.1488f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0069f, -1.436f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0052f, -0.0074f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2416f, 0.7083f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2084f, -2.1492f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9705f, -1.4362f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9691f, -0.0076f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2055f, 0.7079f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.4434f, -0.0051f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.4449f, -1.4337f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 42> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 2 },
    // CoordGen✔️✔️:             { 0, 11, 1 },
    // CoordGen✔️✔️:             { 1, 2, 2 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 2 },
    // CoordGen✔️✔️:             { 3, 35, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 11, 2 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 17, 1 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 17, 2 },
    // CoordGen✔️✔️:             { 13, 14, 2 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 18, 1 },
    // CoordGen✔️✔️:             { 15, 16, 2 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 18, 23, 2 },
    // CoordGen✔️✔️:             { 19, 20, 2 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 2 },
    // CoordGen✔️✔️:             { 21, 25, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 24, 29, 2 },
    // CoordGen✔️✔️:             { 25, 26, 2 },
    // CoordGen✔️✔️:             { 26, 27, 1 },
    // CoordGen✔️✔️:             { 27, 28, 2 },
    // CoordGen✔️✔️:             { 28, 29, 1 },
    // CoordGen✔️✔️:             { 28, 32, 1 },
    // CoordGen✔️✔️:             { 30, 31, 1 },
    // CoordGen✔️✔️:             { 30, 35, 2 },
    // CoordGen✔️✔️:             { 31, 32, 2 },
    // CoordGen✔️✔️:             { 32, 33, 1 },
    // CoordGen✔️✔️:             { 33, 34, 2 },
    // CoordGen✔️✔️:             { 34, 35, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 20> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.1782f, 2.1898f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.7726f, 1.6177f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.5745f, 0.8169f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.7818f, 0.5881f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.1874f, 1.1601f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.3855f, 1.9609f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -6.2055f, 3.0143f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.4297f, 3.2951f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.791f, 2.533f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8805f, 2.6283f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -4.2474f, 0.6956f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8135f, -0.1347f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.6968f, -0.0689f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.1131f, 2.2969f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8996f, 1.5f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1027f, 1.2865f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8892f, 0.4896f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0923f, 0.2761f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4004f, -0.5109f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1037f, 0.5426f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 0, 6, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 4, 10, 1 },
    // CoordGen✔️✔️:             { 5, 8, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 13, 2 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 18, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 2 },
    // CoordGen✔️✔️:             { 17, 19, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 23> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5614f, 2.2242f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5614f, 1.3992f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.153f, 0.9867f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8675f, 1.3992f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8675f, 2.2242f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.153f, 2.6367f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.153f, 3.4617f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8675f, 3.8742f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.582f, 2.6367f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.582f, 3.4617f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.2964f, 3.8742f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.2964f, 4.6992f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.582f, 5.1117f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8675f, 4.6992f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.153f, 5.1117f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5614f, 4.6992f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5614f, 3.8742f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2759f, 3.4617f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2759f, 2.6367f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9904f, 3.8742f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.7049f, 3.4617f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.7049f, 2.6367f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9904f, 2.2242f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 25> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 18, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 17, 19, 1 },
    // CoordGen✔️✔️:             { 18, 22, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 25> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6638f, -1.7467f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6638f, -2.5717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8388f, -2.5717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4263f, -3.2862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3987f, -3.2862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.769f, -4.0234f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.592f, -4.0809f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0613f, -3.4024f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8112f, -2.5717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7171f, -2.6526f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1296f, -1.9381f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7171f, -1.2237f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8921f, -1.2237f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4796f, -0.5092f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2349f, -0.0967f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2349f, 0.7283f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9494f, 1.1408f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6638f, 0.7283f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6638f, -0.0967f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.3783f, -0.5092f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.3783f, -1.3342f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.0928f, -0.0967f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8072f, -0.5092f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8072f, -1.3342f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.0928f, -1.7467f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 27> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 20, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 19, 21, 1 },
    // CoordGen✔️✔️:             { 20, 24, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 27> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0716f, -7.5625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0716f, -8.3875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7861f, -8.8f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5005f, -8.3875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.215f, -8.8f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.215f, -9.625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9295f, -10.0375f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.6439f, -9.625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9295f, -8.3875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.6439f, -8.8f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.3584f, -8.3875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.3584f, -7.5625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.6439f, -7.15f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.6439f, -6.325f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9295f, -5.9125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9295f, -5.0875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.215f, -4.675f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5005f, -5.0875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5005f, -5.9125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7861f, -6.325f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0716f, -5.9125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6429f, -6.325f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6429f, -7.15f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3574f, -5.9125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0718f, -6.325f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0718f, -7.15f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3574f, -7.5625f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 29> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 22, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 2 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 21, 23, 1 },
    // CoordGen✔️✔️:             { 22, 26, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 24> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1593f, 7.9068f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7468f, 7.1923f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9218f, 7.1923f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5093f, 6.4778f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3157f, 6.4778f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7282f, 5.7633f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5532f, 5.7633f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9657f, 6.4778f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7282f, 7.1923f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5532f, 7.1923f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9657f, 7.9068f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5532f, 8.6086f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7282f, 8.6086f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3157f, 9.3231f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5093f, 9.3231f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9218f, 10.0375f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7468f, 10.0375f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1593f, 9.3231f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9295f, 9.0274f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9295f, 8.2024f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.6439f, 9.4399f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.3584f, 9.0274f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.3584f, 8.2024f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.6439f, 7.7899f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 26> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 19, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 18, 20, 1 },
    // CoordGen✔️✔️:             { 19, 23, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 27> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -0.2063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -2.2688f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0f, -2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -2.2688f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8579f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8579f, -0.2063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, 2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8579f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8579f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, 1.0312f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 29> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 22, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 21, 23, 1 },
    // CoordGen✔️✔️:             { 22, 26, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 26> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -0.5914f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7144f, -0.1789f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0f, -0.5914f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7144f, -0.1789f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -0.5914f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -1.4164f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1433f, -1.8288f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8578f, -1.4164f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1433f, -0.1789f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8578f, -0.5914f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.5723f, -0.1789f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.5723f, 0.6461f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8452f, 1.0586f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5495f, 1.8288f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7245f, 1.8288f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 1.0586f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7144f, 0.6461f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0f, 1.0586f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7144f, 0.6461f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 1.0586f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, 0.6461f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, -0.1789f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8578f, 1.0586f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.5723f, 0.6461f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.5723f, -0.1789f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8578f, -0.5914f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 28> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 21, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 20, 22, 1 },
    // CoordGen✔️✔️:             { 21, 25, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 34> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7496f, -1.3082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.464f, -1.7207f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1785f, -1.3082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1785f, -0.4832f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.893f, -0.0707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.893f, 0.7543f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1785f, 1.1668f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.464f, 0.7543f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -0.6482f, 0.8767f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.464f, -0.0707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.7496f, -0.4832f),
    // CoordGen✔️✔️:             tuple<int, float, float>(13, 0.5871f, 0.1009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.7496f, 1.5504f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.464f, 1.9629f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.464f, 2.7879f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7496f, 3.2004f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0351f, 2.7879f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0351f, 1.9629f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1785f, 3.2004f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.893f, 2.7879f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.893f, 1.9629f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1785f, 1.5504f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.8765f, 0.7827f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.5328f, -1.3568f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1782f, -1.8707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9459f, -1.5687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.7612f, -0.7646f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5913f, -2.0826f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4689f, -2.8985f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7012f, -3.2004f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0558f, -2.6865f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2881f, -2.9885f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3573f, -2.4746f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.235f, -1.6587f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 42> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 10, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 9, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 11, 1 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 11, 22, 1 },
    // CoordGen✔️✔️:             { 11, 23, 1 },
    // CoordGen✔️✔️:             { 11, 26, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 12, 17, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 13, 21, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 14, 18, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 2 },
    // CoordGen✔️✔️:             { 18, 19, 2 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 2 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 23, 24, 2 },
    // CoordGen✔️✔️:             { 23, 33, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 24, 30, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 },
    // CoordGen✔️✔️:             { 25, 27, 2 },
    // CoordGen✔️✔️:             { 27, 28, 1 },
    // CoordGen✔️✔️:             { 28, 29, 2 },
    // CoordGen✔️✔️:             { 29, 30, 1 },
    // CoordGen✔️✔️:             { 30, 31, 2 },
    // CoordGen✔️✔️:             { 31, 32, 1 },
    // CoordGen✔️✔️:             { 32, 33, 2 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 22> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1593f, 3.0569f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8597f, 2.621f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8597f, 1.796f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.581f, 2.6926f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6628f, 1.8717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0827f, 1.5185f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3415f, 1.4026f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2746f, 0.5804f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.8093f, -0.0488f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5319f, -0.8258f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7203f, -0.9739f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2512f, -1.6526f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5596f, -1.5001f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.097f, -2.126f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8237f, -2.9044f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0129f, -3.0569f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5245f, -2.431f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7757f, -1.6569f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3801f, -0.933f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8093f, -0.2284f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3402f, 0.4503f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4884f, 1.2619f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 24> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 5, 2 },
    // CoordGen✔️✔️:             { 2, 21, 1 },
    // CoordGen✔️✔️:             { 3, 4, 2 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 11, 16, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 2 },
    // CoordGen✔️✔️:             { 13, 17, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 2 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 22> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.7145f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.4289f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.0f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -0.4125f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 24> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 21, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 16, 18, 1 },
    // CoordGen✔️✔️:             { 17, 21, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 19> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2062f, 1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2063f, 1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.0313f, 1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0312f, 1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4437f, 1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2687f, 1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.6812f, 0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2687f, -0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4437f, -0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0312f, -1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.2062f, -1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2063f, -1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0313f, -1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4438f, -1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0313f, -0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4438f, 0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.2688f, -1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.6812f, -0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.2688f, 0.3572f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 20> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 15, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 2 },
    // CoordGen✔️✔️:             { 13, 16, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 18, 2 },
    // CoordGen✔️✔️:             { 16, 17, 2 },
    // CoordGen✔️✔️:             { 17, 18, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 12> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.2594f, -2.751f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 3.2304f, -1.7031f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.9479f, -2.3215f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6005f, -1.1462f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5154f, -2.8288f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5255f, -1.8186f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3803f, -0.3684f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9054f, -2.1883f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.2752f, -3.5682f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2651f, -4.5784f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8852f, -4.2087f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 14> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 3, 1 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 2, 4, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 3, 5, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 11, 1 },
    // CoordGen✔️✔️:             { 5, 8, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 22> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -17.6528f, -2.5809f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.8634f, -2.422f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.2566f, -0.9952f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.6642f, -0.3065f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.3058f, -3.061f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.37f, -1.8602f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -14.1606f, -1.6244f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.9248f, -0.8338f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -14.684f, -0.5109f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.7895f, -3.7293f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -14.5153f, -4.1216f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -15.3394f, -4.1601f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.0986f, -3.8372f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.6425f, -3.2169f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.3003f, -1.819f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -15.5081f, -0.5494f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.1342f, -1.0697f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -18.4792f, -2.3085f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -17.336f, 0.0706f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -18.9447f, -1.6662f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -18.8636f, -0.722f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -18.2199f, -0.0178f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 24> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 17, 1 },
    // CoordGen✔️✔️:             { 1, 13, 1 },
    // CoordGen✔️✔️:             { 1, 14, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 15, 1 },
    // CoordGen✔️✔️:             { 2, 14, 1 },
    // CoordGen✔️✔️:             { 3, 18, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 5, 16, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 16, 1 },
    // CoordGen✔️✔️:             { 8, 15, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 17, 19, 1 },
    // CoordGen✔️✔️:             { 18, 21, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 21> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -18.3739f, -2.0722f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -17.6823f, -2.522f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.8634f, -2.422f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.2566f, -0.9952f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.7526f, -0.336f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -17.5564f, -0.1498f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -18.2917f, -0.5239f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -18.6146f, -1.2831f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.3058f, -3.061f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.37f, -1.8602f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -14.1606f, -1.6244f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.9248f, -0.8338f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -14.684f, -0.5109f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.7895f, -3.7293f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -14.5153f, -4.1216f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -15.3394f, -4.1601f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.0986f, -3.8372f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.6425f, -3.2169f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -16.3003f, -1.819f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -15.5081f, -0.5494f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -13.1342f, -1.0697f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 23> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 7, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 17, 1 },
    // CoordGen✔️✔️:             { 2, 18, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 19, 1 },
    // CoordGen✔️✔️:             { 3, 18, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 8, 13, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 20, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 11, 20, 1 },
    // CoordGen✔️✔️:             { 12, 19, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 17> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0218f, 0.7835f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8205f, -0.0165f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.027f, -0.2422f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4348f, 0.3321f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6361f, 1.1322f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4296f, 1.3579f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3884f, 0.2763f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6958f, 1.0419f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0626f, 1.5709f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8977f, -0.3727f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7144f, -0.2561f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0218f, 0.5095f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5125f, 1.1585f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0777f, -1.0657f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5897f, -0.5237f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3591f, -1.3159f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4255f, -1.5709f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 20> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 13, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 9, 1 },
    // CoordGen✔️✔️:             { 6, 14, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 13, 16, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 15> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1864f, 1.0359f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3703f, 1.157f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3265f, 0.7153f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0851f, 0.0004f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.3283f, -0.7136f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1515f, 0.7164f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5649f, 0.0024f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1533f, -0.7126f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7248f, 0.4108f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7238f, -0.4142f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1838f, -1.0379f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3674f, -1.157f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5081f, -0.6701f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9938f, -0.0033f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.5097f, 0.6648f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 17> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 8, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 5, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 4, 11, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 8, 9, 2 },
    // CoordGen✔️✔️:             { 8, 14, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 12, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 21> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2278f, -1.8009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, -0.2334f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, 0.5916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7433f, 1.0041f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, 0.2896f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -0.5354f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1599f, 1.5875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.3735f, 2.3842f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1703f, 2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7536f, 2.0144f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5401f, 1.2176f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8702f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5846f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5846f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8702f, -2.5978f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 24> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 0, 20, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 1, 17, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 7, 1 },
    // CoordGen✔️✔️:             { 6, 11, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 12, 1 },
    // CoordGen✔️✔️:             { 9, 16, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 28> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9876f, -2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7021f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7021f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9876f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8703f, -0.4804f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5846f, -0.8929f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5846f, -1.7178f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2278f, -1.8009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, -0.2334f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, 0.5916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7433f, 1.0041f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, 0.2896f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -0.5354f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1599f, 1.5875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.3735f, 2.3842f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1703f, 2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7536f, 2.0144f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5401f, 1.2176f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8702f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5846f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5846f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8702f, -2.5978f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 33> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 0, 27, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 1, 24, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 13, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 14, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 13, 18, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 16, 23, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 },
    // CoordGen✔️✔️:             { 26, 27, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 23> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9876f, -2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7021f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7021f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9876f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8703f, -0.4804f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5846f, -0.8929f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5846f, -1.7178f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2278f, -1.8009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, -0.2334f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, 0.5916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7433f, 1.0041f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, 0.2896f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -0.5354f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8702f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5846f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5846f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8702f, -2.5978f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 27> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 0, 22, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 1, 19, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 13, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 14, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 13, 18, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 19> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2731f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4413f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9876f, -2.5978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7021f, -2.1853f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7021f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9876f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8703f, -0.4804f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5846f, -0.8929f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5846f, -1.7178f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2278f, -1.8009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, -0.2334f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0288f, 0.5916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7433f, 1.0041f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, 0.2896f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1557f, -0.5354f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 13, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 14, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 13, 18, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 16> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6619f, 0.54f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6619f, -0.285f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8772f, -0.54f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3923f, 0.1275f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8772f, 0.7949f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3923f, -1.2074f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3923f, -0.9525f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3923f, -0.1275f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1769f, -1.2074f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6619f, -0.54f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1769f, 0.1275f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8772f, 0.54f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3923f, 1.2074f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3923f, 0.9525f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1911f, 0.3691f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0803f, -0.3264f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 20> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 4, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 5, 1 },
    // CoordGen✔️✔️:             { 2, 15, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 3, 13, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 8, 1 },
    // CoordGen✔️✔️:             { 7, 10, 1 },
    // CoordGen✔️✔️:             { 7, 11, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 33> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.9621f, -4.7103f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.9621f, -6.1389f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 5.9212f, -3.5981f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.6968f, -6.9449f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.3169f, -6.32f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9365f, -6.9621f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4126f, -6.3711f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9385f, -6.8286f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.0544f, -5.8603f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.3986f, -4.4171f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.285f, -2.4894f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.1939f, -0.9591f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.7605f, -3.8655f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -4.2857f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7143f, -1.2372f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -2.4745f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1429f, -1.2372f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4286f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7143f, 1.2372f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1429f, -1.2372f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.3274f, 1.1101f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.6611f, 0.5983f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 3.5865f, -0.8284f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4286f, -2.4745f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8571f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1429f, 1.2372f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 5.9721f, -2.0675f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 5.041f, -1.2002f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 5.143f, 0.1264f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2728f, 2.5959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4286f, 3.4356f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5843f, 2.5959f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 37> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 3, 1 },
    // CoordGen✔️✔️:             { 2, 27, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 2 },
    // CoordGen✔️✔️:             { 9, 12, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 12, 2 },
    // CoordGen✔️✔️:             { 11, 13, 1 },
    // CoordGen✔️✔️:             { 13, 25, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 16, 2 },
    // CoordGen✔️✔️:             { 14, 17, 1 },
    // CoordGen✔️✔️:             { 15, 24, 2 },
    // CoordGen✔️✔️:             { 16, 18, 1 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 17, 25, 1 },
    // CoordGen✔️✔️:             { 18, 20, 2 },
    // CoordGen✔️✔️:             { 18, 21, 1 },
    // CoordGen✔️✔️:             { 19, 30, 1 },
    // CoordGen✔️✔️:             { 19, 26, 1 },
    // CoordGen✔️✔️:             { 20, 23, 1 },
    // CoordGen✔️✔️:             { 20, 24, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 22, 29, 1 },
    // CoordGen✔️✔️:             { 25, 26, 2 },
    // CoordGen✔️✔️:             { 26, 32, 1 },
    // CoordGen✔️✔️:             { 27, 28, 2 },
    // CoordGen✔️✔️:             { 28, 29, 1 },
    // CoordGen✔️✔️:             { 30, 31, 1 },
    // CoordGen✔️✔️:             { 31, 32, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 22> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5954f, 2.0369f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1067f, 1.6036f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9095f, 1.7937f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1301f, 0.8134f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4359f, 0.2131f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2768f, 1.5718f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -2.0667f, 1.771f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5732f, 0.9006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8434f, 0.2015f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.041f, -0.7786f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0523f, -1.0654f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4916f, -0.4603f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3129f, -0.6432f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8088f, -1.8537f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0044f, -2.0369f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5568f, -1.4313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.509f, -1.201f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2387f, 0.4032f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4755f, 1.1935f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9171f, -0.0662f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5732f, 0.4339f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.2928f, 1.2146f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 25> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 2 },
    // CoordGen✔️✔️:             { 1, 3, 1 },
    // CoordGen✔️✔️:             { 2, 18, 1 },
    // CoordGen✔️✔️:             { 3, 4, 2 },
    // CoordGen✔️✔️:             { 4, 17, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 2 },
    // CoordGen✔️✔️:             { 10, 13, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 15, 2 },
    // CoordGen✔️✔️:             { 13, 14, 2 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 17, 18, 2 },
    // CoordGen✔️✔️:             { 17, 19, 1 },
    // CoordGen✔️✔️:             { 18, 21, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 12> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6671f, 1.194f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3729f, 0.7668f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6278f, -0.0178f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1463f, 1.056f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6717f, 0.42f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4563f, 0.165f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6278f, -0.6419f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0147f, -1.194f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.2301f, -0.939f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0586f, -0.1321f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5688f, -1.1448f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.308f, -0.7783f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 13> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 11, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 13> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7206f, 1.0259f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0041f, 0.617f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0f, -0.208f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7124f, -0.6241f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -0.2152f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.433f, 0.6098f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7083f, 1.033f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4248f, 0.6241f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -0.2009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7165f, -0.617f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7124f, 0.208f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0041f, -1.033f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.433f, -1.0259f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 16> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 6, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 9, 1 },
    // CoordGen✔️✔️:             { 2, 11, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 10, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 12, 1 },
    // CoordGen✔️✔️:             { 10, 12, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 31> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9876f, -0.7593f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 3.2265f, 0.0303f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5493f, 0.5015f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.8919f, 0.0031f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1628f, -0.7762f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0816f, 0.1581f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8107f, 0.9374f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3501f, 1.5616f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0792f, 2.3409f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2689f, 2.4959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2705f, 1.8716f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0004f, 1.0924f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.0689f, 2.0308f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6083f, 1.4066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3374f, 0.6273f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8768f, 0.0031f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.6871f, 0.1581f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.958f, 0.9374f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4186f, 1.5616f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.2265f, -0.4661f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9556f, -1.2454f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1453f, -1.4004f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6059f, -0.7762f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.7956f, -0.9312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5247f, -1.7104f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2856f, -1.8655f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5591f, -1.0871f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0651f, -0.5477f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.8178f, -2.4959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.597f, -2.225f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6234f, -1.4004f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 36> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 4, 2 },
    // CoordGen✔️✔️:             { 1, 2, 2 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 5, 1 },
    // CoordGen✔️✔️:             { 4, 30, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 6, 11, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 2 },
    // CoordGen✔️✔️:             { 13, 18, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 2 },
    // CoordGen✔️✔️:             { 15, 22, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 17, 18, 2 },
    // CoordGen✔️✔️:             { 19, 20, 2 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 2 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 23, 27, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 },
    // CoordGen✔️✔️:             { 25, 28, 1 },
    // CoordGen✔️✔️:             { 26, 27, 1 },
    // CoordGen✔️✔️:             { 28, 29, 1 },
    // CoordGen✔️✔️:             { 29, 30, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 24> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5713f, -2.1854f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5713f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8568f, -2.5979f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1424f, -2.1854f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1424f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8568f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5721f, -2.5979f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2866f, -2.1854f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2866f, -1.3604f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5721f, -0.9479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4548f, -0.4804f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1692f, -0.8929f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1692f, -1.7179f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6433f, -1.801f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4443f, -0.2334f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4443f, 0.5916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1588f, 1.0041f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5713f, 0.2896f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5713f, -0.5354f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5754f, 1.5875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.789f, 2.3843f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5859f, 2.5979f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1692f, 2.0145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9557f, 1.2176f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 28> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 13, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 14, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 13, 18, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 16, 23, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 27> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, 1.8351f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, 1.0101f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 0.5976f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 1.0101f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 1.8351f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 2.2476f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 0.5976f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 1.0101f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 1.8351f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 2.2476f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 0.5976f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -0.2274f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -0.6399f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, -0.2274f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, 0.5976f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, 1.0101f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4586f, -0.7794f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7942f, -1.5331f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6147f, -1.4469f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3817f, -2.2476f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4708f, -2.2476f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9883f, -1.678f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0477f, -0.8552f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.8486f, -0.6573f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2843f, -1.3579f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7526f, -1.9888f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.3115f, 0.0256f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 32> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 26, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 10, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 15, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 11, 16, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 18, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 17, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 21, 25, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 23, 26, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 22> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.3572f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.3572f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.0717f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.5006f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.7862f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.3054f, -1.0536f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8929f, -1.7681f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -0.3572f, -0.825f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 24> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 5, 21, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 9, 14, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 11, 15, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 2 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 17> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9687f, 0.294f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7749f, 0.119f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0264f, -0.6668f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4717f, -1.2774f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6655f, -1.1024f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.414f, -0.3166f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.0041f, -1.5844f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6694f, -1.0965f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.411f, -0.313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9603f, 0.3025f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.768f, 0.1345f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0264f, -0.649f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4771f, -1.2645f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9517f, 1.1274f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.3748f, 1.5844f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4444f, 1.3835f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6449f, 0.6594f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 20> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 5, 8, 1 },
    // CoordGen✔️✔️:             { 5, 16, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 9, 13, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 13, 14, 2 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 36> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5817f, 0.3446f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.1692f, -0.3699f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5817f, -1.0843f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.3519f, -1.38f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -2.3519f, -2.205f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5817f, -2.5006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1692f, -3.2151f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.0664f, -2.6175f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.7808f, -2.205f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.7808f, -1.38f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.0664f, -0.9675f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1692f, 1.0591f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5817f, 1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1692f, 2.5006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3442f, 2.5006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0683f, 3.2151f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8933f, 3.2151f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3058f, 3.9296f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1308f, 3.9296f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5433f, 3.2151f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.3683f, 3.2151f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.7808f, 2.5006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.3683f, 1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.7808f, 1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.3683f, 0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.7808f, -0.3572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.3683f, -1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5433f, -1.0717f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1308f, -1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3058f, -1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8933f, -2.5006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.0683f, -2.5006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3058f, -3.2151f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8933f, -3.9296f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0683f, -3.9296f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3442f, -3.2151f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 38> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 11, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 10, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 35, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 2 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 2 },
    // CoordGen✔️✔️:             { 25, 26, 1 },
    // CoordGen✔️✔️:             { 26, 27, 2 },
    // CoordGen✔️✔️:             { 27, 28, 1 },
    // CoordGen✔️✔️:             { 28, 29, 1 },
    // CoordGen✔️✔️:             { 29, 30, 1 },
    // CoordGen✔️✔️:             { 30, 31, 1 },
    // CoordGen✔️✔️:             { 30, 32, 1 },
    // CoordGen✔️✔️:             { 31, 35, 1 },
    // CoordGen✔️✔️:             { 32, 33, 1 },
    // CoordGen✔️✔️:             { 33, 34, 1 },
    // CoordGen✔️✔️:             { 34, 35, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 8> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(26, -5.7389f, 2.4841f),
    // CoordGen✔️✔️:             tuple<int, float, float>(16, -4.5017f, 3.1984f),
    // CoordGen✔️✔️:             tuple<int, float, float>(26, -4.5017f, 4.627f),
    // CoordGen✔️✔️:             tuple<int, float, float>(16, -5.7389f, 5.3413f),
    // CoordGen✔️✔️:             tuple<int, float, float>(26, -6.9761f, 4.627f),
    // CoordGen✔️✔️:             tuple<int, float, float>(16, -6.9761f, 3.1984f),
    // CoordGen✔️✔️:             tuple<int, float, float>(26, -6.2969f, 3.8639f),
    // CoordGen✔️✔️:             tuple<int, float, float>(16, -4.8637f, 3.9143f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 15> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 7, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 0, 6, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 6, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 2, 7, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 16> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.054f, -2.4738f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.276f, -3.2135f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7411f, -1.2213f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.3742f, -2.5049f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.6845f, -2.9747f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.5944f, -1.8734f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.5633f, -0.4452f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.6062f, 0.6154f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1886f, 0.7924f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.0f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4282f, -0.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1153f, -1.2836f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.4683f, 1.7546f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9127f, 3.0707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4952f, 3.2477f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6331f, 2.1085f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 18> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 4, 1 },
    // CoordGen✔️✔️:             { 2, 9, 1 },
    // CoordGen✔️✔️:             { 3, 11, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 15, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 12> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3959f, -0.7295f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3098f, -1.1567f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1232f, -1.0188f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6487f, -0.3828f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6307f, 0.442f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.078f, 1.0545f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2593f, 1.1567f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.4271f, 0.6991f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0009f, -0.0062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2519f, 0.6811f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6487f, -0.0422f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.2207f, -0.7475f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 13> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 8, 1 },
    // CoordGen✔️✔️:             { 0, 11, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 26> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1992f, 1.5479f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.7062f, 2.1987f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5206f, 2.0665f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7957f, 1.2887f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3309f, 0.6071f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5266f, 0.7907f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.6183f, 1.2271f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9763f, 0.4838f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5116f, -0.1979f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6889f, -0.1362f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3309f, -0.8795f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5266f, -1.0631f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0064f, -0.1362f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1184f, -0.5487f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1184f, 0.2763f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8329f, 0.6888f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5474f, 0.2763f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5474f, -0.5487f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8329f, -0.9612f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8329f, -1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5474f, -2.1987f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2618f, -1.7862f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2618f, -0.9612f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9763f, -0.5487f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -2.9763f, 0.2763f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2618f, 0.6888f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 32> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 2 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 12, 1 },
    // CoordGen✔️✔️:             { 5, 14, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 2 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 11, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 13, 18, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 16, 25, 1 },
    // CoordGen✔️✔️:             { 17, 18, 2 },
    // CoordGen✔️✔️:             { 17, 22, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 2 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 2 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 19> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1536f, -1.4947f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9579f, -1.3111f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.3159f, -0.5678f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2316f, -0.2195f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9579f, 0.1755f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1536f, 0.3591f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5086f, -0.1553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5086f, -0.9803f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2058f, 0.2572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9203f, -0.1553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6348f, 0.2572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.3159f, -0.027f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.787601f, -0.327842f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.954927f, 0.36928f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6348f, 1.0822f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.9203f, 1.4947f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2058f, 1.0822f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9203f, -0.9803f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2058f, -1.3928f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 23> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 7, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 4, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 8, 1 },
    // CoordGen✔️✔️:             { 7, 18, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 13, 1 },
    // CoordGen✔️✔️:             { 8, 16, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 17, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 14, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 14> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.4289f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.4289f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0565f, 0.3094f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0565f, -0.3094f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.4289f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.4289f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0565f, -0.3094f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0565f, 0.3094f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 17> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 7, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 11, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 13, 1 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 17> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9645f, -1.0314f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7715f, -0.8599f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0264f, -0.0753f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4744f, 0.5378f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9081f, 1.0314f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.0831f, 0.3439f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6674f, 0.3663f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0f, 0.8512f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6674f, 0.3663f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -0.4183f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -0.4183f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4744f, 0.5378f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0264f, -0.0753f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5932f, -0.5171f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.988f, -0.6457f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7715f, -0.8599f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9645f, -1.0314f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 21> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 10, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 10, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 10, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 11, 2 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 14, 1 },
    // CoordGen✔️✔️:             { 9, 16, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 15, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 16> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.9959f, 1.5792f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5792f, 0.9959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9959f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, 0.9959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -0.1709f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1709f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9959f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -0.9959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -0.9959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9959f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9959f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, 0.9959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1026f, -0.8109f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.510524f, -1.402976f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.5792f, -0.9959f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.9959f, -1.5792f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 20> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 4, 1 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 3, 5, 1 },
    // CoordGen✔️✔️:             { 3, 11, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 13, 1 },
    // CoordGen✔️✔️:             { 8, 15, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 12, 1 },
    // CoordGen✔️✔️:             { 9, 14, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 10> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7143f, 0.8571f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.4286f, 0.4286f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.1429f, -1.4286f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5714f, 2.2857f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.1429f, 0.4286f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1429f, 2.2857f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 0.8571f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7143f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5714f, -1.4286f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 12> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 4, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 2, 7, 1 },
    // CoordGen✔️✔️:             { 3, 9, 1 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 5, 8, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 10> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.3709f, 2.6749f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.8663f, 3.1035f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -0.3709f, 1.2463f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.1035f, 2.6749f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5806f, 2.152f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1035f, 1.2463f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8663f, 0.8178f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8178f, 0.2949f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3434f, 0.2949f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5806f, 0.7234f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 12> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 3, 1 },
    // CoordGen✔️✔️:             { 1, 4, 1 },
    // CoordGen✔️✔️:             { 2, 8, 1 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 3, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 5, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 11> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.2594f, -2.751f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2304f, -1.7031f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9479f, -2.3215f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6005f, -1.1462f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5154f, -2.8288f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5255f, -1.8186f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3803f, -0.3684f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1571f, 0.8305f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.257f, 1.9398f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0762f, 1.4265f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 13> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 3, 1 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 2, 4, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 3, 5, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 8, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 7, 10, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 30> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.8968f, -2.1736f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -7.7218f, -2.1736f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -7.7218f, -3.6026f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.8968f, -3.6026f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.4843f, -2.8881f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -8.2409f, -1.5325f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -9.0111f, -1.8281f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -8.968f, -2.652f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -8.1343f, -2.8881f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -9.8669f, -2.1006f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.6593f, -1.4591f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.4843f, -1.4591f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.6593f, -2.8881f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.2468f, -2.1736f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -4.4218f, -2.1736f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8973f, -2.7275f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -9.808f, -2.8667f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -10.3457f, -3.3676f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -10.3163f, -4.2515f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -9.7624f, -4.8938f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -9.7624f, -5.7188f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -9.0317f, -6.1843f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -8.2348f, -5.8234f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -7.4376f, -6.1942f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.6585f, -5.8529f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.7773f, -6.1171f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8447f, -3.6112f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.1476f, -4.4059f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.9341f, -4.7245f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.1329f, -5.5579f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 33> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 4, 2 },
    // CoordGen✔️✔️:             { 0, 11, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 1, 8, 2 },
    // CoordGen✔️✔️:             { 2, 8, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 12, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 9, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 9, 16, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 13, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 26, 1 },
    // CoordGen✔️✔️:             { 16, 17, 2 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 29, 1 },
    // CoordGen✔️✔️:             { 26, 27, 2 },
    // CoordGen✔️✔️:             { 27, 28, 1 },
    // CoordGen✔️✔️:             { 28, 29, 2 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 17> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0447f, -0.7938f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0447f, -1.6188f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7399f, -1.8737f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2248f, -1.2063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7399f, -0.5388f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8293f, -0.5388f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3143f, -1.2063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8293f, -1.8737f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8093f, 0.2458f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 1.4612f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 0.6362f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 1.4612f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 1.8737f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 0.2237f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 0.6362f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 1.4612f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 1.8737f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 19> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 4, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 7, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 13, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 5, 8, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 8, 10, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 12, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 11, 16, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 42> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.4289f, 3.3f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -2.1434f, 2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 3.3f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.1434f, 2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.4289f, 3.3f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8579f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8579f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -3.5724f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -3.5724f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8579f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.8579f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8579f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.8579f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1434f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.4289f, -3.3f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -2.1434f, -2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8579f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 3.5724f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 3.5724f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.8579f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1434f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -3.3f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.1434f, -2.8875f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.4289f, -3.3f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 48> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 0, 13, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 8, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 9, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 12, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 20, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 17, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 22, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 29, 1 },
    // CoordGen✔️✔️:             { 21, 33, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 23, 28, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 },
    // CoordGen✔️✔️:             { 26, 27, 1 },
    // CoordGen✔️✔️:             { 26, 36, 1 },
    // CoordGen✔️✔️:             { 27, 28, 1 },
    // CoordGen✔️✔️:             { 29, 30, 1 },
    // CoordGen✔️✔️:             { 30, 31, 1 },
    // CoordGen✔️✔️:             { 31, 32, 1 },
    // CoordGen✔️✔️:             { 31, 34, 1 },
    // CoordGen✔️✔️:             { 32, 33, 1 },
    // CoordGen✔️✔️:             { 34, 35, 1 },
    // CoordGen✔️✔️:             { 35, 39, 1 },
    // CoordGen✔️✔️:             { 35, 40, 1 },
    // CoordGen✔️✔️:             { 36, 37, 1 },
    // CoordGen✔️✔️:             { 37, 38, 1 },
    // CoordGen✔️✔️:             { 37, 41, 1 },
    // CoordGen✔️✔️:             { 38, 39, 1 },
    // CoordGen✔️✔️:             { 40, 41, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 20> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0625f, -0.1207f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6494f, 0.5935f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6506f, -0.8355f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6885f, -0.2179f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3787f, 0.3177f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8256f, -0.8361f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.001f, -1.384f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8244f, -0.8374f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6494f, -0.838f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0625f, -0.1239f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6506f, 0.5909f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -0.1226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8256f, 0.5915f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4136f, 1.3063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4114f, 1.307f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8244f, 0.5928f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -0.122f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.3363f, 1.384f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8229f, 0.5936f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3375f, -0.1975f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 25> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 15, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 5, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 15, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 5, 16, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 7, 11, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 10, 12, 1 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 11, 16, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 17, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 18> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0625f, -0.1207f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6494f, 0.5935f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6506f, -0.8355f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8256f, -0.8361f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.001f, -1.384f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8244f, -0.8374f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6494f, -0.838f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0625f, -0.1239f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6506f, 0.5909f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -0.1226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8256f, 0.5915f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4136f, 1.3063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4114f, 1.307f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8244f, 0.5928f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -0.122f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.3363f, 1.384f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8229f, 0.5936f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3375f, -0.1975f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 13, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 14, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 2 },
    // CoordGen✔️✔️:             { 5, 9, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 8, 10, 1 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 9, 14, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 15, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 17, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 21> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, -2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, -0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, -0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4289f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4289f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7145f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7145f, 2.2687f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 5, 11, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 15, 1 },
    // CoordGen✔️✔️:             { 11, 14, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 20, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 25> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2151f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2151f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.2151f, -1.2375f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1817f, -0.3025f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1419f, 0.5701f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6268f, 1.2375f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1419f, 1.9049f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 28> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 0, 20, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 6, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 11, 13, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 21, 1 },
    // CoordGen✔️✔️:             { 19, 24, 1 },
    // CoordGen✔️✔️:             { 20, 22, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 20> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2612f, -1.5367f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5967f, -0.783f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9836f, -0.2309f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.4407f, -1.4504f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2691f, -0.6434f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4453f, -0.2309f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4453f, 0.5941f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.089f, 1.1102f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4245f, 1.9077f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.7682f, 0.849f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9836f, 0.5941f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2691f, 1.0066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2532f, 0.1816f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7682f, -0.4859f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8937f, 0.9285f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.2532f, 0.1859f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.8965f, -0.558f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0924f, -0.7427f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.995f, -1.5619f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.246f, -1.9077f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 25> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 4, 1 },
    // CoordGen✔️✔️:             { 2, 10, 1 },
    // CoordGen✔️✔️:             { 2, 13, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 19, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 5, 17, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 11, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 14, 2 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 12, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 36> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.3413f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5162f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1038f, -0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5162f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.3413f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.7538f, -0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1038f, 0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5162f, 1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.3413f, 1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.7538f, 0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6912f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8662f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6912f, 1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8662f, 1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4537f, 0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3713f, 0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7838f, 1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3713f, 2.1434f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4537f, 2.1434f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4537f, -2.1434f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3713f, -2.1434f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7838f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3713f, -0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4537f, -0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6912f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1038f, -0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5162f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.3413f, -1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.7538f, -0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.3413f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5162f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.7538f, 0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.3413f, 1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5162f, 1.4289f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1038f, 0.7145f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1038f, 2.1434f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 42> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 10, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 9, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 12, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 19, 1 },
    // CoordGen✔️✔️:             { 11, 23, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 13, 18, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 17, 35, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 21, 24, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 },
    // CoordGen✔️✔️:             { 25, 30, 1 },
    // CoordGen✔️✔️:             { 26, 27, 1 },
    // CoordGen✔️✔️:             { 27, 28, 1 },
    // CoordGen✔️✔️:             { 28, 29, 1 },
    // CoordGen✔️✔️:             { 29, 30, 1 },
    // CoordGen✔️✔️:             { 29, 31, 1 },
    // CoordGen✔️✔️:             { 30, 34, 1 },
    // CoordGen✔️✔️:             { 31, 32, 1 },
    // CoordGen✔️✔️:             { 32, 33, 1 },
    // CoordGen✔️✔️:             { 33, 34, 1 },
    // CoordGen✔️✔️:             { 33, 35, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 50> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.1562f, 1.7691f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4417f, 2.1816f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4417f, 3.0066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.7272f, 3.4191f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.1562f, 3.4191f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8707f, 3.0066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8707f, 2.1816f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.5851f, 1.7691f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.5851f, 0.9441f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.8707f, 0.5316f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -3.1562f, 0.9441f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4417f, 0.5316f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7272f, 0.9441f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.0128f, 0.5316f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2983f, 0.9441f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4162f, 0.5316f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.1306f, 0.9441f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8451f, 0.5316f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5596f, 0.9441f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 3.2741f, 0.5316f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9073f, -0.2911f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.6508f, -0.6486f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.6139f, -1.4755f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9166f, -1.9164f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1929f, -1.5203f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1881f, -0.6954f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2983f, 1.7691f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4162f, 2.1816f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0128f, 2.1816f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0128f, 3.0066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2983f, 3.4191f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4162f, 3.0066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.1306f, 3.4191f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8451f, 3.0066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8451f, 2.1816f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5596f, 1.7691f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5596f, 3.4191f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2741f, 3.0066f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2741f, 2.1816f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.9885f, 1.7691f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.9885f, 0.9441f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.567f, 0.3237f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 4.1338f, -0.3784f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.4472f, -1.1416f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.0513f, -1.8654f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2396f, -2.0133f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.5851f, -2.4944f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 4.3073f, -3.2712f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.4957f, -3.4191f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9618f, -2.7901f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 57> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 6, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 4, 2 },
    // CoordGen✔️✔️:             { 3, 29, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 2 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 26, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 17, 20, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 40, 1 },
    // CoordGen✔️✔️:             { 20, 21, 2 },
    // CoordGen✔️✔️:             { 20, 25, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 2 },
    // CoordGen✔️✔️:             { 22, 45, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 2 },
    // CoordGen✔️✔️:             { 26, 27, 2 },
    // CoordGen✔️✔️:             { 26, 28, 1 },
    // CoordGen✔️✔️:             { 27, 31, 1 },
    // CoordGen✔️✔️:             { 28, 29, 2 },
    // CoordGen✔️✔️:             { 29, 30, 1 },
    // CoordGen✔️✔️:             { 30, 31, 2 },
    // CoordGen✔️✔️:             { 31, 32, 1 },
    // CoordGen✔️✔️:             { 32, 33, 1 },
    // CoordGen✔️✔️:             { 33, 34, 2 },
    // CoordGen✔️✔️:             { 33, 36, 1 },
    // CoordGen✔️✔️:             { 34, 35, 1 },
    // CoordGen✔️✔️:             { 35, 38, 2 },
    // CoordGen✔️✔️:             { 36, 37, 2 },
    // CoordGen✔️✔️:             { 37, 38, 1 },
    // CoordGen✔️✔️:             { 38, 39, 1 },
    // CoordGen✔️✔️:             { 39, 40, 1 },
    // CoordGen✔️✔️:             { 40, 41, 1 },
    // CoordGen✔️✔️:             { 41, 42, 1 },
    // CoordGen✔️✔️:             { 42, 43, 1 },
    // CoordGen✔️✔️:             { 43, 44, 1 },
    // CoordGen✔️✔️:             { 44, 45, 2 },
    // CoordGen✔️✔️:             { 44, 46, 1 },
    // CoordGen✔️✔️:             { 45, 49, 1 },
    // CoordGen✔️✔️:             { 46, 47, 2 },
    // CoordGen✔️✔️:             { 47, 48, 1 },
    // CoordGen✔️✔️:             { 48, 49, 2 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 23> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.442f, -1.5973f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.418f, -1.6008f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1001f, -2.0649f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7523f, -1.5596f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4732f, -0.7832f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.6486f, -0.8087f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9373f, -0.1011f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6048f, 0.6539f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0202f, 1.3667f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4706f, 1.982f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7156f, 1.6495f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.7985f, 0.8287f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0028f, 2.0649f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7133f, 1.6553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4657f, 1.9939f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0202f, 1.383f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6105f, 0.6669f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.8029f, 0.8351f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9491f, -0.0855f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4906f, -0.7713f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.6662f, -0.8034f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7758f, -1.5454f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1278f, -2.0559f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 27> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 20, 1 },
    // CoordGen✔️✔️:             { 0, 22, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 5, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 11, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 2 },
    // CoordGen✔️✔️:             { 10, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 13, 17, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 2 },
    // CoordGen✔️✔️:             { 16, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 2 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 19, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 17> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0186f, -1.4569f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0952f, -0.6355f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5779f, -0.1584f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3276f, -0.5028f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.4042f, -1.3242f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.7311f, -1.8013f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.8868f, 0.1038f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6411f, 0.8914f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8362f, 1.0723f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4321f, 1.7916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3929f, 1.8013f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.8137f, 1.0917f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6227f, 0.9296f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8868f, 0.1481f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.342f, -0.4715f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4378f, -1.2909f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7761f, -1.7836f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 18> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 0, 16, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 22> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9567f, 1.6008f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.936f, 0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1514f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1514f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.421f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.936f, -0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.1867f, 2.0133f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4369f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.4369f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.2775f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.992f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.992f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7065f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.421f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4209f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7065f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.7065f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.992f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.992f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2775f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4369f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4369f, -0.825f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 25> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 6, 2 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 4, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 2, 8, 1 },
    // CoordGen✔️✔️:             { 3, 5, 1 },
    // CoordGen✔️✔️:             { 3, 21, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 2 },
    // CoordGen✔️✔️:             { 10, 15, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 12, 16, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 18> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.3572f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.7862f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.0717f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.7862f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.7862f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 0.4125f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 19> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 15, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 12, 16, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 15, 17, 1 },
    // CoordGen✔️✔️:             { 16, 17, 2 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 17> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0807f, -0.8666f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8877f, -0.6951f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1426f, 0.0895f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5906f, 0.7026f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9321f, 0.8748f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.4263f, 0.4193f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7836f, 0.5311f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1162f, 1.016f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5287f, -0.2535f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2963f, -0.2535f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5513f, 0.5311f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7508f, -0.9421f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5725f, -1.016f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1426f, -0.4197f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0736f, -0.4019f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0319f, 0.3978f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3237f, 0.821f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 21> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 8, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 8, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 8, 1 },
    // CoordGen✔️✔️:             { 7, 10, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 11, 1 },
    // CoordGen✔️✔️:             { 10, 14, 1 },
    // CoordGen✔️✔️:             { 10, 16, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 13, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 15> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0637f, 0.6406f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3492f, 1.0531f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0637f, -0.1844f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8306f, 1.0366f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3492f, -0.5969f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.15f, -1.0531f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6348f, -0.1844f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0797f, -0.5969f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.6348f, 0.6406f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0797f, 1.0531f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7942f, 0.6406f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.5788f, 0.8955f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0637f, 0.2281f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5788f, -0.4393f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7942f, -0.1844f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 19> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 8, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 4, 1 },
    // CoordGen✔️✔️:             { 3, 9, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 5, 14, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 8, 1 },
    // CoordGen✔️✔️:             { 7, 14, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 14, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 16> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6245f, -0.1243f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6245f, -0.9493f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.91f, -1.3618f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1955f, -0.9493f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3947f, -1.5257f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.212f, -1.4132f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6245f, -0.6987f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -0.9301f, -0.9617f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -0.222f, -0.7382f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.3133f, 0.0653f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5189f, 0.2882f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -0.5189f, 1.1132f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1955f, 1.5257f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.91f, 1.1132f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.91f, 0.2882f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1955f, -0.1243f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 19> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 14, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 15, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 9, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 15, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 15, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 11> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4849f, 0.54f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 1.2074f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7846f, 0.9525f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7846f, 0.1275f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -0.1275f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2695f, -0.54f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7846f, -1.2074f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -0.9525f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7846f, -1.2074f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2695f, -0.54f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7846f, 0.1275f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 13> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 4, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 5, 1 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 4, 10, 1 },
    // CoordGen✔️✔️:             { 5, 6, 2 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 20> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1561f, 0.9057f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9813f, 0.0995f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.2419f, -0.2665f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6481f, -0.6327f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6348f, 1.5451f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8098f, 1.5361f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3025f, 0.8856f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4948f, 0.0833f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2894f, 0.2623f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8438f, -0.6414f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4948f, -1.3661f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2894f, -1.5451f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9183f, -1.0436f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9183f, -0.2392f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6833f, -1.2922f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 2.1561f, -0.6414f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6833f, 0.0093f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8013f, 0.8259f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0414f, 1.1469f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.5383f, 0.493f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 24> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 4, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 3, 1 },
    // CoordGen✔️✔️:             { 2, 7, 1 },
    // CoordGen✔️✔️:             { 3, 9, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 13, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 14, 1 },
    // CoordGen✔️✔️:             { 13, 16, 1 },
    // CoordGen✔️✔️:             { 13, 19, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 18> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6174f, -1.3111f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8131f, -1.4947f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9753f, -0.5678f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1903f, -1.2937f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6174f, 0.1755f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.8131f, 0.3591f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1681f, -0.1553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5464f, 0.2572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8884f, -0.2584f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.8884f, -0.8772f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2609f, -0.1553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2609f, -0.9803f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5464f, -1.3928f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1681f, -0.9803f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5464f, 1.0822f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2609f, 1.4947f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9753f, 1.0822f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9753f, 0.2572f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 13, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 4, 1 },
    // CoordGen✔️✔️:             { 3, 13, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 13, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 10, 1 },
    // CoordGen✔️✔️:             { 7, 14, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 12, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 17, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 23> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 1.8562f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 0.6187f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 1.8562f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.3572f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 0.6187f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 1.8562f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -0.3572f, 0.2063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -0.6187f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -1.8562f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -1.8562f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -1.8562f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -0.6187f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.0717f, 0.2063f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 28> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 1, 2, 2 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 5, 10, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 11, 1 },
    // CoordGen✔️✔️:             { 7, 22, 1 },
    // CoordGen✔️✔️:             { 8, 9, 2 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 12, 17, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 13, 21, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 14, 18, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 2 },
    // CoordGen✔️✔️:             { 18, 19, 2 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 2 },
    // CoordGen✔️✔️:             { 21, 22, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 16> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.2502f, 0.0934f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0131f, 0.8077f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0131f, 2.2363f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.2502f, 2.9506f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -4.4874f, 2.2363f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -4.4874f, 0.8077f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5429f, 4.18f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5429f, -1.1515f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5663f, 0.0934f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.8034f, 0.8077f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 2.8034f, 2.2363f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5663f, 2.9506f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3291f, 2.2363f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3291f, 0.8077f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8571f, 4.18f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.8571f, -1.1515f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 18> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 7, 1 },
    // CoordGen✔️✔️:             { 0, 5, 2 },
    // CoordGen✔️✔️:             { 1, 2, 2 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 2 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 14, 1 },
    // CoordGen✔️✔️:             { 7, 15, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 15, 1 },
    // CoordGen✔️✔️:             { 8, 13, 2 },
    // CoordGen✔️✔️:             { 9, 10, 2 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 11, 14, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 25> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4521f, 1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.707f, 0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6674f, 1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.0f, 1.2221f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6674f, 1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, 2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, 2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4521f, 1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.707f, 0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.2221f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.707f, -0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4916f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4916f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4521f, -1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6674f, -1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.0f, -1.2221f),
    // CoordGen✔️✔️:             tuple<int, float, float>(28, -0.0063f, 0.0208f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6674f, -1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4521f, -1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.707f, -0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.2221f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4916f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4916f, 0.4125f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 32> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 22, 1 },
    // CoordGen✔️✔️:             { 1, 24, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 6, 2 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 16, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 12, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 16, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 13, 2 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 19, 2 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 15, 17, 1 },
    // CoordGen✔️✔️:             { 16, 22, 1 },
    // CoordGen✔️✔️:             { 17, 18, 2 },
    // CoordGen✔️✔️:             { 17, 20, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 20, 21, 2 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 21, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 2 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 25> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4521f, 1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.707f, 0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6674f, 1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.0f, 1.2221f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6674f, 1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, 2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, 2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4521f, 1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.707f, 0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.2221f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.707f, -0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4916f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4916f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4521f, -1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6674f, -1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.0f, -1.2221f),
    // CoordGen✔️✔️:             tuple<int, float, float>(28, -0.0063f, 0.0208f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6674f, -1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4521f, -1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.707f, -0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.2221f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4916f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4916f, 0.4125f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 30> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 22, 1 },
    // CoordGen✔️✔️:             { 1, 24, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 12, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 9, 16, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 13, 2 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 14, 19, 1 },
    // CoordGen✔️✔️:             { 15, 17, 1 },
    // CoordGen✔️✔️:             { 16, 22, 1 },
    // CoordGen✔️✔️:             { 17, 18, 2 },
    // CoordGen✔️✔️:             { 17, 20, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 20, 21, 2 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 21, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 2 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 24> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4521f, 1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.707f, 0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6674f, 1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.0f, 1.2221f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6674f, 1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, 2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, 2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4521f, 1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.707f, 0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.2221f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.707f, -0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4916f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4916f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.4521f, -1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6674f, -1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.0f, -1.2221f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6674f, -1.707f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.4125f, -2.4916f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4521f, -1.4521f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.707f, -0.6674f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.2221f, 0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4916f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4916f, 0.4125f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 28> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 2 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 21, 1 },
    // CoordGen✔️✔️:             { 1, 23, 1 },
    // CoordGen✔️✔️:             { 2, 3, 2 },
    // CoordGen✔️✔️:             { 2, 6, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 2 },
    // CoordGen✔️✔️:             { 4, 7, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 7, 8, 2 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 8, 12, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 13, 2 },
    // CoordGen✔️✔️:             { 11, 12, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 2 },
    // CoordGen✔️✔️:             { 14, 18, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 2 },
    // CoordGen✔️✔️:             { 16, 19, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 19, 20, 2 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 20, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 2 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 19> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.9191f, 1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 0.2046f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.6336f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6336f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9388f, -0.4428f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3888f, -0.9653f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4813f, -0.5528f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9191f, -0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2046f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.9191f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2046f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5098f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5098f, -0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2243f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9388f, -0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.6632f, -0.7603f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1274f, -1.0696f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.9388f, -1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.2243f, -1.4438f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 23> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 2, 1 },
    // CoordGen✔️✔️:             { 1, 8, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 8, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 12, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 11, 16, 1 },
    // CoordGen✔️✔️:             { 11, 18, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 17, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 20> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5773f, 0.9186f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.1357f, 0.2217f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.6743f, 0.3782f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3016f, -0.1576f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0296f, 0.2307f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.7298f, -0.2056f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -2.702f, -1.0302f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.9741f, -1.4184f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2739f, -0.9821f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.612f, -1.4745f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1857f, -1.264f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.5185f, -0.5091f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3428f, -0.5431f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0429f, -0.9794f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.7298f, -0.5224f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5977f, 0.292f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 2.7176f, 1.1082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, 1.9784f, 1.4745f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4016f, 0.8847f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7843f, 0.1538f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 18, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 12, 19, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 15, 19, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 18> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4011f, 1.0822f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1156f, 1.4947f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8301f, 1.0822f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.8301f, 0.2572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1206f, -0.3935f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 0.8556f, -0.476f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1156f, -0.1553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1156f, -0.9803f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4011f, -1.3928f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4011f, 0.2572f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3133f, -0.1553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3133f, -0.9803f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9583f, 0.3591f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7626f, 0.1755f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1206f, -0.5678f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0984f, -0.2544f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7626f, -1.3111f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9583f, -1.4947f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 9, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 9, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 9, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 8, 11, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 12, 1 },
    // CoordGen✔️✔️:             { 11, 15, 1 },
    // CoordGen✔️✔️:             { 11, 17, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 18> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5382f, 0.7033f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.1432f, 1.3633f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7207f, 1.0608f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5906f, 0.3553f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.1426f, -0.2578f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, 1.8877f, -1.0424f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0807f, -1.214f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.7836f, 0.1837f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1162f, 0.6687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5287f, -0.6009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2963f, -0.6009f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5513f, 0.1837f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7508f, -1.2894f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5725f, -1.3633f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1426f, -0.767f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0736f, -0.7492f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0319f, 0.0505f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.3237f, 0.4736f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 22> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 9, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 9, 1 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 11, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 10, 12, 1 },
    // CoordGen✔️✔️:             { 11, 15, 1 },
    // CoordGen✔️✔️:             { 11, 17, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 14, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 18> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.825f, 2.0426f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.4125f, 1.3281f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, 1.3281f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.825f, 0.6137f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -0.1008f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.825f, -0.8153f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.65f, 0.6137f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.0625f, -0.1008f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.65f, -0.8153f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.65f, 2.0426f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -2.0625f, 1.3281f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.65f, 0.6137f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.0625f, -0.1008f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.65f, -0.8153f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7791f, -1.6301f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0646f, -2.0426f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.4125f, -1.5297f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -1.5297f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 19> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 9, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 2 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 8, 2 },
    // CoordGen✔️✔️:             { 5, 17, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 18> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.1713f, 1.5474f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.7588f, 2.2618f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0662f, 2.2618f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4787f, 1.5474f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0662f, 0.8329f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5806f, 0.1879f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2988f, 1.637f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7713f, 0.9607f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.4049f, 0.2215f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.7588f, 0.8329f),
    // CoordGen✔️✔️:             tuple<int, float, float>(8, -1.2732f, 0.1879f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0896f, -0.6164f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7713f, -1.0812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7096f, -1.9039f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9663f, -2.2618f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.2847f, -1.7971f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -0.3463f, -0.9744f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.397f, -0.6164f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 19> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 9, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 2 },
    // CoordGen✔️✔️:             { 3, 6, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 8, 2 },
    // CoordGen✔️✔️:             { 5, 17, 1 },
    // CoordGen✔️✔️:             { 6, 7, 2 },
    // CoordGen✔️✔️:             { 7, 8, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 2 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 23> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 2.0625f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 1.65f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 0.825f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, 0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, -0.4125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, -0.825f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 25> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 18, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 17, 19, 1 },
    // CoordGen✔️✔️:             { 18, 22, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 25> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.825f, -0.2767f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.825f, -1.1017f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.0f, -1.1017f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.4125f, -1.8161f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.2375f, -1.8161f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.6078f, -2.5533f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.4308f, -2.6108f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9001f, -1.9323f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.65f, -1.1017f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5559f, -1.1826f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.9684f, -0.4681f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5559f, 0.2464f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7309f, 0.2464f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.3184f, 0.9608f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6039f, 1.3733f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6039f, 2.1983f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.1105f, 2.6108f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.825f, 2.1983f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.825f, 1.3733f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5395f, 0.9608f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5395f, 0.1358f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2539f, 1.3733f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9684f, 0.9608f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9684f, 0.1358f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.2539f, -0.2767f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 27> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 20, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 19, 21, 1 },
    // CoordGen✔️✔️:             { 20, 24, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 27> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -0.2063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, -2.2688f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, -2.2688f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, -1.4438f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2151f, -1.0313f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.2151f, -0.2063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.5006f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.7862f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.0717f, 2.6812f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 2.2687f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.3572f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.3572f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0717f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7862f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, 1.4437f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.2151f, 1.0312f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.2151f, 0.2062f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5006f, -0.2063f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 29> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 22, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 2 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 19, 20, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 21, 23, 1 },
    // CoordGen✔️✔️:             { 22, 26, 1 },
    // CoordGen✔️✔️:             { 23, 24, 1 },
    // CoordGen✔️✔️:             { 24, 25, 1 },
    // CoordGen✔️✔️:             { 25, 26, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 24> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9629f, 0.0063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5504f, -0.7082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2746f, -0.7082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6871f, -1.4226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5121f, -1.4226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9246f, -2.1371f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.7496f, -2.1371f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.1621f, -1.4226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9246f, -0.7082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.7496f, -0.7082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 3.1621f, 0.0063f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 2.7496f, 0.7082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.9246f, 0.7082f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 1.5121f, 1.4226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.6871f, 1.4226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.2746f, 2.1371f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5504f, 2.1371f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9629f, 1.4226f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7331f, 1.127f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7331f, 0.302f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4476f, 1.5395f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.1621f, 1.127f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.1621f, 0.302f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.4476f, -0.1105f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 26> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 19, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 8, 1 },
    // CoordGen✔️✔️:             { 5, 6, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 7, 9, 1 },
    // CoordGen✔️✔️:             { 8, 9, 1 },
    // CoordGen✔️✔️:             { 9, 10, 1 },
    // CoordGen✔️✔️:             { 10, 11, 1 },
    // CoordGen✔️✔️:             { 11, 12, 1 },
    // CoordGen✔️✔️:             { 12, 13, 1 },
    // CoordGen✔️✔️:             { 13, 14, 1 },
    // CoordGen✔️✔️:             { 14, 15, 1 },
    // CoordGen✔️✔️:             { 15, 16, 1 },
    // CoordGen✔️✔️:             { 16, 17, 1 },
    // CoordGen✔️✔️:             { 17, 18, 1 },
    // CoordGen✔️✔️:             { 18, 19, 1 },
    // CoordGen✔️✔️:             { 18, 20, 1 },
    // CoordGen✔️✔️:             { 19, 23, 1 },
    // CoordGen✔️✔️:             { 20, 21, 1 },
    // CoordGen✔️✔️:             { 21, 22, 1 },
    // CoordGen✔️✔️:             { 22, 23, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 8> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7634f, 2.7232f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.7634f, 1.8982f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9384f, 1.8982f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.9384f, 2.7232f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1145f, 1.5083f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2895f, 1.5083f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.1145f, 2.3333f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.2895f, 2.3333f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 12> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 0, 6, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 4, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 2, 5, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 4, 6, 1 },
    // CoordGen✔️✔️:             { 5, 7, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 8> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.808f, 0.4902f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -2.5225f, 0.0777f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.5225f, -0.7474f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.808f, -1.1598f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.0935f, -0.7474f),
    // CoordGen✔️✔️:             tuple<int, float, float>(7, -1.0935f, 0.0777f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -1.5071f, -0.1127f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.042f, -0.5793f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 9> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 5, 1 },
    // CoordGen✔️✔️:             { 0, 6, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 7, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 5> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -0.5833f, -0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, 0.5833f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.5833f, -0.0f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.0f, -0.5833f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, 0.1458f, -0.0f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 6> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 4, 1 },
    // CoordGen✔️✔️:             { 2, 3, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         auto molecule = new sketcherMinimizerMolecule();
    // CoordGen✔️✔️:         std::array<std::tuple<int, float, float>, 9> atoms = {{
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.0f, 7.8125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.46f, 7.8125f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -3.69f, 6.4788f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.77f, 6.4788f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -6.0f, 5.1451f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -4.46f, 5.1451f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9954f, 7.3366f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -2.9954f, 5.621f),
    // CoordGen✔️✔️:             tuple<int, float, float>(6, -5.2637f, 6.1586f)
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:         std::array<std::array<int, 3>, 11> bonds = {{
    // CoordGen✔️✔️:             { 0, 1, 1 },
    // CoordGen✔️✔️:             { 0, 3, 1 },
    // CoordGen✔️✔️:             { 1, 2, 1 },
    // CoordGen✔️✔️:             { 1, 6, 1 },
    // CoordGen✔️✔️:             { 2, 5, 1 },
    // CoordGen✔️✔️:             { 3, 4, 1 },
    // CoordGen✔️✔️:             { 3, 8, 1 },
    // CoordGen✔️✔️:             { 4, 5, 1 },
    // CoordGen✔️✔️:             { 5, 7, 1 },
    // CoordGen✔️✔️:             { 6, 7, 1 },
    // CoordGen✔️✔️:             { 6, 8, 1 }
    // CoordGen✔️✔️:         }};
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         add_atoms(molecule, atoms);
    // CoordGen✔️✔️:         add_bonds(molecule, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         molecules[i] = molecule;
    // CoordGen✔️✔️:         ++i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     return molecules;
    // CoordGen✔️✔️: }
    // CoordGen✔️✔️:
    // Behavior: all 82 original tables, unchanged literal precision and order.
    // Cost: same O(total atoms+bonds) construction, with dense typed arenas.
    let mut templates = Vec::with_capacity(82);
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 5.4331_f32, -5.9998_f32),
                (6, 4.1959_f32, -5.2856_f32),
                (6, 4.1959_f32, -3.857_f32),
                (6, 5.4331_f32, -3.1427_f32),
                (6, 6.6703_f32, -3.857_f32),
                (6, 6.6703_f32, -5.2856_f32),
                (6, 3.2084_f32, -6.993_f32),
                (6, 1.9704_f32, -7.7058_f32),
                (6, 1.9686_f32, -9.1343_f32),
                (6, 3.205_f32, -9.8501_f32),
                (6, 4.443_f32, -9.1373_f32),
                (6, 4.4447_f32, -7.7087_f32),
                (6, -0.0072_f32, -7.7056_f32),
                (6, -1.2451_f32, -6.9926_f32),
                (6, -2.4815_f32, -7.7081_f32),
                (6, -2.48_f32, -9.1367_f32),
                (6, -1.2421_f32, -9.8497_f32),
                (6, -0.0057_f32, -9.1341_f32),
                (6, -3.4698_f32, -5.9991_f32),
                (6, -2.2326_f32, -5.2849_f32),
                (6, -2.2325_f32, -3.8563_f32),
                (6, -3.4697_f32, -3.142_f32),
                (6, -4.7069_f32, -3.8562_f32),
                (6, -4.7069_f32, -5.2848_f32),
                (6, -2.4796_f32, -0.0045_f32),
                (6, -2.4813_f32, -1.4331_f32),
                (6, -1.2449_f32, -2.1488_f32),
                (6, -0.0069_f32, -1.436_f32),
                (6, -0.0052_f32, -0.0074_f32),
                (6, -1.2416_f32, 0.7083_f32),
                (6, 3.2084_f32, -2.1492_f32),
                (6, 1.9705_f32, -1.4362_f32),
                (6, 1.9691_f32, -0.0076_f32),
                (6, 3.2055_f32, 0.7079_f32),
                (6, 4.4434_f32, -0.0051_f32),
                (6, 4.4449_f32, -1.4337_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 2],
                [0, 11, 1],
                [1, 2, 2],
                [2, 3, 1],
                [3, 4, 2],
                [3, 35, 1],
                [4, 5, 1],
                [6, 7, 1],
                [6, 11, 2],
                [7, 8, 2],
                [8, 9, 1],
                [8, 17, 1],
                [9, 10, 2],
                [10, 11, 1],
                [12, 13, 1],
                [12, 17, 2],
                [13, 14, 2],
                [14, 15, 1],
                [14, 18, 1],
                [15, 16, 2],
                [16, 17, 1],
                [18, 19, 1],
                [18, 23, 2],
                [19, 20, 2],
                [20, 21, 1],
                [21, 22, 2],
                [21, 25, 1],
                [22, 23, 1],
                [24, 25, 1],
                [24, 29, 2],
                [25, 26, 2],
                [26, 27, 1],
                [27, 28, 2],
                [28, 29, 1],
                [28, 32, 1],
                [30, 31, 1],
                [30, 35, 2],
                [31, 32, 2],
                [32, 33, 1],
                [33, 34, 2],
                [34, 35, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -6.1782_f32, 2.1898_f32),
                (6, -6.7726_f32, 1.6177_f32),
                (6, -6.5745_f32, 0.8169_f32),
                (6, -5.7818_f32, 0.5881_f32),
                (6, -5.1874_f32, 1.1601_f32),
                (6, -5.3855_f32, 1.9609_f32),
                (7, -6.2055_f32, 3.0143_f32),
                (6, -5.4297_f32, 3.2951_f32),
                (6, -4.791_f32, 2.533_f32),
                (6, -3.8805_f32, 2.6283_f32),
                (7, -4.2474_f32, 0.6956_f32),
                (6, -3.8135_f32, -0.1347_f32),
                (6, -2.6968_f32, -0.0689_f32),
                (6, -3.1131_f32, 2.2969_f32),
                (6, -2.8996_f32, 1.5_f32),
                (6, -2.1027_f32, 1.2865_f32),
                (6, -1.8892_f32, 0.4896_f32),
                (6, -1.0923_f32, 0.2761_f32),
                (6, -1.4004_f32, -0.5109_f32),
                (6, 0.1037_f32, 0.5426_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 5, 1],
                [0, 6, 1],
                [1, 2, 1],
                [2, 3, 2],
                [3, 4, 1],
                [4, 5, 2],
                [4, 10, 1],
                [5, 8, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 13, 2],
                [10, 11, 1],
                [11, 12, 1],
                [12, 18, 1],
                [13, 14, 1],
                [14, 15, 2],
                [15, 16, 1],
                [16, 17, 2],
                [17, 19, 1],
                [18, 19, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.5614_f32, 2.2242_f32),
                (6, -0.5614_f32, 1.3992_f32),
                (6, 0.153_f32, 0.9867_f32),
                (6, 0.8675_f32, 1.3992_f32),
                (6, 0.8675_f32, 2.2242_f32),
                (6, 0.153_f32, 2.6367_f32),
                (6, 0.153_f32, 3.4617_f32),
                (6, 0.8675_f32, 3.8742_f32),
                (6, 1.582_f32, 2.6367_f32),
                (6, 1.582_f32, 3.4617_f32),
                (6, 2.2964_f32, 3.8742_f32),
                (6, 2.2964_f32, 4.6992_f32),
                (6, 1.582_f32, 5.1117_f32),
                (6, 0.8675_f32, 4.6992_f32),
                (6, 0.153_f32, 5.1117_f32),
                (6, -0.5614_f32, 4.6992_f32),
                (6, -0.5614_f32, 3.8742_f32),
                (6, -1.2759_f32, 3.4617_f32),
                (6, -1.2759_f32, 2.6367_f32),
                (6, -1.9904_f32, 3.8742_f32),
                (6, -2.7049_f32, 3.4617_f32),
                (6, -2.7049_f32, 2.6367_f32),
                (6, -1.9904_f32, 2.2242_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 18, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [17, 19, 1],
                [18, 22, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.6638_f32, -1.7467_f32),
                (6, -1.6638_f32, -2.5717_f32),
                (6, -0.8388_f32, -2.5717_f32),
                (6, -0.4263_f32, -3.2862_f32),
                (6, 0.3987_f32, -3.2862_f32),
                (6, 0.769_f32, -4.0234_f32),
                (6, 1.592_f32, -4.0809_f32),
                (6, 2.0613_f32, -3.4024_f32),
                (6, 0.8112_f32, -2.5717_f32),
                (6, 1.7171_f32, -2.6526_f32),
                (6, 2.1296_f32, -1.9381_f32),
                (6, 1.7171_f32, -1.2237_f32),
                (6, 0.8921_f32, -1.2237_f32),
                (6, 0.4796_f32, -0.5092_f32),
                (6, -0.2349_f32, -0.0967_f32),
                (6, -0.2349_f32, 0.7283_f32),
                (6, -0.9494_f32, 1.1408_f32),
                (6, -1.6638_f32, 0.7283_f32),
                (6, -1.6638_f32, -0.0967_f32),
                (6, -2.3783_f32, -0.5092_f32),
                (6, -2.3783_f32, -1.3342_f32),
                (6, -3.0928_f32, -0.0967_f32),
                (6, -3.8072_f32, -0.5092_f32),
                (6, -3.8072_f32, -1.3342_f32),
                (6, -3.0928_f32, -1.7467_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 20, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [19, 21, 1],
                [20, 24, 1],
                [21, 22, 1],
                [22, 23, 1],
                [23, 24, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.0716_f32, -7.5625_f32),
                (6, 0.0716_f32, -8.3875_f32),
                (6, 0.7861_f32, -8.8_f32),
                (6, 1.5005_f32, -8.3875_f32),
                (6, 2.215_f32, -8.8_f32),
                (6, 2.215_f32, -9.625_f32),
                (6, 2.9295_f32, -10.0375_f32),
                (6, 3.6439_f32, -9.625_f32),
                (6, 2.9295_f32, -8.3875_f32),
                (6, 3.6439_f32, -8.8_f32),
                (6, 4.3584_f32, -8.3875_f32),
                (6, 4.3584_f32, -7.5625_f32),
                (6, 3.6439_f32, -7.15_f32),
                (6, 3.6439_f32, -6.325_f32),
                (6, 2.9295_f32, -5.9125_f32),
                (6, 2.9295_f32, -5.0875_f32),
                (6, 2.215_f32, -4.675_f32),
                (6, 1.5005_f32, -5.0875_f32),
                (6, 1.5005_f32, -5.9125_f32),
                (6, 0.7861_f32, -6.325_f32),
                (6, 0.0716_f32, -5.9125_f32),
                (6, -0.6429_f32, -6.325_f32),
                (6, -0.6429_f32, -7.15_f32),
                (6, -1.3574_f32, -5.9125_f32),
                (6, -2.0718_f32, -6.325_f32),
                (6, -2.0718_f32, -7.15_f32),
                (6, -1.3574_f32, -7.5625_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 22, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 2],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [21, 23, 1],
                [22, 26, 1],
                [23, 24, 1],
                [24, 25, 1],
                [25, 26, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -2.1593_f32, 7.9068_f32),
                (6, -1.7468_f32, 7.1923_f32),
                (6, -0.9218_f32, 7.1923_f32),
                (6, -0.5093_f32, 6.4778_f32),
                (6, 0.3157_f32, 6.4778_f32),
                (6, 0.7282_f32, 5.7633_f32),
                (6, 1.5532_f32, 5.7633_f32),
                (6, 1.9657_f32, 6.4778_f32),
                (6, 0.7282_f32, 7.1923_f32),
                (6, 1.5532_f32, 7.1923_f32),
                (6, 1.9657_f32, 7.9068_f32),
                (6, 1.5532_f32, 8.6086_f32),
                (6, 0.7282_f32, 8.6086_f32),
                (6, 0.3157_f32, 9.3231_f32),
                (6, -0.5093_f32, 9.3231_f32),
                (6, -0.9218_f32, 10.0375_f32),
                (6, -1.7468_f32, 10.0375_f32),
                (6, -2.1593_f32, 9.3231_f32),
                (6, -2.9295_f32, 9.0274_f32),
                (6, -2.9295_f32, 8.2024_f32),
                (6, -3.6439_f32, 9.4399_f32),
                (6, -4.3584_f32, 9.0274_f32),
                (6, -4.3584_f32, 8.2024_f32),
                (6, -3.6439_f32, 7.7899_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 19, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [18, 20, 1],
                [19, 23, 1],
                [20, 21, 1],
                [21, 22, 1],
                [22, 23, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.7145_f32, 1.0312_f32),
                (6, -0.7145_f32, 0.2062_f32),
                (6, -1.4289_f32, -0.2063_f32),
                (6, -1.4289_f32, -1.0313_f32),
                (6, -0.7145_f32, -1.4438_f32),
                (6, -0.7145_f32, -2.2688_f32),
                (6, -0.0_f32, -2.6812_f32),
                (6, 0.7145_f32, -2.2688_f32),
                (6, 0.0_f32, -1.0313_f32),
                (6, 0.7145_f32, -1.4438_f32),
                (6, 1.4289_f32, -1.0313_f32),
                (6, 2.1434_f32, -1.4438_f32),
                (6, 2.8579_f32, -1.0313_f32),
                (6, 2.8579_f32, -0.2063_f32),
                (6, 2.1434_f32, 0.2062_f32),
                (6, 2.1434_f32, 1.0312_f32),
                (6, 1.4289_f32, 1.4437_f32),
                (6, 1.4289_f32, 2.2687_f32),
                (6, 0.7145_f32, 2.6812_f32),
                (6, 0.0_f32, 2.2687_f32),
                (6, -0.7145_f32, 2.6812_f32),
                (6, -1.4289_f32, 2.2687_f32),
                (6, -1.4289_f32, 1.4437_f32),
                (6, -2.1434_f32, 2.6812_f32),
                (6, -2.8579_f32, 2.2687_f32),
                (6, -2.8579_f32, 1.4437_f32),
                (6, -2.1434_f32, 1.0312_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 22, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [21, 23, 1],
                [22, 26, 1],
                [23, 24, 1],
                [24, 25, 1],
                [25, 26, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.4289_f32, -0.5914_f32),
                (6, -0.7144_f32, -0.1789_f32),
                (6, -0.0_f32, -0.5914_f32),
                (6, 0.7144_f32, -0.1789_f32),
                (6, 1.4289_f32, -0.5914_f32),
                (6, 1.4289_f32, -1.4164_f32),
                (6, 2.1433_f32, -1.8288_f32),
                (6, 2.8578_f32, -1.4164_f32),
                (6, 2.1433_f32, -0.1789_f32),
                (6, 2.8578_f32, -0.5914_f32),
                (6, 3.5723_f32, -0.1789_f32),
                (6, 3.5723_f32, 0.6461_f32),
                (6, 2.8452_f32, 1.0586_f32),
                (6, 2.5495_f32, 1.8288_f32),
                (6, 1.7245_f32, 1.8288_f32),
                (6, 1.4289_f32, 1.0586_f32),
                (6, 0.7144_f32, 0.6461_f32),
                (6, -0.0_f32, 1.0586_f32),
                (6, -0.7144_f32, 0.6461_f32),
                (6, -1.4289_f32, 1.0586_f32),
                (6, -2.1434_f32, 0.6461_f32),
                (6, -2.1434_f32, -0.1789_f32),
                (6, -2.8578_f32, 1.0586_f32),
                (6, -3.5723_f32, 0.6461_f32),
                (6, -3.5723_f32, -0.1789_f32),
                (6, -2.8578_f32, -0.5914_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 21, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
                [20, 22, 1],
                [21, 25, 1],
                [22, 23, 1],
                [23, 24, 1],
                [24, 25, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.7496_f32, -1.3082_f32),
                (6, -1.464_f32, -1.7207_f32),
                (6, -2.1785_f32, -1.3082_f32),
                (6, -2.1785_f32, -0.4832_f32),
                (6, -2.893_f32, -0.0707_f32),
                (6, -2.893_f32, 0.7543_f32),
                (6, -2.1785_f32, 1.1668_f32),
                (6, -1.464_f32, 0.7543_f32),
                (8, -0.6482_f32, 0.8767_f32),
                (6, -1.464_f32, -0.0707_f32),
                (7, -0.7496_f32, -0.4832_f32),
                (13, 0.5871_f32, 0.1009_f32),
                (7, 0.7496_f32, 1.5504_f32),
                (6, 1.464_f32, 1.9629_f32),
                (6, 1.464_f32, 2.7879_f32),
                (6, 0.7496_f32, 3.2004_f32),
                (6, 0.0351_f32, 2.7879_f32),
                (6, 0.0351_f32, 1.9629_f32),
                (6, 2.1785_f32, 3.2004_f32),
                (6, 2.893_f32, 2.7879_f32),
                (6, 2.893_f32, 1.9629_f32),
                (6, 2.1785_f32, 1.5504_f32),
                (8, 1.8765_f32, 0.7827_f32),
                (7, 0.5328_f32, -1.3568_f32),
                (6, 1.1782_f32, -1.8707_f32),
                (6, 1.9459_f32, -1.5687_f32),
                (8, 1.7612_f32, -0.7646_f32),
                (6, 2.5913_f32, -2.0826_f32),
                (6, 2.4689_f32, -2.8985_f32),
                (6, 1.7012_f32, -3.2004_f32),
                (6, 1.0558_f32, -2.6865_f32),
                (6, 0.2881_f32, -2.9885_f32),
                (6, -0.3573_f32, -2.4746_f32),
                (6, -0.235_f32, -1.6587_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 10, 1],
                [1, 2, 1],
                [2, 3, 2],
                [3, 4, 1],
                [3, 9, 1],
                [4, 5, 2],
                [5, 6, 1],
                [6, 7, 2],
                [7, 8, 1],
                [7, 9, 1],
                [8, 11, 1],
                [9, 10, 2],
                [10, 11, 1],
                [11, 12, 1],
                [11, 22, 1],
                [11, 23, 1],
                [11, 26, 1],
                [12, 13, 2],
                [12, 17, 1],
                [13, 14, 1],
                [13, 21, 1],
                [14, 15, 2],
                [14, 18, 1],
                [15, 16, 1],
                [16, 17, 2],
                [18, 19, 2],
                [19, 20, 1],
                [20, 21, 2],
                [21, 22, 1],
                [23, 24, 2],
                [23, 33, 1],
                [24, 25, 1],
                [24, 30, 1],
                [25, 26, 1],
                [25, 27, 2],
                [27, 28, 1],
                [28, 29, 2],
                [29, 30, 1],
                [30, 31, 2],
                [31, 32, 1],
                [32, 33, 2],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.1593_f32, 3.0569_f32),
                (6, 0.8597_f32, 2.621_f32),
                (6, 0.8597_f32, 1.796_f32),
                (6, -0.581_f32, 2.6926_f32),
                (6, -0.6628_f32, 1.8717_f32),
                (6, 0.0827_f32, 1.5185_f32),
                (6, -1.3415_f32, 1.4026_f32),
                (6, -1.2746_f32, 0.5804_f32),
                (7, -1.8093_f32, -0.0488_f32),
                (6, -1.5319_f32, -0.8258_f32),
                (6, -0.7203_f32, -0.9739_f32),
                (6, -0.2512_f32, -1.6526_f32),
                (6, 0.5596_f32, -1.5001_f32),
                (6, 1.097_f32, -2.126_f32),
                (6, 0.8237_f32, -2.9044_f32),
                (6, 0.0129_f32, -3.0569_f32),
                (6, -0.5245_f32, -2.431_f32),
                (6, 1.7757_f32, -1.6569_f32),
                (6, 1.3801_f32, -0.933_f32),
                (6, 1.8093_f32, -0.2284_f32),
                (6, 1.3402_f32, 0.4503_f32),
                (6, 1.4884_f32, 1.2619_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 3, 1],
                [1, 2, 1],
                [2, 5, 2],
                [2, 21, 1],
                [3, 4, 2],
                [4, 5, 1],
                [4, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 2],
                [11, 16, 1],
                [12, 13, 1],
                [13, 14, 2],
                [13, 17, 1],
                [14, 15, 1],
                [15, 16, 2],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.7145_f32, 1.65_f32),
                (7, 0.7145_f32, 0.825_f32),
                (6, 1.4289_f32, 0.4125_f32),
                (6, 0.0_f32, 2.0625_f32),
                (6, -0.7145_f32, 1.65_f32),
                (6, -1.4289_f32, 2.0625_f32),
                (6, -2.1434_f32, 1.65_f32),
                (6, -2.1434_f32, 0.825_f32),
                (6, -0.7145_f32, 0.825_f32),
                (6, -1.4289_f32, 0.4125_f32),
                (8, -1.4289_f32, -0.4125_f32),
                (6, -2.1434_f32, -0.825_f32),
                (6, -2.1434_f32, -1.65_f32),
                (6, -1.4289_f32, -2.0625_f32),
                (6, -0.7145_f32, -1.65_f32),
                (7, 0.0_f32, -2.0625_f32),
                (6, 0.7145_f32, -1.65_f32),
                (6, 0.7145_f32, -0.825_f32),
                (6, 1.4289_f32, -2.0625_f32),
                (6, 2.1434_f32, -1.65_f32),
                (6, 2.1434_f32, -0.825_f32),
                (6, 1.4289_f32, -0.4125_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [1, 2, 1],
                [2, 21, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [16, 18, 1],
                [17, 21, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.2062_f32, 1.7862_f32),
                (6, 0.2063_f32, 1.0717_f32),
                (7, 1.0313_f32, 1.0717_f32),
                (6, -1.0312_f32, 1.7862_f32),
                (6, -1.4437_f32, 1.0717_f32),
                (6, -2.2687_f32, 1.0717_f32),
                (6, -2.6812_f32, 0.3572_f32),
                (6, -2.2687_f32, -0.3572_f32),
                (6, -1.4437_f32, -0.3572_f32),
                (6, -1.0312_f32, -1.0717_f32),
                (7, -0.2062_f32, -1.0717_f32),
                (6, 0.2063_f32, -1.7862_f32),
                (6, 1.0313_f32, -1.7862_f32),
                (6, 1.4438_f32, -1.0717_f32),
                (6, 1.0313_f32, -0.3572_f32),
                (6, 1.4438_f32, 0.3572_f32),
                (6, 2.2688_f32, -1.0717_f32),
                (6, 2.6812_f32, -0.3572_f32),
                (6, 2.2688_f32, 0.3572_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [1, 2, 1],
                [2, 15, 1],
                [3, 4, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 2],
                [13, 16, 1],
                [14, 15, 1],
                [15, 18, 2],
                [16, 17, 2],
                [17, 18, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (7, 2.2594_f32, -2.751_f32),
                (7, 3.2304_f32, -1.7031_f32),
                (7, 0.9479_f32, -2.3215_f32),
                (6, 0.6005_f32, -1.1462_f32),
                (6, -0.5154_f32, -2.8288_f32),
                (6, -1.5255_f32, -1.8186_f32),
                (6, 1.3803_f32, -0.3684_f32),
                (6, 0.0_f32, 0.0_f32),
                (6, -2.9054_f32, -2.1883_f32),
                (6, -3.2752_f32, -3.5682_f32),
                (6, -2.2651_f32, -4.5784_f32),
                (6, -0.8852_f32, -4.2087_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 3, 1],
                [2, 6, 1],
                [2, 4, 1],
                [3, 7, 1],
                [3, 5, 1],
                [4, 5, 1],
                [4, 11, 1],
                [5, 8, 1],
                [6, 7, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -17.6528_f32, -2.5809_f32),
                (6, -16.8634_f32, -2.422_f32),
                (6, -16.2566_f32, -0.9952_f32),
                (6, -16.6642_f32, -0.3065_f32),
                (6, -13.3058_f32, -3.061_f32),
                (6, -13.37_f32, -1.8602_f32),
                (6, -14.1606_f32, -1.6244_f32),
                (6, -13.9248_f32, -0.8338_f32),
                (6, -14.684_f32, -0.5109_f32),
                (6, -13.7895_f32, -3.7293_f32),
                (6, -14.5153_f32, -4.1216_f32),
                (6, -15.3394_f32, -4.1601_f32),
                (6, -16.0986_f32, -3.8372_f32),
                (6, -16.6425_f32, -3.2169_f32),
                (6, -16.3003_f32, -1.819_f32),
                (6, -15.5081_f32, -0.5494_f32),
                (6, -13.1342_f32, -1.0697_f32),
                (6, -18.4792_f32, -2.3085_f32),
                (6, -17.336_f32, 0.0706_f32),
                (6, -18.9447_f32, -1.6662_f32),
                (6, -18.8636_f32, -0.722_f32),
                (6, -18.2199_f32, -0.0178_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 17, 1],
                [1, 13, 1],
                [1, 14, 1],
                [2, 3, 1],
                [2, 15, 1],
                [2, 14, 1],
                [3, 18, 1],
                [4, 9, 1],
                [4, 5, 1],
                [5, 6, 1],
                [5, 16, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 16, 1],
                [8, 15, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [17, 19, 1],
                [18, 21, 1],
                [19, 20, 1],
                [20, 21, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -18.3739_f32, -2.0722_f32),
                (6, -17.6823_f32, -2.522_f32),
                (6, -16.8634_f32, -2.422_f32),
                (6, -16.2566_f32, -0.9952_f32),
                (6, -16.7526_f32, -0.336_f32),
                (6, -17.5564_f32, -0.1498_f32),
                (6, -18.2917_f32, -0.5239_f32),
                (6, -18.6146_f32, -1.2831_f32),
                (6, -13.3058_f32, -3.061_f32),
                (6, -13.37_f32, -1.8602_f32),
                (6, -14.1606_f32, -1.6244_f32),
                (6, -13.9248_f32, -0.8338_f32),
                (6, -14.684_f32, -0.5109_f32),
                (6, -13.7895_f32, -3.7293_f32),
                (6, -14.5153_f32, -4.1216_f32),
                (6, -15.3394_f32, -4.1601_f32),
                (6, -16.0986_f32, -3.8372_f32),
                (6, -16.6425_f32, -3.2169_f32),
                (6, -16.3003_f32, -1.819_f32),
                (6, -15.5081_f32, -0.5494_f32),
                (6, -13.1342_f32, -1.0697_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 7, 1],
                [1, 2, 1],
                [2, 17, 1],
                [2, 18, 1],
                [3, 4, 1],
                [3, 19, 1],
                [3, 18, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [8, 13, 1],
                [8, 9, 1],
                [9, 10, 1],
                [9, 20, 1],
                [10, 11, 1],
                [11, 12, 1],
                [11, 20, 1],
                [12, 19, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -2.0218_f32, 0.7835_f32),
                (6, -1.8205_f32, -0.0165_f32),
                (6, -1.027_f32, -0.2422_f32),
                (6, -0.4348_f32, 0.3321_f32),
                (6, -0.6361_f32, 1.1322_f32),
                (6, -1.4296_f32, 1.3579_f32),
                (6, 0.3884_f32, 0.2763_f32),
                (6, 0.6958_f32, 1.0419_f32),
                (6, 0.0626_f32, 1.5709_f32),
                (6, 0.8977_f32, -0.3727_f32),
                (6, 1.7144_f32, -0.2561_f32),
                (6, 2.0218_f32, 0.5095_f32),
                (6, 1.5125_f32, 1.1585_f32),
                (6, -1.0777_f32, -1.0657_f32),
                (6, 0.5897_f32, -0.5237_f32),
                (6, 0.3591_f32, -1.3159_f32),
                (6, -0.4255_f32, -1.5709_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 13, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 8, 1],
                [6, 7, 1],
                [6, 9, 1],
                [6, 14, 1],
                [7, 8, 1],
                [7, 12, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [13, 16, 1],
                [14, 15, 1],
                [15, 16, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.1864_f32, 1.0359_f32),
                (6, 0.3703_f32, 1.157_f32),
                (6, -0.3265_f32, 0.7153_f32),
                (6, 0.0851_f32, 0.0004_f32),
                (7, -0.3283_f32, -0.7136_f32),
                (6, -1.1515_f32, 0.7164_f32),
                (6, -1.5649_f32, 0.0024_f32),
                (6, -1.1533_f32, -0.7126_f32),
                (6, 1.7248_f32, 0.4108_f32),
                (6, 1.7238_f32, -0.4142_f32),
                (6, 1.1838_f32, -1.0379_f32),
                (6, 0.3674_f32, -1.157_f32),
                (6, 2.5081_f32, -0.6701_f32),
                (6, 2.9938_f32, -0.0033_f32),
                (7, 2.5097_f32, 0.6648_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 8, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 5, 1],
                [3, 4, 1],
                [4, 7, 1],
                [4, 11, 1],
                [5, 6, 1],
                [6, 7, 1],
                [8, 9, 2],
                [8, 14, 1],
                [9, 10, 1],
                [9, 12, 1],
                [10, 11, 1],
                [12, 13, 2],
                [13, 14, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.1557_f32, -2.1853_f32),
                (6, -1.1557_f32, -1.3604_f32),
                (6, -0.4413_f32, -2.5978_f32),
                (6, 0.2731_f32, -2.1853_f32),
                (6, 0.2731_f32, -1.3604_f32),
                (6, -0.4413_f32, -0.9479_f32),
                (6, -0.2278_f32, -1.8009_f32),
                (6, -0.0288_f32, -0.2334_f32),
                (6, -0.0288_f32, 0.5916_f32),
                (6, -0.7433_f32, 1.0041_f32),
                (6, -1.1557_f32, 0.2896_f32),
                (6, -1.1557_f32, -0.5354_f32),
                (6, -0.1599_f32, 1.5875_f32),
                (7, -0.3735_f32, 2.3842_f32),
                (6, -1.1703_f32, 2.5978_f32),
                (6, -1.7536_f32, 2.0144_f32),
                (6, -1.5401_f32, 1.2176_f32),
                (6, -1.8702_f32, -0.9479_f32),
                (6, -2.5846_f32, -1.3604_f32),
                (6, -2.5846_f32, -2.1853_f32),
                (6, -1.8702_f32, -2.5978_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [0, 20, 1],
                [1, 5, 1],
                [1, 17, 1],
                [2, 3, 1],
                [2, 6, 1],
                [3, 4, 1],
                [4, 5, 1],
                [5, 7, 1],
                [6, 11, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [9, 12, 1],
                [9, 16, 1],
                [10, 11, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.1557_f32, -2.1853_f32),
                (6, -1.1557_f32, -1.3604_f32),
                (6, -0.4413_f32, -2.5978_f32),
                (6, 0.2731_f32, -2.1853_f32),
                (6, 0.2731_f32, -1.3604_f32),
                (6, -0.4413_f32, -0.9479_f32),
                (6, 0.9876_f32, -2.5978_f32),
                (6, 1.7021_f32, -2.1853_f32),
                (6, 1.7021_f32, -1.3604_f32),
                (6, 0.9876_f32, -0.9479_f32),
                (6, 1.8703_f32, -0.4804_f32),
                (6, 2.5846_f32, -0.8929_f32),
                (6, 2.5846_f32, -1.7178_f32),
                (6, -0.2278_f32, -1.8009_f32),
                (6, -0.0288_f32, -0.2334_f32),
                (6, -0.0288_f32, 0.5916_f32),
                (6, -0.7433_f32, 1.0041_f32),
                (6, -1.1557_f32, 0.2896_f32),
                (6, -1.1557_f32, -0.5354_f32),
                (6, -0.1599_f32, 1.5875_f32),
                (7, -0.3735_f32, 2.3842_f32),
                (6, -1.1703_f32, 2.5978_f32),
                (6, -1.7536_f32, 2.0144_f32),
                (6, -1.5401_f32, 1.2176_f32),
                (6, -1.8702_f32, -0.9479_f32),
                (6, -2.5846_f32, -1.3604_f32),
                (6, -2.5846_f32, -2.1853_f32),
                (6, -1.8702_f32, -2.5978_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [0, 27, 1],
                [1, 5, 1],
                [1, 24, 1],
                [2, 3, 1],
                [2, 13, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [5, 14, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 12, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [13, 18, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [16, 19, 1],
                [16, 23, 1],
                [17, 18, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [22, 23, 1],
                [24, 25, 1],
                [25, 26, 1],
                [26, 27, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.1557_f32, -2.1853_f32),
                (6, -1.1557_f32, -1.3604_f32),
                (6, -0.4413_f32, -2.5978_f32),
                (6, 0.2731_f32, -2.1853_f32),
                (6, 0.2731_f32, -1.3604_f32),
                (6, -0.4413_f32, -0.9479_f32),
                (6, 0.9876_f32, -2.5978_f32),
                (6, 1.7021_f32, -2.1853_f32),
                (6, 1.7021_f32, -1.3604_f32),
                (6, 0.9876_f32, -0.9479_f32),
                (6, 1.8703_f32, -0.4804_f32),
                (6, 2.5846_f32, -0.8929_f32),
                (6, 2.5846_f32, -1.7178_f32),
                (6, -0.2278_f32, -1.8009_f32),
                (6, -0.0288_f32, -0.2334_f32),
                (6, -0.0288_f32, 0.5916_f32),
                (6, -0.7433_f32, 1.0041_f32),
                (6, -1.1557_f32, 0.2896_f32),
                (6, -1.1557_f32, -0.5354_f32),
                (6, -1.8702_f32, -0.9479_f32),
                (6, -2.5846_f32, -1.3604_f32),
                (6, -2.5846_f32, -2.1853_f32),
                (6, -1.8702_f32, -2.5978_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [0, 22, 1],
                [1, 5, 1],
                [1, 19, 1],
                [2, 3, 1],
                [2, 13, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [5, 14, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 12, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [13, 18, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.1557_f32, -2.1853_f32),
                (6, -1.1557_f32, -1.3604_f32),
                (6, -0.4413_f32, -2.5978_f32),
                (6, 0.2731_f32, -2.1853_f32),
                (6, 0.2731_f32, -1.3604_f32),
                (6, -0.4413_f32, -0.9479_f32),
                (6, 0.9876_f32, -2.5978_f32),
                (6, 1.7021_f32, -2.1853_f32),
                (6, 1.7021_f32, -1.3604_f32),
                (6, 0.9876_f32, -0.9479_f32),
                (6, 1.8703_f32, -0.4804_f32),
                (6, 2.5846_f32, -0.8929_f32),
                (6, 2.5846_f32, -1.7178_f32),
                (6, -0.2278_f32, -1.8009_f32),
                (6, -0.0288_f32, -0.2334_f32),
                (6, -0.0288_f32, 0.5916_f32),
                (6, -0.7433_f32, 1.0041_f32),
                (6, -1.1557_f32, 0.2896_f32),
                (6, -1.1557_f32, -0.5354_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 5, 1],
                [2, 3, 1],
                [2, 13, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [5, 14, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 12, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [13, 18, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.6619_f32, 0.54_f32),
                (6, -1.6619_f32, -0.285_f32),
                (6, -0.8772_f32, -0.54_f32),
                (6, -0.3923_f32, 0.1275_f32),
                (6, -0.8772_f32, 0.7949_f32),
                (6, -0.3923_f32, -1.2074_f32),
                (6, 0.3923_f32, -0.9525_f32),
                (6, 0.3923_f32, -0.1275_f32),
                (6, 1.1769_f32, -1.2074_f32),
                (6, 1.6619_f32, -0.54_f32),
                (6, 1.1769_f32, 0.1275_f32),
                (6, 0.8772_f32, 0.54_f32),
                (6, 0.3923_f32, 1.2074_f32),
                (6, -0.3923_f32, 0.9525_f32),
                (6, 0.1911_f32, 0.3691_f32),
                (6, -0.0803_f32, -0.3264_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 4, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 5, 1],
                [2, 15, 1],
                [3, 4, 1],
                [3, 7, 1],
                [3, 13, 1],
                [5, 6, 1],
                [6, 7, 1],
                [6, 8, 1],
                [7, 10, 1],
                [7, 11, 1],
                [8, 9, 1],
                [9, 10, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 4.9621_f32, -4.7103_f32),
                (6, 4.9621_f32, -6.1389_f32),
                (6, 5.9212_f32, -3.5981_f32),
                (6, 3.6968_f32, -6.9449_f32),
                (6, 2.3169_f32, -6.32_f32),
                (6, 0.9365_f32, -6.9621_f32),
                (6, -0.4126_f32, -6.3711_f32),
                (6, -1.9385_f32, -6.8286_f32),
                (6, -3.0544_f32, -5.8603_f32),
                (6, -3.3986_f32, -4.4171_f32),
                (6, -5.285_f32, -2.4894_f32),
                (6, -5.1939_f32, -0.9591_f32),
                (6, -4.7605_f32, -3.8655_f32),
                (7, -4.2857_f32, 0.0_f32),
                (6, -0.7143_f32, -1.2372_f32),
                (6, 0.0_f32, -2.4745_f32),
                (6, 0.0_f32, 0.0_f32),
                (6, -2.1429_f32, -1.2372_f32),
                (6, 1.4286_f32, 0.0_f32),
                (6, -0.7143_f32, 1.2372_f32),
                (6, 2.1429_f32, -1.2372_f32),
                (6, 2.3274_f32, 1.1101_f32),
                (6, 3.6611_f32, 0.5983_f32),
                (8, 3.5865_f32, -0.8284_f32),
                (6, 1.4286_f32, -2.4745_f32),
                (6, -2.8571_f32, 0.0_f32),
                (6, -2.1429_f32, 1.2372_f32),
                (6, 5.9721_f32, -2.0675_f32),
                (6, 5.041_f32, -1.2002_f32),
                (8, 5.143_f32, 0.1264_f32),
                (6, -0.2728_f32, 2.5959_f32),
                (6, -1.4286_f32, 3.4356_f32),
                (6, -2.5843_f32, 2.5959_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 3, 1],
                [2, 27, 1],
                [3, 4, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 2],
                [9, 12, 1],
                [10, 11, 1],
                [10, 12, 2],
                [11, 13, 1],
                [13, 25, 1],
                [14, 15, 1],
                [14, 16, 2],
                [14, 17, 1],
                [15, 24, 2],
                [16, 18, 1],
                [16, 19, 1],
                [17, 25, 1],
                [18, 20, 2],
                [18, 21, 1],
                [19, 30, 1],
                [19, 26, 1],
                [20, 23, 1],
                [20, 24, 1],
                [21, 22, 1],
                [22, 23, 1],
                [22, 29, 1],
                [25, 26, 2],
                [26, 32, 1],
                [27, 28, 2],
                [28, 29, 1],
                [30, 31, 1],
                [31, 32, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.5954_f32, 2.0369_f32),
                (6, 0.1067_f32, 1.6036_f32),
                (6, 0.9095_f32, 1.7937_f32),
                (6, -0.1301_f32, 0.8134_f32),
                (6, 0.4359_f32, 0.2131_f32),
                (6, -1.2768_f32, 1.5718_f32),
                (8, -2.0667_f32, 1.771_f32),
                (6, -2.5732_f32, 0.9006_f32),
                (6, -1.8434_f32, 0.2015_f32),
                (6, -2.041_f32, -0.7786_f32),
                (6, -1.0523_f32, -1.0654_f32),
                (6, -0.4916_f32, -0.4603_f32),
                (6, 0.3129_f32, -0.6432_f32),
                (6, -0.8088_f32, -1.8537_f32),
                (6, -0.0044_f32, -2.0369_f32),
                (6, 0.5568_f32, -1.4313_f32),
                (8, 1.509_f32, -1.201_f32),
                (6, 1.2387_f32, 0.4032_f32),
                (6, 1.4755_f32, 1.1935_f32),
                (6, 1.9171_f32, -0.0662_f32),
                (6, 2.5732_f32, 0.4339_f32),
                (6, 2.2928_f32, 1.2146_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 2],
                [1, 3, 1],
                [2, 18, 1],
                [3, 4, 2],
                [4, 17, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 2],
                [10, 13, 1],
                [11, 12, 1],
                [12, 15, 2],
                [13, 14, 2],
                [14, 15, 1],
                [15, 16, 1],
                [16, 19, 1],
                [17, 18, 2],
                [17, 19, 1],
                [18, 21, 1],
                [19, 20, 1],
                [20, 21, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.6671_f32, 1.194_f32),
                (6, 1.3729_f32, 0.7668_f32),
                (6, 1.6278_f32, -0.0178_f32),
                (6, -0.1463_f32, 1.056_f32),
                (6, -0.6717_f32, 0.42_f32),
                (6, -1.4563_f32, 0.165_f32),
                (6, -1.6278_f32, -0.6419_f32),
                (6, -1.0147_f32, -1.194_f32),
                (7, -0.2301_f32, -0.939_f32),
                (6, -0.0586_f32, -0.1321_f32),
                (6, 0.5688_f32, -1.1448_f32),
                (6, 1.308_f32, -0.7783_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [1, 2, 1],
                [2, 11, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 9, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [8, 10, 1],
                [10, 11, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.7206_f32, 1.0259_f32),
                (6, 0.0041_f32, 0.617_f32),
                (6, -0.0_f32, -0.208_f32),
                (6, 0.7124_f32, -0.6241_f32),
                (6, 1.4289_f32, -0.2152_f32),
                (6, 1.433_f32, 0.6098_f32),
                (6, -0.7083_f32, 1.033_f32),
                (6, -1.4248_f32, 0.6241_f32),
                (6, -1.4289_f32, -0.2009_f32),
                (6, -0.7165_f32, -0.617_f32),
                (6, -0.7124_f32, 0.208_f32),
                (6, -0.0041_f32, -1.033_f32),
                (6, -1.433_f32, -1.0259_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 1],
                [1, 6, 1],
                [2, 3, 1],
                [2, 9, 1],
                [2, 11, 1],
                [3, 4, 1],
                [4, 5, 1],
                [6, 7, 1],
                [6, 10, 1],
                [7, 8, 1],
                [8, 9, 1],
                [8, 12, 1],
                [10, 12, 1],
                [11, 12, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 2.9876_f32, -0.7593_f32),
                (7, 3.2265_f32, 0.0303_f32),
                (6, 2.5493_f32, 0.5015_f32),
                (7, 1.8919_f32, 0.0031_f32),
                (6, 2.1628_f32, -0.7762_f32),
                (6, 1.0816_f32, 0.1581_f32),
                (6, 0.8107_f32, 0.9374_f32),
                (6, 1.3501_f32, 1.5616_f32),
                (6, 1.0792_f32, 2.3409_f32),
                (6, 0.2689_f32, 2.4959_f32),
                (6, -0.2705_f32, 1.8716_f32),
                (6, 0.0004_f32, 1.0924_f32),
                (8, -1.0689_f32, 2.0308_f32),
                (6, -1.6083_f32, 1.4066_f32),
                (6, -1.3374_f32, 0.6273_f32),
                (6, -1.8768_f32, 0.0031_f32),
                (6, -2.6871_f32, 0.1581_f32),
                (6, -2.958_f32, 0.9374_f32),
                (6, -2.4186_f32, 1.5616_f32),
                (6, -3.2265_f32, -0.4661_f32),
                (6, -2.9556_f32, -1.2454_f32),
                (6, -2.1453_f32, -1.4004_f32),
                (6, -1.6059_f32, -0.7762_f32),
                (7, -0.7956_f32, -0.9312_f32),
                (6, -0.5247_f32, -1.7104_f32),
                (6, 0.2856_f32, -1.8655_f32),
                (6, 0.5591_f32, -1.0871_f32),
                (6, -0.0651_f32, -0.5477_f32),
                (7, 0.8178_f32, -2.4959_f32),
                (6, 1.597_f32, -2.225_f32),
                (6, 1.6234_f32, -1.4004_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 4, 2],
                [1, 2, 2],
                [2, 3, 1],
                [3, 4, 1],
                [3, 5, 1],
                [4, 30, 1],
                [5, 6, 1],
                [6, 7, 2],
                [6, 11, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [10, 12, 1],
                [12, 13, 1],
                [13, 14, 2],
                [13, 18, 1],
                [14, 15, 1],
                [15, 16, 2],
                [15, 22, 1],
                [16, 17, 1],
                [16, 19, 1],
                [17, 18, 2],
                [19, 20, 2],
                [20, 21, 1],
                [21, 22, 2],
                [22, 23, 1],
                [23, 24, 1],
                [23, 27, 1],
                [24, 25, 1],
                [25, 26, 1],
                [25, 28, 1],
                [26, 27, 1],
                [28, 29, 1],
                [29, 30, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.5713_f32, -2.1854_f32),
                (6, -1.5713_f32, -1.3604_f32),
                (6, -0.8568_f32, -2.5979_f32),
                (6, -0.1424_f32, -2.1854_f32),
                (6, -0.1424_f32, -1.3604_f32),
                (6, -0.8568_f32, -0.9479_f32),
                (6, 0.5721_f32, -2.5979_f32),
                (6, 1.2866_f32, -2.1854_f32),
                (6, 1.2866_f32, -1.3604_f32),
                (6, 0.5721_f32, -0.9479_f32),
                (6, 1.4548_f32, -0.4804_f32),
                (6, 2.1692_f32, -0.8929_f32),
                (6, 2.1692_f32, -1.7179_f32),
                (6, -0.6433_f32, -1.801_f32),
                (6, -0.4443_f32, -0.2334_f32),
                (6, -0.4443_f32, 0.5916_f32),
                (6, -1.1588_f32, 1.0041_f32),
                (6, -1.5713_f32, 0.2896_f32),
                (6, -1.5713_f32, -0.5354_f32),
                (6, -0.5754_f32, 1.5875_f32),
                (7, -0.789_f32, 2.3843_f32),
                (6, -1.5859_f32, 2.5979_f32),
                (6, -2.1692_f32, 2.0145_f32),
                (6, -1.9557_f32, 1.2176_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 5, 1],
                [2, 3, 1],
                [2, 13, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [5, 14, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 12, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [13, 18, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [16, 19, 1],
                [16, 23, 1],
                [17, 18, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [22, 23, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -2.5006_f32, 1.8351_f32),
                (6, -2.5006_f32, 1.0101_f32),
                (6, -1.7862_f32, 0.5976_f32),
                (6, -1.0717_f32, 1.0101_f32),
                (6, -1.0717_f32, 1.8351_f32),
                (6, -1.7862_f32, 2.2476_f32),
                (6, -0.3572_f32, 0.5976_f32),
                (6, 0.3572_f32, 1.0101_f32),
                (6, 0.3572_f32, 1.8351_f32),
                (6, -0.3572_f32, 2.2476_f32),
                (6, 1.0717_f32, 0.5976_f32),
                (6, 1.0717_f32, -0.2274_f32),
                (6, 1.7862_f32, -0.6399_f32),
                (6, 2.5006_f32, -0.2274_f32),
                (6, 2.5006_f32, 0.5976_f32),
                (6, 1.7862_f32, 1.0101_f32),
                (6, 0.4586_f32, -0.7794_f32),
                (6, 0.7942_f32, -1.5331_f32),
                (6, 1.6147_f32, -1.4469_f32),
                (6, 0.3817_f32, -2.2476_f32),
                (6, -0.4708_f32, -2.2476_f32),
                (6, -0.9883_f32, -1.678_f32),
                (6, -1.0477_f32, -0.8552_f32),
                (6, -1.8486_f32, -0.6573_f32),
                (6, -2.2843_f32, -1.3579_f32),
                (6, -1.7526_f32, -1.9888_f32),
                (6, -2.3115_f32, 0.0256_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 26, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 10, 1],
                [8, 9, 1],
                [10, 11, 1],
                [10, 15, 1],
                [11, 12, 1],
                [11, 16, 1],
                [12, 13, 1],
                [12, 18, 1],
                [13, 14, 1],
                [14, 15, 1],
                [16, 17, 1],
                [17, 18, 1],
                [17, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [21, 25, 1],
                [22, 23, 1],
                [23, 24, 1],
                [23, 26, 1],
                [24, 25, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.7862_f32, -0.825_f32),
                (6, -2.5006_f32, -0.4125_f32),
                (6, -2.5006_f32, 0.4125_f32),
                (6, -1.7862_f32, 0.825_f32),
                (6, -1.0717_f32, 0.4125_f32),
                (6, -1.0717_f32, -0.4125_f32),
                (7, -0.3572_f32, 0.825_f32),
                (6, -0.3572_f32, 1.65_f32),
                (7, 0.3572_f32, 2.0625_f32),
                (6, 1.0717_f32, 1.65_f32),
                (7, 1.0717_f32, 0.825_f32),
                (6, 1.7862_f32, 0.4125_f32),
                (6, 2.5006_f32, 0.825_f32),
                (7, 2.5006_f32, 1.65_f32),
                (6, 1.7862_f32, 2.0625_f32),
                (8, 1.7862_f32, -0.4125_f32),
                (6, 2.3054_f32, -1.0536_f32),
                (6, 1.8929_f32, -1.7681_f32),
                (6, 1.0717_f32, -1.65_f32),
                (6, 0.3572_f32, -2.0625_f32),
                (6, -0.3572_f32, -1.65_f32),
                (8, -0.3572_f32, -0.825_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 5, 1],
                [1, 2, 1],
                [2, 3, 2],
                [3, 4, 1],
                [4, 5, 2],
                [4, 6, 1],
                [5, 21, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 2],
                [9, 14, 1],
                [10, 11, 1],
                [11, 12, 2],
                [11, 15, 1],
                [12, 13, 1],
                [13, 14, 2],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.9687_f32, 0.294_f32),
                (6, -1.7749_f32, 0.119_f32),
                (6, -2.0264_f32, -0.6668_f32),
                (6, -1.4717_f32, -1.2774_f32),
                (6, -0.6655_f32, -1.1024_f32),
                (6, -0.414_f32, -0.3166_f32),
                (8, 0.0041_f32, -1.5844_f32),
                (6, 0.6694_f32, -1.0965_f32),
                (6, 0.411_f32, -0.313_f32),
                (6, 0.9603_f32, 0.3025_f32),
                (6, 1.768_f32, 0.1345_f32),
                (6, 2.0264_f32, -0.649_f32),
                (6, 1.4771_f32, -1.2645_f32),
                (6, 0.9517_f32, 1.1274_f32),
                (7, 0.3748_f32, 1.5844_f32),
                (6, -0.4444_f32, 1.3835_f32),
                (6, -0.6449_f32, 0.6594_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 5, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 6, 1],
                [5, 8, 1],
                [5, 16, 1],
                [6, 7, 1],
                [7, 8, 2],
                [7, 12, 1],
                [8, 9, 1],
                [9, 10, 2],
                [9, 13, 1],
                [10, 11, 1],
                [11, 12, 2],
                [13, 14, 2],
                [14, 15, 1],
                [15, 16, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.5817_f32, 0.3446_f32),
                (8, -1.1692_f32, -0.3699_f32),
                (6, -1.5817_f32, -1.0843_f32),
                (6, -2.3519_f32, -1.38_f32),
                (7, -2.3519_f32, -2.205_f32),
                (6, -1.5817_f32, -2.5006_f32),
                (6, -1.1692_f32, -3.2151_f32),
                (6, -3.0664_f32, -2.6175_f32),
                (6, -3.7808_f32, -2.205_f32),
                (6, -3.7808_f32, -1.38_f32),
                (6, -3.0664_f32, -0.9675_f32),
                (6, -1.1692_f32, 1.0591_f32),
                (6, -1.5817_f32, 1.7862_f32),
                (6, -1.1692_f32, 2.5006_f32),
                (6, -0.3442_f32, 2.5006_f32),
                (6, 0.0683_f32, 3.2151_f32),
                (6, 0.8933_f32, 3.2151_f32),
                (6, 1.3058_f32, 3.9296_f32),
                (6, 2.1308_f32, 3.9296_f32),
                (6, 2.5433_f32, 3.2151_f32),
                (6, 3.3683_f32, 3.2151_f32),
                (6, 3.7808_f32, 2.5006_f32),
                (6, 3.3683_f32, 1.7862_f32),
                (6, 3.7808_f32, 1.0717_f32),
                (6, 3.3683_f32, 0.3572_f32),
                (6, 3.7808_f32, -0.3572_f32),
                (6, 3.3683_f32, -1.0717_f32),
                (6, 2.5433_f32, -1.0717_f32),
                (6, 2.1308_f32, -1.7862_f32),
                (6, 1.3058_f32, -1.7862_f32),
                (6, 0.8933_f32, -2.5006_f32),
                (8, 0.0683_f32, -2.5006_f32),
                (6, 1.3058_f32, -3.2151_f32),
                (6, 0.8933_f32, -3.9296_f32),
                (6, 0.0683_f32, -3.9296_f32),
                (6, -0.3442_f32, -3.2151_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 11, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 10, 1],
                [4, 5, 1],
                [4, 7, 1],
                [5, 6, 1],
                [6, 35, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 2],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [22, 23, 2],
                [23, 24, 1],
                [24, 25, 2],
                [25, 26, 1],
                [26, 27, 2],
                [27, 28, 1],
                [28, 29, 1],
                [29, 30, 1],
                [30, 31, 1],
                [30, 32, 1],
                [31, 35, 1],
                [32, 33, 1],
                [33, 34, 1],
                [34, 35, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (26, -5.7389_f32, 2.4841_f32),
                (16, -4.5017_f32, 3.1984_f32),
                (26, -4.5017_f32, 4.627_f32),
                (16, -5.7389_f32, 5.3413_f32),
                (26, -6.9761_f32, 4.627_f32),
                (16, -6.9761_f32, 3.1984_f32),
                (26, -6.2969_f32, 3.8639_f32),
                (16, -4.8637_f32, 3.9143_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 7, 1],
                [0, 5, 1],
                [0, 6, 1],
                [1, 2, 1],
                [1, 6, 1],
                [2, 3, 1],
                [2, 6, 1],
                [2, 7, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 6, 1],
                [4, 7, 1],
                [5, 6, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.054_f32, -2.4738_f32),
                (6, 1.276_f32, -3.2135_f32),
                (6, 0.7411_f32, -1.2213_f32),
                (7, -1.3742_f32, -2.5049_f32),
                (6, 2.6845_f32, -2.9747_f32),
                (6, 3.5944_f32, -1.8734_f32),
                (6, 3.5633_f32, -0.4452_f32),
                (6, 2.6062_f32, 0.6154_f32),
                (6, 1.1886_f32, 0.7924_f32),
                (7, 0.0_f32, 0.0_f32),
                (6, -1.4282_f32, -0.0312_f32),
                (6, -2.1153_f32, -1.2836_f32),
                (6, 3.4683_f32, 1.7546_f32),
                (6, 2.9127_f32, 3.0707_f32),
                (6, 1.4952_f32, 3.2477_f32),
                (6, 0.6331_f32, 2.1085_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [0, 3, 1],
                [1, 4, 1],
                [2, 9, 1],
                [3, 11, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 12, 1],
                [8, 9, 1],
                [8, 15, 1],
                [9, 10, 1],
                [10, 11, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.3959_f32, -0.7295_f32),
                (6, -0.3098_f32, -1.1567_f32),
                (6, -1.1232_f32, -1.0188_f32),
                (6, -1.6487_f32, -0.3828_f32),
                (6, -1.6307_f32, 0.442_f32),
                (6, -1.078_f32, 1.0545_f32),
                (6, -0.2593_f32, 1.1567_f32),
                (7, 0.4271_f32, 0.6991_f32),
                (6, -0.0009_f32, -0.0062_f32),
                (6, 1.2519_f32, 0.6811_f32),
                (6, 1.6487_f32, -0.0422_f32),
                (7, 1.2207_f32, -0.7475_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 8, 1],
                [0, 11, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.1992_f32, 1.5479_f32),
                (8, 0.7062_f32, 2.1987_f32),
                (6, 1.5206_f32, 2.0665_f32),
                (6, 1.7957_f32, 1.2887_f32),
                (6, 1.3309_f32, 0.6071_f32),
                (6, 0.5266_f32, 0.7907_f32),
                (6, 2.6183_f32, 1.2271_f32),
                (6, 2.9763_f32, 0.4838_f32),
                (6, 2.5116_f32, -0.1979_f32),
                (6, 1.6889_f32, -0.1362_f32),
                (6, 1.3309_f32, -0.8795_f32),
                (6, 0.5266_f32, -1.0631_f32),
                (6, -0.0064_f32, -0.1362_f32),
                (6, -0.1184_f32, -0.5487_f32),
                (6, -0.1184_f32, 0.2763_f32),
                (6, -0.8329_f32, 0.6888_f32),
                (6, -1.5474_f32, 0.2763_f32),
                (6, -1.5474_f32, -0.5487_f32),
                (6, -0.8329_f32, -0.9612_f32),
                (6, -0.8329_f32, -1.7862_f32),
                (6, -1.5474_f32, -2.1987_f32),
                (6, -2.2618_f32, -1.7862_f32),
                (6, -2.2618_f32, -0.9612_f32),
                (6, -2.9763_f32, -0.5487_f32),
                (8, -2.9763_f32, 0.2763_f32),
                (6, -2.2618_f32, 0.6888_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 2],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [5, 12, 1],
                [5, 14, 1],
                [6, 7, 2],
                [7, 8, 1],
                [8, 9, 2],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [11, 13, 1],
                [13, 14, 1],
                [13, 18, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [16, 25, 1],
                [17, 18, 2],
                [17, 22, 1],
                [18, 19, 1],
                [19, 20, 2],
                [20, 21, 1],
                [21, 22, 2],
                [22, 23, 1],
                [23, 24, 1],
                [24, 25, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.1536_f32, -1.4947_f32),
                (6, -1.9579_f32, -1.3111_f32),
                (6, -2.3159_f32, -0.5678_f32),
                (6, -1.2316_f32, -0.2195_f32),
                (6, -1.9579_f32, 0.1755_f32),
                (6, -1.1536_f32, 0.3591_f32),
                (6, -0.5086_f32, -0.1553_f32),
                (6, -0.5086_f32, -0.9803_f32),
                (6, 0.2058_f32, 0.2572_f32),
                (6, 0.9203_f32, -0.1553_f32),
                (6, 1.6348_f32, 0.2572_f32),
                (6, 2.3159_f32, -0.027_f32),
                (6, 1.787601_f32, -0.327842_f32),
                (6, 0.954927_f32, 0.36928_f32),
                (6, 1.6348_f32, 1.0822_f32),
                (8, 0.9203_f32, 1.4947_f32),
                (6, 0.2058_f32, 1.0822_f32),
                (6, 0.9203_f32, -0.9803_f32),
                (6, 0.2058_f32, -1.3928_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 7, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 4, 1],
                [3, 7, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [6, 8, 1],
                [7, 18, 1],
                [8, 9, 1],
                [8, 13, 1],
                [8, 16, 1],
                [9, 10, 1],
                [9, 17, 1],
                [10, 11, 1],
                [10, 14, 1],
                [11, 12, 1],
                [12, 13, 1],
                [14, 15, 1],
                [15, 16, 1],
                [17, 18, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (7, 1.4289_f32, -0.4125_f32),
                (8, 1.4289_f32, 0.4125_f32),
                (6, 0.7145_f32, -0.825_f32),
                (6, 0.0_f32, -0.4125_f32),
                (6, 0.0_f32, 0.4125_f32),
                (6, 0.7145_f32, 0.825_f32),
                (6, 1.0565_f32, 0.3094_f32),
                (6, 1.0565_f32, -0.3094_f32),
                (6, -0.7145_f32, 0.825_f32),
                (7, -1.4289_f32, 0.4125_f32),
                (7, -1.4289_f32, -0.4125_f32),
                (6, -0.7145_f32, -0.825_f32),
                (6, -1.0565_f32, -0.3094_f32),
                (6, -1.0565_f32, 0.3094_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 5, 1],
                [2, 3, 1],
                [2, 7, 1],
                [3, 4, 1],
                [3, 11, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 2],
                [8, 9, 1],
                [8, 13, 1],
                [9, 10, 2],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.9645_f32, -1.0314_f32),
                (6, 1.7715_f32, -0.8599_f32),
                (6, 2.0264_f32, -0.0753_f32),
                (6, 1.4744_f32, 0.5378_f32),
                (6, 0.9081_f32, 1.0314_f32),
                (8, 0.0831_f32, 0.3439_f32),
                (6, 0.6674_f32, 0.3663_f32),
                (6, -0.0_f32, 0.8512_f32),
                (6, -0.6674_f32, 0.3663_f32),
                (6, -0.4125_f32, -0.4183_f32),
                (6, 0.4125_f32, -0.4183_f32),
                (6, -1.4744_f32, 0.5378_f32),
                (6, -2.0264_f32, -0.0753_f32),
                (6, -1.5932_f32, -0.5171_f32),
                (6, -0.988_f32, -0.6457_f32),
                (6, -1.7715_f32, -0.8599_f32),
                (6, -0.9645_f32, -1.0314_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 10, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [5, 10, 1],
                [6, 7, 1],
                [6, 10, 1],
                [7, 8, 1],
                [8, 9, 1],
                [8, 11, 2],
                [9, 10, 1],
                [9, 14, 1],
                [9, 16, 1],
                [11, 12, 1],
                [12, 13, 1],
                [12, 15, 1],
                [13, 14, 1],
                [15, 16, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (7, -0.9959_f32, 1.5792_f32),
                (6, -1.5792_f32, 0.9959_f32),
                (6, -0.9959_f32, 0.4125_f32),
                (6, -0.4125_f32, 0.9959_f32),
                (6, -0.4125_f32, -0.1709_f32),
                (6, 0.1709_f32, 0.4125_f32),
                (6, -0.9959_f32, -0.4125_f32),
                (6, -0.4125_f32, -0.9959_f32),
                (6, 0.4125_f32, -0.9959_f32),
                (6, 0.9959_f32, -0.4125_f32),
                (6, 0.9959_f32, 0.4125_f32),
                (6, 0.4125_f32, 0.9959_f32),
                (6, 1.1026_f32, -0.8109_f32),
                (6, 0.510524_f32, -1.402976_f32),
                (7, 1.5792_f32, -0.9959_f32),
                (7, 0.9959_f32, -1.5792_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 4, 1],
                [2, 6, 1],
                [3, 5, 1],
                [3, 11, 1],
                [4, 5, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [8, 13, 1],
                [8, 15, 1],
                [9, 10, 1],
                [9, 12, 1],
                [9, 14, 1],
                [10, 11, 1],
                [12, 13, 1],
                [14, 15, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.0_f32, 0.0_f32),
                (6, 1.7143_f32, 0.8571_f32),
                (7, -1.4286_f32, 0.4286_f32),
                (7, 0.1429_f32, -1.4286_f32),
                (6, 1.5714_f32, 2.2857_f32),
                (6, 3.1429_f32, 0.4286_f32),
                (6, 0.1429_f32, 2.2857_f32),
                (6, 0.0_f32, 0.8571_f32),
                (6, 1.7143_f32, 0.0_f32),
                (6, 1.5714_f32, -1.4286_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [0, 3, 1],
                [1, 4, 1],
                [1, 5, 1],
                [2, 7, 1],
                [3, 9, 1],
                [4, 6, 1],
                [5, 8, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (7, -0.3709_f32, 2.6749_f32),
                (7, 0.8663_f32, 3.1035_f32),
                (8, -0.3709_f32, 1.2463_f32),
                (7, 2.1035_f32, 2.6749_f32),
                (6, 1.5806_f32, 2.152_f32),
                (6, 2.1035_f32, 1.2463_f32),
                (6, 0.8663_f32, 0.8178_f32),
                (6, 2.8178_f32, 0.2949_f32),
                (6, 0.3434_f32, 0.2949_f32),
                (6, 1.5806_f32, 0.7234_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 3, 1],
                [1, 4, 1],
                [2, 8, 1],
                [2, 6, 1],
                [3, 5, 1],
                [4, 9, 1],
                [5, 6, 1],
                [5, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 2.2594_f32, -2.751_f32),
                (6, 3.2304_f32, -1.7031_f32),
                (6, 0.9479_f32, -2.3215_f32),
                (6, 0.6005_f32, -1.1462_f32),
                (6, -0.5154_f32, -2.8288_f32),
                (6, -1.5255_f32, -1.8186_f32),
                (6, 1.3803_f32, -0.3684_f32),
                (6, 0.0_f32, 0.0_f32),
                (6, 2.1571_f32, 0.8305_f32),
                (6, 1.257_f32, 1.9398_f32),
                (6, -0.0762_f32, 1.4265_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 2, 1],
                [1, 3, 1],
                [2, 6, 1],
                [2, 4, 1],
                [3, 7, 1],
                [3, 5, 1],
                [4, 5, 1],
                [6, 8, 1],
                [6, 7, 2],
                [7, 10, 1],
                [8, 9, 1],
                [9, 10, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -6.8968_f32, -2.1736_f32),
                (6, -7.7218_f32, -2.1736_f32),
                (6, -7.7218_f32, -3.6026_f32),
                (6, -6.8968_f32, -3.6026_f32),
                (6, -6.4843_f32, -2.8881_f32),
                (6, -8.2409_f32, -1.5325_f32),
                (6, -9.0111_f32, -1.8281_f32),
                (8, -8.968_f32, -2.652_f32),
                (6, -8.1343_f32, -2.8881_f32),
                (8, -9.8669_f32, -2.1006_f32),
                (6, -5.6593_f32, -1.4591_f32),
                (6, -6.4843_f32, -1.4591_f32),
                (6, -5.6593_f32, -2.8881_f32),
                (6, -5.2468_f32, -2.1736_f32),
                (7, -4.4218_f32, -2.1736_f32),
                (6, -3.8973_f32, -2.7275_f32),
                (6, -9.808_f32, -2.8667_f32),
                (6, -10.3457_f32, -3.3676_f32),
                (6, -10.3163_f32, -4.2515_f32),
                (6, -9.7624_f32, -4.8938_f32),
                (6, -9.7624_f32, -5.7188_f32),
                (6, -9.0317_f32, -6.1843_f32),
                (6, -8.2348_f32, -5.8234_f32),
                (6, -7.4376_f32, -6.1942_f32),
                (6, -6.6585_f32, -5.8529_f32),
                (6, -5.7773_f32, -6.1171_f32),
                (6, -3.8447_f32, -3.6112_f32),
                (6, -4.1476_f32, -4.4059_f32),
                (6, -4.9341_f32, -4.7245_f32),
                (6, -5.1329_f32, -5.5579_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 4, 2],
                [0, 11, 1],
                [1, 5, 1],
                [1, 8, 2],
                [2, 8, 1],
                [2, 3, 2],
                [3, 4, 1],
                [4, 12, 1],
                [5, 6, 1],
                [6, 7, 1],
                [6, 9, 1],
                [7, 8, 1],
                [9, 16, 1],
                [10, 11, 1],
                [10, 13, 1],
                [12, 13, 2],
                [13, 14, 1],
                [14, 15, 1],
                [15, 26, 1],
                [16, 17, 2],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [22, 23, 1],
                [23, 24, 1],
                [24, 25, 1],
                [25, 29, 1],
                [26, 27, 2],
                [27, 28, 1],
                [28, 29, 2],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.0447_f32, -0.7938_f32),
                (6, -0.0447_f32, -1.6188_f32),
                (6, 0.7399_f32, -1.8737_f32),
                (6, 1.2248_f32, -1.2063_f32),
                (6, 0.7399_f32, -0.5388_f32),
                (6, -0.8293_f32, -0.5388_f32),
                (6, -1.3143_f32, -1.2063_f32),
                (6, -0.8293_f32, -1.8737_f32),
                (6, -0.8093_f32, 0.2458_f32),
                (6, -1.4289_f32, 1.4612_f32),
                (6, -1.4289_f32, 0.6362_f32),
                (6, 0.0_f32, 1.4612_f32),
                (6, -0.7145_f32, 1.8737_f32),
                (6, 0.7145_f32, 0.2237_f32),
                (6, 1.4289_f32, 0.6362_f32),
                (6, 1.4289_f32, 1.4612_f32),
                (6, 0.7145_f32, 1.8737_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 4, 1],
                [0, 5, 1],
                [1, 2, 1],
                [1, 7, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 13, 1],
                [5, 6, 1],
                [5, 8, 1],
                [6, 7, 1],
                [8, 10, 1],
                [9, 10, 1],
                [9, 12, 1],
                [11, 12, 1],
                [11, 16, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -2.1434_f32, 2.0625_f32),
                (6, -1.4289_f32, 1.65_f32),
                (6, -0.7145_f32, 2.0625_f32),
                (6, -0.7145_f32, 2.8875_f32),
                (7, -1.4289_f32, 3.3_f32),
                (7, -2.1434_f32, 2.8875_f32),
                (6, 0.7145_f32, 2.0625_f32),
                (6, 0.7145_f32, 2.8875_f32),
                (6, 0.0_f32, 3.3_f32),
                (6, 1.4289_f32, 1.65_f32),
                (6, 2.1434_f32, 2.0625_f32),
                (7, 2.1434_f32, 2.8875_f32),
                (7, 1.4289_f32, 3.3_f32),
                (6, -2.8579_f32, 1.65_f32),
                (6, -2.8579_f32, 0.825_f32),
                (7, -3.5724_f32, 0.4125_f32),
                (7, -3.5724_f32, -0.4125_f32),
                (6, -2.1434_f32, 0.4125_f32),
                (6, -2.1434_f32, -0.4125_f32),
                (6, -2.8579_f32, -0.825_f32),
                (7, 2.8579_f32, 1.65_f32),
                (6, 2.8579_f32, 0.825_f32),
                (6, -2.8579_f32, -1.65_f32),
                (6, -2.1434_f32, -2.0625_f32),
                (6, -1.4289_f32, -1.65_f32),
                (6, -0.7145_f32, -2.0625_f32),
                (6, -0.7145_f32, -2.8875_f32),
                (7, -1.4289_f32, -3.3_f32),
                (7, -2.1434_f32, -2.8875_f32),
                (6, 2.1434_f32, 0.4125_f32),
                (6, 2.1434_f32, -0.4125_f32),
                (6, 2.8579_f32, -0.825_f32),
                (7, 3.5724_f32, -0.4125_f32),
                (7, 3.5724_f32, 0.4125_f32),
                (6, 2.8579_f32, -1.65_f32),
                (6, 2.1434_f32, -2.0625_f32),
                (6, 0.0_f32, -3.3_f32),
                (6, 0.7145_f32, -2.8875_f32),
                (6, 0.7145_f32, -2.0625_f32),
                (6, 1.4289_f32, -1.65_f32),
                (7, 2.1434_f32, -2.8875_f32),
                (7, 1.4289_f32, -3.3_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [0, 13, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 8, 1],
                [4, 5, 1],
                [6, 7, 1],
                [6, 9, 1],
                [7, 8, 1],
                [7, 12, 1],
                [9, 10, 1],
                [10, 11, 1],
                [10, 20, 1],
                [11, 12, 1],
                [13, 14, 1],
                [14, 15, 1],
                [14, 17, 1],
                [15, 16, 1],
                [16, 19, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 22, 1],
                [20, 21, 1],
                [21, 29, 1],
                [21, 33, 1],
                [22, 23, 1],
                [23, 24, 1],
                [23, 28, 1],
                [24, 25, 1],
                [25, 26, 1],
                [26, 27, 1],
                [26, 36, 1],
                [27, 28, 1],
                [29, 30, 1],
                [30, 31, 1],
                [31, 32, 1],
                [31, 34, 1],
                [32, 33, 1],
                [34, 35, 1],
                [35, 39, 1],
                [35, 40, 1],
                [36, 37, 1],
                [37, 38, 1],
                [37, 41, 1],
                [38, 39, 1],
                [40, 41, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 2.0625_f32, -0.1207_f32),
                (6, 1.6494_f32, 0.5935_f32),
                (6, 1.6506_f32, -0.8355_f32),
                (6, 1.6885_f32, -0.2179_f32),
                (6, 1.3787_f32, 0.3177_f32),
                (6, 0.8256_f32, -0.8361_f32),
                (8, 0.001_f32, -1.384_f32),
                (6, -0.8244_f32, -0.8374_f32),
                (6, -1.6494_f32, -0.838_f32),
                (6, -2.0625_f32, -0.1239_f32),
                (6, -1.6506_f32, 0.5909_f32),
                (6, -0.4125_f32, -0.1226_f32),
                (6, -0.8256_f32, 0.5915_f32),
                (6, -0.4136_f32, 1.3063_f32),
                (6, 0.4114_f32, 1.307_f32),
                (6, 0.8244_f32, 0.5928_f32),
                (6, 0.4125_f32, -0.122_f32),
                (7, 1.3363_f32, 1.384_f32),
                (6, 1.8229_f32, 0.5936_f32),
                (6, 1.3375_f32, -0.1975_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 15, 1],
                [2, 3, 1],
                [2, 5, 1],
                [3, 4, 1],
                [4, 15, 1],
                [5, 6, 1],
                [5, 16, 1],
                [6, 7, 1],
                [7, 8, 2],
                [7, 11, 1],
                [8, 9, 1],
                [9, 10, 2],
                [10, 12, 1],
                [11, 12, 2],
                [11, 16, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [14, 17, 1],
                [15, 16, 1],
                [16, 19, 1],
                [17, 18, 1],
                [18, 19, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 2.0625_f32, -0.1207_f32),
                (6, 1.6494_f32, 0.5935_f32),
                (6, 1.6506_f32, -0.8355_f32),
                (6, 0.8256_f32, -0.8361_f32),
                (8, 0.001_f32, -1.384_f32),
                (6, -0.8244_f32, -0.8374_f32),
                (6, -1.6494_f32, -0.838_f32),
                (6, -2.0625_f32, -0.1239_f32),
                (6, -1.6506_f32, 0.5909_f32),
                (6, -0.4125_f32, -0.1226_f32),
                (6, -0.8256_f32, 0.5915_f32),
                (6, -0.4136_f32, 1.3063_f32),
                (6, 0.4114_f32, 1.307_f32),
                (6, 0.8244_f32, 0.5928_f32),
                (6, 0.4125_f32, -0.122_f32),
                (7, 1.3363_f32, 1.384_f32),
                (6, 1.8229_f32, 0.5936_f32),
                (6, 1.3375_f32, -0.1975_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 13, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 14, 1],
                [4, 5, 1],
                [5, 6, 2],
                [5, 9, 1],
                [6, 7, 1],
                [7, 8, 2],
                [8, 10, 1],
                [9, 10, 2],
                [9, 14, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [12, 15, 1],
                [13, 14, 1],
                [14, 17, 1],
                [15, 16, 1],
                [16, 17, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.4289_f32, -1.4438_f32),
                (6, -1.4289_f32, -2.2687_f32),
                (6, -0.7145_f32, -2.6812_f32),
                (6, 0.0_f32, -2.2687_f32),
                (6, 0.0_f32, -1.4438_f32),
                (6, -0.7145_f32, -1.0312_f32),
                (6, 0.7145_f32, -2.6812_f32),
                (6, 1.4289_f32, -2.2687_f32),
                (6, 1.4289_f32, -1.4438_f32),
                (6, 0.7145_f32, -1.0312_f32),
                (6, 0.7145_f32, -0.2062_f32),
                (6, -0.7145_f32, -0.2062_f32),
                (6, -0.7145_f32, 1.4438_f32),
                (6, -1.4289_f32, 1.0312_f32),
                (6, -1.4289_f32, 0.2062_f32),
                (6, 1.4289_f32, 0.2062_f32),
                (6, 1.4289_f32, 1.0312_f32),
                (6, 0.7145_f32, 1.4438_f32),
                (6, 0.7145_f32, 2.2687_f32),
                (6, 0.0_f32, 2.6812_f32),
                (6, -0.7145_f32, 2.2687_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [5, 11, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 15, 1],
                [11, 14, 1],
                [12, 13, 1],
                [12, 20, 1],
                [13, 14, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.7862_f32, -0.825_f32),
                (6, 1.7862_f32, -1.65_f32),
                (6, 2.5006_f32, -2.0625_f32),
                (6, 3.2151_f32, -1.65_f32),
                (6, 3.2151_f32, -0.825_f32),
                (6, 2.5006_f32, -0.4125_f32),
                (6, 1.0717_f32, -2.0625_f32),
                (6, 0.3572_f32, -1.65_f32),
                (6, -0.3572_f32, -2.0625_f32),
                (6, -1.0717_f32, -1.65_f32),
                (6, -1.7862_f32, -2.0625_f32),
                (6, -2.5006_f32, -1.65_f32),
                (6, -2.5006_f32, -0.825_f32),
                (6, -3.2151_f32, -1.2375_f32),
                (6, -1.7862_f32, -0.4125_f32),
                (6, -1.7862_f32, 0.4125_f32),
                (6, -1.0717_f32, 0.825_f32),
                (6, -1.0717_f32, 1.65_f32),
                (6, -0.3572_f32, 2.0625_f32),
                (6, 0.3572_f32, 1.65_f32),
                (6, 1.1817_f32, -0.3025_f32),
                (6, 0.3572_f32, 0.825_f32),
                (6, 1.1419_f32, 0.5701_f32),
                (6, 1.6268_f32, 1.2375_f32),
                (6, 1.1419_f32, 1.9049_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [0, 20, 1],
                [1, 2, 1],
                [1, 6, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [11, 13, 1],
                [12, 13, 1],
                [12, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 21, 1],
                [19, 24, 1],
                [20, 22, 1],
                [21, 22, 1],
                [22, 23, 1],
                [23, 24, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.2612_f32, -1.5367_f32),
                (6, -1.5967_f32, -0.783_f32),
                (6, -0.9836_f32, -0.2309_f32),
                (7, -0.4407_f32, -1.4504_f32),
                (6, -0.2691_f32, -0.6434_f32),
                (6, 0.4453_f32, -0.2309_f32),
                (6, 0.4453_f32, 0.5941_f32),
                (6, 1.089_f32, 1.1102_f32),
                (6, -0.4245_f32, 1.9077_f32),
                (7, -1.7682_f32, 0.849_f32),
                (6, -0.9836_f32, 0.5941_f32),
                (6, -0.2691_f32, 1.0066_f32),
                (6, -2.2532_f32, 0.1816_f32),
                (6, -1.7682_f32, -0.4859_f32),
                (6, 1.8937_f32, 0.9285_f32),
                (6, 2.2532_f32, 0.1859_f32),
                (8, 1.8965_f32, -0.558_f32),
                (6, 1.0924_f32, -0.7427_f32),
                (6, 0.995_f32, -1.5619_f32),
                (6, 0.246_f32, -1.9077_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [1, 2, 1],
                [2, 4, 1],
                [2, 10, 1],
                [2, 13, 1],
                [3, 4, 1],
                [3, 19, 1],
                [4, 5, 1],
                [5, 6, 1],
                [5, 17, 1],
                [6, 7, 1],
                [6, 11, 1],
                [7, 8, 1],
                [7, 14, 2],
                [8, 9, 1],
                [9, 10, 1],
                [9, 12, 1],
                [10, 11, 1],
                [12, 13, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -3.3413_f32, -1.4289_f32),
                (6, -2.5162_f32, -1.4289_f32),
                (6, -2.1038_f32, -0.7145_f32),
                (6, -2.5162_f32, 0.0_f32),
                (6, -3.3413_f32, 0.0_f32),
                (6, -3.7538_f32, -0.7145_f32),
                (6, -2.1038_f32, 0.7145_f32),
                (6, -2.5162_f32, 1.4289_f32),
                (6, -3.3413_f32, 1.4289_f32),
                (6, -3.7538_f32, 0.7145_f32),
                (6, -1.6912_f32, -1.4289_f32),
                (6, -0.8662_f32, -1.4289_f32),
                (6, -1.6912_f32, 1.4289_f32),
                (6, -0.8662_f32, 1.4289_f32),
                (6, -0.4537_f32, 0.7145_f32),
                (6, 0.3713_f32, 0.7145_f32),
                (6, 0.7838_f32, 1.4289_f32),
                (6, 0.3713_f32, 2.1434_f32),
                (6, -0.4537_f32, 2.1434_f32),
                (6, -0.4537_f32, -2.1434_f32),
                (6, 0.3713_f32, -2.1434_f32),
                (6, 0.7838_f32, -1.4289_f32),
                (6, 0.3713_f32, -0.7145_f32),
                (6, -0.4537_f32, -0.7145_f32),
                (6, 1.6912_f32, -1.4289_f32),
                (6, 2.1038_f32, -0.7145_f32),
                (6, 2.5162_f32, -1.4289_f32),
                (6, 3.3413_f32, -1.4289_f32),
                (6, 3.7538_f32, -0.7145_f32),
                (6, 3.3413_f32, 0.0_f32),
                (6, 2.5162_f32, 0.0_f32),
                (6, 3.7538_f32, 0.7145_f32),
                (6, 3.3413_f32, 1.4289_f32),
                (6, 2.5162_f32, 1.4289_f32),
                (6, 2.1038_f32, 0.7145_f32),
                (6, 2.1038_f32, 2.1434_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 10, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [4, 9, 1],
                [6, 7, 1],
                [6, 12, 1],
                [7, 8, 1],
                [8, 9, 1],
                [10, 11, 1],
                [11, 19, 1],
                [11, 23, 1],
                [12, 13, 1],
                [13, 14, 1],
                [13, 18, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [17, 35, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [21, 24, 1],
                [22, 23, 1],
                [24, 25, 1],
                [25, 26, 1],
                [25, 30, 1],
                [26, 27, 1],
                [27, 28, 1],
                [28, 29, 1],
                [29, 30, 1],
                [29, 31, 1],
                [30, 34, 1],
                [31, 32, 1],
                [32, 33, 1],
                [33, 34, 1],
                [33, 35, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -3.1562_f32, 1.7691_f32),
                (6, -2.4417_f32, 2.1816_f32),
                (6, -2.4417_f32, 3.0066_f32),
                (8, -1.7272_f32, 3.4191_f32),
                (6, -3.1562_f32, 3.4191_f32),
                (6, -3.8707_f32, 3.0066_f32),
                (6, -3.8707_f32, 2.1816_f32),
                (6, -4.5851_f32, 1.7691_f32),
                (6, -4.5851_f32, 0.9441_f32),
                (6, -3.8707_f32, 0.5316_f32),
                (7, -3.1562_f32, 0.9441_f32),
                (6, -2.4417_f32, 0.5316_f32),
                (6, -1.7272_f32, 0.9441_f32),
                (7, -1.0128_f32, 0.5316_f32),
                (6, -0.2983_f32, 0.9441_f32),
                (6, 0.4162_f32, 0.5316_f32),
                (7, 1.1306_f32, 0.9441_f32),
                (6, 1.8451_f32, 0.5316_f32),
                (6, 2.5596_f32, 0.9441_f32),
                (7, 3.2741_f32, 0.5316_f32),
                (6, 1.9073_f32, -0.2911_f32),
                (6, 2.6508_f32, -0.6486_f32),
                (6, 2.6139_f32, -1.4755_f32),
                (6, 1.9166_f32, -1.9164_f32),
                (6, 1.1929_f32, -1.5203_f32),
                (6, 1.1881_f32, -0.6954_f32),
                (6, -0.2983_f32, 1.7691_f32),
                (6, 0.4162_f32, 2.1816_f32),
                (6, -1.0128_f32, 2.1816_f32),
                (6, -1.0128_f32, 3.0066_f32),
                (6, -0.2983_f32, 3.4191_f32),
                (6, 0.4162_f32, 3.0066_f32),
                (8, 1.1306_f32, 3.4191_f32),
                (6, 1.8451_f32, 3.0066_f32),
                (6, 1.8451_f32, 2.1816_f32),
                (6, 2.5596_f32, 1.7691_f32),
                (6, 2.5596_f32, 3.4191_f32),
                (6, 3.2741_f32, 3.0066_f32),
                (6, 3.2741_f32, 2.1816_f32),
                (6, 3.9885_f32, 1.7691_f32),
                (6, 3.9885_f32, 0.9441_f32),
                (6, 4.567_f32, 0.3237_f32),
                (7, 4.1338_f32, -0.3784_f32),
                (6, 4.4472_f32, -1.1416_f32),
                (6, 4.0513_f32, -1.8654_f32),
                (6, 3.2396_f32, -2.0133_f32),
                (6, 4.5851_f32, -2.4944_f32),
                (6, 4.3073_f32, -3.2712_f32),
                (6, 3.4957_f32, -3.4191_f32),
                (6, 2.9618_f32, -2.7901_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 6, 1],
                [1, 2, 1],
                [2, 3, 1],
                [2, 4, 2],
                [3, 29, 1],
                [4, 5, 1],
                [5, 6, 2],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [14, 26, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [17, 20, 1],
                [18, 19, 1],
                [19, 40, 1],
                [20, 21, 2],
                [20, 25, 1],
                [21, 22, 1],
                [22, 23, 2],
                [22, 45, 1],
                [23, 24, 1],
                [24, 25, 2],
                [26, 27, 2],
                [26, 28, 1],
                [27, 31, 1],
                [28, 29, 2],
                [29, 30, 1],
                [30, 31, 2],
                [31, 32, 1],
                [32, 33, 1],
                [33, 34, 2],
                [33, 36, 1],
                [34, 35, 1],
                [35, 38, 2],
                [36, 37, 2],
                [37, 38, 1],
                [38, 39, 1],
                [39, 40, 1],
                [40, 41, 1],
                [41, 42, 1],
                [42, 43, 1],
                [43, 44, 1],
                [44, 45, 2],
                [44, 46, 1],
                [45, 49, 1],
                [46, 47, 2],
                [47, 48, 1],
                [48, 49, 2],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.442_f32, -1.5973_f32),
                (6, 0.418_f32, -1.6008_f32),
                (6, 1.1001_f32, -2.0649_f32),
                (6, 1.7523_f32, -1.5596_f32),
                (6, 1.4732_f32, -0.7832_f32),
                (7, 0.6486_f32, -0.8087_f32),
                (6, 1.9373_f32, -0.1011_f32),
                (6, 1.6048_f32, 0.6539_f32),
                (6, 2.0202_f32, 1.3667_f32),
                (6, 1.4706_f32, 1.982_f32),
                (6, 0.7156_f32, 1.6495_f32),
                (7, 0.7985_f32, 0.8287_f32),
                (6, 0.0028_f32, 2.0649_f32),
                (6, -0.7133_f32, 1.6553_f32),
                (6, -1.4657_f32, 1.9939_f32),
                (6, -2.0202_f32, 1.383_f32),
                (6, -1.6105_f32, 0.6669_f32),
                (7, -0.8029_f32, 0.8351_f32),
                (6, -1.9491_f32, -0.0855_f32),
                (6, -1.4906_f32, -0.7713_f32),
                (7, -0.6662_f32, -0.8034_f32),
                (6, -1.7758_f32, -1.5454_f32),
                (6, -1.1278_f32, -2.0559_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 20, 1],
                [0, 22, 1],
                [1, 2, 1],
                [1, 5, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 2],
                [4, 6, 1],
                [6, 7, 2],
                [7, 8, 1],
                [7, 11, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 2],
                [10, 12, 1],
                [12, 13, 2],
                [13, 14, 1],
                [13, 17, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 2],
                [16, 18, 1],
                [18, 19, 2],
                [19, 20, 1],
                [19, 21, 1],
                [21, 22, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.0186_f32, -1.4569_f32),
                (6, 0.0952_f32, -0.6355_f32),
                (6, -0.5779_f32, -0.1584_f32),
                (6, -1.3276_f32, -0.5028_f32),
                (7, -1.4042_f32, -1.3242_f32),
                (7, -0.7311_f32, -1.8013_f32),
                (8, -1.8868_f32, 0.1038_f32),
                (6, -1.6411_f32, 0.8914_f32),
                (6, -0.8362_f32, 1.0723_f32),
                (6, -0.4321_f32, 1.7916_f32),
                (6, 0.3929_f32, 1.8013_f32),
                (7, 0.8137_f32, 1.0917_f32),
                (6, 1.6227_f32, 0.9296_f32),
                (6, 1.8868_f32, 0.1481_f32),
                (7, 1.342_f32, -0.4715_f32),
                (6, 1.4378_f32, -1.2909_f32),
                (6, 0.7761_f32, -1.7836_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 5, 1],
                [0, 16, 1],
                [1, 2, 1],
                [2, 3, 2],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 2],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.9567_f32, 1.6008_f32),
                (7, 1.936_f32, 0.6674_f32),
                (6, 1.1514_f32, 0.4125_f32),
                (6, 1.1514_f32, -0.4125_f32),
                (7, 2.421_f32, 0.0_f32),
                (6, 1.936_f32, -0.6674_f32),
                (7, 1.1867_f32, 2.0133_f32),
                (6, 0.4369_f32, 1.65_f32),
                (7, 0.4369_f32, 0.825_f32),
                (7, -0.2775_f32, 2.0625_f32),
                (6, -0.992_f32, 1.65_f32),
                (6, -0.992_f32, 0.825_f32),
                (6, -1.7065_f32, 0.4125_f32),
                (6, -2.421_f32, 0.825_f32),
                (6, -2.4209_f32, 1.65_f32),
                (6, -1.7065_f32, 2.0625_f32),
                (7, -1.7065_f32, -0.4125_f32),
                (6, -0.992_f32, -0.825_f32),
                (6, -0.992_f32, -1.65_f32),
                (6, -0.2775_f32, -2.0625_f32),
                (6, 0.4369_f32, -1.65_f32),
                (6, 0.4369_f32, -0.825_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 6, 2],
                [1, 2, 1],
                [1, 4, 1],
                [2, 3, 2],
                [2, 8, 1],
                [3, 5, 1],
                [3, 21, 1],
                [4, 5, 2],
                [6, 7, 1],
                [7, 8, 2],
                [7, 9, 1],
                [9, 10, 1],
                [10, 11, 2],
                [10, 15, 1],
                [11, 12, 1],
                [12, 13, 2],
                [12, 16, 1],
                [13, 14, 1],
                [14, 15, 2],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.3572_f32, 2.0625_f32),
                (6, 1.0717_f32, 1.65_f32),
                (7, -0.3572_f32, 1.65_f32),
                (6, -1.0717_f32, 2.0625_f32),
                (6, -1.7862_f32, 1.65_f32),
                (7, -1.7862_f32, 0.825_f32),
                (6, -1.0717_f32, 0.4125_f32),
                (6, -1.0717_f32, -0.4125_f32),
                (6, -0.3572_f32, -0.825_f32),
                (6, -0.3572_f32, -1.65_f32),
                (6, 0.3572_f32, -2.0625_f32),
                (8, 1.0717_f32, -1.65_f32),
                (6, 1.0717_f32, -0.825_f32),
                (7, 1.7862_f32, -0.4125_f32),
                (7, 1.7862_f32, 0.4125_f32),
                (6, 1.0717_f32, 0.825_f32),
                (6, 0.3572_f32, -0.4125_f32),
                (6, 0.3572_f32, 0.4125_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 15, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 2],
                [12, 16, 1],
                [13, 14, 1],
                [14, 15, 2],
                [15, 17, 1],
                [16, 17, 2],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.0807_f32, -0.8666_f32),
                (6, 1.8877_f32, -0.6951_f32),
                (6, 2.1426_f32, 0.0895_f32),
                (6, 1.5906_f32, 0.7026_f32),
                (6, 0.9321_f32, 0.8748_f32),
                (8, 0.4263_f32, 0.4193_f32),
                (6, 0.7836_f32, 0.5311_f32),
                (6, 0.1162_f32, 1.016_f32),
                (6, 0.5287_f32, -0.2535_f32),
                (6, -0.2963_f32, -0.2535_f32),
                (6, -0.5513_f32, 0.5311_f32),
                (6, -0.7508_f32, -0.9421_f32),
                (6, -1.5725_f32, -1.016_f32),
                (6, -2.1426_f32, -0.4197_f32),
                (6, -1.0736_f32, -0.4019_f32),
                (6, -2.0319_f32, 0.3978_f32),
                (6, -1.3237_f32, 0.821_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 8, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [5, 8, 1],
                [6, 7, 1],
                [6, 8, 1],
                [7, 10, 1],
                [8, 9, 1],
                [9, 10, 1],
                [9, 11, 1],
                [10, 14, 1],
                [10, 16, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [13, 15, 1],
                [15, 16, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -2.0637_f32, 0.6406_f32),
                (6, -1.3492_f32, 1.0531_f32),
                (6, -2.0637_f32, -0.1844_f32),
                (6, -0.8306_f32, 1.0366_f32),
                (6, -1.3492_f32, -0.5969_f32),
                (6, -0.15_f32, -1.0531_f32),
                (6, -0.6348_f32, -0.1844_f32),
                (6, 0.0797_f32, -0.5969_f32),
                (7, -0.6348_f32, 0.6406_f32),
                (6, 0.0797_f32, 1.0531_f32),
                (6, 0.7942_f32, 0.6406_f32),
                (7, 1.5788_f32, 0.8955_f32),
                (6, 2.0637_f32, 0.2281_f32),
                (6, 1.5788_f32, -0.4393_f32),
                (6, 0.7942_f32, -0.1844_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 8, 1],
                [2, 3, 1],
                [2, 4, 1],
                [3, 9, 1],
                [4, 5, 1],
                [4, 6, 1],
                [5, 14, 1],
                [6, 7, 1],
                [6, 8, 1],
                [7, 14, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [10, 14, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.6245_f32, -0.1243_f32),
                (6, 1.6245_f32, -0.9493_f32),
                (6, 0.91_f32, -1.3618_f32),
                (6, 0.1955_f32, -0.9493_f32),
                (6, -0.3947_f32, -1.5257_f32),
                (6, -1.212_f32, -1.4132_f32),
                (6, -1.6245_f32, -0.6987_f32),
                (8, -0.9301_f32, -0.9617_f32),
                (8, -0.222_f32, -0.7382_f32),
                (8, -1.3133_f32, 0.0653_f32),
                (6, -0.5189_f32, 0.2882_f32),
                (8, -0.5189_f32, 1.1132_f32),
                (6, 0.1955_f32, 1.5257_f32),
                (6, 0.91_f32, 1.1132_f32),
                (6, 0.91_f32, 0.2882_f32),
                (6, 0.1955_f32, -0.1243_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 14, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 15, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [6, 9, 1],
                [7, 8, 1],
                [8, 15, 1],
                [9, 10, 1],
                [10, 11, 1],
                [10, 15, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.4849_f32, 0.54_f32),
                (6, 0.0_f32, 1.2074_f32),
                (6, 0.7846_f32, 0.9525_f32),
                (6, 0.7846_f32, 0.1275_f32),
                (6, 0.0_f32, -0.1275_f32),
                (6, 1.2695_f32, -0.54_f32),
                (6, 0.7846_f32, -1.2074_f32),
                (6, 0.0_f32, -0.9525_f32),
                (6, -0.7846_f32, -1.2074_f32),
                (6, -1.2695_f32, -0.54_f32),
                (6, -0.7846_f32, 0.1275_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 4, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 5, 1],
                [4, 7, 1],
                [4, 10, 1],
                [5, 6, 2],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -2.1561_f32, 0.9057_f32),
                (6, -1.9813_f32, 0.0995_f32),
                (8, -1.2419_f32, -0.2665_f32),
                (6, -1.6481_f32, -0.6327_f32),
                (6, -1.6348_f32, 1.5451_f32),
                (6, -0.8098_f32, 1.5361_f32),
                (6, -0.3025_f32, 0.8856_f32),
                (6, -0.4948_f32, 0.0833_f32),
                (6, 0.2894_f32, 0.2623_f32),
                (6, -0.8438_f32, -0.6414_f32),
                (6, -0.4948_f32, -1.3661_f32),
                (6, 0.2894_f32, -1.5451_f32),
                (6, 0.9183_f32, -1.0436_f32),
                (6, 0.9183_f32, -0.2392_f32),
                (6, 1.6833_f32, -1.2922_f32),
                (8, 2.1561_f32, -0.6414_f32),
                (6, 1.6833_f32, 0.0093_f32),
                (6, 1.8013_f32, 0.8259_f32),
                (6, 1.0414_f32, 1.1469_f32),
                (8, 0.5383_f32, 0.493_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 4, 1],
                [1, 2, 1],
                [1, 3, 1],
                [2, 7, 1],
                [3, 9, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [7, 9, 1],
                [8, 13, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [12, 14, 1],
                [13, 16, 1],
                [13, 19, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.6174_f32, -1.3111_f32),
                (6, -0.8131_f32, -1.4947_f32),
                (6, -1.9753_f32, -0.5678_f32),
                (6, -1.1903_f32, -1.2937_f32),
                (6, -1.6174_f32, 0.1755_f32),
                (6, -0.8131_f32, 0.3591_f32),
                (6, -0.1681_f32, -0.1553_f32),
                (6, 0.5464_f32, 0.2572_f32),
                (6, 0.8884_f32, -0.2584_f32),
                (8, 0.8884_f32, -0.8772_f32),
                (6, 1.2609_f32, -0.1553_f32),
                (6, 1.2609_f32, -0.9803_f32),
                (6, 0.5464_f32, -1.3928_f32),
                (6, -0.1681_f32, -0.9803_f32),
                (6, 0.5464_f32, 1.0822_f32),
                (6, 1.2609_f32, 1.4947_f32),
                (6, 1.9753_f32, 1.0822_f32),
                (6, 1.9753_f32, 0.2572_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 13, 1],
                [2, 3, 1],
                [2, 4, 1],
                [3, 13, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [6, 13, 1],
                [7, 8, 1],
                [7, 10, 1],
                [7, 14, 1],
                [8, 9, 1],
                [9, 12, 1],
                [10, 11, 1],
                [10, 17, 1],
                [11, 12, 1],
                [12, 13, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.0717_f32, 2.2687_f32),
                (6, -1.7862_f32, 1.8562_f32),
                (6, -1.7862_f32, 1.0312_f32),
                (6, -1.0717_f32, 0.6187_f32),
                (6, -0.3572_f32, 1.0312_f32),
                (6, -0.3572_f32, 1.8562_f32),
                (8, 0.3572_f32, 1.4437_f32),
                (6, 0.3572_f32, 0.6187_f32),
                (6, 1.0717_f32, 1.0312_f32),
                (6, 1.0717_f32, 1.8562_f32),
                (6, 0.3572_f32, 2.2687_f32),
                (8, -0.3572_f32, 0.2063_f32),
                (6, -0.3572_f32, -0.6187_f32),
                (6, 0.3572_f32, -1.0312_f32),
                (6, 0.3572_f32, -1.8562_f32),
                (6, -0.3572_f32, -2.2687_f32),
                (6, -1.0717_f32, -1.8562_f32),
                (6, -1.0717_f32, -1.0312_f32),
                (6, 1.0717_f32, -2.2687_f32),
                (6, 1.7862_f32, -1.8562_f32),
                (6, 1.7862_f32, -1.0312_f32),
                (6, 1.0717_f32, -0.6187_f32),
                (8, 1.0717_f32, 0.2063_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [1, 2, 2],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 6, 1],
                [4, 7, 1],
                [5, 6, 1],
                [5, 10, 1],
                [7, 8, 1],
                [7, 11, 1],
                [7, 22, 1],
                [8, 9, 2],
                [9, 10, 1],
                [11, 12, 1],
                [12, 13, 2],
                [12, 17, 1],
                [13, 14, 1],
                [13, 21, 1],
                [14, 15, 2],
                [14, 18, 1],
                [15, 16, 1],
                [16, 17, 2],
                [18, 19, 2],
                [19, 20, 1],
                [20, 21, 2],
                [21, 22, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -3.2502_f32, 0.0934_f32),
                (6, -2.0131_f32, 0.8077_f32),
                (6, -2.0131_f32, 2.2363_f32),
                (6, -3.2502_f32, 2.9506_f32),
                (8, -4.4874_f32, 2.2363_f32),
                (7, -4.4874_f32, 0.8077_f32),
                (6, -2.5429_f32, 4.18_f32),
                (6, -2.5429_f32, -1.1515_f32),
                (6, 1.5663_f32, 0.0934_f32),
                (7, 2.8034_f32, 0.8077_f32),
                (8, 2.8034_f32, 2.2363_f32),
                (6, 1.5663_f32, 2.9506_f32),
                (6, 0.3291_f32, 2.2363_f32),
                (6, 0.3291_f32, 0.8077_f32),
                (6, 0.8571_f32, 4.18_f32),
                (6, 0.8571_f32, -1.1515_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 7, 1],
                [0, 5, 2],
                [1, 2, 2],
                [2, 3, 1],
                [3, 4, 2],
                [3, 6, 1],
                [4, 5, 1],
                [6, 14, 1],
                [7, 15, 1],
                [8, 9, 1],
                [8, 15, 1],
                [8, 13, 2],
                [9, 10, 2],
                [10, 11, 1],
                [11, 12, 2],
                [11, 14, 1],
                [12, 13, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.4521_f32, 1.4521_f32),
                (6, 1.707_f32, 0.6674_f32),
                (6, 0.6674_f32, 1.707_f32),
                (7, -0.0_f32, 1.2221_f32),
                (6, -0.6674_f32, 1.707_f32),
                (6, -0.4125_f32, 2.4916_f32),
                (6, 0.4125_f32, 2.4916_f32),
                (6, -1.4521_f32, 1.4521_f32),
                (6, -1.707_f32, 0.6674_f32),
                (7, -1.2221_f32, 0.0_f32),
                (6, -1.707_f32, -0.6674_f32),
                (6, -2.4916_f32, -0.4125_f32),
                (6, -2.4916_f32, 0.4125_f32),
                (6, -1.4521_f32, -1.4521_f32),
                (6, -0.6674_f32, -1.707_f32),
                (7, -0.0_f32, -1.2221_f32),
                (28, -0.0063_f32, 0.0208_f32),
                (6, 0.6674_f32, -1.707_f32),
                (6, 0.4125_f32, -2.4916_f32),
                (6, -0.4125_f32, -2.4916_f32),
                (6, 1.4521_f32, -1.4521_f32),
                (6, 1.707_f32, -0.6674_f32),
                (7, 1.2221_f32, 0.0_f32),
                (6, 2.4916_f32, -0.4125_f32),
                (6, 2.4916_f32, 0.4125_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 2, 1],
                [1, 22, 1],
                [1, 24, 1],
                [2, 3, 1],
                [2, 6, 2],
                [3, 4, 1],
                [3, 16, 1],
                [4, 5, 2],
                [4, 7, 1],
                [5, 6, 1],
                [7, 8, 2],
                [8, 9, 1],
                [8, 12, 1],
                [9, 10, 1],
                [9, 16, 1],
                [10, 11, 1],
                [10, 13, 2],
                [11, 12, 2],
                [13, 14, 1],
                [14, 15, 1],
                [14, 19, 2],
                [15, 16, 1],
                [15, 17, 1],
                [16, 22, 1],
                [17, 18, 2],
                [17, 20, 1],
                [18, 19, 1],
                [20, 21, 2],
                [21, 22, 1],
                [21, 23, 1],
                [23, 24, 2],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.4521_f32, 1.4521_f32),
                (6, 1.707_f32, 0.6674_f32),
                (6, 0.6674_f32, 1.707_f32),
                (7, -0.0_f32, 1.2221_f32),
                (6, -0.6674_f32, 1.707_f32),
                (6, -0.4125_f32, 2.4916_f32),
                (6, 0.4125_f32, 2.4916_f32),
                (6, -1.4521_f32, 1.4521_f32),
                (6, -1.707_f32, 0.6674_f32),
                (7, -1.2221_f32, 0.0_f32),
                (6, -1.707_f32, -0.6674_f32),
                (6, -2.4916_f32, -0.4125_f32),
                (6, -2.4916_f32, 0.4125_f32),
                (6, -1.4521_f32, -1.4521_f32),
                (6, -0.6674_f32, -1.707_f32),
                (7, -0.0_f32, -1.2221_f32),
                (28, -0.0063_f32, 0.0208_f32),
                (6, 0.6674_f32, -1.707_f32),
                (6, 0.4125_f32, -2.4916_f32),
                (6, -0.4125_f32, -2.4916_f32),
                (6, 1.4521_f32, -1.4521_f32),
                (6, 1.707_f32, -0.6674_f32),
                (7, 1.2221_f32, 0.0_f32),
                (6, 2.4916_f32, -0.4125_f32),
                (6, 2.4916_f32, 0.4125_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 2, 1],
                [1, 22, 1],
                [1, 24, 1],
                [2, 3, 2],
                [2, 6, 1],
                [3, 4, 1],
                [4, 5, 2],
                [4, 7, 1],
                [5, 6, 1],
                [7, 8, 2],
                [8, 9, 1],
                [8, 12, 1],
                [9, 10, 1],
                [9, 16, 1],
                [10, 11, 1],
                [10, 13, 2],
                [11, 12, 2],
                [13, 14, 1],
                [14, 15, 2],
                [14, 19, 1],
                [15, 17, 1],
                [16, 22, 1],
                [17, 18, 2],
                [17, 20, 1],
                [18, 19, 1],
                [20, 21, 2],
                [21, 22, 1],
                [21, 23, 1],
                [23, 24, 2],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 1.4521_f32, 1.4521_f32),
                (6, 1.707_f32, 0.6674_f32),
                (6, 0.6674_f32, 1.707_f32),
                (7, -0.0_f32, 1.2221_f32),
                (6, -0.6674_f32, 1.707_f32),
                (6, -0.4125_f32, 2.4916_f32),
                (6, 0.4125_f32, 2.4916_f32),
                (6, -1.4521_f32, 1.4521_f32),
                (6, -1.707_f32, 0.6674_f32),
                (7, -1.2221_f32, 0.0_f32),
                (6, -1.707_f32, -0.6674_f32),
                (6, -2.4916_f32, -0.4125_f32),
                (6, -2.4916_f32, 0.4125_f32),
                (6, -1.4521_f32, -1.4521_f32),
                (6, -0.6674_f32, -1.707_f32),
                (7, -0.0_f32, -1.2221_f32),
                (6, 0.6674_f32, -1.707_f32),
                (6, 0.4125_f32, -2.4916_f32),
                (6, -0.4125_f32, -2.4916_f32),
                (6, 1.4521_f32, -1.4521_f32),
                (6, 1.707_f32, -0.6674_f32),
                (7, 1.2221_f32, 0.0_f32),
                (6, 2.4916_f32, -0.4125_f32),
                (6, 2.4916_f32, 0.4125_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 2],
                [0, 2, 1],
                [1, 21, 1],
                [1, 23, 1],
                [2, 3, 2],
                [2, 6, 1],
                [3, 4, 1],
                [4, 5, 2],
                [4, 7, 1],
                [5, 6, 1],
                [7, 8, 2],
                [8, 9, 1],
                [8, 12, 1],
                [9, 10, 1],
                [10, 11, 1],
                [10, 13, 2],
                [11, 12, 2],
                [13, 14, 1],
                [14, 15, 2],
                [14, 18, 1],
                [15, 16, 1],
                [16, 17, 2],
                [16, 19, 1],
                [17, 18, 1],
                [19, 20, 2],
                [20, 21, 1],
                [20, 22, 1],
                [22, 23, 2],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (7, 0.9191_f32, 1.4438_f32),
                (7, 0.2046_f32, 1.0312_f32),
                (7, 1.6336_f32, 1.0312_f32),
                (6, 1.6336_f32, 0.2062_f32),
                (6, 1.9388_f32, -0.4428_f32),
                (6, 1.3888_f32, -0.9653_f32),
                (6, 0.4813_f32, -0.5528_f32),
                (6, 0.9191_f32, -0.2062_f32),
                (6, 0.2046_f32, 0.2062_f32),
                (6, 0.9191_f32, -1.0312_f32),
                (6, 0.2046_f32, -1.4438_f32),
                (6, -0.5098_f32, -1.0312_f32),
                (6, -0.5098_f32, -0.2062_f32),
                (6, -1.2243_f32, 0.2062_f32),
                (6, -1.9388_f32, -0.2062_f32),
                (6, -1.6632_f32, -0.7603_f32),
                (6, -1.1274_f32, -1.0696_f32),
                (7, -1.9388_f32, -1.0312_f32),
                (7, -1.2243_f32, -1.4438_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 2, 1],
                [1, 8, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 7, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 8, 1],
                [7, 8, 1],
                [7, 9, 1],
                [8, 12, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [11, 16, 1],
                [11, 18, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [14, 17, 1],
                [15, 16, 1],
                [17, 18, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.5773_f32, 0.9186_f32),
                (8, 0.1357_f32, 0.2217_f32),
                (6, -0.6743_f32, 0.3782_f32),
                (6, -1.3016_f32, -0.1576_f32),
                (6, -2.0296_f32, 0.2307_f32),
                (6, -2.7298_f32, -0.2056_f32),
                (8, -2.702_f32, -1.0302_f32),
                (6, -1.9741_f32, -1.4184_f32),
                (6, -1.2739_f32, -0.9821_f32),
                (6, -0.612_f32, -1.4745_f32),
                (6, 0.1857_f32, -1.264_f32),
                (8, 0.5185_f32, -0.5091_f32),
                (6, 1.3428_f32, -0.5431_f32),
                (6, 2.0429_f32, -0.9794_f32),
                (6, 2.7298_f32, -0.5224_f32),
                (6, 2.5977_f32, 0.292_f32),
                (7, 2.7176_f32, 1.1082_f32),
                (7, 1.9784_f32, 1.4745_f32),
                (6, 1.4016_f32, 0.8847_f32),
                (6, 1.7843_f32, 0.1538_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 18, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 8, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [12, 19, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [15, 19, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.4011_f32, 1.0822_f32),
                (6, 1.1156_f32, 1.4947_f32),
                (6, 1.8301_f32, 1.0822_f32),
                (6, 1.8301_f32, 0.2572_f32),
                (6, 2.1206_f32, -0.3935_f32),
                (8, 0.8556_f32, -0.476_f32),
                (6, 1.1156_f32, -0.1553_f32),
                (6, 1.1156_f32, -0.9803_f32),
                (6, 0.4011_f32, -1.3928_f32),
                (6, 0.4011_f32, 0.2572_f32),
                (6, -0.3133_f32, -0.1553_f32),
                (6, -0.3133_f32, -0.9803_f32),
                (6, -0.9583_f32, 0.3591_f32),
                (6, -1.7626_f32, 0.1755_f32),
                (6, -2.1206_f32, -0.5678_f32),
                (6, -1.0984_f32, -0.2544_f32),
                (6, -1.7626_f32, -1.3111_f32),
                (6, -0.9583_f32, -1.4947_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 9, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 6, 1],
                [4, 5, 1],
                [5, 9, 1],
                [6, 7, 1],
                [6, 9, 1],
                [7, 8, 1],
                [8, 11, 1],
                [9, 10, 1],
                [10, 11, 1],
                [10, 12, 1],
                [11, 15, 1],
                [11, 17, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [14, 16, 1],
                [16, 17, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, 0.5382_f32, 0.7033_f32),
                (6, 1.1432_f32, 1.3633_f32),
                (6, 1.7207_f32, 1.0608_f32),
                (6, 1.5906_f32, 0.3553_f32),
                (6, 2.1426_f32, -0.2578_f32),
                (8, 1.8877_f32, -1.0424_f32),
                (6, 1.0807_f32, -1.214_f32),
                (6, 0.7836_f32, 0.1837_f32),
                (6, 0.1162_f32, 0.6687_f32),
                (6, 0.5287_f32, -0.6009_f32),
                (6, -0.2963_f32, -0.6009_f32),
                (6, -0.5513_f32, 0.1837_f32),
                (6, -0.7508_f32, -1.2894_f32),
                (6, -1.5725_f32, -1.3633_f32),
                (6, -2.1426_f32, -0.767_f32),
                (6, -1.0736_f32, -0.7492_f32),
                (6, -2.0319_f32, 0.0505_f32),
                (6, -1.3237_f32, 0.4736_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 9, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 7, 1],
                [4, 5, 1],
                [5, 6, 1],
                [6, 9, 1],
                [7, 8, 1],
                [7, 9, 1],
                [8, 11, 1],
                [9, 10, 1],
                [10, 11, 1],
                [10, 12, 1],
                [11, 15, 1],
                [11, 17, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [14, 16, 1],
                [16, 17, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.825_f32, 2.0426_f32),
                (7, -0.4125_f32, 1.3281_f32),
                (6, 0.4125_f32, 1.3281_f32),
                (6, 0.825_f32, 0.6137_f32),
                (6, 0.4125_f32, -0.1008_f32),
                (6, 0.825_f32, -0.8153_f32),
                (6, 1.65_f32, 0.6137_f32),
                (6, 2.0625_f32, -0.1008_f32),
                (6, 1.65_f32, -0.8153_f32),
                (6, -1.65_f32, 2.0426_f32),
                (8, -2.0625_f32, 1.3281_f32),
                (6, -1.65_f32, 0.6137_f32),
                (6, -2.0625_f32, -0.1008_f32),
                (6, -1.65_f32, -0.8153_f32),
                (6, -1.7791_f32, -1.6301_f32),
                (6, -1.0646_f32, -2.0426_f32),
                (7, -0.4125_f32, -1.5297_f32),
                (6, 0.4125_f32, -1.5297_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 9, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 2],
                [3, 6, 1],
                [4, 5, 1],
                [5, 8, 2],
                [5, 17, 1],
                [6, 7, 2],
                [7, 8, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 2],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.1713_f32, 1.5474_f32),
                (7, -0.7588_f32, 2.2618_f32),
                (6, 0.0662_f32, 2.2618_f32),
                (6, 0.4787_f32, 1.5474_f32),
                (6, 0.0662_f32, 0.8329_f32),
                (6, 0.5806_f32, 0.1879_f32),
                (6, 1.2988_f32, 1.637_f32),
                (6, 1.7713_f32, 0.9607_f32),
                (6, 1.4049_f32, 0.2215_f32),
                (6, -0.7588_f32, 0.8329_f32),
                (8, -1.2732_f32, 0.1879_f32),
                (6, -1.0896_f32, -0.6164_f32),
                (6, -1.7713_f32, -1.0812_f32),
                (6, -1.7096_f32, -1.9039_f32),
                (6, -0.9663_f32, -2.2618_f32),
                (6, -0.2847_f32, -1.7971_f32),
                (7, -0.3463_f32, -0.9744_f32),
                (6, 0.397_f32, -0.6164_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 9, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 2],
                [3, 6, 1],
                [4, 5, 1],
                [5, 8, 2],
                [5, 17, 1],
                [6, 7, 2],
                [7, 8, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 2],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.3572_f32, -0.825_f32),
                (6, -0.3572_f32, -1.65_f32),
                (6, 0.3572_f32, -2.0625_f32),
                (6, 1.0717_f32, -1.65_f32),
                (6, 1.0717_f32, -0.825_f32),
                (6, 0.3572_f32, -0.4125_f32),
                (6, 0.3572_f32, 0.4125_f32),
                (6, 1.0717_f32, 0.825_f32),
                (6, 1.7862_f32, -0.4125_f32),
                (6, 1.7862_f32, 0.4125_f32),
                (6, 2.5006_f32, 0.825_f32),
                (6, 2.5006_f32, 1.65_f32),
                (6, 1.7862_f32, 2.0625_f32),
                (6, 1.0717_f32, 1.65_f32),
                (6, 0.3572_f32, 2.0625_f32),
                (6, -0.3572_f32, 1.65_f32),
                (6, -0.3572_f32, 0.825_f32),
                (6, -1.0717_f32, 0.4125_f32),
                (6, -1.0717_f32, -0.4125_f32),
                (6, -1.7862_f32, 0.825_f32),
                (6, -2.5006_f32, 0.4125_f32),
                (6, -2.5006_f32, -0.4125_f32),
                (6, -1.7862_f32, -0.825_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 18, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [17, 19, 1],
                [18, 22, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.825_f32, -0.2767_f32),
                (6, -0.825_f32, -1.1017_f32),
                (6, -0.0_f32, -1.1017_f32),
                (6, 0.4125_f32, -1.8161_f32),
                (6, 1.2375_f32, -1.8161_f32),
                (6, 1.6078_f32, -2.5533_f32),
                (6, 2.4308_f32, -2.6108_f32),
                (6, 2.9001_f32, -1.9323_f32),
                (6, 1.65_f32, -1.1017_f32),
                (6, 2.5559_f32, -1.1826_f32),
                (6, 2.9684_f32, -0.4681_f32),
                (6, 2.5559_f32, 0.2464_f32),
                (6, 1.7309_f32, 0.2464_f32),
                (6, 1.3184_f32, 0.9608_f32),
                (6, 0.6039_f32, 1.3733_f32),
                (6, 0.6039_f32, 2.1983_f32),
                (6, -0.1105_f32, 2.6108_f32),
                (6, -0.825_f32, 2.1983_f32),
                (6, -0.825_f32, 1.3733_f32),
                (6, -1.5395_f32, 0.9608_f32),
                (6, -1.5395_f32, 0.1358_f32),
                (6, -2.2539_f32, 1.3733_f32),
                (6, -2.9684_f32, 0.9608_f32),
                (6, -2.9684_f32, 0.1358_f32),
                (6, -2.2539_f32, -0.2767_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 20, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [19, 20, 1],
                [19, 21, 1],
                [20, 24, 1],
                [21, 22, 1],
                [22, 23, 1],
                [23, 24, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.0717_f32, -0.2063_f32),
                (6, -1.0717_f32, -1.0313_f32),
                (6, -0.3572_f32, -1.4438_f32),
                (6, 0.3572_f32, -1.0313_f32),
                (6, 1.0717_f32, -1.4438_f32),
                (6, 1.0717_f32, -2.2688_f32),
                (6, 1.7862_f32, -2.6812_f32),
                (6, 2.5006_f32, -2.2688_f32),
                (6, 1.7862_f32, -1.0313_f32),
                (6, 2.5006_f32, -1.4438_f32),
                (6, 3.2151_f32, -1.0313_f32),
                (6, 3.2151_f32, -0.2063_f32),
                (6, 2.5006_f32, 0.2062_f32),
                (6, 2.5006_f32, 1.0312_f32),
                (6, 1.7862_f32, 1.4437_f32),
                (6, 1.7862_f32, 2.2687_f32),
                (6, 1.0717_f32, 2.6812_f32),
                (6, 0.3572_f32, 2.2687_f32),
                (6, 0.3572_f32, 1.4437_f32),
                (6, -0.3572_f32, 1.0312_f32),
                (6, -1.0717_f32, 1.4437_f32),
                (6, -1.7862_f32, 1.0312_f32),
                (6, -1.7862_f32, 0.2062_f32),
                (6, -2.5006_f32, 1.4437_f32),
                (6, -3.2151_f32, 1.0312_f32),
                (6, -3.2151_f32, 0.2062_f32),
                (6, -2.5006_f32, -0.2063_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 22, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 2],
                [18, 19, 1],
                [19, 20, 1],
                [20, 21, 1],
                [21, 22, 1],
                [21, 23, 1],
                [22, 26, 1],
                [23, 24, 1],
                [24, 25, 1],
                [25, 26, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.9629_f32, 0.0063_f32),
                (6, -0.5504_f32, -0.7082_f32),
                (6, 0.2746_f32, -0.7082_f32),
                (6, 0.6871_f32, -1.4226_f32),
                (6, 1.5121_f32, -1.4226_f32),
                (6, 1.9246_f32, -2.1371_f32),
                (6, 2.7496_f32, -2.1371_f32),
                (6, 3.1621_f32, -1.4226_f32),
                (6, 1.9246_f32, -0.7082_f32),
                (6, 2.7496_f32, -0.7082_f32),
                (6, 3.1621_f32, 0.0063_f32),
                (6, 2.7496_f32, 0.7082_f32),
                (6, 1.9246_f32, 0.7082_f32),
                (6, 1.5121_f32, 1.4226_f32),
                (6, 0.6871_f32, 1.4226_f32),
                (6, 0.2746_f32, 2.1371_f32),
                (6, -0.5504_f32, 2.1371_f32),
                (6, -0.9629_f32, 1.4226_f32),
                (6, -1.7331_f32, 1.127_f32),
                (6, -1.7331_f32, 0.302_f32),
                (6, -2.4476_f32, 1.5395_f32),
                (6, -3.1621_f32, 1.127_f32),
                (6, -3.1621_f32, 0.302_f32),
                (6, -2.4476_f32, -0.1105_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 19, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [4, 5, 1],
                [4, 8, 1],
                [5, 6, 1],
                [6, 7, 1],
                [7, 9, 1],
                [8, 9, 1],
                [9, 10, 1],
                [10, 11, 1],
                [11, 12, 1],
                [12, 13, 1],
                [13, 14, 1],
                [14, 15, 1],
                [15, 16, 1],
                [16, 17, 1],
                [17, 18, 1],
                [18, 19, 1],
                [18, 20, 1],
                [19, 23, 1],
                [20, 21, 1],
                [21, 22, 1],
                [22, 23, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.7634_f32, 2.7232_f32),
                (6, -1.7634_f32, 1.8982_f32),
                (6, -0.9384_f32, 1.8982_f32),
                (6, -0.9384_f32, 2.7232_f32),
                (6, -2.1145_f32, 1.5083_f32),
                (6, -1.2895_f32, 1.5083_f32),
                (6, -2.1145_f32, 2.3333_f32),
                (6, -1.2895_f32, 2.3333_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [0, 6, 1],
                [1, 2, 1],
                [1, 4, 1],
                [2, 3, 1],
                [2, 5, 1],
                [3, 7, 1],
                [4, 5, 1],
                [4, 6, 1],
                [5, 7, 1],
                [6, 7, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -1.808_f32, 0.4902_f32),
                (7, -2.5225_f32, 0.0777_f32),
                (6, -2.5225_f32, -0.7474_f32),
                (6, -1.808_f32, -1.1598_f32),
                (6, -1.0935_f32, -0.7474_f32),
                (7, -1.0935_f32, 0.0777_f32),
                (6, -1.5071_f32, -0.1127_f32),
                (6, -2.042_f32, -0.5793_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 5, 1],
                [0, 6, 1],
                [1, 2, 1],
                [2, 3, 1],
                [3, 4, 1],
                [3, 7, 1],
                [4, 5, 1],
                [6, 7, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -0.5833_f32, -0.0_f32),
                (6, 0.0_f32, 0.5833_f32),
                (6, 0.5833_f32, -0.0_f32),
                (6, 0.0_f32, -0.5833_f32),
                (6, 0.1458_f32, -0.0_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [1, 2, 1],
                [1, 4, 1],
                [2, 3, 1],
                [3, 4, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    {
        let mut graph = Graph::default();
        let component = graph.add_component();
        add_atoms(
            &mut graph,
            component,
            &[
                (6, -6.0_f32, 7.8125_f32),
                (6, -4.46_f32, 7.8125_f32),
                (6, -3.69_f32, 6.4788_f32),
                (6, -6.77_f32, 6.4788_f32),
                (6, -6.0_f32, 5.1451_f32),
                (6, -4.46_f32, 5.1451_f32),
                (6, -2.9954_f32, 7.3366_f32),
                (6, -2.9954_f32, 5.621_f32),
                (6, -5.2637_f32, 6.1586_f32),
            ],
        );
        add_bonds(
            &mut graph,
            component,
            &[
                [0, 1, 1],
                [0, 3, 1],
                [1, 2, 1],
                [1, 6, 1],
                [2, 5, 1],
                [3, 4, 1],
                [3, 8, 1],
                [4, 5, 1],
                [5, 7, 1],
                [6, 7, 1],
                [6, 8, 1],
            ],
        );
        templates.push(Template { graph, component });
    }
    templates
}
