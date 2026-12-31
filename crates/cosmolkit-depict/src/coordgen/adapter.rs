//! The pinned in-memory RDKit CoordGen adapter; no runtime installation authority.
use super::engine::Engine;
use super::graph::{AtomIndex, BondStereo, BondStereoInfo, Graph};
use super::maths::Point;
use crate::coordgen_values::{CoordGenParams, CoordGenTemplate};
use cosmolkit_core::{RingInfo, ValenceAssignment};
use cosmolkit_model::{BondOrder, BondStereo as NativeBondStereo};
use cosmolkit_model::{CoordinateBlock, MoleculeProperties, TopologyBlock};
use cosmolkit_search::{
    SearchTarget, SubstructMatchError, SubstructMatchParams, try_get_substruct_matches_with_params,
};
use std::collections::BTreeMap;

pub(crate) struct Input<'a> {
    pub topology: &'a TopologyBlock,
    pub properties: &'a MoleculeProperties,
    pub coordinate_map: &'a BTreeMap<cosmolkit_model::AtomId, [f64; 2]>,
    pub template: Option<&'a CoordGenTemplate>,
    pub params: &'a CoordGenParams,
    pub ring_info: Option<&'a RingInfo>,
    pub valence: Option<&'a ValenceAssignment>,
    pub query_state: Option<cosmolkit_model::QueryStateRef<'a>>,
}
pub(crate) struct Output {
    pub coordinates: Vec<[f64; 2]>,
    pub clean_pose: bool,
}
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum AdapterError {
    TemplateMatch(SubstructMatchError),
    QueryState(cosmolkit_model::QueryStateError),
}

pub(crate) fn generate(input: Input<'_>) -> Result<Output, AdapterError> {
    // RDKit✔️✔️:   bool hasTemplateMatch = false;
    // RDKit✔️✔️:   MatchVectType mv;
    // RDKit✔️✔️:   if (params->templateMol && params->templateMol->getNumConformers() == 1) {
    // RDKit✔️✔️:     if (SubstructMatch(mol, *(params->templateMol), mv)) {
    // RDKit✔️✔️:       hasTemplateMatch = true;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   // if we're doing coordinate minimization it makes our life easier to
    // RDKit✔️✔️:   // start by translating to the origin
    // RDKit✔️✔️:   RDGeom::Point3D centroid{0.0, 0.0, 0.0};
    // RDKit✔️✔️:   std::vector<sketcherMinimizerAtom *> ats(mol.getNumAtoms());
    // RDKit✔️✔️:   for (auto atit = mol.beginAtoms(); atit != mol.endAtoms(); ++atit) {
    // RDKit✔️✔️:     auto oatom = *atit;
    // RDKit✔️✔️:     auto atom = min_mol->addNewAtom();
    // RDKit✔️✔️:     atom->molecule = min_mol;  // seems like this should be in addNewAtom()
    // RDKit✔️✔️:     atom->atomicNumber = oatom->getAtomicNum();
    // RDKit✔️✔️:     atom->charge = oatom->getFormalCharge();
    // RDKit✔️✔️:     if (hasTemplateMatch ||
    // RDKit✔️✔️:         params->coordMap.find(oatom->getIdx()) != params->coordMap.end()) {
    // RDKit✔️✔️:       atom->constrained = params->dbg_useConstrained;
    // RDKit✔️✔️:       atom->fixed = params->dbg_useFixed;
    // RDKit✔️✔️:       if (hasTemplateMatch) {
    // RDKit✔️✔️:         for (auto &pr : mv) {
    // RDKit✔️✔️:           if (pr.second == static_cast<int>(oatom->getIdx())) {
    // RDKit✔️✔️:             const RDGeom::Point3D &coords =
    // RDKit✔️✔️:                 params->templateMol->getConformer().getAtomPos(pr.first);
    // RDKit✔️✔️:             atom->templateCoordinates = sketcherMinimizerPointF(
    // RDKit✔️✔️:                 coords.x * scaleFactor, coords.y * scaleFactor);
    // RDKit✔️✔️:             break;
    // RDKit✔️✔️:           }
    // RDKit✔️✔️:         }
    // RDKit✔️✔️:       } else {
    // RDKit✔️✔️:         const RDGeom::Point2D &coords =
    // RDKit✔️✔️:             params->coordMap.find(oatom->getIdx())->second;
    // RDKit✔️✔️:         atom->templateCoordinates = sketcherMinimizerPointF(
    // RDKit✔️✔️:             coords.x * scaleFactor, coords.y * scaleFactor);
    // RDKit✔️✔️:       }
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:     ats[oatom->getIdx()] = atom;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   std::vector<sketcherMinimizerBond *> bnds(mol.getNumBonds());
    // RDKit✔️✔️:   for (auto bndit = mol.beginBonds(); bndit != mol.endBonds(); ++bndit) {
    // RDKit✔️✔️:     auto obnd = *bndit;
    // RDKit✔️✔️:     auto bnd = min_mol->addNewBond(ats[obnd->getBeginAtomIdx()],
    // RDKit✔️✔️:                                    ats[obnd->getEndAtomIdx()]);
    // RDKit✔️✔️:     // FIX: This is no doubt wrong
    // RDKit✔️✔️:     switch (obnd->getBondType()) {
    // RDKit✔️✔️:       case Bond::ZERO:
    // RDKit✔️✔️:         bnd->bondOrder = 0;
    // RDKit✔️✔️:         break;
    // RDKit✔️✔️:       case Bond::SINGLE:
    // RDKit✔️✔️:         bnd->bondOrder = 1;
    // RDKit✔️✔️:         break;
    // RDKit✔️✔️:       case Bond::DOUBLE:
    // RDKit✔️✔️:         bnd->bondOrder = 2;
    // RDKit✔️✔️:         break;
    // RDKit✔️✔️:       case Bond::TRIPLE:
    // RDKit✔️✔️:         bnd->bondOrder = 3;
    // RDKit✔️✔️:         break;
    // RDKit✔️✔️:       case Bond::AROMATIC:
    // RDKit✔️✔️:         bnd->bondOrder = 1;
    // RDKit✔️✔️:         break;
    // RDKit✔️✔️:       default:
    // RDKit✔️✔️:         BOOST_LOG(rdWarningLog) << "unrecognized bond type";
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:     bnds[obnd->getIdx()] = bnd;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   // setup double bond stereo
    // RDKit✔️✔️:   min_mol->assignBondsAndNeighbors(ats, bnds);
    // RDKit✔️✔️:   for (auto bndit = mol.beginBonds(); bndit != mol.endBonds(); ++bndit) {
    // RDKit✔️✔️:     auto obnd = *bndit;
    // RDKit✔️✔️:     if (obnd->getBondType() != Bond::DOUBLE ||
    // RDKit✔️✔️:         obnd->getStereo() <= Bond::STEREOANY ||
    // RDKit✔️✔️:         obnd->getStereo() > Bond::STEREOTRANS ||
    // RDKit✔️✔️:         obnd->getStereoAtoms().size() < 2) {
    // RDKit✔️✔️:       continue;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:
    // RDKit✔️✔️:     sketcherMinimizerBondStereoInfo sinfo;
    // RDKit✔️✔️:     sinfo.atom1 = ats[obnd->getStereoAtoms()[0]];
    // RDKit✔️✔️:     sinfo.atom2 = ats[obnd->getStereoAtoms()[1]];
    // RDKit✔️✔️:     sinfo.stereo = (obnd->getStereo() == Bond::STEREOZ ||
    // RDKit✔️✔️:                     obnd->getStereo() == Bond::STEREOCIS)
    // RDKit✔️✔️:                        ? sketcherMinimizerBondStereoInfo::cis
    // RDKit✔️✔️:                        : sketcherMinimizerBondStereoInfo::trans;
    // RDKit✔️✔️:     auto bnd = bnds[obnd->getIdx()];
    // RDKit✔️✔️:     bnd->setStereoChemistry(sinfo);
    // RDKit✔️✔️:     bnd->setAbsoluteStereoFromStereoInfo();
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   minimizer.initialize(min_mol);
    // RDKit✔️✔️:   minimizer.runGenerateCoordinates();
    // Behavior: ordinary Molecule carriers and original source atom/bond order;
    // template matching is the existing exact typed owner with native flags.
    // Source MAE loading is compiled out; no file/environment option is exposed.
    // Cost: one source working graph, source vectors, first-match VF2 and one
    // output allocation. The immutable query snapshot is borrowed, not rebuilt.
    let _properties = input.properties; // source adapter does not read molecule properties
    let empty_coordinates = CoordinateBlock::default();
    let matches = if let Some(template) = input.template {
        let target = SearchTarget::new(
            input.topology,
            &empty_coordinates,
            &input.topology.stereo_groups,
            input.ring_info,
            input.valence,
        );
        let target = match input.query_state {
            Some(state) => target
                .try_with_query_state(state)
                .map_err(AdapterError::QueryState)?,
            None => target,
        };
        let params = SubstructMatchParams {
            max_matches: 1,
            recursion_possible: true,
            use_chirality: false,
            use_query_query_matches: false,
            ..Default::default()
        };
        try_get_substruct_matches_with_params(&target, template.query.as_ref(), &params)
            .map_err(AdapterError::TemplateMatch)?
    } else {
        Vec::new()
    };
    // Native bool overload returns false for an empty MatchVect, even if VF2
    // reports one empty-query match.
    let mapping = matches.first().filter(|m| !m.atom_mapping.is_empty());
    let mut g = Graph::default();
    let c = g.add_component();
    let scale = input.params.coordinate_scaling;
    for (index, atom) in input.topology.atoms.iter().enumerate() {
        let a = g.add_atom(c);
        g.atoms[a.0].atomic_number = atom.atomic_number() as i32;
        g.atoms[a.0].charge = atom.formal_charge() as i32;
        if mapping.is_some()
            || input
                .coordinate_map
                .contains_key(&cosmolkit_model::AtomId::new(index))
        {
            g.atoms[a.0].constrained = input.params.constrained;
            g.atoms[a.0].fixed = input.params.fixed;
            if let Some(mapping) = mapping {
                for (query, &target) in mapping.atom_mapping.iter().enumerate() {
                    if target.index() == index {
                        let coords =
                            input.template.expect("source matched template").coordinates[query];
                        g.atoms[a.0].template_coordinates =
                            Point::new((coords[0] * scale) as f32, (coords[1] * scale) as f32);
                        break;
                    }
                }
            } else {
                let coords = input.coordinate_map[&cosmolkit_model::AtomId::new(index)];
                g.atoms[a.0].template_coordinates =
                    Point::new((coords[0] * scale) as f32, (coords[1] * scale) as f32);
            }
        }
    }
    for bond in &input.topology.bonds {
        let b = g.add_bond(
            c,
            AtomIndex(bond.begin().index()),
            AtomIndex(bond.end().index()),
        );
        match bond.order() {
            BondOrder::Zero => g.bonds[b.0].order = 0,
            BondOrder::Single | BondOrder::Aromatic => g.bonds[b.0].order = 1,
            BondOrder::Double => g.bonds[b.0].order = 2,
            BondOrder::Triple => g.bonds[b.0].order = 3,
            _ => eprint!("unrecognized bond type"),
        }
    }
    let atoms = g.components[c.0].atoms.clone();
    let bonds = g.components[c.0].bonds.clone();
    super::graph::assign_bonds_and_neighbors(&mut g.atoms, &mut g.bonds, &atoms, &bonds);
    for (index, bond) in input.topology.bonds.iter().enumerate() {
        if bond.order() != BondOrder::Double
            || !matches!(
                bond.stereo(),
                NativeBondStereo::Z
                    | NativeBondStereo::E
                    | NativeBondStereo::Cis
                    | NativeBondStereo::Trans
            )
            || bond.stereo_atom_references().len() < 2
        {
            continue;
        }
        // Native accepts any width >=2 and reads exactly the first two.
        let refs = bond.stereo_atom_references();
        let b = bonds[index];
        g.bonds[b.0].stereo = BondStereoInfo {
            atom1: Some(AtomIndex(refs[0].index())),
            atom2: Some(AtomIndex(refs[1].index())),
            stereo: if matches!(bond.stereo(), NativeBondStereo::Z | NativeBondStereo::Cis) {
                BondStereo::Cis
            } else {
                BondStereo::Trans
            },
        };
        g.set_absolute_stereo_from_stereo_info(b);
    }
    let mut engine = Engine::initialize(
        g,
        c,
        input.params.minimizer_precision,
        false,
        false,
        false,
        input.params.treat_nonterminal_bonds_to_metal_as_zero_order,
    );
    engine.builder.macrocycles.legacy_search = input.params.legacy_macrocycle_search;
    let clean_pose = engine.run_generate_coordinates();
    let coordinates = export_coordinates(
        &engine,
        input.topology,
        scale,
        input.coordinate_map.is_empty() && input.template.is_none(),
    );
    Ok(Output {
        coordinates,
        clean_pose,
    })
}
fn export_coordinates(
    engine: &Engine,
    topology: &TopologyBlock,
    scale: f64,
    center: bool,
) -> Vec<[f64; 2]> {
    // RDKit✔️✔️:   auto conf = new Conformer(mol.getNumAtoms());
    // RDKit✔️✔️:   for (size_t i = 0; i < mol.getNumAtoms(); ++i) {
    // RDKit✔️✔️:     auto coords = RDGeom::Point3D(ats[i]->coordinates.x() / scaleFactor,
    // RDKit✔️✔️:                                   ats[i]->coordinates.y() / scaleFactor, 0.0);
    // RDKit✔️✔️:     conf->setAtomPos(i, coords);
    // RDKit✔️✔️:     // std::cerr << atom->coordinates << std::endl;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   conf->set3D(false);
    // RDKit✔️✔️:   mol.clearConformers();
    // RDKit✔️✔️:   auto res = mol.addConformer(conf, true);
    // RDKit✔️✔️:   if (params->coordMap.empty() && !params->templateMol) {
    // RDKit✔️✔️:     // center the coordinates
    // RDKit✔️✔️:     RDGeom::Transform3D tf;
    // RDKit✔️✔️:     auto centroid = MolTransforms::computeCentroid(*conf);
    // RDKit✔️✔️:     centroid *= -1;
    // RDKit✔️✔️:     tf.SetTranslation(centroid);
    // RDKit✔️✔️:     MolTransforms::transformConformer(*conf, tf);
    // RDKit✔️✔️:   }
    // Behavior: adapter divides each f32 in f64, then conditionally uses the
    // exact heavy-atom centroid/Transform3D expressions below. cleanPose false
    // is deliberately not converted to an error. Runtime owns conformer IDs.
    // Cost: same atom-ordered output and two linear centering walks.
    let mut coordinates: Vec<_> = engine
        .prepared
        .reference_atoms
        .iter()
        .map(|&a| {
            let p = engine.graph.atoms[a.0].coordinates;
            [p.x as f64 / scale, p.y as f64 / scale]
        })
        .collect();
    if center {
        center_coordinates(&mut coordinates, topology);
    }
    coordinates
}
fn center_coordinates(coordinates: &mut [[f64; 2]], topology: &TopologyBlock) {
    // RDKit✔️✔️: RDGeom::Point3D computeCentroid(const Conformer &conf, bool ignoreHs,
    // RDKit✔️✔️:                                 const std::vector<double> *weights) {
    // RDKit✔️✔️:   PRECONDITION(!weights || weights->size() >= conf.getNumAtoms(),
    // RDKit✔️✔️:                "bad weights vector");
    // RDKit✔️✔️:   RDGeom::Point3D res(0.0, 0.0, 0.0);
    // RDKit✔️✔️:   const ROMol &mol = conf.getOwningMol();
    // RDKit✔️✔️:   double wSum = 0.0;
    // RDKit✔️✔️:   for (unsigned int i = 0; i < conf.getNumAtoms(); ++i) {
    // RDKit✔️✔️:     if (ignoreHs && mol.getAtomWithIdx(i)->getAtomicNum() == 1) {
    // RDKit✔️✔️:       continue;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:     double w = (weights ? weights->at(i) : 1.0);
    // RDKit✔️✔️:     wSum += w;
    // RDKit✔️✔️:     res += conf.getAtomPos(i) * w;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   res /= wSum;
    // RDKit✔️✔️:   return res;
    // RDKit✔️✔️: }
    // RDKit✔️✔️: void Transform3D::TransformPoint(Point3D &pt) const {
    // RDKit✔️✔️:   double *data = d_data.get();
    // RDKit✔️✔️:   double x = data[0] * pt.x + data[1] * pt.y + data[2] * pt.z + data[3];
    // RDKit✔️✔️:   double y = data[4] * pt.x + data[5] * pt.y + data[6] * pt.z + data[7];
    // RDKit✔️✔️:   double z = data[8] * pt.x + data[9] * pt.y + data[10] * pt.z + data[11];
    // RDKit✔️✔️:   pt.x = x;
    // RDKit✔️✔️:   pt.y = y;
    // RDKit✔️✔️:   pt.z = z;
    // RDKit✔️✔️: }
    // RDKit✔️✔️:   constexpr Point3D &operator+=(const Point3D &other) {
    // RDKit✔️✔️:     x += other.x;
    // RDKit✔️✔️:     y += other.y;
    // RDKit✔️✔️:     z += other.z;
    // RDKit✔️✔️:     return *this;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   constexpr Point3D &operator*=(double scale) {
    // RDKit✔️✔️:     x *= scale;
    // RDKit✔️✔️:     y *= scale;
    // RDKit✔️✔️:     z *= scale;
    // RDKit✔️✔️:     return *this;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   constexpr Point3D &operator/=(double scale) {
    // RDKit✔️✔️:     x /= scale;
    // RDKit✔️✔️:     y /= scale;
    // RDKit✔️✔️:     z /= scale;
    // RDKit✔️✔️:     return *this;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️: Point3D operator*(const Point3D &p1, double v) {
    // RDKit✔️✔️:   Point3D res;
    // RDKit✔️✔️:   res.x = p1.x * v;
    // RDKit✔️✔️:   res.y = p1.y * v;
    // RDKit✔️✔️:   res.z = p1.z * v;
    // RDKit✔️✔️:   return res;
    // RDKit✔️✔️: }
    // RDKit✔️✔️:   Transform3D() : RDNumeric::SquareMatrix<double>(DIM_3D, 0.0) {
    // RDKit✔️✔️:     for (unsigned int i = 0; i < DIM_3D; i++) {
    // RDKit✔️✔️:       unsigned int id = i * (DIM_3D + 1);
    // RDKit✔️✔️:       d_data[id] = 1.0;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // RDKit✔️✔️: void Transform3D::SetTranslation(const Point3D &move) {
    // RDKit✔️✔️:   unsigned int i = DIM_3D - 1;
    // RDKit✔️✔️:   double *data = d_data.get();
    // RDKit✔️✔️:   data[i] = move.x;
    // RDKit✔️✔️:   i += DIM_3D;
    // RDKit✔️✔️:   data[i] = move.y;
    // RDKit✔️✔️:   i += DIM_3D;
    // RDKit✔️✔️:   data[i] = move.z;
    // RDKit✔️✔️:   i += DIM_3D;
    // RDKit✔️✔️:   data[i] = 1.0;
    // RDKit✔️✔️: }
    // Behavior: preserve default ignoreHs=true, division by zero, multiplication
    // by1, source summation order, negative translation, and every zero term.
    // Cost: source two linear walks, constant auxiliary storage.
    let mut centroid = [0.0f64; 3];
    let mut weight = 0.0;
    for (position, atom) in coordinates.iter().zip(&topology.atoms) {
        if atom.atomic_number() == 1 {
            continue;
        }
        weight += 1.0;
        centroid[0] += position[0] * 1.0;
        centroid[1] += position[1] * 1.0;
        centroid[2] += 0.0 * 1.0;
    }
    for value in &mut centroid {
        *value /= weight;
        *value *= -1.0;
    }
    for p in coordinates {
        let x = 1.0 * p[0] + 0.0 * p[1] + 0.0 * 0.0 + centroid[0];
        let y = 0.0 * p[0] + 1.0 * p[1] + 0.0 * 0.0 + centroid[1];
        p[0] = x;
        p[1] = y;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmolkit_model::{Atom, AtomId, AtomSpec, Bond, BondId, BondSpec, Element};
    fn topology(elements: &[Element], edges: &[(usize, usize, BondOrder)]) -> TopologyBlock {
        let atoms = elements
            .iter()
            .enumerate()
            .map(|(i, &e)| Atom::from_spec(AtomId::new(i), AtomSpec::new(e)))
            .collect();
        let bonds = edges
            .iter()
            .enumerate()
            .map(|(i, &(a, b, o))| {
                Bond::from_spec(
                    BondId::new(i),
                    BondSpec::new(AtomId::new(a), AtomId::new(b), o),
                )
            })
            .collect();
        TopologyBlock::try_from_parts(atoms, bonds, Vec::new(), Vec::new()).unwrap()
    }
    fn run(
        topology: &TopologyBlock,
        map: &BTreeMap<cosmolkit_model::AtomId, [f64; 2]>,
        params: &CoordGenParams,
    ) -> Output {
        generate(Input {
            topology,
            properties: &MoleculeProperties::default(),
            coordinate_map: map,
            template: params.template.as_ref(),
            params,
            ring_info: None,
            valence: None,
            query_state: None,
        })
        .unwrap()
    }
    #[test]
    fn adapter_scaling_centers_heavy_atoms_and_preserves_all_hydrogen_nan() {
        let t = topology(&[Element::C, Element::H], &[(0, 1, BondOrder::Single)]);
        let out = run(&t, &BTreeMap::new(), &CoordGenParams::default());
        assert_eq!(out.coordinates[0], [0.0, 0.0]);
        assert!((out.coordinates[1][0].hypot(out.coordinates[1][1]) - 1.0).abs() < 0.001);
        let t = topology(&[Element::H], &[]);
        let out = run(&t, &BTreeMap::new(), &CoordGenParams::default());
        assert!(out.coordinates[0].iter().all(|v| v.is_nan()));
        let t = topology(&[], &[]);
        let out = run(&t, &BTreeMap::new(), &CoordGenParams::default());
        assert!(out.clean_pose);
        assert!(out.coordinates.is_empty());
    }
    #[test]
    fn template_match_supersedes_map_and_flags_unmatched_atoms() {
        let t = topology(&[Element::C, Element::N], &[(0, 1, BondOrder::Single)]);
        let template = topology(&[Element::C], &[]);
        let template = CoordGenTemplate::snapshot(&template, vec![[2.0, 3.0]]).unwrap();
        let params = CoordGenParams {
            fixed: true,
            template: Some(template),
            ..Default::default()
        };
        let out = run(
            &t,
            &BTreeMap::from([(0.into(), [9.0, 8.0]), (1.into(), [7.0, 6.0])]),
            &params,
        );
        assert_eq!(out.coordinates, [[2.0, 3.0], [0.0, 0.0]]);
    }
    #[test]
    fn unmatched_template_and_extra_map_key_disable_source_centering() {
        let t = topology(&[Element::C, Element::C], &[(0, 1, BondOrder::Single)]);
        let template = topology(&[Element::O], &[]);
        let params = CoordGenParams {
            template: Some(CoordGenTemplate::snapshot(&template, vec![[100.0, 200.0]]).unwrap()),
            ..Default::default()
        };
        let out = run(&t, &BTreeMap::new(), &params);
        let extra = run(
            &t,
            &BTreeMap::from([(99.into(), [7.0, 8.0])]),
            &CoordGenParams::default(),
        );
        assert_eq!(out.coordinates, extra.coordinates);
        let centered = run(&t, &BTreeMap::new(), &CoordGenParams::default());
        assert_ne!(centered.coordinates, out.coordinates);
    }
    #[test]
    fn snapshot_preserves_plain_atom_charge_and_explicit_bond_query() {
        use cosmolkit_model::{BondQueryPredicate, QueryNode};
        let target = topology(&[Element::C, Element::N], &[(0, 1, BondOrder::Single)]);
        let atoms = vec![
            Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::C)),
            Atom::from_spec(AtomId::new(1), AtomSpec::new(Element::N)),
        ];
        let query_bond = Bond::from_spec(
            BondId::new(0),
            BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Double)
                .with_query(QueryNode::predicate(BondQueryPredicate::Any)),
        );
        let template =
            TopologyBlock::try_from_parts(atoms, vec![query_bond], Vec::new(), Vec::new()).unwrap();
        let params = CoordGenParams {
            fixed: true,
            template: Some(
                CoordGenTemplate::snapshot(&template, vec![[1.0, 2.0], [2.0, 2.0]]).unwrap(),
            ),
            ..Default::default()
        };
        let out = run(&target, &BTreeMap::new(), &params);
        assert_eq!(out.coordinates, [[1.0, 2.0], [2.0, 2.0]]);
        let charged = TopologyBlock::try_from_parts(
            vec![Atom::from_spec(
                AtomId::new(0),
                AtomSpec::new(Element::C).with_formal_charge(1),
            )],
            Vec::new(),
            Vec::new(),
            Vec::new(),
        )
        .unwrap();
        let params = CoordGenParams {
            fixed: true,
            template: Some(CoordGenTemplate::snapshot(&charged, vec![[100.0, 200.0]]).unwrap()),
            ..Default::default()
        };
        let out = run(&target, &BTreeMap::new(), &params);
        assert_ne!(out.coordinates[0], [100.0, 200.0]);
    }

    #[test]
    fn public_backend_is_explicit_and_force_rdkit_has_priority() {
        use crate::{Compute2DCoordinatesParams, Coordinate2DBackend, compute_2d_coordinates};
        let target = topology(&[Element::C, Element::C], &[(0, 1, BondOrder::Single)]);
        let properties = MoleculeProperties::default();
        let baseline =
            compute_2d_coordinates(&target, &properties, &Compute2DCoordinatesParams::default())
                .unwrap();
        let forced = compute_2d_coordinates(
            &target,
            &properties,
            &Compute2DCoordinatesParams {
                backend: Coordinate2DBackend::CoordGen,
                force_rdkit: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(baseline, forced);
        let generated = compute_2d_coordinates(
            &target,
            &properties,
            &Compute2DCoordinatesParams {
                backend: Coordinate2DBackend::CoordGen,
                ..Default::default()
            },
        )
        .unwrap();
        let p = generated.coordinates();
        assert!(((p[0][0] - p[1][0]).hypot(p[0][1] - p[1][1]) - 1.0).abs() < 0.001);
    }
    #[test]
    fn macrocycle_perfect_fit_preserves_double_bond_constraints() {
        // The first batch has a zero-penalty Z/E/E fit. The final batch
        // has no valid fit, so CoordGen 3.0.2 falls back to opening the ring.
        let stereo = [
            (0, NativeBondStereo::Z),
            (2, NativeBondStereo::E),
            (5, NativeBondStereo::E),
        ];
        let edges: Vec<_> = (0..13)
            .map(|i| {
                let order = if stereo.iter().any(|&(b, _)| i == b) {
                    BondOrder::Double
                } else {
                    BondOrder::Single
                };
                (i, (i + 1) % 13, order)
            })
            .collect();
        let mut ring = topology(&[Element::C; 13], &edges);
        for (i, tag) in stereo {
            ring.bonds[i].set_stereo_atoms(Some([AtomId::new((i + 12) % 13), AtomId::new(i + 2)]));
            ring.bonds[i].set_stereo(tag).unwrap();
        }
        let current = run(&ring, &BTreeMap::new(), &CoordGenParams::default());
        let legacy = run(
            &ring,
            &BTreeMap::new(),
            &CoordGenParams {
                legacy_macrocycle_search: true,
                ..Default::default()
            },
        );
        assert_ne!(current.coordinates, legacy.coordinates);
        let xy = current.coordinates;
        for (i, tag) in stereo {
            let [x, y] = xy[i];
            let [u, v] = xy[i + 1];
            let side = |[a, b]: [f64; 2]| (u - x) * (b - y) - (v - y) * (a - x);
            let product = side(xy[(i + 12) % 13]) * side(xy[i + 2]);
            assert!(if tag == NativeBondStereo::Z {
                product > 0.0
            } else {
                product < 0.0
            });
        }
    }
    #[test]
    fn stereo_import_uses_first_two_of_complete_native_reference_vector() {
        let mut t = topology(
            &[Element::C; 4],
            &[
                (0, 1, BondOrder::Single),
                (1, 2, BondOrder::Double),
                (2, 3, BondOrder::Single),
            ],
        );
        t.bonds[1].set_stereo_atoms(Some([AtomId::new(0), AtomId::new(3)]));
        t.bonds[1].set_stereo(NativeBondStereo::Z).unwrap();
        let pair = run(&t, &BTreeMap::new(), &CoordGenParams::default());
        let mut bonds = t.bonds.clone();
        bonds[1].set_source_stereo_atom_references(vec![
            AtomId::new(0),
            AtomId::new(3),
            AtomId::new(0),
        ]);
        let complete =
            TopologyBlock::try_from_parts(t.atoms.clone(), bonds, Vec::new(), Vec::new()).unwrap();
        let extended = run(&complete, &BTreeMap::new(), &CoordGenParams::default());
        assert_eq!(pair.coordinates, extended.coordinates);
    }

    #[test]
    fn query_template_factory_keeps_explicit_atom_predicate() {
        use cosmolkit_model::{AtomQueryPredicate, Conformer2D, QueryAtom, QueryGraph, QueryNode};
        let atom = Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::C));
        let query = QueryGraph::from_parts(
            vec![QueryAtom::from_parts(
                atom,
                QueryNode::predicate(AtomQueryPredicate::Any),
            )],
            Vec::new(),
            std::iter::empty(),
            vec![Conformer2D::new(29, vec![[2.0, 3.0]])],
            Vec::new(),
            Vec::new(),
        )
        .unwrap();
        let template = CoordGenTemplate::from_query_graph(
            &query,
            crate::CoordGenTemplateSelection::TwoD { id: 29 },
        )
        .unwrap();
        let target = topology(&[Element::O], &[]);
        let params = CoordGenParams {
            fixed: true,
            template: Some(template),
            ..Default::default()
        };
        assert_eq!(
            run(&target, &BTreeMap::new(), &params).coordinates,
            [[2.0, 3.0]]
        );
    }
}
