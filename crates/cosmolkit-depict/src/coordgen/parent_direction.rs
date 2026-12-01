//! Source parent-fragment orientation helpers.
use super::alignment;
use super::graph::{AtomIndex, BondIndex, FragmentIndex, Graph};
use super::maths::{self, BOND_LENGTH, EPSILON, Point};

pub(super) fn constrained(g: &Graph, f: FragmentIndex, position: Point, angle: f32) -> bool {
    // CoordGen❗✔️: bool sketcherMinimizer::alignWithParentDirectionConstrained(
    // CoordGen❗✔️:     sketcherMinimizerFragment* fragment,
    // CoordGen❗✔️:     const sketcherMinimizerPointF& position, float angle)
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     vector<sketcherMinimizerPointF> templates, plainCoordinates,
    // CoordGen❗✔️:         flippedCoordinates;
    // CoordGen❗✔️:     float sine = sin(angle);
    // CoordGen❗✔️:     float cosine = cos(angle);
    // CoordGen❗✔️:     for (const auto& atom : fragment->_coordinates) {
    // CoordGen❗✔️:         if (atom.first->constrained) {
    // CoordGen❗✔️:             sketcherMinimizerPointF plainCoordinatesAtom = atom.second;
    // CoordGen❗✔️:             sketcherMinimizerPointF flippedCoordinatesAtom(
    // CoordGen❗✔️:                 plainCoordinatesAtom.x(), -plainCoordinatesAtom.y());
    // CoordGen❗✔️:             plainCoordinatesAtom.rotate(sine, cosine);
    // CoordGen❗✔️:             flippedCoordinatesAtom.rotate(sine, cosine);
    // CoordGen❗✔️:             templates.push_back(atom.first->templateCoordinates);
    // CoordGen❗✔️:             plainCoordinates.push_back(plainCoordinatesAtom + position);
    // CoordGen❗✔️:             flippedCoordinates.push_back(flippedCoordinatesAtom + position);
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     float scorePlain =
    // CoordGen❗✔️:         roundToTwoDecimalDigits(RMSD(templates, plainCoordinates));
    // CoordGen❗✔️:     float scoreFlipped =
    // CoordGen❗✔️:         roundToTwoDecimalDigits(RMSD(templates, flippedCoordinates));
    // CoordGen❗✔️:     return (scoreFlipped < scorePlain);
    // CoordGen❗✔️: }
    // Behavior/cost: same f32 trig, coordinate transforms and rounded RMSD comparison; actual stable Atom address-map traversal, same buffers and linear work.
    let mut templates = Vec::new();
    let mut plain = Vec::new();
    let mut flipped = Vec::new();
    let sine = angle.sin();
    let cosine = angle.cos();
    // Source coordinate map and this map both iterate actual Atom addresses;
    // preserve that order in the observable RMSD accumulation.
    for (key, &p) in &g.fragments[f].coordinates {
        let a = key.atom;
        if g.atoms[a.0].constrained {
            let mut p_plain = p;
            let mut p_flipped = Point::new(p.x, -p.y);
            p_plain.rotate(sine, cosine);
            p_flipped.rotate(sine, cosine);
            templates.push(g.atoms[a.0].template_coordinates);
            plain.push(p_plain + position);
            flipped.push(p_flipped + position);
        }
    }
    let plain_score = maths::round_two(alignment::rmsd(&templates, &plain));
    let flipped_score = maths::round_two(alignment::rmsd(&templates, &flipped));
    flipped_score < plain_score
}

pub(super) fn terminal_bonds(g: &Graph, f: FragmentIndex) -> Vec<BondIndex> {
    // CoordGen✔️✔️: vector<sketcherMinimizerBond*>
    // CoordGen✔️✔️: sketcherMinimizer::getAllTerminalBonds(sketcherMinimizerFragment* fragment)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bonds;
    // CoordGen✔️✔️:     for (auto bond : fragment->getBonds()) {
    // CoordGen✔️✔️:         if (bond->isResidueInteraction()) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (bond->startAtom->neighbors.size() == 1 ||
    // CoordGen✔️✔️:             bond->endAtom->neighbors.size() == 1) {
    // CoordGen✔️✔️:             bonds.push_back(bond);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto child : fragment->_children) {
    // CoordGen✔️✔️:         bonds.push_back(child->_bondToParent);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (fragment->getParent()) {
    // CoordGen✔️✔️:         bonds.push_back(fragment->_bondToParent);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return bonds;
    // CoordGen✔️✔️: }
    // Behavior/cost: same local-bond/child-bond/parent-bond order and possible duplicates; adapter has no residue interactions, linear append cost.
    let mut bonds = Vec::new();
    for &b in &g.fragments[f].bonds {
        let bond = &g.bonds[b.0];
        if g.atoms[bond.start.0].neighbors.len() == 1 || g.atoms[bond.end.0].neighbors.len() == 1 {
            bonds.push(b);
        }
    }
    for &child in &g.fragments[f].children {
        bonds.push(
            g.fragments[child]
                .bond_to_parent
                .expect("source child parent bond"),
        );
    }
    if g.fragments[f].parent.is_some() {
        bonds.push(
            g.fragments[f]
                .bond_to_parent
                .expect("source fragment parent bond"),
        );
    }
    bonds
}

pub(super) fn directions_to_align_with(g: &Graph, f: FragmentIndex) -> Vec<(Point, f32)> {
    // CoordGen✔️✔️: vector<std::pair<sketcherMinimizerPointF, float>>
    // CoordGen✔️✔️: sketcherMinimizer::findDirectionsToAlignWith(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<std::pair<sketcherMinimizerPointF, float>> chainDirs;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     sketcherMinimizerPointF origin =
    // CoordGen✔️✔️:         (fragment->_bondToParent->startAtom->coordinates +
    // CoordGen✔️✔️:          fragment->_bondToParent->endAtom->coordinates) *
    // CoordGen✔️✔️:         0.5;
    // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> parentEndBonds =
    // CoordGen✔️✔️:         getAllTerminalBonds(fragment->getParent());
    // CoordGen✔️✔️:     for (auto bond : parentEndBonds) {
    // CoordGen✔️✔️:         if (bond->endAtom->fragment == fragment) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerPointF direction =
    // CoordGen✔️✔️:             origin -
    // CoordGen✔️✔️:             (bond->startAtom->coordinates + bond->endAtom->coordinates) * 0.5;
    // CoordGen✔️✔️:         direction.normalize();
    // CoordGen✔️✔️:         float score = 1.f;
    // CoordGen✔️✔️:         if (bond->bondOrder == 2) {
    // CoordGen✔️✔️:             score *= SCORE_MULTIPLIER_FOR_DOUBLE_BONDS;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if ((bond->startAtom->neighbors.size() == 1 &&
    // CoordGen✔️✔️:              bond->startAtom->atomicNumber != 6) ||
    // CoordGen✔️✔️:             (bond->endAtom->neighbors.size() == 1 &&
    // CoordGen✔️✔️:              bond->endAtom->atomicNumber != 6)) {
    // CoordGen✔️✔️:             score *= SCORE_MULTIPLIER_FOR_SINGLE_BONDED_HETEROATOMS;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (bond->endAtom->fragment != fragment->getParent() ||
    // CoordGen✔️✔️:             bond->startAtom->fragment != fragment->getParent()) {
    // CoordGen✔️✔️:             score = bond->endAtom->fragment->longestChainFromHere *
    // CoordGen✔️✔️:                     SCORE_MULTIPLIER_FOR_FRAGMENTS;
    // CoordGen✔️✔️:             if (fragment->getParent()->getParent() &&
    // CoordGen✔️✔️:                 bond->startAtom->fragment ==
    // CoordGen✔️✔️:                     fragment->getParent()->getParent()) {
    // CoordGen✔️✔️:                 score *= 100;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         chainDirs.emplace_back(direction, score);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return chainDirs;
    // CoordGen✔️✔️: }
    // Behavior/cost: same ordered terminal directions, overridden fragment score and grandparent multiplier; linear source traversal.
    let mut directions = Vec::new();
    let b = g.fragments[f]
        .bond_to_parent
        .expect("source child parent bond");
    let bond = &g.bonds[b.0];
    let origin = (g.atoms[bond.start.0].coordinates + g.atoms[bond.end.0].coordinates) * 0.5;
    let parent = g.fragments[f].parent.expect("source fragment parent");
    for b in terminal_bonds(g, parent) {
        let bond = &g.bonds[b.0];
        if g.atoms[bond.end.0].fragment == Some(f) {
            continue;
        }
        let mut direction =
            origin - (g.atoms[bond.start.0].coordinates + g.atoms[bond.end.0].coordinates) * 0.5;
        direction.normalize();
        let mut score = 1.0_f32;
        if bond.order == 2 {
            score *= 0.82_f32;
        }
        if (g.atoms[bond.start.0].neighbors.len() == 1 && g.atoms[bond.start.0].atomic_number != 6)
            || (g.atoms[bond.end.0].neighbors.len() == 1 && g.atoms[bond.end.0].atomic_number != 6)
        {
            score *= 0.9_f32;
        }
        if g.atoms[bond.end.0].fragment != Some(parent)
            || g.atoms[bond.start.0].fragment != Some(parent)
        {
            let end_fragment = g.atoms[bond.end.0]
                .fragment
                .expect("source terminal bond end fragment");
            score = g.fragments[end_fragment].longest_chain * 0.1_f32;
            if g.fragments[parent].parent.is_some()
                && g.atoms[bond.start.0].fragment == g.fragments[parent].parent
            {
                score *= 100.0;
            }
        }
        directions.push((direction, score));
    }
    directions
}

pub(super) fn test_alignment(direction: Point, template: (Point, f32)) -> f32 {
    // CoordGen✔️✔️: float sketcherMinimizer::testAlignment(
    // CoordGen✔️✔️:     const sketcherMinimizerPointF& direction,
    // CoordGen✔️✔️:     const std::pair<sketcherMinimizerPointF, float>& templat)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float dot = sketcherMinimizerMaths::dotProduct(direction, templat.first);
    // CoordGen✔️✔️:     if (dot < 0) {
    // CoordGen✔️✔️:         dot = 0;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     float score = dot * dot;
    // CoordGen✔️✔️:     if (dot > 1 - SKETCHER_EPSILON) {
    // CoordGen✔️✔️:         score += 1000;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     score *= templat.second;
    // CoordGen✔️✔️:     return score;
    // CoordGen✔️✔️: }
    // Behavior/cost: same strict f32 dot clamp and near-parallel bonus, constant work.
    let mut dot = maths::dot(direction, template.0);
    if dot < 0.0 {
        dot = 0.0;
    }
    let mut score = dot * dot;
    if dot > 1.0_f32 - EPSILON {
        score += 1000.0;
    }
    score *= template.1;
    score
}

pub(super) fn score_directions(
    g: &mut Graph,
    f: FragmentIndex,
    angle: f32,
    directions: &[(Point, f32)],
    invert: &mut bool,
) -> Point {
    // CoordGen✔️✔️: sketcherMinimizerPointF sketcherMinimizer::scoreDirections(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment, float angle,
    // CoordGen✔️✔️:     const vector<std::pair<sketcherMinimizerPointF, float>>& directions,
    // CoordGen✔️✔️:     bool& invert)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float sine = sin(angle);
    // CoordGen✔️✔️:     float cosine = cos(angle);
    // CoordGen✔️✔️:     float bestScore = 0.f;
    // CoordGen✔️✔️:     sketcherMinimizerPointF bestDirection(1.f, 0.f);
    // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> terminalBonds =
    // CoordGen✔️✔️:         getAllTerminalBonds(fragment);
    // CoordGen✔️✔️:     for (auto bond : terminalBonds) {
    // CoordGen✔️✔️:         if (bond->startAtom->fragment != fragment) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerPointF bondDirectionPlain =
    // CoordGen✔️✔️:             (fragment->_coordinates[bond->startAtom] +
    // CoordGen✔️✔️:              fragment->_coordinates[bond->endAtom]) *
    // CoordGen✔️✔️:                 0.5 -
    // CoordGen✔️✔️:             sketcherMinimizerPointF(-bondLength * 0.5, 0);
    // CoordGen✔️✔️:         bondDirectionPlain.normalize();
    // CoordGen✔️✔️:         sketcherMinimizerPointF bondDirectionInverted(bondDirectionPlain.x(),
    // CoordGen✔️✔️:                                                       -bondDirectionPlain.y());
    // CoordGen✔️✔️:         bondDirectionPlain.rotate(sine, cosine);
    // CoordGen✔️✔️:         bondDirectionInverted.rotate(sine, cosine);
    // CoordGen✔️✔️:         float scoreModifier = 1.f;
    // CoordGen✔️✔️:         if (bond->bondOrder == 2) {
    // CoordGen✔️✔️:             scoreModifier *= SCORE_MULTIPLIER_FOR_DOUBLE_BONDS;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if ((bond->startAtom->neighbors.size() == 1 &&
    // CoordGen✔️✔️:              bond->startAtom->atomicNumber != 6) ||
    // CoordGen✔️✔️:             (bond->endAtom->neighbors.size() == 1 &&
    // CoordGen✔️✔️:              bond->endAtom->atomicNumber != 6)) {
    // CoordGen✔️✔️:             scoreModifier *= SCORE_MULTIPLIER_FOR_SINGLE_BONDED_HETEROATOMS;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (bond->endAtom->fragment != fragment) {
    // CoordGen✔️✔️:             scoreModifier = bond->endAtom->fragment->longestChainFromHere *
    // CoordGen✔️✔️:                             SCORE_MULTIPLIER_FOR_FRAGMENTS;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (const auto& direction : directions) {
    // CoordGen✔️✔️:             float scorePlain =
    // CoordGen✔️✔️:                 testAlignment(bondDirectionPlain, direction) * scoreModifier;
    // CoordGen✔️✔️:             if (scorePlain > bestScore) {
    // CoordGen✔️✔️:                 bestScore = scorePlain;
    // CoordGen✔️✔️:                 bestDirection = direction.first;
    // CoordGen✔️✔️:                 invert = false;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             float scoreInverted =
    // CoordGen✔️✔️:                 testAlignment(bondDirectionInverted, direction) * scoreModifier;
    // CoordGen✔️✔️:             if (scoreInverted > bestScore) {
    // CoordGen✔️✔️:                 bestScore = scoreInverted;
    // CoordGen✔️✔️:                 bestDirection = direction.first;
    // CoordGen✔️✔️:                 invert = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return bestDirection;
    // CoordGen✔️✔️: }
    // Behavior/cost: same source coordinate-map missing-key insertion (Point default), direction order and strict plain-before-inverted tie; same nested scoring work.
    let sine = angle.sin();
    let cosine = angle.cos();
    let mut best_score = 0.0_f32;
    let mut best_direction = Point::new(1.0, 0.0);
    for b in terminal_bonds(g, f) {
        let bond = &g.bonds[b.0];
        if g.atoms[bond.start.0].fragment != Some(f) {
            continue;
        }
        let start = *g.fragments[f]
            .coordinates
            .entry(crate::coordgen::graph::atom_order_key(bond.start, &g.atoms))
            .or_default();
        let end = *g.fragments[f]
            .coordinates
            .entry(crate::coordgen::graph::atom_order_key(bond.end, &g.atoms))
            .or_default();
        let mut plain = (start + end) * 0.5 - Point::new(-BOND_LENGTH * 0.5, 0.0);
        plain.normalize();
        let mut flipped = Point::new(plain.x, -plain.y);
        plain.rotate(sine, cosine);
        flipped.rotate(sine, cosine);
        let mut modifier = 1.0_f32;
        if bond.order == 2 {
            modifier *= 0.82_f32;
        }
        if (g.atoms[bond.start.0].neighbors.len() == 1 && g.atoms[bond.start.0].atomic_number != 6)
            || (g.atoms[bond.end.0].neighbors.len() == 1 && g.atoms[bond.end.0].atomic_number != 6)
        {
            modifier *= 0.9_f32;
        }
        if g.atoms[bond.end.0].fragment != Some(f) {
            let end_fragment = g.atoms[bond.end.0]
                .fragment
                .expect("source terminal bond end fragment");
            modifier = g.fragments[end_fragment].longest_chain * 0.1_f32;
        }
        for &direction in directions {
            let plain_score = test_alignment(plain, direction) * modifier;
            if plain_score > best_score {
                best_score = plain_score;
                best_direction = direction.0;
                *invert = false;
            }
            let flipped_score = test_alignment(flipped, direction) * modifier;
            if flipped_score > best_score {
                best_score = flipped_score;
                best_direction = direction.0;
                *invert = true;
            }
        }
    }
    best_direction
}

pub(super) fn unconstrained(g: &mut Graph, f: FragmentIndex, angle: f32) -> bool {
    // CoordGen✔️✔️: bool sketcherMinimizer::alignWithParentDirectionUnconstrained(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment, float angle)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<std::pair<sketcherMinimizerPointF, float>> directions =
    // CoordGen✔️✔️:         findDirectionsToAlignWith(fragment);
    // CoordGen✔️✔️:     bool invert = false;
    // CoordGen✔️✔️:     scoreDirections(fragment, angle, directions, invert);
    // CoordGen✔️✔️:     return invert;
    // CoordGen✔️✔️: }
    // Behavior/cost: same true scoring body and initial false tie choice, no replacement orientation heuristic.
    let directions = directions_to_align_with(g, f);
    let mut invert = false;
    score_directions(g, f, angle, &directions, &mut invert);
    invert
}

pub(super) fn align(g: &mut Graph, f: FragmentIndex, position: Point, angle: f32) {
    // CoordGen✔️✔️: void sketcherMinimizer::alignWithParentDirection(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* f, const sketcherMinimizerPointF& position,
    // CoordGen✔️✔️:     float angle)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // deciding which "side" the fragment will be drawn, rotating 180° around
    // CoordGen✔️✔️:     // the axis of its bond to parent
    // CoordGen✔️✔️:     if (f->fixed) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     bool invert = (f->constrained
    // CoordGen✔️✔️:                        ? alignWithParentDirectionConstrained(f, position, angle)
    // CoordGen✔️✔️:                        : alignWithParentDirectionUnconstrained(f, angle));
    // CoordGen✔️✔️:     if (invert) {
    // CoordGen✔️✔️:         for (auto& atom : f->_coordinates) {
    // CoordGen✔️✔️:             atom.second.setY(-atom.second.y());
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (auto atom : f->getAtoms()) {
    // CoordGen✔️✔️:             if (atom->hasStereochemistrySet) {
    // CoordGen✔️✔️:                 for (auto bond : atom->bonds) {
    // CoordGen✔️✔️:                     bond->isWedge = !bond->isWedge;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same constrained branch, raw coordinate y negation and wedge toggles including repeated shared-bond toggles; constrained map uses actual Atom addresses.
    if g.fragments[f].fixed {
        return;
    }
    let invert = if g.fragments[f].constrained {
        constrained(g, f, position, angle)
    } else {
        unconstrained(g, f, angle)
    };
    if invert {
        for p in g.fragments[f].coordinates.values_mut() {
            p.y = -p.y;
        }
        for i in 0..g.fragments[f].atoms.len() {
            let a = g.fragments[f].atoms[i];
            if g.atoms[a.0].has_stereochemistry_set {
                for &b in &g.atoms[a.0].bonds {
                    g.bonds[b.0].is_wedge = !g.bonds[b.0].is_wedge;
                }
            }
        }
    }
}

pub(super) fn assign_child_counts(g: &mut Graph, f: FragmentIndex) {
    // CoordGen✔️✔️: void sketcherMinimizer::assignNumberOfChildrenAtomsFromHere(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* f)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     size_t cumulatedNumberOfAtoms = 0;
    // CoordGen✔️✔️:     float cumulatedNumberOfAtomsRanks = 0;
    // CoordGen✔️✔️:     size_t childrenAtoms = 0;
    // CoordGen✔️✔️:     for (sketcherMinimizerFragment* child : f->_children) {
    // CoordGen✔️✔️:         assignNumberOfChildrenAtomsFromHere(child);
    // CoordGen✔️✔️:         cumulatedNumberOfAtoms += child->numberOfChildrenAtoms;
    // CoordGen✔️✔️:         cumulatedNumberOfAtomsRanks += child->numberOfChildrenAtomsRank;
    // CoordGen✔️✔️:         childrenAtoms += child->getAtoms().size();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     f->numberOfChildrenAtoms = cumulatedNumberOfAtoms + childrenAtoms;
    // CoordGen✔️✔️:     f->numberOfChildrenAtomsRank =
    // CoordGen✔️✔️:         static_cast<float>(0.01f * cumulatedNumberOfAtomsRanks + childrenAtoms);
    // CoordGen✔️✔️: }
    // Behavior/cost: same postorder source accumulation, f32 conversion of child count in final expression, linear tree traversal.
    let mut cumulative = 0_usize;
    let mut ranks = 0.0_f32;
    let mut children = 0_usize;
    for i in 0..g.fragments[f].children.len() {
        let child = g.fragments[f].children[i];
        assign_child_counts(g, child);
        cumulative += g.fragments[child].children_atom_count;
        ranks += g.fragments[child].children_atom_rank;
        children += g.fragments[child].atoms.len();
    }
    g.fragments[f].children_atom_count = cumulative + children;
    g.fragments[f].children_atom_rank = 0.01_f32 * ranks + children as f32;
}

pub(super) fn assign_longest_chain(g: &mut Graph, f: FragmentIndex) {
    // CoordGen✔️✔️: void sketcherMinimizer::assignLongestChainFromHere(sketcherMinimizerFragment* f)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float longestDist = 0;
    // CoordGen✔️✔️:     for (sketcherMinimizerFragment* child : f->_children) {
    // CoordGen✔️✔️:         assignLongestChainFromHere(child);
    // CoordGen✔️✔️:         if (child->longestChainFromHere > longestDist) {
    // CoordGen✔️✔️:             longestDist = child->longestChainFromHere;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     sketcherMinimizerPointF positionFromParent(0.f, 0.f);
    // CoordGen✔️✔️:     if (f->getParent()) {
    // CoordGen✔️✔️:         positionFromParent =
    // CoordGen✔️✔️:             f->getParent()->_coordinates[f->_bondToParent->endAtom];
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     f->longestChainFromHere = longestDist + positionFromParent.length();
    // CoordGen✔️✔️: }
    // Behavior/cost: same postorder max, source parent coordinate-map insertion and source length, linear tree work.
    let mut longest = 0.0_f32;
    for i in 0..g.fragments[f].children.len() {
        let child = g.fragments[f].children[i];
        assign_longest_chain(g, child);
        if g.fragments[child].longest_chain > longest {
            longest = g.fragments[child].longest_chain;
        }
    }
    let mut from_parent = Point::new(0.0, 0.0);
    if let Some(parent) = g.fragments[f].parent {
        let b = g.fragments[f]
            .bond_to_parent
            .expect("source fragment parent bond");
        let a = g.bonds[b.0].end;
        from_parent = *g.fragments[parent]
            .coordinates
            .entry(crate::coordgen::graph::atom_order_key(a, &g.atoms))
            .or_default();
    }
    g.fragments[f].longest_chain = longest + from_parent.length();
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn constrained_flip_toggles_stereo_bonds_after_actual_rmsd() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        let bond = g.add_bond(c, a, b);
        g.update_component(c);
        g.add_atom_to_fragment(f, a);
        g.fragments[f].constrained = true;
        g.fragments[f].coordinates.insert(
            crate::coordgen::graph::atom_order_key(a, &g.atoms),
            Point::new(1.0, 1.0),
        );
        g.atoms[a.0].constrained = true;
        g.atoms[a.0].template_coordinates = Point::new(1.0, -1.0);
        g.atoms[a.0].has_stereochemistry_set = true;
        align(&mut g, f, Point::new(0.0, 0.0), 0.0);
        assert_eq!(
            g.fragments[f].coordinates[&crate::coordgen::graph::atom_order_key(a, &g.atoms)],
            Point::new(1.0, -1.0)
        );
        assert!(g.bonds[bond.0].is_wedge);
    }
}

pub(super) fn pick_best_atom(g: &Graph, atoms: &[AtomIndex]) -> AtomIndex {
    // CoordGen✔️✔️: sketcherMinimizerAtom*
    // CoordGen✔️✔️: sketcherMinimizer::pickBestAtom(vector<sketcherMinimizerAtom*>& atoms)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> candidates, oldCandidates;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         size_t biggestSize = atoms[0]->fragment->numberOfChildrenAtoms;
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a : atoms) {
    // CoordGen✔️✔️:             size_t size = a->fragment->numberOfChildrenAtoms;
    // CoordGen✔️✔️:             if (size == biggestSize) {
    // CoordGen✔️✔️:                 candidates.push_back(a);
    // CoordGen✔️✔️:             } else if (size > biggestSize) {
    // CoordGen✔️✔️:                 biggestSize = size;
    // CoordGen✔️✔️:                 candidates.clear();
    // CoordGen✔️✔️:                 candidates.push_back(a);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (candidates.size() == 1) {
    // CoordGen✔️✔️:             return candidates[0];
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         oldCandidates = candidates;
    // CoordGen✔️✔️:         candidates.clear();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         float biggestSize =
    // CoordGen✔️✔️:             oldCandidates[0]->fragment->numberOfChildrenAtomsRank;
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a : oldCandidates) {
    // CoordGen✔️✔️:             float size = a->fragment->numberOfChildrenAtomsRank;
    // CoordGen✔️✔️:             if (size == biggestSize) {
    // CoordGen✔️✔️:                 candidates.push_back(a);
    // CoordGen✔️✔️:             } else if (size > biggestSize) {
    // CoordGen✔️✔️:                 biggestSize = size;
    // CoordGen✔️✔️:                 candidates.clear();
    // CoordGen✔️✔️:                 candidates.push_back(a);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (candidates.size() == 1) {
    // CoordGen✔️✔️:             return candidates[0];
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         oldCandidates = candidates;
    // CoordGen✔️✔️:         candidates.clear();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         int biggestSize = oldCandidates[0]->atomicNumber;
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a : oldCandidates) {
    // CoordGen✔️✔️:             int size = a->atomicNumber;
    // CoordGen✔️✔️:             if (size == biggestSize) {
    // CoordGen✔️✔️:                 candidates.push_back(a);
    // CoordGen✔️✔️:             } else if (size > biggestSize) {
    // CoordGen✔️✔️:                 biggestSize = size;
    // CoordGen✔️✔️:                 candidates.clear();
    // CoordGen✔️✔️:                 candidates.push_back(a);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (candidates.size() == 1) {
    // CoordGen✔️✔️:             return candidates[0];
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         oldCandidates = candidates;
    // CoordGen✔️✔️:         candidates.clear();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     // give up
    // CoordGen✔️✔️:     return oldCandidates[0];
    // CoordGen✔️✔️: }
    // Behavior/cost: same three maximum filters and final first survivor, source index failure on empty input; vector move replaces dead source copies without changing order or adding scans.
    let mut candidates = Vec::new();
    let mut largest = g.fragments[g.atoms[atoms[0].0]
        .fragment
        .expect("source candidate fragment")]
    .children_atom_count;
    for &a in atoms {
        let size = g.fragments[g.atoms[a.0].fragment.expect("source candidate fragment")]
            .children_atom_count;
        if size == largest {
            candidates.push(a);
        } else if size > largest {
            largest = size;
            candidates.clear();
            candidates.push(a);
        }
    }
    if candidates.len() == 1 {
        return candidates[0];
    }
    let old = candidates;
    let mut candidates = Vec::new();
    let mut largest = g.fragments[g.atoms[old[0].0]
        .fragment
        .expect("source candidate fragment")]
    .children_atom_rank;
    for a in old {
        let size = g.fragments[g.atoms[a.0].fragment.expect("source candidate fragment")]
            .children_atom_rank;
        if size == largest {
            candidates.push(a);
        } else if size > largest {
            largest = size;
            candidates.clear();
            candidates.push(a);
        }
    }
    if candidates.len() == 1 {
        return candidates[0];
    }
    let old = candidates;
    let mut candidates = Vec::new();
    let mut largest = g.atoms[old[0].0].atomic_number;
    for a in old {
        let size = g.atoms[a.0].atomic_number;
        if size == largest {
            candidates.push(a);
        } else if size > largest {
            largest = size;
            candidates.clear();
            candidates.push(a);
        }
    }
    if candidates.len() == 1 {
        return candidates[0];
    }
    candidates[0]
}
