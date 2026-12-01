//! Source force-field interactions with detached arena references.
use super::graph::{Atom, AtomIndex};
use super::maths::{self, EPSILON, Point};

#[derive(Debug, Clone, Copy)]
pub(super) enum Kind {
    Basic,
    Stretch {
        tolerance: f32,
    },
    Bend {
        atom3: AtomIndex,
        k2: f32,
        is_ring: bool,
    },
    Clash {
        atom3: AtomIndex,
        k2: f32,
        squared_distance: Option<f32>,
    },
    Constraint {
        origin: Point,
    },
    Ez {
        atom3: AtomIndex,
        atom4: AtomIndex,
        is_z: bool,
        force_movement: bool,
    },
}
#[derive(Debug, Clone)]
pub(super) struct Interaction {
    pub atom1: AtomIndex,
    pub atom2: AtomIndex,
    pub k: f32,
    pub rest: f32,
    pub kind: Kind,
}
impl Interaction {
    pub fn new(atom1: AtomIndex, atom2: AtomIndex) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerInteraction(sketcherMinimizerAtom* at1,
        // CoordGen✔️✔️:                                  sketcherMinimizerAtom* at2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         atom1 = at1;
        // CoordGen✔️✔️:         atom2 = at2;
        // CoordGen✔️✔️:         k = 1.f;
        // CoordGen✔️✔️:         restV = 50;
        // CoordGen✔️✔️:         // minimizationPhase = 0;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same source defaults and endpoints, constant detached state.
        Self {
            atom1,
            atom2,
            k: 1.0,
            rest: 50.0,
            kind: Kind::Basic,
        }
    }
    pub fn stretch(atom1: AtomIndex, atom2: AtomIndex) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerStretchInteraction(sketcherMinimizerAtom* at1,
        // CoordGen✔️✔️:                                         sketcherMinimizerAtom* at2)
        // CoordGen✔️✔️:         : sketcherMinimizerInteraction(at1, at2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:     }
        // Behavior/cost: same base initialization and zero member initializer tolerance; constant state.
        let mut interaction = Self::new(atom1, atom2);
        interaction.kind = Kind::Stretch { tolerance: 0.0 };
        interaction
    }
    pub fn bend(atom1: AtomIndex, atom2: AtomIndex, atom3: AtomIndex) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerBendInteraction(sketcherMinimizerAtom* at1,
        // CoordGen✔️✔️:                                      sketcherMinimizerAtom* at2,
        // CoordGen✔️✔️:                                      sketcherMinimizerAtom* at3)
        // CoordGen✔️✔️:         : sketcherMinimizerInteraction(at1, at2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         atom3 = at3;
        // CoordGen✔️✔️:         restV = 120;
        // CoordGen✔️✔️:         k2 = 0.05f;
        // CoordGen✔️✔️:         //    multipleSnap = false;
        // CoordGen✔️✔️:         isRing = false;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same source base and bend defaults; constant state.
        let mut interaction = Self::new(atom1, atom2);
        interaction.rest = 120.0;
        interaction.kind = Kind::Bend {
            atom3,
            k2: 0.05,
            is_ring: false,
        };
        interaction
    }
    pub fn clash(atom1: AtomIndex, atom2: AtomIndex, atom3: AtomIndex) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerClashInteraction(sketcherMinimizerAtom* at1,
        // CoordGen✔️✔️:                                       sketcherMinimizerAtom* at2,
        // CoordGen✔️✔️:                                       sketcherMinimizerAtom* at3)
        // CoordGen✔️✔️:         : sketcherMinimizerInteraction(at1, at2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         atom3 = at3;
        // CoordGen✔️✔️:         restV = 900;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         k2 = 0.1f;
        // CoordGen✔️✔️:     }
        // Behavior/cost: source distance is uninitialized until energy; explicit None cannot be read by score before its energy call, constant state.
        let mut interaction = Self::new(atom1, atom2);
        interaction.rest = 900.0;
        interaction.kind = Kind::Clash {
            atom3,
            k2: 0.1,
            squared_distance: None,
        };
        interaction
    }
    pub fn constraint(atom1: AtomIndex, origin: Point) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerConstraintInteraction(
        // CoordGen✔️✔️:         sketcherMinimizerAtom* at1, const sketcherMinimizerPointF& position)
        // CoordGen✔️✔️:         : sketcherMinimizerInteraction(at1, at1), origin(position)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         k = CONSTRAINT_SCALE;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same origin value, common endpoints and CONSTRAINT_SCALE=.5f, constant state.
        let mut interaction = Self::new(atom1, atom1);
        interaction.k = 0.5;
        interaction.kind = Kind::Constraint { origin };
        interaction
    }
    pub fn ez(
        atom1: AtomIndex,
        atom2: AtomIndex,
        atom3: AtomIndex,
        atom4: AtomIndex,
        is_z: bool,
    ) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerEZConstrainInteraction(sketcherMinimizerAtom* at1,
        // CoordGen✔️✔️:                                             sketcherMinimizerAtom* at2,
        // CoordGen✔️✔️:                                             sketcherMinimizerAtom* at3,
        // CoordGen✔️✔️:                                             sketcherMinimizerAtom* at4,
        // CoordGen✔️✔️:                                             bool isZ)
        // CoordGen✔️✔️:         : sketcherMinimizerInteraction(at1, at2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         atom3 = at3;
        // CoordGen✔️✔️:         atom4 = at4;
        // CoordGen✔️✔️:         m_isZ = isZ;
        // CoordGen✔️✔️:         m_forceMovement = false;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same endpoints/stereo flag and disabled force movement, constant state; unused uninitialized k2 is not read.
        let mut interaction = Self::new(atom1, atom2);
        interaction.kind = Kind::Ez {
            atom3,
            atom4,
            is_z,
            force_movement: false,
        };
        interaction
    }
    pub fn base_energy(&self, atoms: &[Box<Atom>], e: &mut f32) {
        // CoordGen✔️✔️:     virtual void energy(float& e)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         sketcherMinimizerPointF l = atom1->coordinates - atom2->coordinates;
        // CoordGen✔️✔️:         float dr = sqrt(l.x() * l.x() + l.y() * l.y()) - restV;
        // CoordGen✔️✔️:         e += 0.5f * k * dr * dr;
        // CoordGen✔️✔️:     }
        // Behavior/cost: header global sqrt promotes f32 sum to double, subtracts rest in double then stores dr; constant arithmetic.
        let l = atoms[self.atom1.0].coordinates - atoms[self.atom2.0].coordinates;
        let dr = (((l.x * l.x + l.y * l.y) as f64).sqrt() - self.rest as f64) as f32;
        *e += 0.5_f32 * self.k * dr * dr;
    }
    pub fn angle(&self, atoms: &[Box<Atom>], atom3: AtomIndex) -> f32 {
        // CoordGen✔️✔️:     float angle()
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float x1 = atom1->coordinates.x();
        // CoordGen✔️✔️:         float y1 = atom1->coordinates.y();
        // CoordGen✔️✔️:         float x2 = atom2->coordinates.x();
        // CoordGen✔️✔️:         float y2 = atom2->coordinates.y();
        // CoordGen✔️✔️:         float x3 = atom3->coordinates.x();
        // CoordGen✔️✔️:         float y3 = atom3->coordinates.y();
        // CoordGen✔️✔️:         float v1x = x1 - x2;
        // CoordGen✔️✔️:         float v1y = y1 - y2;
        // CoordGen✔️✔️:         float v2x = x3 - x2;
        // CoordGen✔️✔️:         float v2y = y3 - y2;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         float d = sqrt(v1x * v1x + v1y * v1y) * sqrt(v2x * v2x + v2y * v2y);
        // CoordGen✔️✔️:         if (d < SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             d = SKETCHER_EPSILON;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         float cosine = (v1x * v2x + v1y * v2y) / d;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (cosine < -1) {
        // CoordGen✔️✔️:             cosine = -1;
        // CoordGen✔️✔️:         } else if (cosine > 1) {
        // CoordGen✔️✔️:             cosine = 1;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         return float((acos(cosine)) * 180 / M_PI);
        // CoordGen✔️✔️:     }
        // Behavior/cost: same two global double sqrt product narrowed once, clamp comparisons preserve NaN, global acos; constant arithmetic.
        let p1 = atoms[self.atom1.0].coordinates;
        let p2 = atoms[self.atom2.0].coordinates;
        let p3 = atoms[atom3.0].coordinates;
        let v1x = p1.x - p2.x;
        let v1y = p1.y - p2.y;
        let v2x = p3.x - p2.x;
        let v2y = p3.y - p2.y;
        let mut d = (((v1x * v1x + v1y * v1y) as f64).sqrt()
            * ((v2x * v2x + v2y * v2y) as f64).sqrt()) as f32;
        if d < EPSILON {
            d = EPSILON;
        }
        let mut cosine = (v1x * v2x + v1y * v2y) / d;
        if cosine < -1.0 {
            cosine = -1.0;
        } else if cosine > 1.0 {
            cosine = 1.0;
        }
        ((cosine as f64).acos() * 180.0 / std::f64::consts::PI) as f32
    }
    pub fn inversion(
        &self,
        atoms: &[Box<Atom>],
        atom3: AtomIndex,
        atom4: AtomIndex,
        is_z: bool,
    ) -> bool {
        // CoordGen✔️✔️:     bool inversion()
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         return sketcherMinimizerMaths::sameSide(
        // CoordGen✔️✔️:                    atom1->coordinates, atom4->coordinates, atom2->coordinates,
        // CoordGen✔️✔️:                    atom3->coordinates) != m_isZ;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same ordered sameSide inputs and stereo comparison; constant geometry.
        maths::same_side(
            atoms[self.atom1.0].coordinates,
            atoms[atom4.0].coordinates,
            atoms[self.atom2.0].coordinates,
            atoms[atom3.0].coordinates,
        ) != is_z
    }
    fn bend_energy(&self, atoms: &[Box<Atom>], e: &mut f32, atom3: AtomIndex, k2: f32) {
        // CoordGen✔️✔️:     void energy(float& e) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float dA = angle() - restV;
        // CoordGen✔️✔️:         e += 0.5f * k * k2 * dA * dA * 10;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         //   qDebug () << restV << "  " << angle ()<<endl;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same f32 product order and energy accumulation, constant work.
        let da = self.angle(atoms, atom3) - self.rest;
        *e += 0.5_f32 * self.k * k2 * da * da * 10.0;
    }
    fn clash_energy(&mut self, atoms: &[Box<Atom>], e: &mut f32, atom3: AtomIndex, k2: f32) {
        // CoordGen✔️✔️:     void energy(float& e) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         squaredDistance = sketcherMinimizerMaths::squaredDistancePointSegment(
        // CoordGen✔️✔️:             atom2->coordinates, atom1->coordinates, atom3->coordinates);
        // CoordGen✔️✔️:         if (squaredDistance > restV) {
        // CoordGen✔️✔️:             return;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         float dr = restV - squaredDistance;
        // CoordGen✔️✔️:         if (dr > 0) {
        // CoordGen✔️✔️:             e += 0.5f * k * k2 * dr;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // Behavior/cost: same cached squared distance write before strict cutoff and f32 energy; constant geometry.
        let distance = maths::squared_distance_point_segment(
            atoms[self.atom2.0].coordinates,
            atoms[self.atom1.0].coordinates,
            atoms[atom3.0].coordinates,
            None,
        );
        if let Kind::Clash {
            squared_distance, ..
        } = &mut self.kind
        {
            *squared_distance = Some(distance);
        }
        if distance > self.rest {
            return;
        }
        let dr = self.rest - distance;
        if dr > 0.0 {
            *e += 0.5_f32 * self.k * k2 * dr;
        }
    }
    fn constraint_energy(&self, atoms: &[Box<Atom>], e: &mut f32, origin: Point) {
        // CoordGen✔️✔️:     void energy(float& e) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         e += k * sketcherMinimizerMaths::squaredDistance(atom1->coordinates,
        // CoordGen✔️✔️:                                                          origin);
        // CoordGen✔️✔️:     }
        // Behavior/cost: same f32 constraint energy with no force, constant geometry.
        *e += self.k * maths::squared_distance(atoms[self.atom1.0].coordinates, origin);
    }
    fn ez_energy(
        &self,
        atoms: &[Box<Atom>],
        e: &mut f32,
        atom3: AtomIndex,
        atom4: AtomIndex,
        is_z: bool,
    ) {
        // CoordGen✔️✔️:     void energy(float& e) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         if (inversion()) {
        // CoordGen✔️✔️:             e += 5000;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // Behavior/cost: same binary inversion penalty, constant geometry.
        if self.inversion(atoms, atom3, atom4, is_z) {
            *e += 5000.0;
        }
    }
    pub fn energy(&mut self, atoms: &[Box<Atom>], e: &mut f32) {
        match self.kind {
            Kind::Basic | Kind::Stretch { .. } => self.base_energy(atoms, e),
            Kind::Bend { atom3, k2, .. } => self.bend_energy(atoms, e, atom3, k2),
            Kind::Clash { atom3, k2, .. } => self.clash_energy(atoms, e, atom3, k2),
            Kind::Constraint { origin } => self.constraint_energy(atoms, e, origin),
            Kind::Ez {
                atom3, atom4, is_z, ..
            } => self.ez_energy(atoms, e, atom3, atom4, is_z),
        }
    }
    fn basic_score(&mut self, atoms: &mut [Box<Atom>], total: &mut f32) {
        // CoordGen✔️✔️:     virtual void score(float& totalE, bool = false)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         sketcherMinimizerPointF l = atom1->coordinates - atom2->coordinates;
        // CoordGen✔️✔️:         if (l.x() > 0 && l.x() < SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             l.setX(SKETCHER_EPSILON);
        // CoordGen✔️✔️:         } else if (l.x() < 0 && l.x() > -SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             l.setX(-SKETCHER_EPSILON);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         float delta = 0.05f;
        // CoordGen✔️✔️:         float e1 = 0.f;
        // CoordGen✔️✔️:         float e2 = 0.f;
        // CoordGen✔️✔️:         float dx, dy;
        // CoordGen✔️✔️:         atom1->coordinates.rx() += delta;
        // CoordGen✔️✔️:         energy(e1);
        // CoordGen✔️✔️:         atom1->coordinates.rx() -= 2 * delta;
        // CoordGen✔️✔️:         energy(e2);
        // CoordGen✔️✔️:         dx = (e2 - e1) / (2 * delta);
        // CoordGen✔️✔️:         atom1->coordinates.rx() += delta;
        // CoordGen✔️✔️:         dy = dx * l.y() / l.x();
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         totalE += (e2 + e1) * .5f;
        // CoordGen✔️✔️:         sketcherMinimizerPointF dForce(dx, dy);
        // CoordGen✔️✔️:         atom1->force += dForce;
        // CoordGen✔️✔️:         atom2->force -= dForce;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same finite-difference coordinate mutations and nonzero-only epsilon adjustment, ignores skipForce as source; constant work.
        let mut l = atoms[self.atom1.0].coordinates - atoms[self.atom2.0].coordinates;
        if l.x > 0.0 && l.x < EPSILON {
            l.x = EPSILON;
        } else if l.x < 0.0 && l.x > -EPSILON {
            l.x = -EPSILON;
        }
        let delta = 0.05_f32;
        let mut e1 = 0.0_f32;
        let mut e2 = 0.0_f32;
        atoms[self.atom1.0].coordinates.x += delta;
        self.energy(atoms, &mut e1);
        atoms[self.atom1.0].coordinates.x -= 2.0 * delta;
        self.energy(atoms, &mut e2);
        let dx = (e2 - e1) / (2.0 * delta);
        atoms[self.atom1.0].coordinates.x += delta;
        let dy = dx * l.y / l.x;
        *total += (e2 + e1) * 0.5_f32;
        let force = Point::new(dx, dy);
        atoms[self.atom1.0].force += force;
        atoms[self.atom2.0].force -= force;
    }
    fn stretch_score(&mut self, atoms: &mut [Box<Atom>], total: &mut f32, tolerance: f32) {
        // CoordGen✔️✔️:     void score(float& totalE, bool = false) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         energy(totalE);
        // CoordGen✔️✔️:         sketcherMinimizerPointF l = atom1->coordinates - atom2->coordinates;
        // CoordGen✔️✔️:         float m = l.length();
        // CoordGen✔️✔️:         float dr = 0;
        // CoordGen✔️✔️:         if (m < restV - tolerance) dr =  restV - tolerance - m;
        // CoordGen✔️✔️:         else if (m > restV + tolerance) dr =  restV + tolerance - m;
        // CoordGen✔️✔️:         else return;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         float shortBondThreshold = restV * 0.4f;
        // CoordGen✔️✔️:         float penaltyForVeryShortBonds = (shortBondThreshold - m);
        // CoordGen✔️✔️:         if (penaltyForVeryShortBonds < 0) {
        // CoordGen✔️✔️:             penaltyForVeryShortBonds = 0;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (m > SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             l /= m;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         l *= (k * dr + penaltyForVeryShortBonds * 10);
        // CoordGen✔️✔️:         atom1->force += l;
        // CoordGen✔️✔️:         atom2->force -= l;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same energy even inside tolerance, short-bond extra force and ignored skipForce; constant arithmetic.
        self.energy(atoms, total);
        let mut l = atoms[self.atom1.0].coordinates - atoms[self.atom2.0].coordinates;
        let m = l.length();
        let dr;
        if m < self.rest - tolerance {
            dr = self.rest - tolerance - m;
        } else if m > self.rest + tolerance {
            dr = self.rest + tolerance - m;
        } else {
            return;
        }
        let threshold = self.rest * 0.4_f32;
        let mut penalty = threshold - m;
        if penalty < 0.0 {
            penalty = 0.0;
        }
        if m > EPSILON {
            l /= m;
        }
        l *= self.k * dr + penalty * 10.0;
        atoms[self.atom1.0].force += l;
        atoms[self.atom2.0].force -= l;
    }
    fn bend_score(&mut self, atoms: &mut [Box<Atom>], total: &mut f32, atom3: AtomIndex, k2: f32) {
        // CoordGen✔️✔️:     void score(float& totalE, bool = false) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float a = angle();
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (a < 0) {
        // CoordGen✔️✔️:             a = -a;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         float target = restV;
        // CoordGen✔️✔️:         if (target > 180) {
        // CoordGen✔️✔️:             target = 360 - target; // this is needed when the angle function is
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         // based on cos and only works in [0, 180[ .
        // CoordGen✔️✔️:         // not needed if using atan2
        // CoordGen✔️✔️:         /*    if (multipleSnap) {
        // CoordGen✔️✔️:                 vector <int > targets;
        // CoordGen✔️✔️:                 targets .push_back(60);
        // CoordGen✔️✔️:                 targets .push_back(90);
        // CoordGen✔️✔️:                 targets .push_back(120);
        // CoordGen✔️✔️:             //    targets .push_back(150);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 target = targets [0];
        // CoordGen✔️✔️:                 float distance = target - a;
        // CoordGen✔️✔️:                 if (distance < 0) distance =  -distance;
        // CoordGen✔️✔️:                 for (unsigned int i =1; i < targets.size (); i++) {
        // CoordGen✔️✔️:                     float newtarget = targets [i];
        // CoordGen✔️✔️:                     float newdistance = newtarget - a;
        // CoordGen✔️✔️:                     if (newdistance < 0) newdistance = - newdistance;
        // CoordGen✔️✔️:                     if (newdistance < distance) {
        // CoordGen✔️✔️:                         target = newtarget;
        // CoordGen✔️✔️:                         distance = newdistance;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:              */
        // CoordGen✔️✔️:         float dA = target - a;
        // CoordGen✔️✔️:         energy(totalE);
        // CoordGen✔️✔️:         float x1 = atom1->coordinates.x();
        // CoordGen✔️✔️:         float y1 = atom1->coordinates.y();
        // CoordGen✔️✔️:         float x2 = atom2->coordinates.x();
        // CoordGen✔️✔️:         float y2 = atom2->coordinates.y();
        // CoordGen✔️✔️:         float x3 = atom3->coordinates.x();
        // CoordGen✔️✔️:         float y3 = atom3->coordinates.y();
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         float v1x = x1 - x2;
        // CoordGen✔️✔️:         float v1y = y1 - y2;
        // CoordGen✔️✔️:         float v2x = x3 - x2;
        // CoordGen✔️✔️:         float v2y = y3 - y2;
        // CoordGen✔️✔️:         float v3x = x3 - x1;
        // CoordGen✔️✔️:         float v3y = y3 - y1;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         float newk2 = k2;
        // CoordGen✔️✔️:         // if (minimizationPhase < 1) newk2 *= 5;
        // CoordGen✔️✔️:         sketcherMinimizerPointF n1(v1y, -v1x);
        // CoordGen✔️✔️:         sketcherMinimizerPointF n2(v2y, -v2x);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if ((n1.x() * v3x + n1.y() * v3y) > 0) {
        // CoordGen✔️✔️:             n1 *= -1; // dot product n1 v3
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if ((n2.x() * v3x + n2.y() * v3y) < 0) {
        // CoordGen✔️✔️:             n2 *= -1; // dot product n2 v3
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         float q1 = sqrt(n1.x() * n1.x() + n1.y() * n1.y());
        // CoordGen✔️✔️:         if (q1 < SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             q1 = SKETCHER_EPSILON;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         float q2 = sqrt(n2.x() * n2.x() + n2.y() * n2.y());
        // CoordGen✔️✔️:         if (q2 < SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             q2 = SKETCHER_EPSILON;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         n1 /= q1;
        // CoordGen✔️✔️:         n2 /= q2;
        // CoordGen✔️✔️:         n1 *= k * newk2 * dA;
        // CoordGen✔️✔️:         n2 *= k * newk2 * dA;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         atom1->force += n1;
        // CoordGen✔️✔️:         atom3->force += n2;
        // CoordGen✔️✔️:         atom2->force -= n1 + n2;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same header global sqrt narrowing, separate energy angle calculation and force update order; constant arithmetic.
        let mut angle = self.angle(atoms, atom3);
        if angle < 0.0 {
            angle = -angle;
        }
        let mut target = self.rest;
        if target > 180.0 {
            target = 360.0 - target;
        }
        let da = target - angle;
        self.energy(atoms, total);
        let p1 = atoms[self.atom1.0].coordinates;
        let p2 = atoms[self.atom2.0].coordinates;
        let p3 = atoms[atom3.0].coordinates;
        let v1x = p1.x - p2.x;
        let v1y = p1.y - p2.y;
        let v2x = p3.x - p2.x;
        let v2y = p3.y - p2.y;
        let v3x = p3.x - p1.x;
        let v3y = p3.y - p1.y;
        let mut n1 = Point::new(v1y, -v1x);
        let mut n2 = Point::new(v2y, -v2x);
        if n1.x * v3x + n1.y * v3y > 0.0 {
            n1 *= -1.0;
        }
        if n2.x * v3x + n2.y * v3y < 0.0 {
            n2 *= -1.0;
        }
        let mut q1 = ((n1.x * n1.x + n1.y * n1.y) as f64).sqrt() as f32;
        if q1 < EPSILON {
            q1 = EPSILON;
        }
        let mut q2 = ((n2.x * n2.x + n2.y * n2.y) as f64).sqrt() as f32;
        if q2 < EPSILON {
            q2 = EPSILON;
        }
        n1 /= q1;
        n2 /= q2;
        n1 *= self.k * k2 * da;
        n2 *= self.k * k2 * da;
        atoms[self.atom1.0].force += n1;
        atoms[atom3.0].force += n2;
        atoms[self.atom2.0].force -= n1 + n2;
    }
    fn clash_score(
        &mut self,
        atoms: &mut [Box<Atom>],
        total: &mut f32,
        skip_force: bool,
        atom3: AtomIndex,
        k2: f32,
    ) {
        // CoordGen✔️✔️:     void score(float& totalE, bool skipForce = false) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         energy(totalE);
        // CoordGen✔️✔️:         if (skipForce) {
        // CoordGen✔️✔️:             return;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (squaredDistance > restV) {
        // CoordGen✔️✔️:             return;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         sketcherMinimizerPointF atomP = atom2->coordinates;
        // CoordGen✔️✔️:         sketcherMinimizerPointF bondP1 = atom1->coordinates;
        // CoordGen✔️✔️:         sketcherMinimizerPointF bondP2 = atom3->coordinates;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         sketcherMinimizerPointF projection =
        // CoordGen✔️✔️:             sketcherMinimizerMaths::projectPointOnLine(atomP, bondP1, bondP2);
        // CoordGen✔️✔️:         sketcherMinimizerPointF f = atomP - projection;
        // CoordGen✔️✔️:         f.normalize();
        // CoordGen✔️✔️:         f *= (restV - squaredDistance) * k * k2;
        // CoordGen✔️✔️:         atom2->force += f;
        // CoordGen✔️✔️:         atom1->force -= f * 0.5;
        // CoordGen✔️✔️:         atom3->force -= f * 0.5;
        // CoordGen✔️✔️:     }
        // Behavior/cost: same energy cache and only concrete skipForce implementation, source line projection not clamped segment projection; constant work.
        self.energy(atoms, total);
        if skip_force {
            return;
        }
        let Kind::Clash {
            squared_distance: Some(distance),
            ..
        } = self.kind
        else {
            unreachable!("energy initialized source clash distance")
        };
        if distance > self.rest {
            return;
        }
        let point = atoms[self.atom2.0].coordinates;
        let p1 = atoms[self.atom1.0].coordinates;
        let p2 = atoms[atom3.0].coordinates;
        let projection = maths::project_point_on_line(point, p1, p2);
        let mut force = point - projection;
        force.normalize();
        force *= (self.rest - distance) * self.k * k2;
        atoms[self.atom2.0].force += force;
        atoms[self.atom1.0].force -= force * 0.5;
        atoms[atom3.0].force -= force * 0.5;
    }
    fn constraint_score(&mut self, atoms: &mut [Box<Atom>], total: &mut f32) {
        // CoordGen✔️✔️:     void score(float& totalE, bool = false) override { energy(totalE); }
        // Behavior/cost: source constraint score adds energy only; no invented restoring force, constant work.
        self.energy(atoms, total);
    }
    fn ez_score(
        &mut self,
        atoms: &mut [Box<Atom>],
        total: &mut f32,
        atom3: AtomIndex,
        atom4: AtomIndex,
        is_z: bool,
        movement: bool,
    ) {
        // CoordGen✔️✔️:     void score(float& totalE, bool = false) override
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         if (!inversion()) {
        // CoordGen✔️✔️:             return;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         energy(totalE);
        // CoordGen✔️✔️:         sketcherMinimizerPointF projection1 =
        // CoordGen✔️✔️:             sketcherMinimizerMaths::projectPointOnLine(
        // CoordGen✔️✔️:                 atom1->coordinates, atom2->coordinates, atom3->coordinates);
        // CoordGen✔️✔️:         sketcherMinimizerPointF projection2 =
        // CoordGen✔️✔️:             sketcherMinimizerMaths::projectPointOnLine(
        // CoordGen✔️✔️:                 atom4->coordinates, atom2->coordinates, atom3->coordinates);
        // CoordGen✔️✔️:         sketcherMinimizerAtom* sideAtom = atom1;
        // CoordGen✔️✔️:         sketcherMinimizerAtom* doubleBondAtom = atom2;
        // CoordGen✔️✔️:         sketcherMinimizerPointF projection = projection1;
        // CoordGen✔️✔️:         if (sketcherMinimizerMaths::squaredDistance(atom1->coordinates,
        // CoordGen✔️✔️:                                                     projection1) >
        // CoordGen✔️✔️:             sketcherMinimizerMaths::squaredDistance(atom4->coordinates,
        // CoordGen✔️✔️:                                                     projection2)) {
        // CoordGen✔️✔️:             sideAtom = atom4;
        // CoordGen✔️✔️:             doubleBondAtom = atom3;
        // CoordGen✔️✔️:             projection = projection2;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         sketcherMinimizerPointF force = projection - sideAtom->coordinates;
        // CoordGen✔️✔️:         if (m_forceMovement) {
        // CoordGen✔️✔️:             sideAtom->coordinates += force;
        // CoordGen✔️✔️:             doubleBondAtom->coordinates -= force;
        // CoordGen✔️✔️:             sideAtom->force = sketcherMinimizerPointF(0, 0);
        // CoordGen✔️✔️:             doubleBondAtom->force = sketcherMinimizerPointF(0, 0);
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             force.normalize();
        // CoordGen✔️✔️:             force *= 10;
        // CoordGen✔️✔️:             sideAtom->force += force;
        // CoordGen✔️✔️:             doubleBondAtom->force -= force;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // Behavior/cost: same second inversion check, strict closest-side tie, direct coordinate movement and zero forces; constant geometry.
        if !self.inversion(atoms, atom3, atom4, is_z) {
            return;
        }
        self.energy(atoms, total);
        let p1 = maths::project_point_on_line(
            atoms[self.atom1.0].coordinates,
            atoms[self.atom2.0].coordinates,
            atoms[atom3.0].coordinates,
        );
        let p2 = maths::project_point_on_line(
            atoms[atom4.0].coordinates,
            atoms[self.atom2.0].coordinates,
            atoms[atom3.0].coordinates,
        );
        let mut side = self.atom1;
        let mut center = self.atom2;
        let mut projection = p1;
        if maths::squared_distance(atoms[self.atom1.0].coordinates, p1)
            > maths::squared_distance(atoms[atom4.0].coordinates, p2)
        {
            side = atom4;
            center = atom3;
            projection = p2;
        }
        let mut force = projection - atoms[side.0].coordinates;
        if movement {
            atoms[side.0].coordinates += force;
            atoms[center.0].coordinates -= force;
            atoms[side.0].force = Point::new(0.0, 0.0);
            atoms[center.0].force = Point::new(0.0, 0.0);
        } else {
            force.normalize();
            force *= 10.0;
            atoms[side.0].force += force;
            atoms[center.0].force -= force;
        }
    }
    pub fn score(&mut self, atoms: &mut [Box<Atom>], total: &mut f32, skip_force: bool) {
        match self.kind {
            Kind::Basic => self.basic_score(atoms, total),
            Kind::Stretch { tolerance } => self.stretch_score(atoms, total, tolerance),
            Kind::Bend { atom3, k2, .. } => self.bend_score(atoms, total, atom3, k2),
            Kind::Clash { atom3, k2, .. } => self.clash_score(atoms, total, skip_force, atom3, k2),
            Kind::Constraint { .. } => self.constraint_score(atoms, total),
            Kind::Ez {
                atom3,
                atom4,
                is_z,
                force_movement,
            } => self.ez_score(atoms, total, atom3, atom4, is_z, force_movement),
        }
    }
    pub fn is_clash(&self) -> bool {
        // CoordGen✔️✔️:     virtual bool isClash() { return false; };
        // CoordGen✔️✔️:     bool isClash() override { return true; };
        // Behavior/cost: only source Clash has this classification; constant tag check.
        matches!(self.kind, Kind::Clash { .. })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn atoms(points: &[Point]) -> Vec<Box<Atom>> {
        points
            .iter()
            .map(|&coordinates| {
                Box::new(Atom {
                    coordinates,
                    ..Atom::default()
                })
            })
            .collect()
    }
    #[test]
    fn deleted_interaction_identity_cannot_alias_reused_storage() {
        let mut arena = InteractionArena::default();
        let old = arena.insert(Interaction::stretch(AtomIndex(0), AtomIndex(1)));
        arena.remove(old);
        let new = arena.insert(Interaction::constraint(AtomIndex(0), Point::new(0.0, 0.0)));
        assert_ne!(old, new);
        assert!(std::panic::catch_unwind(|| &arena[old]).is_err());
        assert!(matches!(arena[new].kind, Kind::Constraint { .. }));
    }

    #[test]
    fn stretch_tolerance_changes_force_but_not_energy() {
        let mut a = atoms(&[Point::new(0.0, 0.0), Point::new(55.0, 0.0)]);
        let mut i = Interaction::stretch(AtomIndex(0), AtomIndex(1));
        i.kind = Kind::Stretch { tolerance: 10.0 };
        let mut e = 0.0;
        i.score(&mut a, &mut e, true);
        assert_eq!(e, 12.5);
        assert_eq!(a[0].force, Point::new(0.0, 0.0));
        i.kind = Kind::Stretch { tolerance: 0.0 };
        i.score(&mut a, &mut e, true);
        assert_eq!(e, 25.0);
        assert_eq!(a[0].force, Point::new(5.0, 0.0));
    }
    #[test]
    fn clash_skip_force_and_constraint_energy_only() {
        let mut a = atoms(&[
            Point::new(0.0, 0.0),
            Point::new(25.0, 10.0),
            Point::new(50.0, 0.0),
        ]);
        let mut i = Interaction::clash(AtomIndex(0), AtomIndex(1), AtomIndex(2));
        let mut e = 0.0;
        i.score(&mut a, &mut e, true);
        assert_eq!(e, 40.0);
        assert_eq!(a[1].force, Point::new(0.0, 0.0));
        i.score(&mut a, &mut e, false);
        assert_eq!(e, 80.0);
        assert_eq!(a[1].force, Point::new(0.0, 80.0));
        a[1].force = Point::new(0.0, 0.0);
        let mut c = Interaction::constraint(AtomIndex(1), Point::new(25.0, 0.0));
        let mut ce = 0.0;
        c.score(&mut a, &mut ce, false);
        assert_eq!(ce, 50.0);
        assert_eq!(a[1].force, Point::new(0.0, 0.0));
    }
    #[test]
    fn bend_uses_source_angle_and_ordered_forces() {
        let mut a = atoms(&[
            Point::new(0.0, 50.0),
            Point::new(0.0, 0.0),
            Point::new(50.0, 0.0),
        ]);
        let mut i = Interaction::bend(AtomIndex(0), AtomIndex(1), AtomIndex(2));
        assert_eq!(i.angle(&a, AtomIndex(2)), 90.0);
        let mut e = 0.0;
        i.score(&mut a, &mut e, true);
        assert_eq!(e, 225.0);
        assert_eq!(a[0].force, Point::new(-1.5, 0.0));
        assert_eq!(a[2].force, Point::new(0.0, -1.5));
        assert_eq!(a[1].force, Point::new(1.5, 1.5));
    }
    #[test]
    fn ez_movement_uses_first_side_on_equal_distance() {
        let mut a = atoms(&[
            Point::new(0.0, 10.0),
            Point::new(0.0, 0.0),
            Point::new(50.0, 0.0),
            Point::new(50.0, 10.0),
        ]);
        let mut i = Interaction::ez(
            AtomIndex(0),
            AtomIndex(1),
            AtomIndex(2),
            AtomIndex(3),
            false,
        );
        if let Kind::Ez { force_movement, .. } = &mut i.kind {
            *force_movement = true;
        }
        let mut e = 0.0;
        i.score(&mut a, &mut e, true);
        assert_eq!(e, 5000.0);
        assert_eq!(a[0].coordinates, Point::new(0.0, 0.0));
        assert_eq!(a[1].coordinates, Point::new(0.0, 10.0));
        assert_eq!(a[3].coordinates, Point::new(50.0, 10.0));
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct InteractionIndex {
    slot: usize,
    generation: u64,
}

struct InteractionSlot {
    generation: u64,
    value: Option<Interaction>,
}
/// Upstream lists share interaction pointers. Generations make deleted
/// identities explicit: a dangling source extra-map entry cannot alias a later
/// valid interaction just because its storage slot was reused.
#[derive(Default)]
pub(super) struct InteractionArena {
    slots: Vec<InteractionSlot>,
    free: Vec<usize>,
}
impl InteractionArena {
    pub fn insert(&mut self, value: Interaction) -> InteractionIndex {
        if let Some(slot) = self.free.pop() {
            self.slots[slot].value = Some(value);
            InteractionIndex {
                slot,
                generation: self.slots[slot].generation,
            }
        } else {
            let slot = self.slots.len();
            self.slots.push(InteractionSlot {
                generation: 0,
                value: Some(value),
            });
            InteractionIndex {
                slot,
                generation: 0,
            }
        }
    }
    pub fn remove(&mut self, i: InteractionIndex) {
        let slot = &mut self.slots[i.slot];
        assert_eq!(
            slot.generation, i.generation,
            "source deleted interaction identity remains unresolved"
        );
        assert!(
            slot.value.take().is_some(),
            "source deletes a live interaction"
        );
        slot.generation = slot
            .generation
            .checked_add(1)
            .expect("interaction generation capacity");
        self.free.push(i.slot);
    }
}
impl std::ops::Index<InteractionIndex> for InteractionArena {
    type Output = Interaction;
    fn index(&self, i: InteractionIndex) -> &Interaction {
        let slot = &self.slots[i.slot];
        assert_eq!(
            slot.generation, i.generation,
            "source deleted interaction identity remains unresolved"
        );
        slot.value.as_ref().expect("source live interaction")
    }
}
impl std::ops::IndexMut<InteractionIndex> for InteractionArena {
    fn index_mut(&mut self, i: InteractionIndex) -> &mut Interaction {
        let slot = &mut self.slots[i.slot];
        assert_eq!(
            slot.generation, i.generation,
            "source deleted interaction identity remains unresolved"
        );
        slot.value.as_mut().expect("source live interaction")
    }
}
