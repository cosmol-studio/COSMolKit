//! Original axial-grid shapes and contour walk for CoordGen macrocycles.
use std::ops::{Add, Sub};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Vertex {
    pub x: i32,
    pub y: i32,
    pub z: i32,
}
impl Vertex {
    pub fn new(x: i32, y: i32, z: i32) -> Self {
        // CoordGen✔️✔️:     vertexCoords(int ix, int iy, int iz)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         x = ix;
        // CoordGen✔️✔️:         y = iy;
        // CoordGen✔️✔️:         z = iz;
        // CoordGen✔️✔️:     }
        // Behavior/cost: source coordinate stores, constant work.
        Self { x, y, z }
    }
    pub fn source_less(self, rhs: Self) -> bool {
        // CoordGen✔️✔️:     bool operator<(const vertexCoords& rhs) const
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         if (x < rhs.x) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (y < rhs.y) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (z < rhs.z) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // Behavior: preserve this non-lexicographic OR comparator exactly.
        // It is not Rust Ord; vertex_scoring preserves the reviewed fixed-build
        // source tree walks, with no universal STL/UB equivalence claim.
        // Cost: same short-circuit coordinate comparisons.
        if self.x < rhs.x {
            return true;
        }
        if self.y < rhs.y {
            return true;
        }
        if self.z < rhs.z {
            return true;
        }
        false
    }
}
impl Add for Vertex {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        // CoordGen✔️✔️:     friend const vertexCoords operator+(const vertexCoords& v1,
        // CoordGen✔️✔️:                                         const vertexCoords& v2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         return vertexCoords(v1.x + v2.x, v1.y + v2.y, v1.z + v2.z);
        // CoordGen✔️✔️:     }
        // Behavior/cost: source component-wise arithmetic, explicit native
        // integer wrapping beyond source-defined ordinary grid bounds.
        Self::new(
            self.x.wrapping_add(rhs.x),
            self.y.wrapping_add(rhs.y),
            self.z.wrapping_add(rhs.z),
        )
    }
}
impl Sub for Vertex {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        // CoordGen✔️✔️:     friend const vertexCoords operator-(const vertexCoords& v1,
        // CoordGen✔️✔️:                                         const vertexCoords& v2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         return vertexCoords(v1.x - v2.x, v1.y - v2.y, v1.z - v2.z);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // Behavior/cost: source component-wise arithmetic within grid bounds.
        Self::new(
            self.x.wrapping_sub(rhs.x),
            self.y.wrapping_sub(rhs.y),
            self.z.wrapping_sub(rhs.z),
        )
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct HexCoord {
    pub x: i32,
    pub y: i32,
}
impl HexCoord {
    pub fn new(x: i32, y: i32) -> Self {
        // CoordGen✔️✔️:     hexCoords(int ix, int iy)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         x = ix;
        // CoordGen✔️✔️:         y = iy;
        // CoordGen✔️✔️:     }
        // Behavior/cost: source constant coordinate stores.
        Self { x, y }
    }
    pub fn distance_from(self, origin: Self) -> i32 {
        // CoordGen✔️✔️:     int distanceFrom(const hexCoords& origin) const
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         int dx = abs(x - origin.x);
        // CoordGen✔️✔️:         int dy = abs(y - origin.y);
        // CoordGen✔️✔️:         int dz = abs((-x - y) - (-origin.x - origin.y));
        // CoordGen✔️✔️:         int max = (dx > dy) ? dx : dy;
        // CoordGen✔️✔️:         return (dz > max) ? dz : max;
        // CoordGen✔️✔️:     }
        // Behavior/cost: original maximum absolute cube-component difference.
        let dx = (self.x - origin.x).abs();
        let dy = (self.y - origin.y).abs();
        let dz = ((-self.x - self.y) - (-origin.x - origin.y)).abs();
        let max = if dx > dy { dx } else { dy };
        if dz > max { dz } else { max }
    }
    pub fn rotate_thirty_degrees(self) -> Self {
        // CoordGen✔️✔️:     hexCoords rotate30Degrees()
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         int z = -x - y;
        // CoordGen✔️✔️:         return {-z, -x};
        // CoordGen✔️✔️:     }
        // Behavior/cost: retain the source transform despite its angle name.
        let z = -self.x - self.y;
        Self::new(-z, -self.x)
    }
    pub fn to_vertex(self) -> Vertex {
        // CoordGen✔️✔️:     vertexCoords toVertexCoords() const { return {x, y, -x - y}; }
        // Behavior/cost: source axial-to-cube conversion, fixed arithmetic.
        Vertex::new(self.x, self.y, -self.x - self.y)
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct HexIndex(usize, u64);
#[derive(Debug, Clone, Copy)]
pub(super) struct Hex {
    pub coord: HexCoord,
}
impl Hex {
    pub fn new(coord: HexCoord) -> Self {
        // CoordGen✔️✔️:     Hex(hexCoords coords) : m_coords(coords) {}
        // Behavior/cost: source constant coordinate store.
        Self { coord }
    }
    pub fn neighboring_positions(h: HexCoord) -> Vec<HexCoord> {
        // CoordGen✔️✔️: vector<hexCoords> Hex::neighboringPositions(hexCoords h)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int xx = h.x;
        // CoordGen✔️✔️:     int yy = h.y;
        // CoordGen✔️✔️:     vector<hexCoords> out;
        // CoordGen✔️✔️:     out.emplace_back(xx + 1, yy); // z-1
        // CoordGen✔️✔️:     out.emplace_back(xx + 1, yy - 1);
        // CoordGen✔️✔️:     out.emplace_back(xx, yy - 1); // z+1
        // CoordGen✔️✔️:     out.emplace_back(xx - 1, yy); // z+1
        // CoordGen✔️✔️:     out.emplace_back(xx - 1, yy + 1);
        // CoordGen✔️✔️:     out.emplace_back(xx, yy + 1); // z-1
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior/cost: exact source six-neighbor order and output vector.
        let x = h.x;
        let y = h.y;
        vec![
            HexCoord::new(x + 1, y),
            HexCoord::new(x + 1, y - 1),
            HexCoord::new(x, y - 1),
            HexCoord::new(x - 1, y),
            HexCoord::new(x - 1, y + 1),
            HexCoord::new(x, y + 1),
        ]
    }
    pub fn neighbors(self) -> Vec<HexCoord> {
        // CoordGen✔️✔️: vector<hexCoords> Hex::neighbors() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return neighboringPositions(m_coords);
        // CoordGen✔️✔️: }
        // Behavior/cost: same source helper call and owned output vector.
        Self::neighboring_positions(self.coord)
    }
    pub fn following_vertex(self, v: Vertex) -> Vertex {
        // CoordGen✔️✔️: vertexCoords Hex::followingVertex(vertexCoords v) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int dx = v.x - x();
        // CoordGen✔️✔️:     int dy = v.y - y();
        // CoordGen✔️✔️:     int dz = v.z - z();
        // CoordGen✔️✔️:     if (dx + dy + dz != 1 && dx + dy + dz != -1) {
        // CoordGen✔️✔️:         cerr << "wrong input to transform to following vertex" << endl;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (dx == 0 && dy == 0) {
        // CoordGen✔️✔️:         dx = -dz;
        // CoordGen✔️✔️:         dy = 0;
        // CoordGen✔️✔️:         dz = 0;
        // CoordGen✔️✔️:     } else if (dx == 0 && dz == 0) {
        // CoordGen✔️✔️:         dz = -dy;
        // CoordGen✔️✔️:         dx = 0;
        // CoordGen✔️✔️:         dy = 0;
        // CoordGen✔️✔️:     } else if (dy == 0 && dz == 0) {
        // CoordGen✔️✔️:         dy = -dx;
        // CoordGen✔️✔️:         dx = 0;
        // CoordGen✔️✔️:         dz = 0;
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         cerr << "wrong input to transform to following vertex" << endl;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return {x() + dx, y() + dy, z() + dz};
        // CoordGen✔️✔️: }
        // Behavior: exact source branch transform, retaining unchanged deltas
        // on invalid input as its diagnostic-only branches do. Cost: O(1).
        let x = self.coord.x;
        let y = self.coord.y;
        let z = -x - y;
        let mut dx = v.x - x;
        let mut dy = v.y - y;
        let mut dz = v.z - z;
        if dx == 0 && dy == 0 {
            dx = -dz;
            dy = 0;
            dz = 0;
        } else if dx == 0 && dz == 0 {
            dz = -dy;
            dx = 0;
            dy = 0;
        } else if dy == 0 && dz == 0 {
            dy = -dx;
            dx = 0;
            dz = 0;
        }
        Vertex::new(x + dx, y + dy, z + dz)
    }
}

#[derive(Debug)]
pub(super) struct Polyomino {
    hexes: Vec<Option<Hex>>,
    generations: Vec<u64>,
    free: Vec<usize>,
    pub list: Vec<HexIndex>,
    pub pentagon_vertices: Vec<Vertex>,
    grid: Vec<Option<HexIndex>>,
    grid_size: i32,
}
impl Default for Polyomino {
    fn default() -> Self {
        // CoordGen✔️✔️: Polyomino::Polyomino()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     resizeGrid(1);
        // CoordGen✔️✔️: }
        // Behavior: default-constructed containers then source resizeGrid(1).
        // Cost: same nine-entry initial grid and empty hex list.
        let mut p = Self {
            hexes: Vec::new(),
            generations: Vec::new(),
            free: Vec::new(),
            list: Vec::new(),
            pentagon_vertices: Vec::new(),
            grid: Vec::new(),
            grid_size: 0,
        };
        p.resize_grid(1);
        p
    }
}
impl Clone for Polyomino {
    fn clone(&self) -> Self {
        // CoordGen✔️✔️: Polyomino::Polyomino(const Polyomino& rhs)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     clear();
        // CoordGen✔️✔️:     pentagonVertices = rhs.pentagonVertices;
        // CoordGen✔️✔️:     resizeGrid(1);
        // CoordGen✔️✔️:     for (auto i : rhs.m_list) {
        // CoordGen✔️✔️:         addHex(i->coords());
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     reassignHexs();
        // CoordGen✔️✔️: }
        // Behavior: source independent hex objects, source list and pentagon
        // order, rebuilt grid. Hex identity is only tested by equality in the
        // contour walk, so typed slots preserve those identities without address
        // ordering assumptions. Cost: same O(hexes+grid) copy/rebuild.
        let mut p = Self::default();
        p.pentagon_vertices = self.pentagon_vertices.clone();
        for &h in &self.list {
            p.add_hex(self.hex(h).coord);
        }
        p.reassign_hexes();
        p
    }
    fn clone_from(&mut self, source: &Self) {
        // CoordGen✔️✔️: Polyomino& Polyomino::operator=(const Polyomino& rhs)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clear();
        // CoordGen✔️✔️:     resizeGrid(1);
        // CoordGen✔️✔️:     pentagonVertices = rhs.pentagonVertices;
        // CoordGen✔️✔️:     for (auto i : rhs.m_list) {
        // CoordGen✔️✔️:         addHex(i->coords());
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     reassignHexs();
        // CoordGen✔️✔️:     return *this;
        // CoordGen✔️✔️: }
        // Behavior/cost: source clear/grid-reset/pentagon-copy/hex append order.
        self.clear();
        self.resize_grid(1);
        self.pentagon_vertices = source.pentagon_vertices.clone();
        for &h in &source.list {
            self.add_hex(source.hex(h).coord);
        }
        self.reassign_hexes();
    }
}
impl Polyomino {
    pub fn hex(&self, h: HexIndex) -> Hex {
        assert_eq!(self.generations[h.0], h.1, "source deleted hex identity");
        self.hexes[h.0].expect("source live hex")
    }
    pub fn size(&self) -> usize {
        // CoordGen✔️✔️: size_t Polyomino::size() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return m_list.size();
        // CoordGen✔️✔️: }
        // Behavior/cost: original constant-time list size.
        self.list.len()
    }
    pub fn clear(&mut self) {
        // CoordGen❗✔️: void Polyomino::clear()
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     for (auto& i : m_list) {
        // CoordGen❗✔️:         delete i;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     m_list.clear();
        // CoordGen❗✔️: }
        // Behavior: delete list-owned hexes and clear only the list, retaining
        // source grid/pentagon contents. Reviewed adapter call closure uses
        // fresh builders, copy/assignment followed by grid reassignment, or
        // destruction without later reads; retained dangling entries cannot be
        // observed there. Independent clear/repeated-build reuse is still a
        // source dangling-storage domain, never repaired by
        // clearing extra fields. Generations prevent a retained dangling grid
        // identity from aliasing a later allocation; they do not reproduce C++
        // dereference of deleted storage. Cost: same O(hexes) destruction/retained grid.
        for &h in &self.list {
            assert_eq!(self.generations[h.0], h.1, "source deleted hex identity");
            let value = self.hexes[h.0].take();
            assert!(value.is_some(), "source live hex");
            self.generations[h.0] = self.generations[h.0]
                .checked_add(1)
                .expect("hex identity generation");
            self.free.push(h.0);
        }
        self.list.clear();
    }
    fn resize_grid(&mut self, i: i32) {
        // CoordGen✔️✔️: void Polyomino::resizeGrid(int i) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_grid.resize((2 * i + 1) *
        // CoordGen✔️✔️:                   (2 * i + 1)); // grid can hold coordinates from -i to i
        // CoordGen✔️✔️:     m_gridSize = i;
        // CoordGen✔️✔️:     reassignHexs();
        // CoordGen✔️✔️: }
        // Behavior/cost: source square grid dimensions, preserve resize order
        // then full reassignment. Same O(grid area + hexes) work/allocation.
        self.grid.resize(((2 * i + 1) * (2 * i + 1)) as usize, None);
        self.grid_size = i;
        self.reassign_hexes();
    }
    pub fn reassign_hexes(&mut self) {
        // CoordGen✔️✔️: void Polyomino::reassignHexs() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto& j : m_grid) {
        // CoordGen✔️✔️:         j = nullptr;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (auto hex : m_list) {
        // CoordGen✔️✔️:         m_grid[getIndexInList(hex->coords())] = hex;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: zero all grid slots then source-list-order assignment.
        self.grid.fill(None);
        for i in 0..self.list.len() {
            let h = self.list[i];
            let index = self.index_in_grid(self.hex(h).coord);
            self.grid[index] = Some(h);
        }
    }
    fn index_in_grid(&mut self, c: HexCoord) -> usize {
        // CoordGen✔️✔️: int Polyomino::getIndexInList(hexCoords coords) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int x = coords.x;
        // CoordGen✔️✔️:     int y = coords.y;
        // CoordGen✔️✔️:     if (abs(x) > m_gridSize) {
        // CoordGen✔️✔️:         resizeGrid(abs(x));
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (abs(y) > m_gridSize) {
        // CoordGen✔️✔️:         resizeGrid(abs(y));
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     int a = m_gridSize + x;
        // CoordGen✔️✔️:     int b = m_gridSize + y;
        // CoordGen✔️✔️:     int i = (2 * m_gridSize + 1) * a + b;
        // CoordGen✔️✔️:     return i;
        // CoordGen✔️✔️: }
        // Behavior: source separate x/y resize checks and x-major index.
        // Cost: O(1) lookup unless source expansion reassigns the grid.
        if c.x.abs() > self.grid_size {
            self.resize_grid(c.x.abs());
        }
        if c.y.abs() > self.grid_size {
            self.resize_grid(c.y.abs());
        }
        let a = self.grid_size + c.x;
        let b = self.grid_size + c.y;
        ((2 * self.grid_size + 1) * a + b) as usize
    }
    pub fn get_hex(&mut self, c: HexCoord) -> Option<HexIndex> {
        // CoordGen✔️✔️: Hex* Polyomino::getHex(hexCoords coords) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return m_grid[getIndexInList(coords)];
        // CoordGen✔️✔️: }
        // Behavior/cost: exact source indexed occupancy lookup, including its
        // mutable grid-cache expansion behind the source const method.
        let index = self.index_in_grid(c);
        self.grid[index]
    }
    pub fn add_hex(&mut self, c: HexCoord) {
        // CoordGen✔️✔️: void Polyomino::addHex(hexCoords coords)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int index = getIndexInList(coords);
        // CoordGen✔️✔️:     assert(m_grid[index] == nullptr);
        // CoordGen✔️✔️:     Hex* h = new Hex(coords);
        // CoordGen✔️✔️:     m_list.push_back(h);
        // CoordGen✔️✔️:     m_grid[index] = h;
        // CoordGen✔️✔️: }
        // Behavior: source empty-cell assertion, new identity and list append.
        // Cost: same amortized constant append plus source grid expansion.
        let index = self.index_in_grid(c);
        assert!(self.grid[index].is_none());
        let h = if let Some(slot) = self.free.pop() {
            self.hexes[slot] = Some(Hex::new(c));
            HexIndex(slot, self.generations[slot])
        } else {
            let h = HexIndex(self.hexes.len(), 0);
            self.hexes.push(Some(Hex::new(c)));
            self.generations.push(0);
            h
        };
        self.list.push(h);
        self.grid[index] = Some(h);
    }
    pub fn remove_hex(&mut self, c: HexCoord) {
        // CoordGen✔️✔️: void Polyomino::removeHex(hexCoords coords)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int index = getIndexInList(coords);
        // CoordGen✔️✔️:     Hex* hex = m_grid[getIndexInList(coords)];
        // CoordGen✔️✔️:     assert(hex != nullptr);
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < m_list.size(); i++) {
        // CoordGen✔️✔️:         if (m_list[i] == hex) {
        // CoordGen✔️✔️:             m_list.erase(m_list.begin() + i);
        // CoordGen✔️✔️:             break;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     delete hex;
        // CoordGen✔️✔️:     m_grid[index] = nullptr;
        // CoordGen✔️✔️: }
        // Behavior/cost: source indexed lookup, first list erase, deletion and
        // grid-slot clear, preserving remaining list order. O(hexes) erase.
        let index = self.index_in_grid(c);
        let hex = self.get_hex(c).expect("source present hex");
        for i in 0..self.list.len() {
            if self.list[i] == hex {
                self.list.remove(i);
                break;
            }
        }
        assert_eq!(
            self.generations[hex.0], hex.1,
            "source deleted hex identity"
        );
        assert!(self.hexes[hex.0].take().is_some(), "source live hex");
        self.generations[hex.0] = self.generations[hex.0]
            .checked_add(1)
            .expect("hex identity generation");
        self.free.push(hex.0);
        self.grid[index] = None;
    }
    pub fn is_the_same_as(&mut self, p: &Self) -> bool {
        // CoordGen✔️✔️: bool Polyomino::isTheSameAs(Polyomino& p) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     // mirrored polyominoes are considered to be different
        // CoordGen✔️✔️:     if (size() != p.size()) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<hexCoords> targetCoords;
        // CoordGen✔️✔️:     for (Hex* hex : p.m_list) {
        // CoordGen✔️✔️:         targetCoords.push_back(hex->coords());
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (targetCoords.empty()) {
        // CoordGen✔️✔️:         return true; // both polyominoes are empty
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     int lowestx = m_list[0]->coords().x;
        // CoordGen✔️✔️:     int lowesty = m_list[0]->coords().y;
        // CoordGen✔️✔️:     for (Hex* hex : m_list) {
        // CoordGen✔️✔️:         int x = hex->coords().x;
        // CoordGen✔️✔️:         int y = hex->coords().y;
        // CoordGen✔️✔️:         if (x < lowestx) {
        // CoordGen✔️✔️:             lowestx = x;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (y < lowesty) {
        // CoordGen✔️✔️:             lowesty = y;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < 6;
        // CoordGen✔️✔️:          i++) { // explore 6 possible positions rotating the coordinates 30
        // CoordGen✔️✔️:                 // degrees
        // CoordGen✔️✔️:         int lowestTargetX = 0, lowestTargetY = 0;
        // CoordGen✔️✔️:         for (unsigned int j = 0; j < targetCoords.size(); j++) {
        // CoordGen✔️✔️:             if (j == 0 || targetCoords[j].x < lowestTargetX) {
        // CoordGen✔️✔️:                 lowestTargetX = targetCoords[j].x;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (j == 0 || targetCoords[j].y < lowestTargetY) {
        // CoordGen✔️✔️:                 lowestTargetY = targetCoords[j].y;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         // translate
        // CoordGen✔️✔️:         for (auto& targetCoord : targetCoords) {
        // CoordGen✔️✔️:             targetCoord = hexCoords(targetCoord.x + lowestx - lowestTargetX,
        // CoordGen✔️✔️:                                     targetCoord.y + lowesty - lowestTargetY);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         // check
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         bool same = true;
        // CoordGen✔️✔️:         for (auto targetCoord : targetCoords) {
        // CoordGen✔️✔️:             if (!getHex(targetCoord)) {
        // CoordGen✔️✔️:                 same = false;
        // CoordGen✔️✔️:                 break;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (same) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         // rotate
        // CoordGen✔️✔️:         for (auto& targetCoord : targetCoords) {
        // CoordGen✔️✔️:             targetCoord = targetCoord.rotate30Degrees();
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior: source SIX rotations, translation and occupancy checks;
        // mirroring is deliberately not added despite the header description.
        // Cost: same temporary coordinate vector and O(6*hexes) cache lookups.
        if self.size() != p.size() {
            return false;
        }
        let mut target = Vec::new();
        for &h in &p.list {
            target.push(p.hex(h).coord);
        }
        if target.is_empty() {
            return true;
        }
        let mut lowest_x = self.hex(self.list[0]).coord.x;
        let mut lowest_y = self.hex(self.list[0]).coord.y;
        for &h in &self.list {
            let h = self.hex(h).coord;
            if h.x < lowest_x {
                lowest_x = h.x;
            }
            if h.y < lowest_y {
                lowest_y = h.y;
            }
        }
        for _ in 0..6 {
            let mut target_x = 0;
            let mut target_y = 0;
            for j in 0..target.len() {
                if j == 0 || target[j].x < target_x {
                    target_x = target[j].x;
                }
                if j == 0 || target[j].y < target_y {
                    target_y = target[j].y;
                }
            }
            for c in &mut target {
                *c = HexCoord::new(c.x + lowest_x - target_x, c.y + lowest_y - target_y);
            }
            let mut same = true;
            for &c in &target {
                if self.get_hex(c).is_none() {
                    same = false;
                    break;
                }
            }
            if same {
                return true;
            }
            for c in &mut target {
                *c = c.rotate_thirty_degrees();
            }
        }
        false
    }
    pub fn build_skewed_box_shape(&mut self, x: i32, y: i32, pentagon: bool) {
        // CoordGen✔️✔️: void Polyomino::buildSkewedBoxShape(int x, int y, bool pentagon)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clear();
        // CoordGen✔️✔️:     for (int yy = 0; yy < y; yy++) {
        // CoordGen✔️✔️:         for (int xx = 0; xx < x; xx++) {
        // CoordGen✔️✔️:             addHex(hexCoords(xx, yy));
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (pentagon) {
        // CoordGen✔️✔️:         markOneVertexAsPentagon();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: exact source fresh-object clear and row-major appends,
        // then optional source pentagon mark. O(x*y) plus source grid changes.
        self.clear();
        for yy in 0..y {
            for xx in 0..x {
                self.add_hex(HexCoord::new(xx, yy));
            }
        }
        if pentagon {
            self.mark_one_vertex_as_pentagon();
        }
    }
    pub fn build_ragged_smaller_box_shape(&mut self, x: i32, y: i32, pentagon: bool) {
        // CoordGen✔️✔️: void Polyomino::buildRaggedSmallerBoxShape(
        // CoordGen✔️✔️:     int x, int y,
        // CoordGen✔️✔️:     bool pentagon) // box alternating rows of length x and x-1
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clear();
        // CoordGen✔️✔️:     int startx = 0;
        // CoordGen✔️✔️:     for (int yy = 0; yy < y; yy++) {
        // CoordGen✔️✔️:         // bigger row
        // CoordGen✔️✔️:         for (int xx = 0; xx < x; xx++) {
        // CoordGen✔️✔️:             addHex(hexCoords(startx + xx, yy));
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         yy++;
        // CoordGen✔️✔️:         if (yy >= y) {
        // CoordGen✔️✔️:             break;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         for (int xx = 0; xx < x - 1; xx++) {
        // CoordGen✔️✔️:             addHex(hexCoords(startx + xx, yy));
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         startx--;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (pentagon) {
        // CoordGen✔️✔️:         markOneVertexAsPentagon();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source alternating x/x-1 rows and start-x decrement.
        self.clear();
        let mut start_x = 0;
        let mut yy = 0;
        while yy < y {
            for xx in 0..x {
                self.add_hex(HexCoord::new(start_x + xx, yy));
            }
            yy += 1;
            if yy >= y {
                break;
            }
            for xx in 0..x - 1 {
                self.add_hex(HexCoord::new(start_x + xx, yy));
            }
            start_x -= 1;
            yy += 1;
        }
        if pentagon {
            self.mark_one_vertex_as_pentagon();
        }
    }
    pub fn build_ragged_bigger_box_shape(&mut self, x: i32, y: i32, pentagon: bool) {
        // CoordGen✔️✔️: void Polyomino::buildRaggedBiggerBoxShape(
        // CoordGen✔️✔️:     int x, int y,
        // CoordGen✔️✔️:     bool pentagon) // box alternating rows of length x and x+1
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clear();
        // CoordGen✔️✔️:     int startx = 0;
        // CoordGen✔️✔️:     for (int yy = 0; yy < y; yy++) {
        // CoordGen✔️✔️:         // smaller row
        // CoordGen✔️✔️:         for (int xx = 0; xx < x; xx++) {
        // CoordGen✔️✔️:             addHex(hexCoords(startx + xx, yy));
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         yy++;
        // CoordGen✔️✔️:         if (yy >= y) {
        // CoordGen✔️✔️:             break;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         for (int xx = 0; xx < x + 1; xx++) {
        // CoordGen✔️✔️:             addHex(hexCoords(startx + xx - 1, yy));
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         startx--;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (pentagon) {
        // CoordGen✔️✔️:         markOneVertexAsPentagon();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source alternating x/x+1 rows and exact x offset.
        self.clear();
        let mut start_x = 0;
        let mut yy = 0;
        while yy < y {
            for xx in 0..x {
                self.add_hex(HexCoord::new(start_x + xx, yy));
            }
            yy += 1;
            if yy >= y {
                break;
            }
            for xx in 0..x + 1 {
                self.add_hex(HexCoord::new(start_x + xx - 1, yy));
            }
            start_x -= 1;
            yy += 1;
        }
        if pentagon {
            self.mark_one_vertex_as_pentagon();
        }
    }
    pub fn build_ragged_box_shape(&mut self, x: i32, y: i32, pentagon: bool) {
        // CoordGen✔️✔️: void Polyomino::buildRaggedBoxShape(int x, int y, bool pentagon)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clear();
        // CoordGen✔️✔️:     int startx = 0;
        // CoordGen✔️✔️:     for (int yy = 0; yy < y; yy++) {
        // CoordGen✔️✔️:         for (int xx = 0; xx < x; xx++) {
        // CoordGen✔️✔️:             addHex(hexCoords(startx + xx, yy));
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         yy++;
        // CoordGen✔️✔️:         if (yy >= y) {
        // CoordGen✔️✔️:             break;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         for (int xx = 0; xx < x; xx++) {
        // CoordGen✔️✔️:             addHex(hexCoords(startx + xx, yy));
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         startx--;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (pentagon) {
        // CoordGen✔️✔️:         markOneVertexAsPentagon();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: original equal alternating rows and start-x changes.
        self.clear();
        let mut start_x = 0;
        let mut yy = 0;
        while yy < y {
            for xx in 0..x {
                self.add_hex(HexCoord::new(start_x + xx, yy));
            }
            yy += 1;
            if yy >= y {
                break;
            }
            for xx in 0..x {
                self.add_hex(HexCoord::new(start_x + xx, yy));
            }
            start_x -= 1;
            yy += 1;
        }
        if pentagon {
            self.mark_one_vertex_as_pentagon();
        }
    }
    pub fn build_with_vertices_n(&mut self, total: i32) {
        // CoordGen✔️✔️: void Polyomino::buildWithVerticesN(int totVertices)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clear();
        // CoordGen✔️✔️:     addHex(hexCoords(0, 0));
        // CoordGen✔️✔️:     addHex(hexCoords(1, 0));
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     int vertices = 10;
        // CoordGen✔️✔️:     while (vertices < totVertices) { // find a hexagon with 2 neighbors to add.
        // CoordGen✔️✔️:         std::vector<hexCoords> nextCoords = allFreeNeighbors();
        // CoordGen✔️✔️:         int lowestDistance = -1;
        // CoordGen✔️✔️:         unsigned int bestI = 0;
        // CoordGen✔️✔️:         for (unsigned int i = 0; i < nextCoords.size(); i++) {
        // CoordGen✔️✔️:             hexCoords c = nextCoords[i];
        // CoordGen✔️✔️:             if (countNeighbors(c) != 2) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             int distance = c.distanceFrom(hexCoords(0, 0));
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if (lowestDistance == -1 || distance < lowestDistance) {
        // CoordGen✔️✔️:                 lowestDistance = distance;
        // CoordGen✔️✔️:                 bestI = i;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         assert(lowestDistance != -1);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         addHex(nextCoords[bestI]);
        // CoordGen✔️✔️:         for (unsigned int i = 0; i < nextCoords.size(); i++) {
        // CoordGen✔️✔️:             if (i == bestI) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             hexCoords c = nextCoords[i];
        // CoordGen✔️✔️:             if (countNeighbors(c) == 3) {
        // CoordGen✔️✔️:                 addHex(c);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         vertices += 2;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if ((vertices - totVertices) == 1) {
        // CoordGen✔️✔️:         markOneVertexAsPentagon();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source two-hex seed, first-nearest two-neighbor addition,
        // all three-neighbor fills and final one-vertex fusion. Cost: source
        // perimeter/grid scans, no replacement shape heuristic.
        self.clear();
        self.add_hex(HexCoord::new(0, 0));
        self.add_hex(HexCoord::new(1, 0));
        let mut vertices = 10;
        while vertices < total {
            let next = self.all_free_neighbors();
            let mut lowest = -1;
            let mut best = 0;
            for i in 0..next.len() {
                let c = next[i];
                if self.count_neighbors(c) != 2 {
                    continue;
                }
                let distance = c.distance_from(HexCoord::new(0, 0));
                if lowest == -1 || distance < lowest {
                    lowest = distance;
                    best = i;
                }
            }
            assert_ne!(lowest, -1);
            self.add_hex(next[best]);
            for i in 0..next.len() {
                if i == best {
                    continue;
                }
                let c = next[i];
                if self.count_neighbors(c) == 3 {
                    self.add_hex(c);
                }
            }
            vertices += 2;
        }
        if vertices - total == 1 {
            self.mark_one_vertex_as_pentagon();
        }
    }
    pub fn mark_one_vertex_as_pentagon(&mut self) {
        // CoordGen✔️✔️: void Polyomino::markOneVertexAsPentagon() // TO DO: should check if one vertex
        // CoordGen✔️✔️:                                           // is already marked to avoid marking
        // CoordGen✔️✔️:                                           // it again. Not a problem while we
        // CoordGen✔️✔️:                                           // only mark one vertex per polyomino
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<vertexCoords> pathV = getPath();
        // CoordGen✔️✔️:     size_t previousMultiplicity = hexagonsAtVertex(pathV[pathV.size() - 1]);
        // CoordGen✔️✔️:     size_t thisMultiplicity = hexagonsAtVertex(pathV[0]);
        // CoordGen✔️✔️:     size_t nextMultiplicity = 0;
        // CoordGen✔️✔️:     for (size_t i = 0; i < pathV.size(); i++) {
        // CoordGen✔️✔️:         size_t nextI = (i >= pathV.size() - 1) ? 0 : i + 1;
        // CoordGen✔️✔️:         nextMultiplicity = hexagonsAtVertex(pathV[nextI]);
        // CoordGen✔️✔️:         if (previousMultiplicity == 2 && thisMultiplicity == 1 &&
        // CoordGen✔️✔️:             nextMultiplicity == 2) {
        // CoordGen✔️✔️:             setPentagon(pathV[i]);
        // CoordGen✔️✔️:             return;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         previousMultiplicity = thisMultiplicity;
        // CoordGen✔️✔️:         thisMultiplicity = nextMultiplicity;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     previousMultiplicity = hexagonsAtVertex(pathV[pathV.size() - 1]);
        // CoordGen✔️✔️:     thisMultiplicity = hexagonsAtVertex(pathV[0]);
        // CoordGen✔️✔️:     nextMultiplicity = 0;
        // CoordGen✔️✔️:     for (size_t i = 0; i < pathV.size(); i++) {
        // CoordGen✔️✔️:         size_t nextI = (i >= pathV.size() - 1) ? 0 : i + 1;
        // CoordGen✔️✔️:         nextMultiplicity = hexagonsAtVertex(pathV[nextI]);
        // CoordGen✔️✔️:         if (previousMultiplicity == 1 && thisMultiplicity == 2 &&
        // CoordGen✔️✔️:             nextMultiplicity == 1) {
        // CoordGen✔️✔️:             setPentagon(pathV[i]);
        // CoordGen✔️✔️:             return;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         previousMultiplicity = thisMultiplicity;
        // CoordGen✔️✔️:         thisMultiplicity = nextMultiplicity;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source two ordered multiplicity-pattern passes, first mark
        // wins; do not prevent a repeated mark absent in the source. Cost:
        // one contour vector plus same per-vertex neighbor queries.
        let path = self.get_path();
        let mut previous = self.hexagons_at_vertex(path[path.len() - 1]);
        let mut this = self.hexagons_at_vertex(path[0]);
        for i in 0..path.len() {
            let next_i = if i >= path.len() - 1 { 0 } else { i + 1 };
            let next = self.hexagons_at_vertex(path[next_i]);
            if previous == 2 && this == 1 && next == 2 {
                self.set_pentagon(path[i]);
                return;
            }
            previous = this;
            this = next;
        }
        previous = self.hexagons_at_vertex(path[path.len() - 1]);
        this = self.hexagons_at_vertex(path[0]);
        for i in 0..path.len() {
            let next_i = if i >= path.len() - 1 { 0 } else { i + 1 };
            let next = self.hexagons_at_vertex(path[next_i]);
            if previous == 1 && this == 2 && next == 1 {
                self.set_pentagon(path[i]);
                return;
            }
            previous = this;
            this = next;
        }
    }
    fn set_pentagon(&mut self, c: Vertex) {
        // CoordGen✔️✔️: void Polyomino::setPentagon(vertexCoords c) // the marked vertex and the
        // CoordGen✔️✔️:                                             // following one will count as a
        // CoordGen✔️✔️:                                             // single vertex to turn the hexagon
        // CoordGen✔️✔️:                                             // into a pentagon
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     pentagonVertices.push_back(c);
        // CoordGen✔️✔️: }
        // Behavior/cost: same unchecked append, no deduplication.
        self.pentagon_vertices.push(c);
    }
    pub fn hexagons_at_vertex(&mut self, v: Vertex) -> usize {
        // CoordGen✔️✔️: size_t Polyomino::hexagonsAtVertex(vertexCoords v) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return vertexNeighbors(v).size();
        // CoordGen✔️✔️: }
        // Behavior/cost: source builds neighbor vector then reads size.
        self.vertex_neighbors(v).len()
    }
    pub fn free_vertex_neighbor_positions(&mut self, v: Vertex) -> Vec<HexCoord> {
        // CoordGen✔️✔️: vector<hexCoords> Polyomino::freeVertexNeighborPositions(vertexCoords v) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<hexCoords> out;
        // CoordGen✔️✔️:     int direction = v.x + v.y + v.z;
        // CoordGen✔️✔️:     if (direction != 1 && direction != -1) {
        // CoordGen✔️✔️:         cerr << "wrong input to free vertex neighbor positions " << v << endl;
        // CoordGen✔️✔️:         return out;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     Hex* h = getHex(hexCoords(v.x - direction, v.y));
        // CoordGen✔️✔️:     if (!h) {
        // CoordGen✔️✔️:         out.emplace_back(v.x - direction, v.y);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     h = getHex(hexCoords(v.x, v.y - direction));
        // CoordGen✔️✔️:     if (!h) {
        // CoordGen✔️✔️:         out.emplace_back(v.x, v.y - direction);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     h = getHex(hexCoords(v.x, v.y)); // z - direction
        // CoordGen✔️✔️:     if (!h) {
        // CoordGen✔️✔️:         out.emplace_back(v.x, v.y);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior: source invalid-direction empty result and exact three-cell
        // query/append order. Cost: same bounded vector/cache lookups.
        let mut out = Vec::new();
        let direction = v.x + v.y + v.z;
        if direction != 1 && direction != -1 {
            return out;
        }
        for c in [
            HexCoord::new(v.x - direction, v.y),
            HexCoord::new(v.x, v.y - direction),
            HexCoord::new(v.x, v.y),
        ] {
            if self.get_hex(c).is_none() {
                out.push(c);
            }
        }
        out
    }
    pub fn vertex_neighbors(&mut self, v: Vertex) -> Vec<HexIndex> {
        // CoordGen✔️✔️: vector<Hex*> Polyomino::vertexNeighbors(vertexCoords v) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<Hex*> out;
        // CoordGen✔️✔️:     int direction = v.x + v.y + v.z;
        // CoordGen✔️✔️:     if (direction != 1 && direction != -1) {
        // CoordGen✔️✔️:         cerr << "wrong input to vertex Neighbors " << v << endl;
        // CoordGen✔️✔️:         return out;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     Hex* h = getHex(hexCoords(v.x - direction, v.y));
        // CoordGen✔️✔️:     if (h) {
        // CoordGen✔️✔️:         out.push_back(h);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     h = getHex(hexCoords(v.x, v.y - direction));
        // CoordGen✔️✔️:     if (h) {
        // CoordGen✔️✔️:         out.push_back(h);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     h = getHex(hexCoords(v.x, v.y)); // z - direction
        // CoordGen✔️✔️:     if (h) {
        // CoordGen✔️✔️:         out.push_back(h);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior/cost: same source invalid-direction result and ordered
        // three-neighbor cache lookups; stable indices replace pointer equality.
        let mut out = Vec::new();
        let direction = v.x + v.y + v.z;
        if direction != 1 && direction != -1 {
            return out;
        }
        for c in [
            HexCoord::new(v.x - direction, v.y),
            HexCoord::new(v.x, v.y - direction),
            HexCoord::new(v.x, v.y),
        ] {
            if let Some(h) = self.get_hex(c) {
                out.push(h);
            }
        }
        out
    }
    pub fn find_outer_vertex(&mut self) -> Vertex {
        // CoordGen✔️✔️: vertexCoords Polyomino::findOuterVertex()
        // CoordGen✔️✔️:     const // find an outer vertex. Used to start path around polyomino.
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     // find a hexagon with a free vertex in direction (1, 0, 0). Such a hexagon
        // CoordGen✔️✔️:     // is guarateed to exist in a polyomino.
        // CoordGen✔️✔️:     for (auto h : m_list) {
        // CoordGen✔️✔️:         vertexCoords vert(h->x() + 1, h->y(), h->z());
        // CoordGen✔️✔️:         if (hexagonsAtVertex(vert) == 1) {
        // CoordGen✔️✔️:             return vert;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     cerr << "something went wrong in finding the outer vertex" << endl;
        // CoordGen✔️✔️:     return {0, 0, 0};
        // CoordGen✔️✔️: }
        // Behavior/cost: source first suitable list hex and original zero
        // fallback (not an invented empty/default success), ordered O(hexes).
        for i in 0..self.list.len() {
            let h = self.hex(self.list[i]).coord;
            let v = Vertex::new(h.x + 1, h.y, -h.x - h.y);
            if self.hexagons_at_vertex(v) == 1 {
                return v;
            }
        }
        Vertex::new(0, 0, 0)
    }
    pub fn count_neighbors(&mut self, h: HexCoord) -> i32 {
        // CoordGen✔️✔️: int Polyomino::countNeighbors(hexCoords h) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int out = 0;
        // CoordGen✔️✔️:     vector<hexCoords> neighs = Hex::neighboringPositions(h);
        // CoordGen✔️✔️:     for (auto neigh : neighs) {
        // CoordGen✔️✔️:         if (getHex(neigh) != nullptr) {
        // CoordGen✔️✔️:             out++;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior/cost: exact source ordered six-neighbor occupancy count.
        let mut out = 0;
        for n in Hex::neighboring_positions(h) {
            if self.get_hex(n).is_some() {
                out += 1;
            }
        }
        out
    }
    pub fn all_free_neighbors(&mut self) -> Vec<HexCoord> {
        // CoordGen✔️✔️: std::vector<hexCoords> Polyomino::allFreeNeighbors() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto i : m_list) { // make sure that the grid is big enough to store
        // CoordGen✔️✔️:                             // every neighbor
        // CoordGen✔️✔️:         getIndexInList(hexCoords(i->x() + 1, i->y() + 1));
        // CoordGen✔️✔️:         getIndexInList(hexCoords(i->x() - 1, i->y() - 1));
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     std::vector<hexCoords> out;
        // CoordGen✔️✔️:     std::vector<bool> visited(
        // CoordGen✔️✔️:         m_grid.size(),
        // CoordGen✔️✔️:         false); // keep track if a neighbors has already been checked or not
        // CoordGen✔️✔️:     for (auto i : m_list) {
        // CoordGen✔️✔️:         std::vector<hexCoords> neighborsCoords = i->neighbors();
        // CoordGen✔️✔️:         for (auto neighborsCoord : neighborsCoords) {
        // CoordGen✔️✔️:             bool isPresent = (getHex(neighborsCoord) != nullptr);
        // CoordGen✔️✔️:             if (isPresent) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             int index = getIndexInList(neighborsCoord);
        // CoordGen✔️✔️:             if (visited[index]) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             visited[index] = true;
        // CoordGen✔️✔️:             out.push_back(neighborsCoord);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior: source pre-expands grid before allocating visited and then
        // retains first occurrence in hex-list/six-neighbor order. Cost: same
        // dense visited grid, output vector and bounded per-hex queries.
        for i in 0..self.list.len() {
            let c = self.hex(self.list[i]).coord;
            self.index_in_grid(HexCoord::new(c.x + 1, c.y + 1));
            self.index_in_grid(HexCoord::new(c.x - 1, c.y - 1));
        }
        let mut out = Vec::new();
        let mut visited = vec![false; self.grid.len()];
        for i in 0..self.list.len() {
            let neighbors = self.hex(self.list[i]).neighbors();
            for c in neighbors {
                if self.get_hex(c).is_some() {
                    continue;
                }
                let index = self.index_in_grid(c);
                if visited[index] {
                    continue;
                }
                visited[index] = true;
                out.push(c);
            }
        }
        out
    }
    pub fn is_equivalent_without(&mut self, c: HexCoord) -> bool {
        // CoordGen✔️✔️: bool Polyomino::isEquivalentWithout(hexCoords c) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     /* does removing this hexagon yield another polyomino with the same number
        // CoordGen✔️✔️:      of vertices? true if hte hexagon has 3 neighbors all next to each other */
        // CoordGen✔️✔️:     if (countNeighbors(c) != 3) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<hexCoords> neighs = Hex::neighboringPositions(c);
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < neighs.size(); i++) {
        // CoordGen✔️✔️:         int i2 = (i - 1 + 6) % 6;
        // CoordGen✔️✔️:         int i3 = (i - 2 + 6) % 6;
        // CoordGen✔️✔️:         if (getHex(neighs[i]) != nullptr && getHex(neighs[i2]) != nullptr &&
        // CoordGen✔️✔️:             getHex(neighs[i3]) != nullptr) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior/cost: source count==3 and consecutive neighbor-triplet test.
        if self.count_neighbors(c) != 3 {
            return false;
        }
        let neighbors = Hex::neighboring_positions(c);
        for i in 0..neighbors.len() {
            let i2 = (i + 5) % 6;
            let i3 = (i + 4) % 6;
            if self.get_hex(neighbors[i]).is_some()
                && self.get_hex(neighbors[i2]).is_some()
                && self.get_hex(neighbors[i3]).is_some()
            {
                return true;
            }
        }
        false
    }
    pub fn coordinates_of_substituent(&mut self, pos: Vertex) -> Vertex {
        // CoordGen✔️✔️: vertexCoords Polyomino::coordinatesOfSubstituent(const vertexCoords pos) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<Hex*> neighbors = vertexNeighbors(pos);
        // CoordGen✔️✔️:     assert(!neighbors.empty());
        // CoordGen✔️✔️:     assert(neighbors.size() < 3);
        // CoordGen✔️✔️:     vertexCoords out = pos;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (neighbors.size() == 1) {
        // CoordGen✔️✔️:         /*
        // CoordGen✔️✔️:          the vertex coordinates differ from its parent's by a single +1 or -1
        // CoordGen✔️✔️:          (d). The substituent will be along the same direction, so the other two
        // CoordGen✔️✔️:          coordinates will be incremented by -d. e.g. (1, 0, 0)-> (1, -1, -1)
        // CoordGen✔️✔️:          or (0, -1, 0)-> (1, -1, 1)
        // CoordGen✔️✔️:          */
        // CoordGen✔️✔️:         vertexCoords parentCoords = neighbors[0]->coords().toVertexCoords();
        // CoordGen✔️✔️:         vertexCoords v = pos - parentCoords;
        // CoordGen✔️✔️:         int d = -1;
        // CoordGen✔️✔️:         if (v.x + v.y + v.z > 0) {
        // CoordGen✔️✔️:             d = 1;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (v.x == 0) {
        // CoordGen✔️✔️:             v.x -= d;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (v.y == 0) {
        // CoordGen✔️✔️:             v.y -= d;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (v.z == 0) {
        // CoordGen✔️✔️:             v.z -= d;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         out = parentCoords + v;
        // CoordGen✔️✔️:     } else if (neighbors.size() == 2) {
        // CoordGen✔️✔️:         /*
        // CoordGen✔️✔️:          the two parents share two vertices. One is pos, the other one is the
        // CoordGen✔️✔️:          neighbor we are looking for
        // CoordGen✔️✔️:          */
        // CoordGen✔️✔️:         vertexCoords parent1Coords = neighbors[0]->coords().toVertexCoords();
        // CoordGen✔️✔️:         vertexCoords v = pos - parent1Coords;
        // CoordGen✔️✔️:         vertexCoords parent2Coords = neighbors[1]->coords().toVertexCoords();
        // CoordGen✔️✔️:         out = parent2Coords - v;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior/cost: source one/two-parent cube-coordinate constructions;
        // same bounded vector and assertions, no geometrical replacement.
        let neighbors = self.vertex_neighbors(pos);
        assert!(!neighbors.is_empty());
        assert!(neighbors.len() < 3);
        let mut out = pos;
        if neighbors.len() == 1 {
            let parent = self.hex(neighbors[0]).coord.to_vertex();
            let mut v = pos - parent;
            let d = if v.x + v.y + v.z > 0 { 1 } else { -1 };
            if v.x == 0 {
                v.x -= d;
            }
            if v.y == 0 {
                v.y -= d;
            }
            if v.z == 0 {
                v.z -= d;
            }
            out = parent + v;
        } else if neighbors.len() == 2 {
            let parent1 = self.hex(neighbors[0]).coord.to_vertex();
            let v = pos - parent1;
            let parent2 = self.hex(neighbors[1]).coord.to_vertex();
            out = parent2 - v;
        }
        out
    }
    pub fn get_path(&mut self) -> Vec<Vertex> {
        // CoordGen✔️✔️: vector<vertexCoords> Polyomino::getPath() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<vertexCoords> out;
        // CoordGen✔️✔️:     vertexCoords firstVertex = findOuterVertex();
        // CoordGen✔️✔️:     vertexCoords currentVertex = firstVertex;
        // CoordGen✔️✔️:     vector<Hex*> neighbors = vertexNeighbors(firstVertex);
        // CoordGen✔️✔️:     assert(neighbors.size() == 1);
        // CoordGen✔️✔️:     Hex* currentHex = neighbors[0];
        // CoordGen✔️✔️:     vertexCoords nextVertex = currentHex->followingVertex(currentVertex);
        // CoordGen✔️✔️:     do {
        // CoordGen✔️✔️:         bool skip = false;
        // CoordGen✔️✔️:         if (!pentagonVertices.empty()) {
        // CoordGen✔️✔️:             for (auto pentagonVertice : pentagonVertices) {
        // CoordGen✔️✔️:                 if (pentagonVertice == currentVertex) {
        // CoordGen✔️✔️:                     skip = true;
        // CoordGen✔️✔️:                     break;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (!skip) {
        // CoordGen✔️✔️:             out.push_back(currentVertex);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         currentVertex = nextVertex;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         neighbors = vertexNeighbors(currentVertex);
        // CoordGen✔️✔️:         assert(neighbors.size() <= 2);
        // CoordGen✔️✔️:         if (neighbors.size() == 2) {
        // CoordGen✔️✔️:             currentHex =
        // CoordGen✔️✔️:                 (neighbors[0] != currentHex ? neighbors[0] : neighbors[1]);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         nextVertex = currentHex->followingVertex(currentVertex);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     } while (currentVertex != firstVertex);
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior: source first-outer-vertex contour, hex switching and marked
        // vertex omissions. Cost: same contour/neighbor vectors and O(perimeter)
        // steps; no extra retry, step cap or replacement path is introduced.
        let mut out = Vec::new();
        let first = self.find_outer_vertex();
        let mut current = first;
        let mut neighbors = self.vertex_neighbors(first);
        assert_eq!(neighbors.len(), 1);
        let mut hex = neighbors[0];
        let mut next = self.hex(hex).following_vertex(current);
        loop {
            let mut skip = false;
            for &marked in &self.pentagon_vertices {
                if marked == current {
                    skip = true;
                    break;
                }
            }
            if !skip {
                out.push(current);
            }
            current = next;
            neighbors = self.vertex_neighbors(current);
            assert!(neighbors.len() <= 2);
            if neighbors.len() == 2 {
                hex = if neighbors[0] != hex {
                    neighbors[0]
                } else {
                    neighbors[1]
                };
            }
            next = self.hex(hex).following_vertex(current);
            if current == first {
                break;
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn retained_grid_identity_cannot_alias_reused_hex_storage() {
        let mut p = super::Polyomino::default();
        let old_coord = super::HexCoord::new(0, 0);
        let new_coord = super::HexCoord::new(1, 0);
        p.add_hex(old_coord);
        let old = p.list[0];
        p.clear();
        p.add_hex(new_coord);
        let new = p.list[0];
        assert_eq!(old.0, new.0);
        assert_ne!(old, new);
        assert_eq!(p.get_hex(old_coord), Some(old));
        assert_eq!(p.hex(new).coord, new_coord);
        assert!(std::panic::catch_unwind(|| p.hex(old)).is_err());
    }
    use super::*;
    #[test]
    fn source_single_hex_contour_neighbor_and_substituent_orders() {
        let mut p = Polyomino::default();
        p.add_hex(HexCoord::new(0, 0));
        assert_eq!(
            p.all_free_neighbors(),
            vec![
                HexCoord::new(1, 0),
                HexCoord::new(1, -1),
                HexCoord::new(0, -1),
                HexCoord::new(-1, 0),
                HexCoord::new(-1, 1),
                HexCoord::new(0, 1)
            ]
        );
        assert_eq!(
            p.get_path(),
            vec![
                Vertex::new(1, 0, 0),
                Vertex::new(0, -1, 0),
                Vertex::new(0, 0, 1),
                Vertex::new(-1, 0, 0),
                Vertex::new(0, 1, 0),
                Vertex::new(0, 0, -1)
            ]
        );
        assert_eq!(
            p.coordinates_of_substituent(Vertex::new(1, 0, 0)),
            Vertex::new(1, -1, -1)
        );
        assert_eq!(
            p.free_vertex_neighbor_positions(Vertex::new(1, 0, 0)),
            vec![HexCoord::new(1, -1), HexCoord::new(1, 0)]
        );
        assert!(p.vertex_neighbors(Vertex::new(0, 0, 0)).is_empty());
        assert!(
            p.free_vertex_neighbor_positions(Vertex::new(0, 0, 0))
                .is_empty()
        );
    }
    #[test]
    fn source_two_hex_seed_first_pentagon_and_first_nearest_growth() {
        let mut p = Polyomino::default();
        p.build_with_vertices_n(9);
        assert_eq!(p.size(), 2);
        assert_eq!(p.get_path().len(), 9);
        assert_eq!(p.pentagon_vertices, vec![Vertex::new(1, 0, 0)]);
        let mut p = Polyomino::default();
        p.build_with_vertices_n(12);
        assert_eq!(p.size(), 3);
        assert_eq!(p.get_path().len(), 12);
        assert_eq!(
            p.list.iter().map(|&h| p.hex(h).coord).collect::<Vec<_>>(),
            vec![
                HexCoord::new(0, 0),
                HexCoord::new(1, 0),
                HexCoord::new(1, -1)
            ]
        );
        // Source always starts from two hexes, even below ten vertices.
        let mut p = Polyomino::default();
        p.build_with_vertices_n(8);
        assert_eq!(p.get_path().len(), 10);
    }
    #[test]
    fn source_ragged_box_rows_clone_translation_and_retained_clear_fields() {
        let mut smaller = Polyomino::default();
        smaller.build_ragged_smaller_box_shape(3, 3, false);
        assert_eq!(smaller.size(), 8);
        let mut bigger = Polyomino::default();
        bigger.build_ragged_bigger_box_shape(3, 3, false);
        assert_eq!(bigger.size(), 10);
        let mut equal = Polyomino::default();
        equal.build_ragged_box_shape(3, 3, false);
        assert_eq!(equal.size(), 9);
        let mut skew = Polyomino::default();
        skew.build_skewed_box_shape(2, 1, false);
        assert_eq!(skew.get_path().len(), 10);
        let mut translated = Polyomino::default();
        translated.add_hex(HexCoord::new(5, -3));
        translated.add_hex(HexCoord::new(6, -3));
        assert!(skew.is_the_same_as(&translated));
        let mut copy = skew.clone();
        copy.mark_one_vertex_as_pentagon();
        assert!(skew.is_the_same_as(&copy));
        assert_eq!(skew.pentagon_vertices.len(), 0);
        assert_eq!(copy.get_path().len(), 9);
        let pentagons = copy.pentagon_vertices.clone();
        copy.clear();
        assert_eq!(copy.size(), 0);
        assert_eq!(copy.pentagon_vertices, pentagons);
        assert_eq!(copy.grid.iter().filter(|slot| slot.is_some()).count(), 2); // source retains dangling grid records; no dereference
        let mut assigned = Polyomino::default();
        assigned.clone_from(&translated);
        assert!(assigned.is_the_same_as(&translated));
    }
    #[test]
    fn source_consecutive_neighbor_equivalence_and_nonlexicographic_comparator() {
        let mut p = Polyomino::default();
        for c in [
            HexCoord::new(0, 0),
            HexCoord::new(1, 0),
            HexCoord::new(1, -1),
            HexCoord::new(0, -1),
        ] {
            p.add_hex(c);
        }
        assert!(p.is_equivalent_without(HexCoord::new(0, 0)));
        let before = p.get_path().len();
        p.remove_hex(HexCoord::new(0, 0));
        assert_eq!(p.get_path().len(), before);
        let a = Vertex::new(1, -1, -1);
        let b = Vertex::new(-1, -1, 1);
        assert!(a.source_less(b));
        assert!(b.source_less(a));
        assert_eq!(HexCoord::new(2, -3).distance_from(HexCoord::new(0, 0)), 3);
        assert_eq!(
            HexCoord::new(2, -3).rotate_thirty_degrees(),
            HexCoord::new(-1, -2)
        );
    }
}
