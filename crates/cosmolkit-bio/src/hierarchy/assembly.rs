//! Biological assembly expansion. Gemmi 0.7.5 (5cc1c23), src/assembly.cpp,
//! include/gemmi/{assembly,modify,math,unitcell,neighbor}.hpp.
//! Copyright 2020 Global Phasing Ltd. Adapted under MPL-2.0.
//! The public operation selects AddNumber, keep_spacegroup=false and
//! merge_dist=0.2. NCS expansion is a separate operation in Gemmi.
//! Short/Dup naming, callbacks, numbered TER gaps and keep_spacegroup
//! are outside this operation. The search uses only the identity image
//! of the temporary bounding cell. No periodic grid traversal is selected.
use super::*;
use crate::{AtomAddress, BioAsu, PdbAtomSerial, PdbChainId};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    sync::Arc,
};

/// Failure while resolving or materializing an assembly.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BioAssemblyError {
    NoAssemblies,
    UnknownAssembly(String),
    MissingChain(String),
    MissingSubchain(String),
    ChainNameTooLong(String),
    SerialOverflow,
    Structure(BioStructureError),
    AmbiguousConect,
    InconsistentModelConect,
}
use BioAssemblyError as Error;

impl fmt::Display for BioAssemblyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoAssemblies => f.write_str("no bioassemblies are listed for this structure"),
            Self::UnknownAssembly(names) => write!(f, "wrong assembly name, use one of: {names}"),
            Self::MissingChain(name) => write!(f, "no chain {name}"),
            Self::MissingSubchain(name) => write!(f, "no subchain {name}"),
            Self::ChainNameTooLong(name) => {
                write!(f, "assembly chain name {name:?} exceeds four ASCII bytes")
            }
            Self::SerialOverflow => f.write_str("assembly atom serial exceeds i32"),
            Self::Structure(error) => error.fmt(f),
            Self::AmbiguousConect => {
                f.write_str("a CONECT endpoint identifies multiple atoms in one assembly copy")
            }
            Self::InconsistentModelConect => {
                f.write_str("expanded models require different CONECT tables")
            }
        }
    }
}

impl std::error::Error for BioAssemblyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Structure(error) => Some(error),
            _ => None,
        }
    }
}
impl From<BioStructureError> for BioAssemblyError {
    fn from(e: BioStructureError) -> Self {
        Self::Structure(e)
    }
}

fn transform_adp(atom: &mut BioAtomRow, tr: &BioTransform) {
    // Gemmi✔️✔️: template<class T> void transform_pos_and_adp(T& obj, const Transform& tr) {
    // Gemmi✔️✔️:   for (auto& child : obj.children())
    // Gemmi✔️✔️:     transform_pos_and_adp(child, tr);
    // Gemmi✔️✔️: }
    // Gemmi✔️✔️: template<> inline void transform_pos_and_adp(Atom& atom, const Transform& tr) {
    // Gemmi✔️✔️:   atom.pos = Position(tr.apply(atom.pos));
    // Gemmi✔️✔️:   if (atom.aniso.nonzero())
    // Gemmi✔️✔️:     atom.aniso = atom.aniso.transformed_by<float>(tr.mat);
    // Gemmi✔️✔️: }
    // Gemmi✔️✔️:   T trace() const { return u11 + u22 + u33; }
    // Gemmi✔️✔️:   bool nonzero() const { return trace() != 0; }
    // Gemmi✔️✔️:   template<typename Real=double>
    // Gemmi✔️✔️:   SMat33<Real> transformed_by(const Mat33& m) const {
    // Gemmi✔️✔️:     // slightly faster than m.multiply(as_mat33()).multiply(m.transpose());
    // Gemmi✔️✔️:     auto elem = [&](int i, int j) {
    // Gemmi✔️✔️:       return static_cast<Real>(
    // Gemmi✔️✔️:           m[i][0] * (m[j][0] * u11 + m[j][1] * u12 + m[j][2] * u13) +
    // Gemmi✔️✔️:           m[i][1] * (m[j][0] * u12 + m[j][1] * u22 + m[j][2] * u23) +
    // Gemmi✔️✔️:           m[i][2] * (m[j][0] * u13 + m[j][1] * u23 + m[j][2] * u33));
    // Gemmi✔️✔️:     };
    // Gemmi✔️✔️:     return SMat33<Real>{elem(0, 0), elem(1, 1), elem(2, 2),
    // Gemmi✔️✔️:                         elem(0, 1), elem(0, 2), elem(1, 2)};
    // Gemmi✔️✔️:   }
    // Gemmi stores SMat33<float> in PDB order. Keep the products in
    // double precision and narrow only the resulting six entries.
    let [a, b, c, d, e, f] = atom.anisou.map(|x| x as f32);
    if a + b + c == 0.0 {
        return;
    }
    let [a, b, c, d, e, f] = [a, b, c, d, e, f].map(f64::from);
    let elem = |i: usize, j: usize| {
        let [x, y, z] = tr.matrix[i];
        let [u, v, w] = tr.matrix[j];
        f64::from(
            (x * (u * a + v * d + w * e)
                + y * (u * d + v * b + w * f)
                + z * (u * e + v * f + w * c)) as f32,
        )
    };
    atom.anisou = [
        elem(0, 0),
        elem(1, 1),
        elem(2, 2),
        elem(0, 1),
        elem(0, 2),
        elem(1, 2),
    ];
}

/// Apply one Cartesian transform to a complete set of rows. The atom
/// block stays shared if there are no anisotropic tensors to rotate.
pub fn transform_rows(
    mut atoms: impl AsRef<[BioAtomRow]> + AsMut<[BioAtomRow]>,
    mut coordinates: impl AsRef<[[f64; 3]]> + AsMut<[[f64; 3]]>,
    tr: &BioTransform,
) {
    // Gemmi✔️✔️: template<class T> void transform_pos_and_adp(T& obj, const Transform& tr) {
    // Gemmi✔️✔️:   for (auto& child : obj.children())
    // Gemmi✔️✔️:     transform_pos_and_adp(child, tr);
    // Gemmi✔️✔️: }
    // Gemmi✔️✔️: template<> inline void transform_pos_and_adp(Atom& atom, const Transform& tr) {
    // Gemmi✔️✔️:   atom.pos = Position(tr.apply(atom.pos));
    // Gemmi✔️✔️:   if (atom.aniso.nonzero())
    // Gemmi✔️✔️:     atom.aniso = atom.aniso.transformed_by<float>(tr.mat);
    // Gemmi✔️✔️: }
    if !coordinates.as_ref().is_empty() {
        for position in coordinates.as_mut() {
            *position = tr.apply(*position);
        }
    }
    // Gemmi tests the trace in float. Inspect it before asking for mutable
    // rows so an isotropic structure needs only the coordinate write.
    if let Some(first) = atoms
        .as_ref()
        .iter()
        .position(|a| a.anisou[0] as f32 + a.anisou[1] as f32 + a.anisou[2] as f32 != 0.0)
    {
        for atom in &mut atoms.as_mut()[first..] {
            transform_adp(atom, tr);
        }
    }
}

/// Only the blocks consulted by the assembly algorithm. No metadata or
/// NCS table is needed to expand the already resolved generator operators.
#[doc(hidden)]
#[derive(Clone, Copy)]
pub struct BioAssemblySource<'a> {
    pub input_format: BioCoordinateFormat,
    pub models: &'a [BioModelRow],
    pub chains: &'a [BioChainRow],
    pub residues: &'a [BioResidueRow],
    pub atoms: &'a [BioAtomRow],
    pub entities: &'a Arc<Vec<BioEntityRow>>,
    pub connections: &'a [BioConnection],
    pub cispeps: &'a [BioCisPep],
    pub helices: &'a [BioHelix],
    pub sheets: &'a [BioSheet],
    pub coordinates: &'a BioCoordinateBlock,
    pub crystal: &'a Option<BioCrystalInfo>,
    pub assemblies: &'a [BioAssembly],
    pub source_state: &'a Arc<BioStructureSourceState>,
}

/// Detached replacement blocks installed together by the BIO runtime.
#[doc(hidden)]
pub struct BioAssemblyBlocks {
    pub models: Arc<Vec<BioModelRow>>,
    pub chains: Arc<Vec<BioChainRow>>,
    pub residues: Arc<Vec<BioResidueRow>>,
    pub atoms: Arc<Vec<BioAtomRow>>,
    pub entities: Arc<Vec<BioEntityRow>>,
    pub connections: Arc<Vec<BioConnection>>,
    pub cispeps: Arc<Vec<BioCisPep>>,
    pub helices: Arc<Vec<BioHelix>>,
    pub sheets: Arc<Vec<BioSheet>>,
    pub coordinates: Arc<BioCoordinateBlock>,
    pub crystal: Arc<Option<BioCrystalInfo>>,
    pub assemblies: Arc<Vec<BioAssembly>>,
    pub source_state: Arc<BioStructureSourceState>,
}

impl BioAssemblyBlocks {
    fn view(&self) -> BioStructureView<'_> {
        BioStructureView {
            models: &self.models,
            chains: &self.chains,
            residues: &self.residues,
            atoms: &self.atoms,
            entities: &self.entities,
            coordinates: &self.coordinates,
            assemblies: &self.assemblies,
        }
    }
}

type Conect = BTreeMap<i32, Vec<i32>>;
type Names = BTreeMap<String, PdbChainId>;
#[derive(Default)]
struct Mapping {
    sub: BTreeMap<String, String>,
    chains: Vec<Names>,
}

fn chain_name(chain: &BioChainRow) -> &str {
    chain
        .source
        .auth_chain_id_ref()
        .map(PdbChainId::as_str)
        .or_else(|| chain.source.label_asym_id())
        .unwrap_or_default()
}

fn new_name(used: &mut HashSet<PdbChainId>, base: &str, mut n: usize) -> Result<PdbChainId, Error> {
    // Gemmi✔️✔️:   bool try_add(const std::string& name) {
    // Gemmi✔️✔️:     if (in_vector(name, used_names))
    // Gemmi✔️✔️:       return false;
    // Gemmi✔️✔️:     used_names.push_back(name);
    // Gemmi✔️✔️:     return true;
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:   std::string make_name_with_numeric_postfix(const std::string& base, int n) {
    // Gemmi✔️✔️:     std::string name = base;
    // Gemmi✔️✔️:     name += std::to_string(n);
    // Gemmi✔️✔️:     while (!try_add(name)) {
    // Gemmi✔️✔️:       name.resize(base.size());
    // Gemmi✔️✔️:       name += std::to_string(++n);
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:     return name;
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:       case HowToNameCopiedChain::AddNumber: return make_name_with_numeric_postfix(old, n);
    // The used-name set has no iteration-dependent behavior. Hashing
    // avoids the upstream linear scan for each suffix. CK cannot store
    // longer names and must fail without truncating them.
    loop {
        let name = format!("{base}{n}");
        let id = PdbChainId::from_ascii(name.as_bytes()).ok_or(Error::ChainNameTooLong(name))?;
        if used.insert(id) {
            return Ok(id);
        }
        n += 1;
    }
}

fn index(n: usize) -> Result<u32, Error> {
    u32::try_from(n).map_err(|_| BioStructureError::RowIndexTooLarge { value: n }.into())
}

#[derive(Default)]
struct Rows {
    models: Vec<BioModelRow>,
    chains: Vec<BioChainRow>,
    residues: Vec<BioResidueRow>,
    atoms: Vec<BioAtomRow>,
    positions: Vec<[f64; 3]>,
    // Only populated for PDB inputs with explicit serial connectivity.
    copy_ends: Vec<usize>,
    merged_into: HashMap<usize, usize>,
}

impl Rows {
    fn append_model(
        &mut self,
        source: BioAssemblySource<'_>,
        model: &BioModelRow,
        generators: &[BioAssemblyGenerator],
        mut mapping: Option<&mut Mapping>,
    ) -> Result<(), Error> {
        // Gemmi❗✔️: bool any_subchain_matches(const Chain& chain, const Assembly::Gen& gen) {
        // Gemmi❗✔️:   const std::string* prev_subchain = nullptr;
        // Gemmi❗✔️:   for (const Residue& res : chain.residues)
        // Gemmi❗✔️:     if (prev_subchain == nullptr || res.subchain != *prev_subchain) {
        // Gemmi❗✔️:       if (in_vector(res.subchain, gen.subchains))
        // Gemmi❗✔️:         return true;
        // Gemmi❗✔️:       prev_subchain = &res.subchain;
        // Gemmi❗✔️:     }
        // Gemmi❗✔️:   return false;
        // Gemmi❗✔️: }
        // Gemmi❗✔️:   std::map<std::string, std::string> subchain_to_chain() const {
        // Gemmi❗✔️:     std::map<std::string, std::string> mapping;
        // Gemmi❗✔️:     for (const Chain& chain : chains) {
        // Gemmi❗✔️:       std::string prev;
        // Gemmi❗✔️:       for (const Residue& res : chain.residues)
        // Gemmi❗✔️:         if (!res.subchain.empty() && res.subchain != prev) {
        // Gemmi❗✔️:           prev = res.subchain;
        // Gemmi❗✔️:           mapping[res.subchain] = chain.name;
        // Gemmi❗✔️:         }
        // Gemmi❗✔️:     }
        // Gemmi❗✔️:     return mapping;
        // Gemmi❗✔️:   }
        // Gemmi✔️✔️: Model make_assembly_(const Assembly& assembly, const Model& model,
        // Gemmi❗✔️:                      HowToNameCopiedChain how, const Logger& logger,
        // Gemmi✔️✔️:                      AssemblyMapping* mapping) {
        // Gemmi✔️✔️:   Model new_model(model.num);
        // Gemmi❗✔️:   ChainNameGenerator namegen(how);
        // Gemmi✔️✔️:   std::map<std::string, std::string> subs = model.subchain_to_chain();
        // Gemmi✔️✔️:   int counter = 0;
        // Gemmi✔️✔️:   for (const Assembly::Gen& gen : assembly.generators) {
        // Gemmi✔️✔️:     bool all_chains = (!gen.chains.empty() && gen.chains[0] == "(all)");
        // Gemmi✔️✔️:     for (const Assembly::Operator& oper : gen.operators) {
        // Gemmi❌❌:       if (logger.callback) {
        // Gemmi❌❌:         std::string note = cat("Applying ", oper.name, " to");
        // Gemmi❌❌:         if (all_chains)
        // Gemmi❌❌:           note += " all chains";
        // Gemmi❌❌:         else if (!gen.chains.empty())
        // Gemmi❌❌:           cat_to(note, " chains: ", join_str(gen.chains, ','));
        // Gemmi❌❌:         else if (!gen.subchains.empty())
        // Gemmi❌❌:           cat_to(note, " subchains: ", join_str(gen.subchains, ','));
        // Gemmi❌❌:         logger.note(note);
        // Gemmi❌❌:       }
        // Gemmi✔️✔️:       if (!all_chains) {
        // Gemmi✔️✔️:         for (const std::string& chain_name : gen.chains)
        // Gemmi✔️✔️:           if (!model.find_chain(chain_name))
        // Gemmi❗✔️:             logger.err("no chain ", chain_name);
        // Gemmi✔️✔️:         for (const std::string& subchain_name : gen.subchains)
        // Gemmi✔️✔️:           if (subs.find(subchain_name) == subs.end())
        // Gemmi❗✔️:             logger.err("no subchain ", subchain_name);
        // Gemmi✔️✔️:       }
        // Gemmi✔️✔️:       // chains are not merged here, multiple chains may have the same name
        // Gemmi✔️✔️:       ChainMap chain_map;
        // Gemmi❌❌:       if (counter != 0) {
        // Gemmi❌❌:         chain_map.uses_segments = (how == HowToNameCopiedChain::Dup);
        // Gemmi❌❌:         chain_map.id = std::to_string(counter);
        // Gemmi❌❌:       }
        // Gemmi✔️✔️:       for (const Chain& chain : model.chains) {
        // Gemmi✔️✔️:         // PDB files specify bioassemblies in terms of chains,
        // Gemmi✔️✔️:         // mmCIF files in terms of subchains.
        // Gemmi✔️✔️:         bool whole_chain = (all_chains || in_vector(chain.name, gen.chains));
        // Gemmi✔️✔️:         if (whole_chain ||
        // Gemmi✔️✔️:             (!gen.subchains.empty() && any_subchain_matches(chain, gen))) {
        // Gemmi✔️✔️:           // try add a new empty chain, but first figure out the name for it
        // Gemmi✔️✔️:           auto result = chain_map.names.emplace(chain.name, "");
        // Gemmi✔️✔️:           if (result.second)  // insertion happened - generate a new chain name
        // Gemmi✔️✔️:             result.first->second = namegen.make_new_name(chain.name, counter+1);
        // Gemmi✔️✔️:           new_model.chains.emplace_back(result.first->second);
        // Gemmi✔️✔️:           Chain& new_chain = new_model.chains.back();
        // Gemmi✔️✔️:           // add residues to the chain
        // Gemmi✔️✔️:           for (const Residue& res : chain.residues)
        // Gemmi✔️✔️:             if (whole_chain || in_vector(res.subchain, gen.subchains)) {
        // Gemmi✔️✔️:               new_chain.residues.push_back(res);
        // Gemmi✔️✔️:               Residue& new_res = new_chain.residues.back();
        // Gemmi✔️✔️:               transform_pos_and_adp(new_res, oper.transform);
        // Gemmi✔️✔️:               if (!new_res.subchain.empty()) {
        // Gemmi✔️✔️:                 // change subchain name for the residue
        // Gemmi❌❌:                 if (how == HowToNameCopiedChain::Short)
        // Gemmi❌❌:                   new_res.subchain = new_chain.name + ":" + new_res.subchain;
        // Gemmi❗✔️:                 else if (how == HowToNameCopiedChain::AddNumber)
        // Gemmi✔️✔️:                   new_res.subchain += new_chain.name.substr(chain.name.size());
        // Gemmi✔️✔️:                 if (mapping)
        // Gemmi✔️✔️:                   mapping->sub.emplace(new_res.subchain, res.subchain);
        // Gemmi✔️✔️:               }
        // Gemmi❌❌:               if (chain_map.uses_segments)
        // Gemmi❌❌:                 new_res.segment = chain_map.id;
        // Gemmi✔️✔️:             }
        // Gemmi✔️✔️:         }
        // Gemmi✔️✔️:       }
        // Gemmi✔️✔️:       if (mapping)
        // Gemmi✔️✔️:         mapping->chain_maps.push_back(std::move(chain_map));
        // Gemmi✔️✔️:       ++counter;
        // Gemmi✔️✔️:     }
        // Gemmi✔️✔️:   }
        // Gemmi✔️✔️:   return new_model;
        // Gemmi✔️✔️: }
        // The no-callback, AddNumber route consumes only subchain membership.
        // We index the nonempty names once per model. Adjacent duplicates
        // need no special handling in the set. Unselected generator modes
        // are not implemented, including their segment and log writes.
        // Source iteration order is generator, operator, chain, residue,
        // atom. Only the first model records the address correspondence.
        // With no logging callback, Logger::err throws on missing targets.
        // Gemmi✔️✔️:   template<class... Args> GEMMI_COLD void err(Args const&... args) const {
        // Gemmi❗✔️:     if (threshold >= 3) {
        // Gemmi✔️✔️:       std::string msg = cat(args...);
        // Gemmi❗✔️:       if (callback == nullptr)
        // Gemmi✔️✔️:         fail(msg);
        // Gemmi❌❌:       callback("Warning: " + msg);
        // Gemmi✔️✔️:     }
        // Gemmi✔️✔️:   }
        let start = self.chains.len();
        let model_id = BioModelId::new(index(self.models.len())?);
        let chains = model.chain_span.slice(source.chains)?;
        let mut used = HashSet::new();
        let mut subchains = HashSet::new();
        for chain in chains {
            for r in chain.residue_span.slice(source.residues)? {
                if let Some(id) = r.source.subchain_id().filter(|s| !s.is_empty()) {
                    subchains.insert(id);
                }
            }
        }
        let mut counter = 0;
        for generator in generators {
            let all = generator.chains.first().is_some_and(|s| s == "(all)");
            for op in &generator.operators {
                counter += 1;
                if !all {
                    for id in &generator.chains {
                        if !chains.iter().any(|c| chain_name(c) == id) {
                            return Err(Error::MissingChain(id.clone()));
                        }
                    }
                    for id in &generator.subchains {
                        if !subchains.contains(id.as_str()) {
                            return Err(Error::MissingSubchain(id.clone()));
                        }
                    }
                }
                let mut names = Names::new();
                for chain in chains {
                    let base = chain_name(chain);
                    let whole = all || generator.chains.iter().any(|s| s == base);
                    let selected = |r: &BioResidueRow| {
                        whole
                            || generator
                                .subchains
                                .iter()
                                .any(|s| s == r.source.subchain_id().unwrap_or_default())
                    };
                    let residues = chain.residue_span.slice(source.residues)?;
                    if !whole && !residues.iter().any(selected) {
                        continue;
                    }
                    let id = match names.get(base) {
                        Some(&id) => id,
                        None => {
                            let id = new_name(&mut used, base, counter)?;
                            names.insert(base.to_owned(), id);
                            id
                        }
                    };
                    let suffix = &id.as_str()[base.len()..];
                    let first = self.residues.len();
                    let chain_id = BioChainId::new(index(self.chains.len())?);
                    for residue in residues.iter().filter(|r| selected(r)) {
                        let mut copy = residue.clone();
                        copy.chain_id = chain_id;
                        let src = &residue.source;
                        if let Some(old) = src.subchain_id().filter(|s| !s.is_empty()) {
                            let new = format!("{old}{suffix}");
                            if let Some(m) = mapping.as_deref_mut() {
                                m.sub.entry(new.clone()).or_insert_with(|| old.to_owned());
                            }
                            copy.source = ResidueSourceIds::new(
                                src.seq_id(),
                                src.label_seq_id(),
                                src.segment_id().copied(),
                                Some(new),
                                src.label_entity_id().map(str::to_owned),
                            )
                            .expect("original segment was validated");
                        }
                        let rid = BioResidueId::new(index(self.residues.len())?);
                        let span = residue.atom_span;
                        copy.atom_span =
                            BioRowSpan::from_usize(self.atoms.len(), span.len as usize)?;
                        for i in span.start..span.end() {
                            let mut atom = source.atoms[i as usize].clone();
                            atom.residue_id = rid;
                            transform_adp(&mut atom, &op.transform);
                            self.atoms.push(atom);
                            self.positions
                                .push(op.transform.apply(source.coordinates.positions[i as usize]));
                        }
                        self.residues.push(copy);
                    }
                    self.chains.push(BioChainRow::new(
                        model_id,
                        None,
                        BioRowSpan::from_usize(first, self.residues.len() - first)?,
                        chain.kind,
                        ChainSourceIds::new(Some(id), None),
                    ));
                }
                if !source.source_state.conect_map.is_empty() {
                    self.copy_ends.push(self.atoms.len());
                }
                if let Some(m) = mapping.as_deref_mut() {
                    m.chains.push(names);
                }
            }
        }
        self.models.push(BioModelRow::new(
            BioRowSpan::from_usize(start, self.chains.len() - start)?,
            model.source_model_number,
        ));
        Ok(())
    }
}

// finalize_expansion always constructs the search with an empty UnitCell.
// This is the non-periodic NeighborSearch branch, including the translated
// orthogonal bounding cell used for distance and averaging calculations.
fn empty_cell(z: Option<String>) -> BioCrystalInfo {
    BioCrystalInfo::new(
        BioCrystalCell::default(),
        Some("P 1".into()),
        z,
        BioTransform::identity(),
        BioTransform::identity(),
        false,
        0,
        Vec::new(),
    )
}

fn bounding_cell(points: &[[f64; 3]]) -> Result<BioCrystalInfo, Error> {
    // Gemmi✔️✔️:   void set_bounding_cell(const UnitCell& cell) {
    // Gemmi❗✔️:     use_pbc = cell.is_crystal();
    // Gemmi❌❌:     if (use_pbc) {
    // Gemmi❌❌:       grid.unit_cell = cell;
    // Gemmi✔️✔️:     } else {
    // Gemmi✔️✔️:       // cf. calculate_box()
    // Gemmi✔️✔️:       Box<Position> box;
    // Gemmi✔️✔️:       for (CRA cra : model->all())
    // Gemmi✔️✔️:         box.extend(cra.atom->pos);
    // Gemmi✔️✔️: struct Box {
    // Gemmi✔️✔️:   Pos minimum = Pos(INFINITY, INFINITY, INFINITY);
    // Gemmi✔️✔️:   Pos maximum = Pos(-INFINITY, -INFINITY, -INFINITY);
    // Gemmi✔️✔️:   void extend(const Pos& p) {
    // Gemmi✔️✔️:     if (p.x < minimum.x) minimum.x = p.x;
    // Gemmi✔️✔️:     if (p.y < minimum.y) minimum.y = p.y;
    // Gemmi✔️✔️:     if (p.z < minimum.z) minimum.z = p.z;
    // Gemmi✔️✔️:     if (p.x > maximum.x) maximum.x = p.x;
    // Gemmi✔️✔️:     if (p.y > maximum.y) maximum.y = p.y;
    // Gemmi✔️✔️:     if (p.z > maximum.z) maximum.z = p.z;
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:   Pos get_size() const { return maximum - minimum; }
    // Gemmi✔️✔️:   void add_margins(const Pos& p) { minimum -= p; maximum += p; }
    // Gemmi✔️✔️:   void add_margin(double m) { add_margins(Pos(m, m, m)); }
    // Gemmi✔️✔️: };
    // Gemmi✔️✔️:       box.add_margin(0.01);
    // Gemmi✔️✔️:       Position size = box.get_size();
    // Gemmi✔️✔️:       grid.unit_cell.set(size.x, size.y, size.z, 90, 90, 90);
    // Gemmi✔️✔️:       grid.unit_cell.frac.vec -= grid.unit_cell.fractionalize(box.minimum);
    // Gemmi✔️✔️:       grid.unit_cell.orth.vec += box.minimum;
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for point in points {
        for i in 0..3 {
            lo[i] = lo[i].min(point[i]);
            hi[i] = hi[i].max(point[i]);
        }
    }
    let mut cell = empty_cell(None);
    let minimum = lo.map(|x| x - 0.01);
    let [a, b, c] = std::array::from_fn(|i| (hi[i] + 0.01) - minimum[i]);
    cell.cell = BioCrystalCell {
        a,
        b,
        c,
        ..Default::default()
    };
    cell.calculate_properties()?;
    let shift = cell.fractional.apply(minimum);
    for i in 0..3 {
        cell.fractional.translation[i] -= shift[i];
        cell.orthogonal.translation[i] += minimum[i];
    }
    Ok(cell)
}

fn nearest(cell: &BioCrystalInfo, reference: [f64; 3], pos: [f64; 3]) -> [f64; 3] {
    // Gemmi✔️✔️:   Position orthogonalize_in_pbc(const Position& ref,
    // Gemmi✔️✔️:                                 const Fractional& fpos) const {
    // Gemmi✔️✔️:     Fractional fref = fractionalize(ref);
    // Gemmi✔️✔️:     return orthogonalize_difference((fpos - fref).wrap_to_zero()) + ref;
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:
    // Gemmi✔️✔️:   Position find_nearest_pbc_position(const Position& ref, const Position& pos,
    // Gemmi❗✔️:                                      int image_idx, bool inverse=false) const {
    // Gemmi✔️✔️:     Fractional fpos = fractionalize(pos);
    // Gemmi❗✔️:     apply_transform(fpos, image_idx, inverse);
    // Gemmi✔️✔️:     return orthogonalize_in_pbc(ref, fpos);
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:   Fractional wrap_to_zero() const {
    // Gemmi✔️✔️:     return {x - std::round(x), y - std::round(y), z - std::round(z)};
    // Gemmi✔️✔️:   }
    // Empty UnitCell supplies only the identity image (index zero).
    let a = cell.fractional.apply(reference);
    let b = cell.fractional.apply(pos);
    let delta = std::array::from_fn(|i| {
        let x = b[i] - a[i];
        x - x.round()
    });
    let diff = multiply_matrix_vector(cell.orthogonal.matrix, delta);
    std::array::from_fn(|i| diff[i] + reference[i])
}

impl Rows {
    fn merge(
        &mut self,
        range: std::ops::Range<usize>,
        deleted: &mut [bool],
        format: BioCoordinateFormat,
    ) -> Result<(), Error> {
        // Gemmi✔️✔️: void merge_atoms_in_expanded_model(Model& model, const UnitCell& cell, double max_dist,
        // Gemmi✔️✔️:                                    bool compare_serial) {
        // Gemmi✔️✔️:   using Mark = NeighborSearch::Mark;
        // Gemmi✔️✔️:   NeighborSearch ns(model, cell, 4.0);
        // Gemmi✔️✔️:   ns.populate(true);
        // Gemmi✔️✔️:   std::vector<CRA> to_be_deleted;
        // Gemmi✔️✔️:   for (int n_ch = 0; n_ch != (int) model.chains.size(); ++n_ch) {
        // Gemmi✔️✔️:     Chain& chain = model.chains[n_ch];
        // Gemmi✔️✔️:     for (int n_res = 0; n_res != (int) chain.residues.size(); ++n_res) {
        // Gemmi✔️✔️:       Residue& res = chain.residues[n_res];
        // Gemmi✔️✔️:       for (int n_atom = 0; n_atom != (int) res.atoms.size(); ++n_atom) {
        // Gemmi✔️✔️:         Atom& atom = res.atoms[n_atom];
        // Gemmi✔️✔️:         std::vector<std::pair<CRA, int>> equiv;
        // Gemmi✔️✔️:         ns.for_each_cell(atom.pos, [&](std::vector<Mark>& marks, const Fractional& fr) {
        // Gemmi✔️✔️:             for (Mark& m : marks) {
        // Gemmi✔️✔️:               // We look for the same atoms, but copied to a different chain.
        // Gemmi✔️✔️:               // First quick check that filters out most of non-matching pairs.
        // Gemmi✔️✔️:               if (m.altloc != atom.altloc || m.element != atom.element ||
        // Gemmi✔️✔️:                   m.chain_idx == n_ch || m.atom_idx != n_atom)
        // Gemmi✔️✔️:                 continue;
        // Gemmi✔️✔️:               // Now check if everything else matches.
        // Gemmi✔️✔️:               CRA cra = m.to_cra(model);
        // Gemmi✔️✔️:               if (cra.atom &&
        // Gemmi❗✔️:                   (!compare_serial || cra.atom->serial == atom.serial) &&
        // Gemmi✔️✔️:                   cra.atom->name == atom.name &&
        // Gemmi✔️✔️:                   cra.atom->b_iso == atom.b_iso &&
        // Gemmi✔️✔️:                   cra.residue->matches_noseg(res) &&
        // Gemmi✔️✔️:                   m.pos.dist_sq(ns.grid.unit_cell.orthogonalize(fr)) < sq(max_dist))
        // Gemmi✔️✔️:                 equiv.emplace_back(cra, m.image_idx);
        // Gemmi✔️✔️:             }
        // Gemmi✔️✔️:         });
        // Gemmi✔️✔️:         if (!equiv.empty()) {
        // Gemmi✔️✔️:   void set_grid_size() {
        // Gemmi✔️✔️:     // We don't use set_size_from_spacing() etc because we don't need
        // Gemmi✔️✔️:     // FFT-friendly size nor symmetry.
        // Gemmi✔️✔️:     double inv_radius = 1 / radius_specified;
        // Gemmi✔️✔️:     const UnitCell& uc = grid.unit_cell;
        // Gemmi✔️✔️:     grid.set_size_without_checking(std::max(int(inv_radius / uc.ar), 1),
        // Gemmi✔️✔️:                                    std::max(int(inv_radius / uc.br), 1),
        // Gemmi✔️✔️:                                    std::max(int(inv_radius / uc.cr), 1));
        // Gemmi✔️✔️:   }
        // Gemmi✔️✔️: inline NeighborSearch& NeighborSearch::populate(bool include_h_) {
        // Gemmi✔️✔️:   include_h = include_h_;
        // Gemmi✔️✔️:   if (model) {
        // Gemmi✔️✔️:     for (int n_ch = 0; n_ch != (int) model->chains.size(); ++n_ch)
        // Gemmi✔️✔️:       add_chain_n(model->chains[n_ch], n_ch);
        // Gemmi✔️✔️: inline void NeighborSearch::add_chain_n(const Chain& chain, int n_ch) {
        // Gemmi✔️✔️:   for (int n_res = 0; n_res != (int) chain.residues.size(); ++n_res) {
        // Gemmi✔️✔️:     const Residue& res = chain.residues[n_res];
        // Gemmi✔️✔️:     for (int n_atom = 0; n_atom != (int) res.atoms.size(); ++n_atom) {
        // Gemmi✔️✔️:       const Atom& atom = res.atoms[n_atom];
        // Gemmi✔️✔️:       if (include_h || !atom.is_hydrogen())
        // Gemmi✔️✔️:         add_atom(atom, n_ch, n_res, n_atom);
        // Gemmi✔️✔️:     }
        // Gemmi✔️✔️:   }
        // Gemmi✔️✔️: inline void NeighborSearch::add_atom(const Atom& atom,
        // Gemmi✔️✔️:                                      int n_ch, int n_res, int n_atom) {
        // Gemmi✔️✔️:   const UnitCell& gcell = grid.unit_cell;
        // Gemmi✔️✔️:   Fractional frac0 = gcell.fractionalize(atom.pos);
        // Gemmi✔️✔️:   {
        // Gemmi✔️✔️:     Fractional frac = frac0.wrap_to_unit();
        // Gemmi✔️✔️:     // for non-crystals, frac==frac0 => pos = atom.pos
        // Gemmi❗✔️:     Position pos = use_pbc ? gcell.orthogonalize(frac) : atom.pos;
        // Gemmi✔️✔️:     get_subcell(frac).emplace_back(pos, atom.altloc, atom.element.elem,
        // Gemmi✔️✔️:                                    0, n_ch, n_res, n_atom);
        // Gemmi✔️✔️:   }
        // Gemmi✔️✔️:   Fractional wrap_to_unit() const {
        // Gemmi✔️✔️:     return {x - std::floor(x), y - std::floor(y), z - std::floor(z)};
        // Gemmi✔️✔️:   }
        // Gemmi✔️✔️: void NeighborSearch::for_each_cell(const Position& pos, const Func& func, int k) {
        // Gemmi✔️✔️:   Fractional fr = grid.unit_cell.fractionalize(pos);
        // Gemmi❌❌:   if (use_pbc)
        // Gemmi❌❌:     fr = fr.wrap_to_unit();
        // Gemmi✔️✔️:   int u0 = int(fr.x * grid.nu) - k;
        // Gemmi✔️✔️:   int v0 = int(fr.y * grid.nv) - k;
        // Gemmi✔️✔️:   int w0 = int(fr.z * grid.nw) - k;
        // Gemmi✔️✔️:   int uend = u0 + 2 * k + 1;
        // Gemmi✔️✔️:   int vend = v0 + 2 * k + 1;
        // Gemmi✔️✔️:   int wend = w0 + 2 * k + 1;
        // Gemmi❌❌:   if (use_pbc) {
        // Gemmi✔️✔️:   } else {
        // Gemmi✔️✔️:     u0 = std::max(0, u0);
        // Gemmi✔️✔️:     v0 = std::max(0, v0);
        // Gemmi✔️✔️:     w0 = std::max(0, w0);
        // Gemmi✔️✔️:     uend = std::min(uend, grid.nu);
        // Gemmi✔️✔️:     vend = std::min(vend, grid.nv);
        // Gemmi✔️✔️:     wend = std::min(wend, grid.nw);
        // Gemmi✔️✔️:     for (int w = w0; w < wend; ++w)
        // Gemmi✔️✔️:       for (int v = v0; v < vend; ++v)
        // Gemmi✔️✔️:         for (int u = u0; u < uend; ++u) {
        // Gemmi✔️✔️:           size_t idx = grid.index_q(u, v, w);
        // Gemmi✔️✔️:           func(grid.data[idx], fr);
        // Gemmi✔️✔️:         }
        // Gemmi✔️✔️:   }
        // Gemmi✔️✔️: }
        // A sparse grid stores just the occupied cells. Each bucket keeps
        // insertion order and the query visits w, v, u in Gemmi order.
        // Preserve the original mark positions until the entire model is done.
        if range.is_empty() {
            return Ok(());
        }
        let cell = bounding_cell(&self.positions[range.clone()])?;
        let dims = cell.reciprocal_lengths.map(|x| ((0.25 / x) as i32).max(1));
        let bin = |f: [f64; 3]| -> [i32; 3] {
            std::array::from_fn(|k| (f[k] * f64::from(dims[k])) as i32)
        };
        let mut grid: HashMap<[i32; 3], Vec<(usize, [f64; 3])>> = HashMap::new();
        for i in range.clone() {
            let pos = self.positions[i];
            let fr = cell.fractional.apply(pos);
            grid.entry(bin(fr.map(|x| x - x.floor())))
                .or_default()
                .push((i, pos));
        }
        let mut equiv = Vec::new();
        for i in range {
            if deleted[i] {
                continue;
            }
            let atom = &self.atoms[i];
            let r = &self.residues[atom.residue_id.index()];
            let loc = i - r.atom_span.start as usize;
            let pos = self.positions[i];
            let fr = cell.fractional.apply(pos);
            let p = cell.orthogonal.apply(fr);
            let origin = bin(fr);
            let axis = |k: usize| {
                origin[k].saturating_sub(1).max(0)..origin[k].saturating_add(2).min(dims[k])
            };
            equiv.clear();
            for w in axis(2) {
                for v in axis(1) {
                    for u in axis(0) {
                        let Some(marks) = grid.get(&[u, v, w]) else {
                            continue;
                        };
                        for &(j, q) in marks {
                            let other = &self.atoms[j];
                            if deleted[j]
                                || atom.altloc != other.altloc
                                || atom.element != other.element
                                || (atom.element.atomic_number() == 1
                                    && (atom.isotope_mass_number == Some(2))
                                        != (other.isotope_mass_number == Some(2)))
                            {
                                continue;
                            }
                            let s = &self.residues[other.residue_id.index()];
                            if r.chain_id == s.chain_id
                                || loc != j - s.atom_span.start as usize
                                || atom.source.serial().map_or(0, |n| n.value())
                                    != other.source.serial().map_or(0, |n| n.value())
                                || atom_name_logical_view(&atom.name, format)
                                    != atom_name_logical_view(&other.name, format)
                                || atom.b_iso != other.b_iso
                                || r.name != s.name
                            {
                                continue;
                            }
                            let (a, b) = (r.source.seq_id(), s.source.seq_id());
                            if !crate::relationships::source_seq_id_matches(
                                a.map(|id| id.seq_num()),
                                a.and_then(|id| id.ins_code()),
                                b.map(|id| id.seq_num()),
                                b.and_then(|id| id.ins_code()),
                            ) {
                                continue;
                            }
                            let [x, y, z] = std::array::from_fn(|k| q[k] - p[k]);
                            if x * x + y * y + z * z < 0.2_f64 * 0.2 {
                                equiv.push(j);
                            }
                        }
                    }
                }
            }
            // Gemmi✔️✔️:           Position pos_sum = atom.pos;
            // Gemmi✔️✔️:           for (auto& t : equiv) {
            // Gemmi✔️✔️:             CRA& cra = t.first;
            // Gemmi✔️✔️:             pos_sum += ns.grid.unit_cell.find_nearest_pbc_position(
            // Gemmi✔️✔️:                                           atom.pos, cra.atom->pos, t.second);
            // Gemmi✔️✔️:             // The atoms in equiv are to be discarded later.
            // Gemmi✔️✔️:             // Deleting now would invalidate indices in NeighborSearch.
            // Gemmi✔️✔️:             to_be_deleted.push_back(cra);
            // Gemmi✔️✔️:             // Modify the atoms to avoid processing them again.
            // Gemmi❗✔️:             cra.atom->serial = -1;
            // Gemmi❗✔️:             cra.atom->name.clear();
            // Gemmi✔️✔️:           }
            // Gemmi✔️✔️:           size_t n = 1 + equiv.size();
            // Gemmi✔️✔️:           atom.pos = pos_sum / double(n);
            // Gemmi✔️✔️:           atom.occ = std::min(1.f, n * atom.occ);
            // Gemmi✔️✔️:         }
            // Gemmi✔️✔️:       }
            // Gemmi✔️✔️:     }
            // Gemmi✔️✔️:   }
            // Gemmi✔️✔️:   remove_cras(model, to_be_deleted);
            // Gemmi✔️✔️: }
            // Gemmi✔️✔️:   Vec3_ operator/(Real d) const { return *this * (1.0/d); }
            if !equiv.is_empty() {
                let mut sum = pos;
                for &j in &equiv {
                    let nearest = nearest(&cell, pos, self.positions[j]);
                    for k in 0..3 {
                        sum[k] += nearest[k];
                    }
                    deleted[j] = true;
                    if !self.copy_ends.is_empty() {
                        self.merged_into.insert(j, i);
                    }
                }
                let n = equiv.len() + 1;
                self.positions[i] = sum.map(|x| x * (1.0 / n as f64));
                self.atoms[i].occupancy = f64::from(1_f32.min(n as f32 * atom.occupancy as f32));
            }
        }
        Ok(())
    }

    fn renumber(
        &mut self,
        start: usize,
        deleted: &[bool],
        original: &Conect,
    ) -> Result<Conect, Error> {
        // Gemmi✔️✔️: inline void assign_serial_numbers(Model& model, bool numbered_ter=false) {
        // Gemmi✔️✔️:   int serial = 0;
        // Gemmi✔️✔️:   for (Chain& chain : model.chains)
        // Gemmi✔️✔️:     for (Residue& res : chain.residues) {
        // Gemmi✔️✔️:       for (Atom& atom : res.atoms)
        // Gemmi✔️✔️:         atom.serial = ++serial;
        // Gemmi❌❌:       if (numbered_ter && res.entity_type == EntityType::Polymer &&
        // Gemmi❌❌:           (&res == &chain.residues.back() || (&res + 1)->entity_type != EntityType::Polymer))
        // Gemmi❌❌:         ++serial;
        // Gemmi✔️✔️:     }
        // CK feeds CONECT to its molecular reader. Gemmi leaves this source
        // table alone. Preserve the *edges* in CK across the serial rewrite.
        // Save only an input serial per row when there is a table to migrate.
        let atoms = &mut self.atoms[start..];
        let old: Vec<_> = if original.is_empty() {
            vec![]
        } else {
            atoms
                .iter()
                .map(|atom| atom.source.serial().map(PdbAtomSerial::value))
                .collect()
        };
        let mut serial = 0_i32;
        for (atom, &removed) in atoms.iter_mut().zip(&deleted[start..]) {
            if !removed {
                serial = serial.checked_add(1).ok_or(Error::SerialOverflow)?;
                atom.source = AtomSourceIds::new(Some(PdbAtomSerial::new(serial)));
            }
        }
        let mut result = Conect::new();
        if original.is_empty() {
            return Ok(result);
        }
        let mut first_copy = HashMap::new();
        let mut begin = start;
        let mut lookup = HashMap::new();
        for (copy, end) in self.copy_ends.drain(..).enumerate() {
            lookup.clear();
            for slot in begin..end {
                let Some(id) = old[slot - start] else {
                    continue;
                };
                let mut kept = slot;
                while let Some(&next) = self.merged_into.get(&kept) {
                    kept = next;
                }
                let new = atoms[kept - start]
                    .source
                    .serial()
                    .expect("renumbered representative")
                    .value();
                lookup
                    .entry(id)
                    .and_modify(|value| *value = None)
                    .or_insert(Some(new));
            }
            begin = end;
            // A link is copied only within one generator/operator. Each
            // repeated target in that copy carries bond order. Two copies
            // collapsing onto the same pair must not add their bond orders.
            for (source, targets) in original {
                let Some(from) = lookup.get(source) else {
                    continue;
                };
                for target in targets {
                    let Some(to) = lookup.get(target) else {
                        continue;
                    };
                    let (Some(from), Some(to)) = (*from, *to) else {
                        return Err(Error::AmbiguousConect);
                    };
                    if from != to && *first_copy.entry((from, to)).or_insert(copy) == copy {
                        result.entry(from).or_default().push(to);
                    }
                }
            }
        }
        for targets in result.values_mut() {
            targets.sort_unstable();
        }
        self.merged_into.clear();
        Ok(result)
    }

    fn compact(&mut self, deleted: &[bool]) -> Result<(), Error> {
        // Gemmi✔️✔️: void remove_cras(Model& model, std::vector<CRA>& vec) {
        // Gemmi❗✔️:   // sort in reverse order, so items can be erased without invalidating pointers
        // Gemmi❗✔️:   std::sort(vec.begin(), vec.end(), [](const CRA& a, const CRA& b) {
        // Gemmi❗✔️:       return std::tie(a.chain, a.residue, a.atom) > std::tie(b.chain, b.residue, b.atom);
        // Gemmi❗✔️:   });
        // Gemmi✔️✔️:   const Atom* prev_a = nullptr;
        // Gemmi✔️✔️:   for (CRA& cra : vec) {
        // Gemmi✔️✔️:     if (cra.atom == prev_a)
        // Gemmi✔️✔️:       continue;
        // Gemmi✔️✔️:     prev_a = cra.atom;
        // Gemmi✔️✔️:     auto atom_idx = cra.atom - cra.residue->atoms.data();
        // Gemmi✔️✔️:     cra.residue->atoms.erase(cra.residue->atoms.begin() + atom_idx);
        // Gemmi✔️✔️:     if (cra.residue->atoms.empty()) {
        // Gemmi✔️✔️:       auto res_idx = cra.residue - cra.chain->residues.data();
        // Gemmi✔️✔️:       cra.chain->residues.erase(cra.chain->residues.begin() + res_idx);
        // Gemmi✔️✔️:       if (cra.chain->residues.empty()) {
        // Gemmi✔️✔️:         auto chain_idx = cra.chain - model.chains.data();
        // Gemmi✔️✔️:         model.chains.erase(model.chains.begin() + chain_idx);
        // Gemmi✔️✔️:       }
        // Gemmi✔️✔️:     }
        // Gemmi✔️✔️:   }
        // Gemmi✔️✔️: }
        // Deletion is represented by the bitmap rather than overwriting
        // atom names and serials. The input serials are needed by renumber.
        // Stable forward compaction removes marked rows once. It preserves
        // previously empty parents, fixes dense IDs and spans, and avoids
        // repeated vector erases. Serial numbers were assigned to survivors.
        let (mut nc, mut nr, mut na) = (0, 0, 0);
        for model in &mut self.models {
            let first_chain = nc;
            for ci in model.chain_span.start..model.chain_span.end() {
                let ci = ci as usize;
                let start = nr;
                let rs = self.chains[ci].residue_span;
                for ri in rs.start..rs.end() {
                    let ri = ri as usize;
                    let atoms = self.residues[ri].atom_span;
                    let begin = na;
                    for ai in atoms.start..atoms.end() {
                        let ai = ai as usize;
                        if deleted[ai] {
                            continue;
                        }
                        self.atoms.swap(ai, na);
                        self.positions.swap(ai, na);
                        let atom = &mut self.atoms[na];
                        atom.residue_id = BioResidueId::new(index(nr)?);
                        na += 1;
                    }
                    if na == begin && !atoms.is_empty() {
                        continue;
                    }
                    self.residues.swap(ri, nr);
                    self.residues[nr].chain_id = BioChainId::new(index(nc)?);
                    self.residues[nr].atom_span = BioRowSpan::from_usize(begin, na - begin)?;
                    nr += 1;
                }
                if nr == start && !rs.is_empty() {
                    continue;
                }
                self.chains.swap(ci, nc);
                self.chains[nc].residue_span = BioRowSpan::from_usize(start, nr - start)?;
                nc += 1;
            }
            model.chain_span = BioRowSpan::from_usize(first_chain, nc - first_chain)?;
        }
        self.atoms.truncate(na);
        self.positions.truncate(na);
        self.residues.truncate(nr);
        self.chains.truncate(nc);
        Ok(())
    }
}

fn rename(address: &mut AtomAddress, names: &Names) -> bool {
    // Gemmi✔️✔️: void update_address(AtomAddress& a, const ChainMap& chain_map) {
    // Gemmi✔️✔️:   auto it = chain_map.names.find(a.chain_name);
    // Gemmi✔️✔️:   if (it != chain_map.names.end())
    // Gemmi✔️✔️:     a.chain_name = it->second;
    // Gemmi✔️✔️: }
    if let Some(&id) = names.get(address.chain_name().as_str()) {
        *address = AtomAddress::new(
            id,
            address.residue(),
            address.logical_atom_name(),
            Some(address.altloc()),
        );
        true
    } else {
        false
    }
}

fn finalize(
    output: &mut BioAssemblyBlocks,
    mapping: Mapping,
    source: BioAssemblySource<'_>,
) -> Result<(), Error> {
    // Gemmi✔️✔️:   // update Entity::subchains
    // Gemmi✔️✔️:   if (!mapping.sub.empty())
    // Gemmi✔️✔️:     for (Entity& ent : st.entities) {
    // Gemmi✔️✔️:       std::vector<std::string> new_subchains;
    // Gemmi✔️✔️:       for (const std::string& s : ent.subchains)
    // Gemmi✔️✔️:         for (const auto& new_old : mapping.sub)
    // Gemmi✔️✔️:           if (new_old.second == s)
    // Gemmi✔️✔️:             new_subchains.push_back(new_old.first);
    // Gemmi✔️✔️:       ent.subchains = std::move(new_subchains);
    // Gemmi✔️✔️:     }
    if !mapping.sub.is_empty() {
        // BTreeMap keeps Gemmi std::map's order for each original label.
        let mut by_source: HashMap<&str, Vec<&String>> = HashMap::new();
        for (new, old) in &mapping.sub {
            by_source.entry(old).or_default().push(new);
        }
        for entity in Arc::make_mut(&mut output.entities) {
            entity.subchains = entity
                .subchains
                .iter()
                .flat_map(|old| {
                    by_source
                        .get(old.as_str())
                        .into_iter()
                        .flatten()
                        .map(|s| (*s).clone())
                })
                .collect();
        }
    }
    // Gemmi✔️✔️:   // connections
    // Gemmi✔️✔️:   std::vector<Connection> new_connections;
    // Gemmi✔️✔️:   for (const Connection& conn : st.connections)
    // Gemmi✔️✔️:     if (expanding_ncs || conn.asu == Asu::Same) {
    // Gemmi✔️✔️:       bool first = true;
    // Gemmi✔️✔️:       for (const ChainMap& chain_map : mapping.chain_maps) {
    // Gemmi✔️✔️:         auto ch1 = chain_map.names.find(conn.partner1.chain_name);
    // Gemmi✔️✔️:         auto ch2 = chain_map.names.find(conn.partner2.chain_name);
    // Gemmi✔️✔️:         if (ch1 != chain_map.names.end() &&
    // Gemmi✔️✔️:             ch2 != chain_map.names.end()) {
    // Gemmi✔️✔️:           Connection new_conn = conn;
    // Gemmi✔️✔️:           new_conn.partner1.chain_name = ch1->second;
    // Gemmi✔️✔️:           new_conn.partner2.chain_name = ch2->second;
    // Gemmi❌❌:           if (chain_map.uses_segments)
    // Gemmi❌❌:             new_conn.partner1.res_id.segment =
    // Gemmi❌❌:             new_conn.partner2.res_id.segment = chain_map.id;
    // Gemmi✔️✔️:           if (st.models[0].find_atom(new_conn.partner1) &&
    // Gemmi✔️✔️:               st.models[0].find_atom(new_conn.partner2)) {
    // Gemmi❌❌:             if (!first) {
    // Gemmi❌❌:               cat_to(new_conn.name, '.', chain_map.id);
    // Gemmi❌❌:               first = false;
    // Gemmi❌❌:             }
    // Gemmi✔️✔️:             new_connections.push_back(new_conn);
    // Gemmi✔️✔️:           }
    // Gemmi✔️✔️:         }
    // Gemmi✔️✔️:       }
    // Gemmi✔️✔️:     } else {
    // Gemmi✔️✔️:       // connections other than 1_555 are lost when making assembly
    // Gemmi✔️✔️:       // if it's needed - get in touch
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:   st.connections = std::move(new_connections);
    // The name suffix branch is unreachable in the pinned source.
    // In the pinned implementation first never becomes false: duplicate
    // connections retain their original name. Only same-ASU edges survive.
    // Like mmCIF materialization, derive a chain's label and entity from
    // its first surviving subchain. Selection and merging can both change it.
    let mut entities = HashMap::new();
    for (i, entity) in output.entities.iter().enumerate() {
        for sub in &entity.subchains {
            entities
                .entry(sub.as_str())
                .or_insert(BioEntityId::new(index(i)?));
        }
    }
    for chain in Arc::make_mut(&mut output.chains) {
        let first = chain.residue_span.slice(&output.residues)?.first();
        let label = first.and_then(|r| r.source.subchain_id());
        chain.entity_id = label
            .filter(|s| !s.is_empty())
            .and_then(|id| entities.get(id).copied());
        chain.source = ChainSourceIds::new(chain.source.auth_chain_id(), label.map(str::to_owned));
    }
    let mut connections = Vec::new();
    for c in source.connections.iter().filter(|c| c.asu == BioAsu::Same) {
        for names in &mapping.chains {
            let mut copy = c.clone();
            if !rename(&mut copy.partner1, names) || !rename(&mut copy.partner2, names) {
                continue;
            }
            let found = |a: &AtomAddress| {
                output
                    .view()
                    .find_cra(source.input_format, BioModelId::new(0), a, false)
                    .map(|v| matches!(v, Some((_, _, Some(_)))))
            };
            if found(&copy.partner1)? && found(&copy.partner2)? {
                connections.push(copy);
            }
        }
    }
    output.connections = Arc::new(connections);
    // Gemmi❌❌:   if (mapping.how == HowToNameCopiedChain::Dup)
    // Gemmi❌❌:     return;
    // Gemmi✔️✔️:
    // Gemmi✔️✔️:   // cispeps
    // Gemmi✔️✔️:   std::vector<CisPep> new_cispeps;
    // Gemmi✔️✔️:   new_cispeps.reserve(st.cispeps.size() * mapping.chain_maps.size());
    // Gemmi✔️✔️:   for (const CisPep& cispep : st.cispeps)
    // Gemmi✔️✔️:     for (const ChainMap& chain_map : mapping.chain_maps) {
    // Gemmi✔️✔️:       new_cispeps.push_back(cispep);
    // Gemmi✔️✔️:       update_address(new_cispeps.back().partner_c, chain_map);
    // Gemmi✔️✔️:       update_address(new_cispeps.back().partner_n, chain_map);
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:   st.cispeps = std::move(new_cispeps);
    // Gemmi✔️✔️:
    // Gemmi✔️✔️:   // secondary structure - helices
    // Gemmi✔️✔️:   std::vector<Helix> new_helices;
    // Gemmi✔️✔️:   new_helices.reserve(st.helices.size() * mapping.chain_maps.size());
    // Gemmi✔️✔️:   for (const Helix& helix : st.helices)
    // Gemmi✔️✔️:     for (const ChainMap& chain_map : mapping.chain_maps) {
    // Gemmi✔️✔️:       new_helices.push_back(helix);
    // Gemmi✔️✔️:       update_address(new_helices.back().start, chain_map);
    // Gemmi✔️✔️:       update_address(new_helices.back().end, chain_map);
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:   st.helices = std::move(new_helices);
    // Gemmi✔️✔️:
    // Gemmi✔️✔️:   // secondary structure - sheets
    // Gemmi✔️✔️:   std::vector<Sheet> new_sheets;
    // Gemmi✔️✔️:   new_sheets.reserve(st.sheets.size() * mapping.chain_maps.size());
    // Gemmi✔️✔️:   for (const Sheet& sheet : st.sheets)
    // Gemmi✔️✔️:     for (const ChainMap& chain_map : mapping.chain_maps) {
    // Gemmi✔️✔️:       new_sheets.push_back(sheet);
    // Gemmi✔️✔️:       for (Sheet::Strand& strand : new_sheets.back().strands) {
    // Gemmi✔️✔️:         update_address(strand.start, chain_map);
    // Gemmi✔️✔️:         update_address(strand.end, chain_map);
    // Gemmi✔️✔️:         update_address(strand.hbond_atom2, chain_map);
    // Gemmi✔️✔️:         update_address(strand.hbond_atom1, chain_map);
    // Gemmi✔️✔️:       }
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:   st.sheets = new_sheets;
    // Gemmi✔️✔️: }
    // AddNumber updates source addresses even when a generator did
    // not select both endpoints. The source ordering is annotation-major.
    let cispeps = Arc::make_mut(&mut output.cispeps);
    cispeps.reserve(source.cispeps.len() * mapping.chains.len());
    for item in source.cispeps {
        for names in &mapping.chains {
            let mut copy = item.clone();
            rename(&mut copy.partner_c, names);
            rename(&mut copy.partner_n, names);
            cispeps.push(copy);
        }
    }
    let helices = Arc::make_mut(&mut output.helices);
    helices.reserve(source.helices.len() * mapping.chains.len());
    for item in source.helices {
        for names in &mapping.chains {
            let mut copy = item.clone();
            rename(&mut copy.start, names);
            rename(&mut copy.end, names);
            helices.push(copy);
        }
    }
    let sheets = Arc::make_mut(&mut output.sheets);
    sheets.reserve(source.sheets.len() * mapping.chains.len());
    for item in source.sheets {
        for names in &mapping.chains {
            let mut copy = item.clone();
            for strand in &mut copy.strands {
                rename(&mut strand.start, names);
                rename(&mut strand.end, names);
                rename(&mut strand.hbond_atom2, names);
                rename(&mut strand.hbond_atom1, names);
            }
            sheets.push(copy);
        }
    }
    Ok(())
}

fn unit_cell(cell: &BioCrystalInfo) -> Vec<BioAssemblyGenerator> {
    // Gemmi✔️✔️: inline Assembly pseudo_assembly_for_unit_cell(const UnitCell& cell) {
    // Gemmi✔️✔️:   Assembly assembly("unit_cell");
    // Gemmi✔️✔️:   std::vector<Assembly::Operator> operators(cell.images.size() + 1);
    // Gemmi✔️✔️:   // operators[0] stays as identity
    // Gemmi✔️✔️:   for (size_t i = 1; i != operators.size(); ++i) {
    // Gemmi✔️✔️:     const FTransform& op = cell.images[i-1];
    // Gemmi✔️✔️:     operators[i].transform = cell.orth.combine(op.combine(cell.frac));
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:   assembly.generators.push_back({{"(all)"}, {}, operators});
    // Gemmi✔️✔️:   return assembly;
    // Gemmi✔️✔️: }
    let ops = std::iter::once(BioTransform::identity()).chain(
        cell.symmetry_images
            .iter()
            .map(|op| cell.orthogonal.combine(&op.combine(&cell.fractional))),
    );
    vec![BioAssemblyGenerator::new(
        vec!["(all)".into()],
        Vec::new(),
        ops.map(|transform| BioAssemblyOperator::new(None, None, transform))
            .collect(),
    )]
}

/// Materialize a biological assembly with Gemmi's AddNumber convention.
pub fn expand_assembly(
    source: BioAssemblySource<'_>,
    name: &str,
) -> Result<BioAssemblyBlocks, Error> {
    // Gemmi✔️✔️: GEMMI_DLL void transform_to_assembly(Structure& st, const std::string& assembly_name,
    // Gemmi❗✔️:                                      HowToNameCopiedChain how, const Logger& logging,
    // Gemmi❗✔️:                                      bool keep_spacegroup=false, double merge_dist=0.2);
    // Gemmi✔️✔️:   Assembly* find_assembly(const std::string& assembly_id) {
    // Gemmi✔️✔️:     return impl::find_or_null(assemblies, assembly_id);
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️: void transform_to_assembly(Structure& st, const std::string& assembly_name,
    // Gemmi❗✔️:                            HowToNameCopiedChain how, const Logger& logging,
    // Gemmi❗✔️:                            bool keep_spacegroup, double merge_dist) {
    // Gemmi✔️✔️:   const Assembly* assembly = st.find_assembly(assembly_name);
    // Gemmi✔️✔️:   std::unique_ptr<Assembly> p1_assembly;
    // Gemmi✔️✔️:   if (!assembly) {
    // Gemmi✔️✔️:     if (assembly_name == "unit_cell") {
    // Gemmi✔️✔️:       p1_assembly.reset(new Assembly(pseudo_assembly_for_unit_cell(st.cell)));
    // Gemmi✔️✔️:       assembly = p1_assembly.get();
    // Gemmi✔️✔️:     } else if (st.assemblies.empty()) {
    // Gemmi✔️✔️:       fail("no bioassemblies are listed for this structure");
    // Gemmi✔️✔️:     } else {
    // Gemmi✔️✔️:       fail("wrong assembly name, use one of: " +
    // Gemmi✔️✔️:            join_str(st.assemblies, ' ', [](const Assembly& a) { return a.name; }));
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:
    // Gemmi✔️✔️:   AssemblyMapping mapping;
    // Gemmi❗✔️:   mapping.how = how;
    // Gemmi✔️✔️:   AssemblyMapping* mapping_ptr = &mapping;
    // Gemmi✔️✔️:   for (Model& model : st.models) {
    // Gemmi✔️✔️:     model = make_assembly_(*assembly, model, how, logging, mapping_ptr);
    // Gemmi✔️✔️:     mapping_ptr = nullptr;  // AssemblyMapping is based only on the first model
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:   finalize_expansion(st, mapping, merge_dist, false);
    // Gemmi✔️✔️:
    // Gemmi✔️✔️:   // Should Assembly instructions be kept or removed? Currently - removing.
    // Gemmi✔️✔️:   st.assemblies.clear();
    // Gemmi✔️✔️:
    // Gemmi❗✔️:   if (!keep_spacegroup) {
    // Gemmi✔️✔️:     st.spacegroup_hm = "P 1";  // maybe it should be empty?
    // Gemmi✔️✔️:     if (assembly_name != "unit_cell")
    // Gemmi✔️✔️:       st.cell = UnitCell();
    // Gemmi❌❌:   } else {
    // Gemmi❌❌:     st.cell.images.clear();
    // Gemmi❌❌:   }
    // Gemmi✔️✔️: }
    // Gemmi✔️✔️: void finalize_expansion(Structure& st, const AssemblyMapping& mapping,
    // Gemmi❗✔️:                         double merge_dist, bool expanding_ncs) {
    // Gemmi❗✔️:   if (merge_dist > 0)
    // Gemmi✔️✔️:     for (Model& model : st.models) {
    // Gemmi✔️✔️:       merge_atoms_in_expanded_model(model, gemmi::UnitCell(), merge_dist);
    // Gemmi✔️✔️:       assign_serial_numbers(model);
    // Gemmi✔️✔️:     }
    // The CK entry point selects AddNumber and no logger. We preserve the
    // original model order and only retain first-model address maps.
    validate_structure(BioStructureView {
        models: source.models,
        chains: source.chains,
        residues: source.residues,
        atoms: source.atoms,
        entities: source.entities,
        coordinates: source.coordinates,
        assemblies: source.assemblies,
    })?;
    let mut crystal = if name == "unit_cell" {
        source.crystal.clone().unwrap_or_else(|| empty_cell(None))
    } else {
        empty_cell(source.crystal.as_ref().and_then(|cell| cell.z_pdb.clone()))
    };
    let generated;
    let generators = if let Some(a) = source.assemblies.iter().find(|a| a.name == name) {
        &a.generators
    } else if name == "unit_cell" {
        generated = unit_cell(&crystal);
        &generated
    } else if source.assemblies.is_empty() {
        return Err(Error::NoAssemblies);
    } else {
        return Err(Error::UnknownAssembly(
            source
                .assemblies
                .iter()
                .map(|a| a.name.as_str())
                .collect::<Vec<_>>()
                .join(" "),
        ));
    };
    let mut rows = Rows::default();
    let mut mapping = Mapping::default();
    let mut deleted = Vec::new();
    let mut conect = None;
    for (i, model) in source.models.iter().enumerate() {
        let start = rows.atoms.len();
        rows.append_model(source, model, generators, (i == 0).then_some(&mut mapping))?;
        deleted.resize(rows.atoms.len(), false);
        rows.merge(start..rows.atoms.len(), &mut deleted, source.input_format)?;
        let links = rows.renumber(start, &deleted, &source.source_state.conect_map)?;
        // The PDB representation has one common serial table for all models.
        if let Some(expected) = &conect {
            if &links != expected {
                return Err(Error::InconsistentModelConect);
            }
        } else {
            conect = Some(links);
        }
    }
    rows.compact(&deleted)?;
    crystal.space_group_hm = Some("P 1".into());
    let mut source_state = Arc::clone(source.source_state);
    let conect = conect.unwrap_or_default();
    if source_state.conect_map != conect {
        Arc::make_mut(&mut source_state).conect_map = conect;
    }
    let mut output = BioAssemblyBlocks {
        models: Arc::new(rows.models),
        chains: Arc::new(rows.chains),
        residues: Arc::new(rows.residues),
        atoms: Arc::new(rows.atoms),
        coordinates: Arc::new(BioCoordinateBlock::new(rows.positions)),
        entities: Arc::clone(source.entities),
        connections: Arc::default(),
        cispeps: Arc::default(),
        helices: Arc::default(),
        sheets: Arc::default(),
        source_state,
        crystal: Arc::new(Some(crystal)),
        assemblies: Arc::default(),
    };
    finalize(&mut output, mapping, source)?;
    validate_structure(output.view())?;
    Ok(output)
}
