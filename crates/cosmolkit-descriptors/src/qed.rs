//! QED calculation following pinned RDKit QED.py and CPython 3.13 summation.
use crate::{DescriptorError, DescriptorInput, DescriptorResult, reference_math};

/// The eight QED properties calculated on the molecule after hydrogen removal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QedProperties {
    pub mw: f64,
    pub alogp: f64,
    pub hba: u32,
    pub hbd: u32,
    pub psa: f64,
    pub rotb: u32,
    pub arom: u32,
    pub alerts: u32,
}

/// The property-specific asymmetric double-sigmoid transformations for QED.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QedDesirabilities {
    pub mw: f64,
    pub alogp: f64,
    pub hba: f64,
    pub hbd: f64,
    pub psa: f64,
    pub rotb: f64,
    pub arom: f64,
    pub alerts: f64,
}

/// Weights applied to the logarithms of the eight QED desirabilities.
#[derive(Debug, Clone, Copy, PartialEq, cosmolkit_macros::Configuration)]
#[configuration(required)]
pub struct QedWeights {
    /// Weight on molecular weight.
    pub mw: f64,
    /// Weight on Wildman–Crippen logP.
    pub alogp: f64,
    /// Weight on hydrogen-bond acceptor count.
    pub hba: f64,
    /// Weight on hydrogen-bond donor count.
    pub hbd: f64,
    /// Weight on topological polar surface area.
    pub psa: f64,
    /// Weight on strict rotatable bond count.
    pub rotb: f64,
    /// Weight on aromatic ring count.
    pub arom: f64,
    /// Weight on matching structural-alert count.
    pub alerts: f64,
}

impl QedWeights {
    /// RDKit's default QED weights.
    pub const MEAN: Self = Self {
        // RDKit✔️✔️: WEIGHT_MEAN = QEDproperties(0.66, 0.46, 0.05, 0.61, 0.06, 0.65, 0.48, 0.95)
        mw: 0.66,
        alogp: 0.46,
        hba: 0.05,
        hbd: 0.61,
        psa: 0.06,
        rotb: 0.65,
        arom: 0.48,
        alerts: 0.95,
    };

    /// RDKit's maximum QED weight profile.
    pub const MAX: Self = Self {
        // RDKit✔️✔️: WEIGHT_MAX = QEDproperties(0.50, 0.25, 0.00, 0.50, 0.00, 0.50, 0.25, 1.00)
        mw: 0.50,
        alogp: 0.25,
        hba: 0.00,
        hbd: 0.50,
        psa: 0.00,
        rotb: 0.50,
        arom: 0.25,
        alerts: 1.00,
    };

    /// Equal weights, called `WEIGHT_NONE` in RDKit.
    pub const UNIT: Self = Self {
        // RDKit✔️✔️: WEIGHT_NONE = QEDproperties(1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00)
        mw: 1.0,
        alogp: 1.0,
        hba: 1.0,
        hbd: 1.0,
        psa: 1.0,
        rotb: 1.0,
        arom: 1.0,
        alerts: 1.0,
    };
}

/// A failure computing the weighted QED score.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum QedScoreError {
    #[error("QED weights sum to zero")]
    ZeroWeightSum,
    #[error("QED exponential overflows in {field}")]
    Overflow { field: &'static str },
}

#[derive(Debug, Clone, Copy)]
struct QedAdsParameter {
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    e: f64,
    f: f64,
    dmax: f64,
}

const RDKIT_QED_ALIPHATIC_RINGS_SMARTS: &str = "[$([A;R][!a])]";
const RDKIT_QED_ACCEPTOR_SMARTS: &[&str] = &[
    // RDKit✔️✔️: AcceptorSmarts = [
    // RDKit✔️✔️:   '[oH0;X2]', '[OH1;X2;v2]', '[OH0;X2;v2]', '[OH0;X1;v2]', '[O-;X1]', '[SH0;X2;v2]', '[SH0;X1;v2]',
    // RDKit✔️✔️:   '[S-;X1]', '[nH0;X2]', '[NH0;X1;v3]', '[$([N;+0;X3;v3]);!$(N[C,S]=O)]'
    // RDKit✔️✔️: ]
    "[oH0;X2]",
    "[OH1;X2;v2]",
    "[OH0;X2;v2]",
    "[OH0;X1;v2]",
    "[O-;X1]",
    "[SH0;X2;v2]",
    "[SH0;X1;v2]",
    "[S-;X1]",
    "[nH0;X2]",
    "[NH0;X1;v3]",
    "[$([N;+0;X3;v3]);!$(N[C,S]=O)]",
];

const RDKIT_QED_STRUCTURAL_ALERT_SMARTS: &[&str] = &[
    // RDKit✔️✔️: StructuralAlertSmarts = [
    "*1[O,S,N]*1",
    "[S,C](=[O,S])[F,Br,Cl,I]",
    "[CX4][Cl,Br,I]",
    "[#6]S(=O)(=O)O[#6]",
    "[$([CH]),$(CC)]#CC(=O)[#6]",
    "[$([CH]),$(CC)]#CC(=O)O[#6]",
    "n[OH]",
    "[$([CH]),$(CC)]#CS(=O)(=O)[#6]",
    "C=C(C=O)C=O",
    "n1c([F,Cl,Br,I])cccc1",
    "[CH1](=O)",
    "[#8][#8]",
    "[C;!R]=[N;!R]",
    "[N!R]=[N!R]",
    "[#6](=O)[#6](=O)",
    "[#16][#16]",
    "[#7][NH2]",
    "C(=O)N[NH2]",
    "[#6]=S",
    "[$([CH2]),$([CH][CX4]),$(C([CX4])[CX4])]=[$([CH2]),$([CH][CX4]),$(C([CX4])[CX4])]",
    "C1(=[O,N])C=CC(=[O,N])C=C1",
    "C1(=[O,N])C(=[O,N])C=CC=C1",
    "a21aa3a(aa1aaaa2)aaaa3",
    "a31a(a2a(aa1)aaaa2)aaaa3",
    "a1aa2a3a(a1)A=AA=A3=AA=A2",
    "c1cc([NH2])ccc1",
    // RDKit✔️✔️:   '[Hg,Fe,As,Sb,Zn,Se,se,Te,B,Si,Na,Ca,Ge,Ag,Mg,K,Ba,Sr,Be,Ti,Mo,Mn,Ru,Pd,Ni,Cu,Au,Cd,' +
    // RDKit✔️✔️:   'Al,Ga,Sn,Rh,Tl,Bi,Nb,Li,Pb,Hf,Ho]', 'I', 'OS(=O)(=O)[O-]', '[N+](=O)[O-]', 'C(=O)N[OH]',
    "[Hg,Fe,As,Sb,Zn,Se,se,Te,B,Si,Na,Ca,Ge,Ag,Mg,K,Ba,Sr,Be,Ti,Mo,Mn,Ru,Pd,Ni,Cu,Au,Cd,Al,Ga,Sn,Rh,Tl,Bi,Nb,Li,Pb,Hf,Ho]",
    "I",
    "OS(=O)(=O)[O-]",
    "[N+](=O)[O-]",
    "C(=O)N[OH]",
    "C1NC(=O)NC(=O)1",
    "[SH]",
    "[S-]",
    "c1ccc([Cl,Br,I,F])c([Cl,Br,I,F])c1[Cl,Br,I,F]",
    "c1cc([Cl,Br,I,F])cc([Cl,Br,I,F])c1[Cl,Br,I,F]",
    "[CR1]1[CR1][CR1][CR1][CR1][CR1][CR1]1",
    "[CR1]1[CR1][CR1]cc[CR1][CR1]1",
    "[CR2]1[CR2][CR2][CR2][CR2][CR2][CR2][CR2]1",
    "[CR2]1[CR2][CR2]cc[CR2][CR2][CR2]1",
    "[CH2R2]1N[CH2R2][CH2R2][CH2R2][CH2R2][CH2R2]1",
    "[CH2R2]1N[CH2R2][CH2R2][CH2R2][CH2R2][CH2R2][CH2R2]1",
    "C#C",
    "[OR2,NR2]@[CR2]@[CR2]@[OR2,NR2]@[CR2]@[CR2]@[OR2,NR2]",
    "[$([N+R]),$([n+R]),$([N+]=C)][O-]",
    "[#6]=N[OH]",
    "[#6]=NOC=O",
    "[#6](=O)[CX4,CR0X3,O][#6](=O)",
    "c1ccc2c(c1)ccc(=O)o2",
    "[O+,o+,S+,s+]",
    "N=C=O",
    "[NX3,NX4][F,Cl,Br,I]",
    "c1ccccc1OC(=O)[#6]",
    "[CR0]=[CR0][CR0]=[CR0]",
    "[C+,c+,C-,c-]",
    "N=[N+]=[N-]",
    "C12C(NC(N1)=O)CSC2",
    "c1c([OH])c([OH,NH2,NH])ccc1",
    "P",
    "[N,O,S]C#N",
    "C=C=O",
    "[Si][F,Cl,Br,I]",
    "[SX2]O",
    "[SiR0,CR0](c1ccccc1)(c2ccccc2)(c3ccccc3)",
    "O1CCCCC1OC2CCC3CCCCC3C2",
    "N=[CR0][N,n,O,S]",
    "[cR2]1[cR2][cR2]([Nv3X3,Nv4X4])[cR2][cR2][cR2]1[cR2]2[cR2][cR2][cR2]([Nv3X3,Nv4X4])[cR2][cR2]2",
    "C=[C!r]C#N",
    "[cR2]1[cR2]c([N+0X3R0,nX3R0])c([N+0X3R0,nX3R0])[cR2][cR2]1",
    "[cR2]1[cR2]c([N+0X3R0,nX3R0])[cR2]c([N+0X3R0,nX3R0])[cR2]1",
    "[cR2]1[cR2]c([N+0X3R0,nX3R0])[cR2][cR2]c1([N+0X3R0,nX3R0])",
    "[OH]c1ccc([OH,NH2,NH])cc1",
    "c1ccccc1OC(=O)O",
    "[SX2H0][N]",
    "c12ccccc1(SC(S)=N2)",
    "c12ccccc1(SC(=S)N2)",
    "c1nnnn1C=O",
    "s1c(S)nnc1NC=O",
    "S1C=CSC1=S",
    "C(=O)Onnn",
    "OS(=O)(=O)C(F)(F)F",
    "N#CC[OH]",
    "N#CC(=O)",
    "S(=O)(=O)C#N",
    "N[CH2]C#N",
    "C1(=O)NCC1",
    "S(=O)(=O)[O-,OH]",
    "NC[F,Cl,Br,I]",
    "C=[C!r]O",
    "[NX2+0]=[O+0]",
    "[OR0,NR0][OR0,NR0]",
    "C(=O)O[C,H1].C(=O)O[C,H1].C(=O)O[C,H1]",
    "[CX2R0][NX3R0]",
    "c1ccccc1[C;!R]=[C;!R]c2ccccc2",
    "[NX3R0,NX4R0,OR0,SX2R0][CX4][NX3R0,NX4R0,OR0,SX2R0]",
    "[s,S,c,C,n,N,o,O]~[n+,N+](~[s,S,c,C,n,N,o,O])(~[s,S,c,C,n,N,o,O])~[s,S,c,C,n,N,o,O]",
    "[s,S,c,C,n,N,o,O]~[nX3+,NX3+](~[s,S,c,C,n,N])~[s,S,c,C,n,N]",
    "[*]=[N+]=[*]",
    "[SX3](=O)[O-,OH]",
    "N#N",
    "F.F.F.F",
    "[R0;D2][R0;D2][R0;D2][R0;D2]",
    "[cR,CR]~C(=O)NC(=O)~[cR,CR]",
    "C=!@CC=[O,S]",
    "[#6,#8,#16][#6](=O)O[#6]",
    "c[C;R0](=[O,S])[#6]",
    "c[SX2][C;!R]",
    "C=C=C",
    "c1nc([F,Cl,Br,I,S])ncc1",
    "c1ncnc([F,Cl,Br,I,S])c1",
    "c1nc(c2c(n1)nc(n2)[F,Cl,Br,I])",
    "[#6]S(=O)(=O)c1ccc(cc1)F",
    "[15N]",
    "[13C]",
    "[18O]",
    "[34S]",
];

const RDKIT_QED_ADS_PARAMETERS: [QedAdsParameter; 8] = [
    // RDKit✔️✔️: adsParameters = {
    // RDKit✔️✔️:   'MW':
    QedAdsParameter {
        a: 2.817065973,
        b: 392.5754953,
        c: 290.7489764,
        d: 2.419764353,
        e: 49.22325677,
        f: 65.37051707,
        dmax: 104.9805561,
    },
    // RDKit✔️✔️:   'ALOGP':
    QedAdsParameter {
        a: 3.172690585,
        b: 137.8624751,
        c: 2.534937431,
        d: 4.581497897,
        e: 0.822739154,
        f: 0.576295591,
        dmax: 131.3186604,
    },
    // RDKit✔️✔️:   'HBA':
    QedAdsParameter {
        a: 2.948620388,
        b: 160.4605972,
        c: 3.615294657,
        d: 4.435986202,
        e: 0.290141953,
        f: 1.300669958,
        dmax: 148.7763046,
    },
    // RDKit✔️✔️:   'HBD':
    QedAdsParameter {
        a: 1.618662227,
        b: 1010.051101,
        c: 0.985094388,
        d: 0.000000001,
        e: 0.713820843,
        f: 0.920922555,
        dmax: 258.1632616,
    },
    // RDKit✔️✔️:   'PSA':
    QedAdsParameter {
        a: 1.876861559,
        b: 125.2232657,
        c: 62.90773554,
        d: 87.83366614,
        e: 12.01999824,
        f: 28.51324732,
        dmax: 104.5686167,
    },
    // RDKit✔️✔️:   'ROTB':
    QedAdsParameter {
        a: 0.010000000,
        b: 272.4121427,
        c: 2.558379970,
        d: 1.565547684,
        e: 1.271567166,
        f: 2.758063707,
        dmax: 105.4420403,
    },
    // RDKit✔️✔️:   'AROM':
    QedAdsParameter {
        a: 3.217788970,
        b: 957.7374108,
        c: 2.274627939,
        d: 0.000000001,
        e: 1.317690384,
        f: 0.375760881,
        dmax: 312.3372610,
    },
    // RDKit✔️✔️:   'ALERTS':
    QedAdsParameter {
        a: 0.010000000,
        b: 1199.094025,
        c: -0.09002883,
        d: 0.000000001,
        e: 0.185904477,
        f: 0.875193782,
        dmax: 417.7253140,
    },
];

fn rdkit_qed_exp(x: f64, field: &'static str) -> Result<f64, QedScoreError> {
    // CPython 3.13.12 Modules/mathmodule.c, math_1 (math.exp: can_overflow=1).
    // CPython✔️✔️: r = (*func)(x);
    let result = reference_math::exp(x);
    // CPython✔️✔️: if (Py_IS_INFINITY(r) && Py_IS_FINITE(x)) {
    // CPython✔️✔️:     if (can_overflow)
    // CPython✔️✔️:         PyErr_SetString(PyExc_OverflowError,
    // CPython✔️✔️:                         "math range error"); /* overflow */
    // exp has no real-domain singularity: NaN and infinite inputs remain valid;
    // underflow returns zero. One exp and constant-time checks, no allocation.
    if result.is_infinite() && x.is_finite() {
        return Err(QedScoreError::Overflow { field });
    }
    Ok(result)
}

fn rdkit_qed_ads(x: f64, p: QedAdsParameter, field: &'static str) -> Result<f64, QedScoreError> {
    // RDKit✔️✔️: def ads(x, adsParameter):
    // RDKit✔️✔️:   """ ADS function """
    // RDKit✔️✔️:   p = adsParameter
    // RDKit✔️✔️:   exp1 = 1 + math.exp(-1 * (x - p.C + p.D / 2) / p.E)
    let exp1 = 1.0 + rdkit_qed_exp(-1.0 * (x - p.c + p.d / 2.0) / p.e, field)?;
    // RDKit✔️✔️:   exp2 = 1 + math.exp(-1 * (x - p.C - p.D / 2) / p.F)
    let exp2 = 1.0 + rdkit_qed_exp(-1.0 * (x - p.c - p.d / 2.0) / p.f, field)?;
    // RDKit✔️✔️:   dx = p.A + p.B / exp1 * (1 - 1 / exp2)
    let dx = p.a + p.b / exp1 * (1.0 - 1.0 / exp2);
    // RDKit✔️✔️:   return dx / p.DMAX
    Ok(dx / p.dmax)
}

fn rdkit_qed_python313_sum(values: impl IntoIterator<Item = f64>) -> f64 {
    // The QED reference uses CPython 3.13.12. QED.py delegates both
    // reductions to builtins.sum(), whose float algorithm changed in 3.12.
    // CPython✔️✔️: if (PyFloat_CheckExact(result)) {
    // CPython✔️✔️:     double f_result = PyFloat_AS_DOUBLE(result);
    // CPython✔️✔️:     double c = 0.0;
    // CPython✔️✔️:     Py_SETREF(result, NULL);
    // CPython✔️✔️:     while(result == NULL) {
    // CPython✔️✔️:         item = PyIter_Next(iter);
    // CPython✔️✔️:         if (item == NULL) {
    // CPython✔️✔️:             Py_DECREF(iter);
    // CPython✔️✔️:             if (PyErr_Occurred())
    // CPython✔️✔️:                 return NULL;
    // CPython✔️✔️:             /* Avoid losing the sign on a negative result,
    // CPython✔️✔️:                and don't let adding the compensation convert
    // CPython✔️✔️:                an infinite or overflowed sum to a NaN. */
    // CPython✔️✔️:             if (c && Py_IS_FINITE(c)) {
    // CPython✔️✔️:                 f_result += c;
    // CPython✔️✔️:             }
    // CPython✔️✔️:             return PyFloat_FromDouble(f_result);
    // CPython✔️✔️:         }
    // CPython✔️✔️:         if (PyFloat_CheckExact(item)) {
    // CPython✔️✔️:             // Improved Kahan–Babuška algorithm by Arnold Neumaier
    // CPython✔️✔️:             double x = PyFloat_AS_DOUBLE(item);
    // CPython✔️✔️:             double t = f_result + x;
    // CPython✔️✔️:             if (fabs(f_result) >= fabs(x)) {
    // CPython✔️✔️:                 c += (f_result - t) + x;
    // CPython✔️✔️:             } else {
    // CPython✔️✔️:                 c += (x - t) + f_result;
    // CPython✔️✔️:             }
    // CPython✔️✔️:             f_result = t;
    // CPython✔️✔️:             _Py_DECREF_SPECIALIZED(item, _PyFloat_ExactDealloc);
    // CPython✔️✔️:             continue;
    // CPython✔️✔️:         }
    //
    // RDKit QED calls sum() with its default integer-zero start and an all-f64
    // generator. The first float is therefore produced by 0 + item before the
    // CPython float fast path processes the remaining values.
    let mut values = values.into_iter();
    let Some(first) = values.next() else {
        return 0.0;
    };
    let mut result = 0.0 + first;
    let mut compensation = 0.0;
    for value in values {
        let next = result + value;
        if result.abs() >= value.abs() {
            compensation += (result - next) + value;
        } else {
            compensation += (value - next) + result;
        }
        result = next;
    }
    if compensation != 0.0 && compensation.is_finite() {
        result += compensation;
    }
    result
}

fn with_qed_prepared_input<T>(
    original: &DescriptorInput<'_>,
    evaluate: impl FnOnce(
        &DescriptorInput<'_>,
        &cosmolkit_search::QueryMatchContext<'_>,
    ) -> DescriptorResult<T>,
) -> DescriptorResult<T> {
    // RDKit❗✔️: def properties(mol):
    // RDKit❗✔️:   mol = Chem.RemoveHs(mol)
    // Existing source RemoveHs performs all structural/state transitions on
    // detached owned blocks. No runtime capability or Molecule crosses here.
    let removed = cosmolkit_core::remove_hydrogens_with_params(
        original.topology().clone(),
        original.coordinates().clone(),
        original.properties().clone(),
        &cosmolkit_core::RemoveHsParams::default(),
    )
    .map_err(|source| DescriptorError::Hydrogens {
        function: "qed",
        source,
    })?;
    let valence = removed
        .final_valence
        .as_ref()
        .ok_or(DescriptorError::MissingFinalHydrogenState { field: "valence" })?;
    // RDKit✔️✔️:   mol = Chem.RemoveHs(mol)
    // AddHs.cpp intentionally leaves RingInfo uninitialized for an empty
    // input: atomsToRemove.empty() tests the original bitset size.
    // RDKit✔️✔️:     AROM=len(Chem.GetSSSR(Chem.DeleteSubstructs(Chem.Mol(mol), AliphaticRings))),
    // MolOps.cpp GetSSSR wrapper:
    // RDKit✔️✔️:   MolOps::findSSSR(mol, rings, includeDativeBonds, includeHydrogenBonds);
    // The detached matcher requires prepared ring rows, whereas RDKit can
    // carry uninitialized RingInfo until a consumer needs it. Prepare absent
    // rows through the existing SSSR owner, not by rejecting valid input or
    // inventing an empty/QED result. Existing initialized rows stay borrowed.
    let prepared_rings;
    let rings = if let Some(rings) = removed.final_rings.as_ref() {
        rings
    } else {
        prepared_rings = cosmolkit_core::find_sssr_from_parts(
            removed.topology.atoms.len(),
            &removed.topology.bonds,
            &removed.topology.adjacency,
        )
        .map_err(|source| DescriptorError::Ring {
            function: "qed",
            source,
        })?;
        &prepared_rings
    };
    let input = DescriptorInput::new(
        &removed.topology,
        &removed.coordinates,
        &removed.properties,
        valence,
        rings,
    );
    let context = crate::patterns::prepared_context(&input, "qed")?;
    evaluate(&input, &context)
}

/// Calculate all eight QED properties from one RemoveHs-prepared input.
pub fn qed_properties(input: &DescriptorInput<'_>) -> DescriptorResult<QedProperties> {
    with_qed_prepared_input(input, qed_properties_prepared)
}

/// Count acceptor matches using QED's SMARTS, not the general HBA definition.
pub fn qed_hba(input: &DescriptorInput<'_>) -> DescriptorResult<u32> {
    with_qed_prepared_input(input, qed_hba_prepared)
}

/// Count SSSR rings after deleting QED's aliphatic-ring matches.
pub fn qed_aromatic_ring_count(input: &DescriptorInput<'_>) -> DescriptorResult<u32> {
    with_qed_prepared_input(input, qed_arom_prepared)
}

/// Count distinct matching QED structural-alert rules.
pub fn qed_structural_alert_count(input: &DescriptorInput<'_>) -> DescriptorResult<u32> {
    with_qed_prepared_input(input, qed_alerts_prepared)
}

fn qed_properties_prepared(
    input: &DescriptorInput<'_>,
    context: &cosmolkit_search::QueryMatchContext<'_>,
) -> DescriptorResult<QedProperties> {
    let mut memo = crate::DescriptorComputedState::default();

    // RDKit❗✔️:   qedProperties = QEDproperties(
    // RDKit❗✔️:     MW=rdmd._CalcMolWt(mol),
    let mw = crate::molecular_weight_with_valence(input.topology(), false, Some(input.valence()))?;
    // RDKit❗✔️:     ALOGP=Crippen.MolLogP(mol),
    let alogp = crate::crippen_totals(input, true, false, &mut memo)?.logp;
    // RDKit❗✔️:     HBA=sum(
    // RDKit❗✔️:       len(mol.GetSubstructMatches(pattern)) for pattern in Acceptors
    // RDKit❗✔️:       if mol.HasSubstructMatch(pattern)),
    let hba = qed_hba_prepared(input, context)?;
    // RDKit❗✔️:     HBD=rdmd.CalcNumHBD(mol),
    let hbd = crate::num_hbd_prepared(input)?;
    // RDKit❗✔️:     PSA=MolSurf.TPSA(mol),
    let psa = crate::tpsa(input, false, false, &mut memo)?;
    // RDKit❗✔️:     ROTB=rdmd.CalcNumRotatableBonds(mol, rdmd.NumRotatableBondsOptions.Strict),
    let rotb = crate::num_rotatable_bonds_prepared(input, crate::RotatableBondsOptions::Strict)?;
    // RDKit❗✔️:     AROM=len(Chem.GetSSSR(Chem.DeleteSubstructs(Chem.Mol(mol), AliphaticRings))),
    let arom = qed_arom_prepared(input, context)?;
    // RDKit❗✔️:     ALERTS=sum(1 for alert in StructuralAlerts if mol.HasSubstructMatch(alert)),
    let alerts = qed_alerts_prepared(input, context)?;

    // RDKit❗✔️:   )
    // RDKit❗✔️:   return qedProperties
    Ok(QedProperties {
        mw,
        alogp,
        hba,
        hbd,
        psa,
        rotb,
        arom,
        alerts,
    })
}

fn qed_hba_prepared(
    input: &DescriptorInput<'_>,
    context: &cosmolkit_search::QueryMatchContext<'_>,
) -> DescriptorResult<u32> {
    let mut hba = 0u32;
    for &pattern in RDKIT_QED_ACCEPTOR_SMARTS {
        if qed_has_match(input, pattern, context)? {
            let matches = crate::patterns::count_pattern_matches_with_context(
                input, "qed", pattern, context,
            )?;
            hba = hba
                .checked_add(matches)
                .ok_or(DescriptorError::CountOverflow {
                    function: "qed",
                    field: "HBA",
                })?;
        }
    }
    Ok(hba)
}

fn qed_alerts_prepared(
    input: &DescriptorInput<'_>,
    context: &cosmolkit_search::QueryMatchContext<'_>,
) -> DescriptorResult<u32> {
    let mut alerts = 0u32;
    for &pattern in RDKIT_QED_STRUCTURAL_ALERT_SMARTS {
        if qed_has_match(input, pattern, context)? {
            alerts += 1;
        }
    }
    Ok(alerts)
}

fn qed_has_match(
    input: &DescriptorInput<'_>,
    pattern: &'static str,
    context: &cosmolkit_search::QueryMatchContext<'_>,
) -> DescriptorResult<bool> {
    // RDKit source (Wrap/substructmethods.h HasSubstructMatch):
    // RDKit❗✔️: ps.maxMatches = 1;
    // Use the one retained query and one matcher, including recursive matching;
    // maximum one match gives the source short-circuit behavior for alerts.
    let query = crate::patterns::retained_pattern("qed", pattern)?;
    let target = cosmolkit_search::SearchTarget::new(
        input.topology(),
        input.coordinates(),
        &input.topology().stereo_groups,
        Some(input.ring_info()),
        Some(input.valence()),
    );
    let params = cosmolkit_search::SubstructMatchParams {
        max_matches: 1,
        ..Default::default()
    };
    let matches = cosmolkit_search::try_get_substruct_matches_with_params_and_context(
        &target, &query, &params, context,
    )
    .map_err(|source| DescriptorError::Search {
        function: "qed",
        source: crate::DescriptorSearchCause::Match(source),
    })?;
    Ok(!matches.is_empty())
}

fn qed_arom_prepared(
    input: &DescriptorInput<'_>,
    context: &cosmolkit_search::QueryMatchContext<'_>,
) -> DescriptorResult<u32> {
    // QED's source false/false call reuses the same private graph helper as
    // the original onlyFrags/chirality regression matrix.
    let query = crate::patterns::retained_pattern("qed", RDKIT_QED_ALIPHATIC_RINGS_SMARTS)?;
    let topology = qed_delete_substructs(input, &query, false, false, context)?;
    // RDKit❗✔️: AROM=len(Chem.GetSSSR(Chem.DeleteSubstructs(Chem.Mol(mol), AliphaticRings))),
    // This MUST be ordinary SSSR, not symmetrized SSSR. The existing owner
    // borrows only graph rows, independent of computed valence properties.
    let rings = cosmolkit_core::find_sssr_from_parts(
        topology.atoms.len(),
        &topology.bonds,
        &topology.adjacency,
    )
    .map_err(|source| DescriptorError::Ring {
        function: "qed",
        source,
    })?;
    u32::try_from(rings.atom_rings().len()).map_err(|_| DescriptorError::CountOverflow {
        function: "qed",
        field: "AROM",
    })
}

impl QedProperties {
    /// Calculate each property's desirability using the corresponding RDKit ADS parameters.
    ///
    /// Reports the first component whose exponential overflows.
    pub fn desirabilities(&self) -> Result<QedDesirabilities, QedScoreError> {
        // RDKit✔️✔️:   d = [ads(pi, adsParameters[name]) for name, pi in qedProperties._asdict().items()]
        let [mw, alogp, hba, hbd, psa, rotb, arom, alerts] = RDKIT_QED_ADS_PARAMETERS;
        Ok(QedDesirabilities {
            mw: rdkit_qed_ads(self.mw, mw, "MW")?,
            alogp: rdkit_qed_ads(self.alogp, alogp, "ALOGP")?,
            hba: rdkit_qed_ads(f64::from(self.hba), hba, "HBA")?,
            hbd: rdkit_qed_ads(f64::from(self.hbd), hbd, "HBD")?,
            psa: rdkit_qed_ads(self.psa, psa, "PSA")?,
            rotb: rdkit_qed_ads(f64::from(self.rotb), rotb, "ROTB")?,
            arom: rdkit_qed_ads(f64::from(self.arom), arom, "AROM")?,
            alerts: rdkit_qed_ads(f64::from(self.alerts), alerts, "ALERTS")?,
        })
    }

    /// Score these properties without reading the source molecule.
    ///
    /// Reports an overflowing exponential or a zero compensated weight sum.
    /// Signed and nonfinite weights otherwise participate in the calculation.
    pub fn score(&self, weights: QedWeights) -> Result<f64, QedScoreError> {
        let d = self.desirabilities()?;
        // Pair by field identity, then reduce in RDKit order.
        let terms = [
            (weights.mw, d.mw),
            (weights.alogp, d.alogp),
            (weights.hba, d.hba),
            (weights.hbd, d.hbd),
            (weights.psa, d.psa),
            (weights.rotb, d.rotb),
            (weights.arom, d.arom),
            (weights.alerts, d.alerts),
        ];

        // RDKit✔️✔️:   t = sum(wi * math.log(di) for wi, di in zip(w, d))
        let t = rdkit_qed_python313_sum(
            terms
                .into_iter()
                .map(|(wi, di)| wi * reference_math::ln(di)),
        );
        // RDKit✔️✔️:   return math.exp(t / sum(w))
        let total = rdkit_qed_python313_sum(terms.into_iter().map(|(wi, _)| wi));
        if total == 0.0 {
            return Err(QedScoreError::ZeroWeightSum);
        }

        rdkit_qed_exp(t / total, "QED")
    }
}

pub fn qed(input: &DescriptorInput<'_>) -> DescriptorResult<f64> {
    // RDKit✔️✔️: def qed(mol, w=WEIGHT_MEAN, qedProperties=None):
    // RDKit✔️✔️:   """ Calculate the weighted sum of ADS mapped properties
    // RDKit✔️✔️:
    // RDKit✔️✔️:   some examples from the QED paper, reference values from Peter G's original implementation
    // RDKit✔️✔️:   >>> m = Chem.MolFromSmiles('N=C(CCSCc1csc(N=C(N)N)n1)NS(N)(=O)=O')
    // RDKit✔️✔️:   >>> qed(m)
    // RDKit✔️✔️:   0.253...
    // RDKit✔️✔️:   >>> m = Chem.MolFromSmiles('CNC(=NCCSCc1nc[nH]c1C)NC#N')
    // RDKit✔️✔️:   >>> qed(m)
    // RDKit✔️✔️:   0.234...
    // RDKit✔️✔️:   >>> m = Chem.MolFromSmiles('CCCCCNC(=N)NN=Cc1c[nH]c2ccc(CO)cc12')
    // RDKit✔️✔️:   >>> qed(m)
    // RDKit✔️✔️:   0.234...
    // RDKit✔️✔️:   """
    // RDKit✔️✔️:   if qedProperties is None:
    // RDKit✔️✔️:     qedProperties = properties(mol)
    match qed_properties(input)?.score(QedWeights::MEAN) {
        Ok(score) => Ok(score),
        Err(QedScoreError::Overflow { field }) => Err(DescriptorError::MathOverflow {
            function: "qed",
            field,
        }),
        Err(QedScoreError::ZeroWeightSum) => unreachable!("mean QED weights have a nonzero sum"),
    }
}

#[cfg(test)]
mod original_condition_tests {
    use super::*;
    #[test]
    fn qed_exp_preserves_cpython_overflow_and_nonfinite_input_rules() {
        assert_eq!(rdkit_qed_exp(0.0, "ALOGP").unwrap(), 1.0);
        assert_eq!(rdkit_qed_exp(-1000.0, "ALOGP").unwrap(), 0.0);
        assert_eq!(rdkit_qed_exp(f64::NEG_INFINITY, "ALOGP").unwrap(), 0.0);
        assert_eq!(
            rdkit_qed_exp(f64::INFINITY, "ALOGP").unwrap(),
            f64::INFINITY
        );
        assert!(rdkit_qed_exp(f64::NAN, "ALOGP").unwrap().is_nan());
        for x in [710.0, 784.3035647647276, f64::MAX] {
            assert_eq!(
                rdkit_qed_exp(x, "ALOGP"),
                Err(QedScoreError::Overflow { field: "ALOGP" })
            );
        }
        assert!(rdkit_qed_exp(709.0, "ALOGP").unwrap().is_finite());
        assert_eq!(
            rdkit_qed_ads(-447.16499999999553, RDKIT_QED_ADS_PARAMETERS[1], "ALOGP"),
            Err(QedScoreError::Overflow { field: "ALOGP" })
        );
    }
    #[test]
    fn qed_sum_matches_pinned_cpython_313_compensated_float_sum() {
        let actual = rdkit_qed_python313_sum([1.0e16, 1.0, -1.0e16]);
        assert_eq!(actual.to_bits(), 1.0_f64.to_bits());
    }

    #[test]
    fn rescoring_distinguishes_component_overflow_from_final_overflow() {
        let weights = QedWeights {
            mw: -1.0,
            alogp: 0.0,
            hba: 0.0,
            hbd: 1.0001,
            psa: 0.0,
            rotb: 0.0,
            arom: 0.0,
            alerts: 0.0,
        };
        let mut properties = aspirin_properties();
        assert_eq!(
            properties.score(weights),
            Err(QedScoreError::Overflow { field: "QED" })
        );
        properties.alogp = -447.16499999999553;
        let cancelling = QedWeights {
            hbd: 1.0,
            ..weights
        };
        assert_eq!(
            properties.score(cancelling),
            Err(QedScoreError::Overflow { field: "ALOGP" })
        );
    }

    fn aspirin_properties() -> QedProperties {
        // Detached values from RDKit 2026.09.2 QED.properties for aspirin.
        QedProperties {
            mw: 180.15899999999996,
            alogp: 1.3101,
            hba: 4,
            hbd: 1,
            psa: 63.60000000000001,
            rotb: 2,
            arom: 1,
            alerts: 2,
        }
    }

    #[test]
    fn detached_qed_desirabilities_and_weight_profiles() {
        let properties = aspirin_properties();
        let d = properties.desirabilities().unwrap();

        assert_eq!(d.mw.to_bits(), 0x3fd5892380d06ac2);
        assert_eq!(d.alogp.to_bits(), 0x3feb16bdc54a5589);
        assert_eq!(d.hba.to_bits(), 0x3fec5e51a859bccd);
        assert_eq!(d.hbd.to_bits(), 0x3fef9232989199c9);
        assert_eq!(d.psa.to_bits(), 0x3fef3ec96c1e31a9);
        assert_eq!(d.rotb.to_bits(), 0x3febda30b40ff311);
        assert_eq!(d.arom.to_bits(), 0x3fea799241b85826);
        assert_eq!(d.alerts.to_bits(), 0x3fcee5fea5258d49);

        let custom = QedWeights {
            mw: 0.1,
            alogp: -0.3,
            hba: 0.5,
            hbd: 0.7,
            psa: 0.2,
            rotb: 0.4,
            arom: 0.6,
            alerts: 0.8,
        };
        for (weights, expected_bits) in [
            (QedWeights::MEAN, 0x3fe19a9906b3be6f),
            (QedWeights::MAX, 0x3fdf7420cd54b5e0),
            (QedWeights::UNIT, 0x3fe58c84479b4720),
            (custom, 0x3fe3cd975100477b),
        ] {
            assert_eq!(properties.score(weights).unwrap().to_bits(), expected_bits);
        }
    }

    #[test]
    fn detached_qed_accepts_signed_and_nan_weights_but_errors_on_cancellation() {
        let properties = aspirin_properties();
        let cancellation = QedWeights {
            mw: 1.0,
            alogp: -1.0,
            hba: 0.0,
            hbd: 0.0,
            psa: 0.0,
            rotb: 0.0,
            arom: 0.0,
            alerts: 0.0,
        };
        let compensated_cancellation = QedWeights {
            mw: 1.0e16,
            alogp: 1.0,
            hba: -1.0e16,
            hbd: -1.0,
            ..cancellation
        };
        for weights in [cancellation, compensated_cancellation] {
            assert_eq!(properties.score(weights), Err(QedScoreError::ZeroWeightSum));
        }

        let negative_unit = QedWeights {
            mw: -1.0,
            alogp: -1.0,
            hba: -1.0,
            hbd: -1.0,
            psa: -1.0,
            rotb: -1.0,
            arom: -1.0,
            alerts: -1.0,
        };
        assert_eq!(
            properties.score(negative_unit).unwrap().to_bits(),
            properties.score(QedWeights::UNIT).unwrap().to_bits()
        );

        let nan_weight = QedWeights {
            mw: f64::NAN,
            ..QedWeights::UNIT
        };
        assert!(properties.score(nan_weight).unwrap().is_nan());
    }
}

/// Private graph projection used by QED; SEARCH owns matching and CORE owns
/// connected components. Model batch editing owns compression and stereo remaps.
/// No live state, runtime permission or generalized public transform is created.
fn qed_delete_substructs<'a>(
    input: &DescriptorInput<'a>,
    query: &cosmolkit_search::QueryGraph,
    only_frags: bool,
    use_chirality: bool,
    context: &cosmolkit_search::QueryMatchContext<'_>,
) -> DescriptorResult<std::borrow::Cow<'a, cosmolkit_model::TopologyBlock>> {
    // RDKit❗❌: ROMol *deleteSubstructs(const ROMol &mol, const ROMol &query, bool onlyFrags,
    // RDKit❗❌:                         bool useChirality) {
    // RDKit❗❌:   auto *res = new RWMol(mol, false);
    // RDKit❗❌:   std::vector<MatchVectType> fgpMatches;
    // RDKit❗❌:   // do the substructure matching and get the atoms that match the query
    // RDKit❗❌:   const bool uniquify = true;
    // RDKit❗❌:   const bool recursionPossible = true;
    // RDKit❗❌:   SubstructMatch(*res, query, fgpMatches, uniquify, recursionPossible,
    // RDKit❗❌:                  useChirality);
    // RDKit❗❌:
    // RDKit❗❌:   // if didn't find any matches nothing to be done here
    // RDKit❗❌:   // simply return a copy of the molecule
    // RDKit❗❌:   if (fgpMatches.empty()) {
    // RDKit❗❌:     return res;
    // RDKit❗❌:   }
    // RDKit❗❌:
    // RDKit❗❌:   // all matches on the molecule - list of list of atom ids
    // RDKit❗❌:   VECT_INT_VECT matches;
    // RDKit❗❌:   matches.reserve(fgpMatches.size());
    // RDKit❗❌:   for (const auto &mati : fgpMatches) {
    // RDKit❗❌:     INT_VECT match;  // each match onto the molecule - list of atoms ids
    // RDKit❗❌:     match.reserve(mati.size());
    // RDKit❗❌:     for (const auto &mi : mati) {
    // RDKit❗❌:       match.push_back(mi.second);
    // RDKit❗❌:     }
    // RDKit❗❌:     matches.push_back(std::move(match));
    // RDKit❗❌:   }
    // RDKit❗❌:
    // RDKit❗❌:   // now loop over the list of matches and check if we can delete any of them
    // RDKit❗❌:   INT_VECT delList;
    // RDKit❗❌:   if (onlyFrags) {
    // RDKit❗❌:     VECT_INT_VECT frags;
    // RDKit❗❌:     MolOps::getMolFrags(*res, frags);
    // RDKit❗❌:     for (auto &fi : frags) {
    // RDKit❗❌:       std::sort(fi.begin(), fi.end());
    // RDKit❗❌:       for (auto &mxi : matches) {
    // RDKit❗❌:         std::sort(mxi.begin(), mxi.end());
    // RDKit❗❌:         if (fi == mxi) {
    // RDKit❗❌:           INT_VECT tmp;
    // RDKit❗❌:           Union(mxi, delList, tmp);
    // RDKit❗❌:           delList = tmp;
    // RDKit❗❌:           break;
    // RDKit❗❌:         }  // end of if we found a matching fragment
    // RDKit❗❌:       }  // end of loop over matches
    // RDKit❗❌:     }  // end of loop over fragments
    // RDKit❗❌:   } else {
    // RDKit❗❌:     // in this case we want to delete any matches we find
    // RDKit❗❌:     // simply loop over the matches and collect the atoms that need to
    // RDKit❗❌:     // be removed
    // RDKit❗❌:     for (const auto &mxi : matches) {
    // RDKit❗❌:       INT_VECT tmp;
    // RDKit❗❌:       Union(mxi, delList, tmp);
    // RDKit❗❌:       delList = tmp;
    // RDKit❗❌:     }
    // RDKit❗❌:   }
    // RDKit❗❌:
    // RDKit❗❌:   if (delList.empty()) {
    // RDKit❗❌:     return res;
    // RDKit❗❌:   }
    // RDKit❗❌:
    // RDKit❗❌:   // now loop over the union list and delete the atoms
    // RDKit❗❌:   res->beginBatchEdit();
    // RDKit❗❌:   boost::dynamic_bitset<> removedAtoms(mol.getNumAtoms());
    // RDKit❗❌:   for (auto idx : delList) {
    // RDKit❗❌:     removedAtoms.set(idx);
    // RDKit❗❌:     res->removeAtom(idx);
    // RDKit❗❌:   }
    // RDKit❗❌:   res->commitBatchEdit();
    // RDKit❗❌:
    // RDKit❗❌:   details::updateSubMolConfs(mol, *res, removedAtoms);
    // RDKit❗❌:
    // RDKit❗❌:   res->clearComputedProps(true);
    // RDKit❗❌:   // update our properties, but allow unhappiness:
    // RDKit❗❌:   res->updatePropertyCache(false);
    // RDKit❗❌:
    // RDKit❗❌:   return res;
    // RDKit❗❌: }
    // Behavior scope: the graph projection consumed by QED and the original
    // private graph goldens. Coordinates, ordinary properties and computed cache
    // authority are outside this return boundary. No coordinate/property transform
    // is exposed or claimed. The no-match graph is immutably borrowed, avoiding
    // a source copy that QED immediately discards after GetSSSR.
    // Complexity: matching is the existing owner. onlyFrags keeps source exact
    // fragment equality and nested fragment/match scans; BTreeSet unions and
    // model batch snapshot/validation retain known allocation/complexity debt.
    let target = cosmolkit_search::SearchTarget::new(
        input.topology(),
        input.coordinates(),
        &input.topology().stereo_groups,
        Some(input.ring_info()),
        Some(input.valence()),
    );
    let params = cosmolkit_search::SubstructMatchParams {
        use_chirality,
        ..Default::default()
    };
    let matches = cosmolkit_search::try_get_substruct_matches_with_params_and_context(
        &target, query, &params, context,
    )
    .map_err(|source| DescriptorError::Search {
        function: "qed",
        source: crate::DescriptorSearchCause::Match(source),
    })?;
    if matches.is_empty() {
        return Ok(std::borrow::Cow::Borrowed(input.topology()));
    }
    let mut removed = std::collections::BTreeSet::<usize>::new();
    if only_frags {
        let components =
            cosmolkit_core::connected_components(input.topology()).map_err(|source| {
                DescriptorError::Path {
                    function: "qed",
                    source,
                }
            })?;
        let mut rows = matches
            .iter()
            .map(|m| m.atom_mapping.clone())
            .collect::<Vec<_>>();
        for component in components.components {
            let mut fragment = component.into_iter().map(|a| a.index()).collect::<Vec<_>>();
            fragment.sort_unstable();
            for row in &mut rows {
                row.sort_unstable();
                if fragment == *row {
                    removed.extend(row.iter().copied());
                    break;
                }
            }
        }
    } else {
        for matched in matches {
            removed.extend(matched.atom_mapping);
        }
    }
    if removed.is_empty() {
        return Ok(std::borrow::Cow::Borrowed(input.topology()));
    }
    let mut edit =
        input
            .topology()
            .begin_batch_edit()
            .map_err(|source| DescriptorError::TopologyEdit {
                function: "qed",
                source,
            })?;
    for atom in removed {
        edit.remove_atom(cosmolkit_model::AtomId::new(atom))
            .map_err(|source| DescriptorError::TopologyEdit {
                function: "qed",
                source,
            })?;
    }
    let (topology, _) = edit
        .finish()
        .map_err(|source| DescriptorError::TopologyEdit {
            function: "qed",
            source,
        })?;
    Ok(std::borrow::Cow::Owned(topology))
}

#[cfg(test)]
mod original_qed_source_conditions {
    use super::*;
    use crate::original_condition_fixture::Fixture;

    #[test]
    fn empty_molecule_qed_runs_the_source_property_pipeline() {
        // RDKit 2026.03.1 QED.properties / QED.qed(Chem.MolFromSmiles('')).
        let molecule = Fixture::from_smiles("");
        let before = (
            molecule.topology.clone(),
            molecule.coordinates.clone(),
            molecule.properties.clone(),
        );
        let properties = qed_properties(&molecule.input()).unwrap();
        assert_eq!(
            properties,
            QedProperties {
                mw: 0.0,
                alogp: 0.0,
                hba: 0,
                hbd: 0,
                psa: 0.0,
                rotb: 0,
                arom: 0,
                alerts: 0,
            }
        );
        assert_eq!(
            qed(&molecule.input()).unwrap().to_bits(),
            0x3fd5b91db87826fc
        );
        assert_eq!(
            (molecule.topology, molecule.coordinates, molecule.properties),
            before
        );
    }
    #[test]
    fn qed_aromatic_ring_count_uses_rdkit_sssr_not_symmetrized_sssr() {
        let cases = [
            (
                "c1cc2ccc1Cn1cc[n+](c1)Cc1ccc(cc1)C[n+]1ccn(c1)Cc1ccc(cc1)O2",
                6,
                0x3fd51cef6aee9da4,
            ),
            (
                "COC(=O)c1cc2cc(c1)Cn1cc[n+](c1)Cc1ccc(cc1)-c1ccc(cc1)C[n+]1ccn(c1)Cc1cc(cc(C(=O)OC)c1)Cn1cc[n+](c1)Cc1ccc(cc1)-c1ccc(cc1)C[n+]1ccn(c1)C2.[Cl-].[Cl-].[Cl-].[Cl-]",
                11,
                0x3fc09baf58464657,
            ),
        ];
        for (smiles, expected_arom, expected_qed_bits) in cases {
            let mol = Fixture::from_smiles(smiles);
            let properties = qed_properties(&mol.input()).unwrap();
            assert_eq!(properties.arom, expected_arom, "{smiles}");
            assert_eq!(
                qed(&mol.input()).unwrap().to_bits(),
                expected_qed_bits,
                "{smiles}"
            );
        }
    }

    #[test]
    fn qed_properties_none_input_is_unrepresentable_in_rust_core_api() {
        let _: fn(&DescriptorInput<'_>) -> DescriptorResult<f64> = qed;
        let _: fn(&DescriptorInput<'_>) -> DescriptorResult<QedProperties> = qed_properties;
    }

    #[test]
    fn independent_qed_counts_match_grouped_components() {
        for (smiles, expected) in [
            ("CC(=O)O", [2, 0, 0]),
            ("c1ccc2cccc-2cc1", [0, 2, 0]),
            ("CC(=O)Oc1ccccc1C(=O)O", [4, 1, 2]),
            ("C=C.C=C", [0, 0, 1]),
        ] {
            let molecule = Fixture::from_smiles(smiles);
            let input = molecule.input();
            let properties = qed_properties(&input).unwrap();

            assert_eq!(
                [properties.hba, properties.arom, properties.alerts],
                expected,
                "{smiles}"
            );
            assert_eq!(
                [
                    qed_hba(&input).unwrap(),
                    qed_aromatic_ring_count(&input).unwrap(),
                    qed_structural_alert_count(&input).unwrap(),
                ],
                expected,
                "{smiles}"
            );
        }
    }

    #[test]
    fn qed_removes_explicit_hydrogens_without_changing_the_source() {
        let parsed = cosmolkit_smiles::parse_smiles_complete_source(
            "[H]OC([H])([H])C([H])([H])[H]",
            &cosmolkit_smiles::SmilesParseParams {
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap();
        let valence = cosmolkit_core::assign_valence_with_options_for_topology(
            &parsed.topology,
            cosmolkit_core::ValenceModel::RdkitLike,
            false,
        )
        .unwrap();
        let rings =
            cosmolkit_core::symmetrized_sssr(&parsed.topology, &Default::default()).unwrap();
        let input = DescriptorInput::new(
            &parsed.topology,
            &parsed.coordinates,
            &parsed.properties,
            &valence,
            &rings,
        );
        let before = parsed.topology.clone();
        assert_eq!(before.atoms.len(), 9);

        let properties = qed_properties(&input).unwrap();
        assert_eq!(properties.rotb, 0);
        assert_eq!(properties.hba, 1);
        assert_eq!(qed_hba(&input).unwrap(), 1);
        assert_eq!(parsed.topology, before);
    }

    fn structural_alert_hits(smiles: &str) -> Vec<usize> {
        let fixture = Fixture::from_smiles(smiles);
        let input = fixture.input();
        let context = crate::patterns::prepared_context(&input, "qed").unwrap();
        RDKIT_QED_STRUCTURAL_ALERT_SMARTS
            .iter()
            .enumerate()
            .filter_map(|(index, &pattern)| {
                qed_has_match(&input, pattern, &context)
                    .unwrap()
                    .then_some(index)
            })
            .collect()
    }
    fn load_delete_substructs_golden() -> Vec<serde_json::Value> {
        let path=std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../testdata/substructure/fixtures/rdkit/delete_substructs_onlyfrags_chirality.jsonl");
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|error| panic!("missing original golden {}: {error}", path.display()));
        let rows = text
            .lines()
            .enumerate()
            .map(|(index, line)| {
                serde_json::from_str(line)
                    .unwrap_or_else(|error| panic!("original golden row {}: {error}", index + 1))
            })
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), 15);
        rows
    }
    #[test]
    fn delete_substructs_golden_covers_required_parameter_branches() {
        let records = load_delete_substructs_golden();
        for flag in ["only_frags", "use_chirality"] {
            for expected in [false, true] {
                assert!(
                    records
                        .iter()
                        .any(|record| record[flag].as_bool() == Some(expected)),
                    "original golden lacks {flag}={expected}"
                );
            }
        }
    }
    #[test]
    fn delete_substructs_matches_rdkit_golden_for_only_frags_matrix() {
        let records = load_delete_substructs_golden();
        let mut failures = Vec::new();
        let mut compared = 0;
        for (index, record) in records.iter().enumerate() {
            let smiles = record["smiles"].as_str().unwrap();
            let smarts = record["smarts"].as_str().unwrap();
            let only_frags = record["only_frags"].as_bool().unwrap();
            let use_chirality = record["use_chirality"].as_bool().unwrap();
            let label = format!(
                "row{} case{} {smiles} {smarts} onlyFrags={only_frags} useChirality={use_chirality}",
                index + 1,
                record["case"]
            );
            if !record["rdkit_ok"].as_bool().unwrap() {
                assert!(
                    record["error"].as_str().is_some(),
                    "{label} source rejected row missing error"
                );
                continue;
            }
            let fixture = Fixture::from_smiles(smiles);
            let before = fixture.topology.clone();
            let input = fixture.input();
            let context = crate::patterns::prepared_context(&input, "qed").unwrap();
            let query = cosmolkit_search::parse_smarts(smarts, &Default::default()).unwrap();
            match qed_delete_substructs(&input, &query, only_frags, use_chirality, &context) {
                Ok(topology) => {
                    let coordinates = Default::default();
                    let properties = Default::default();
                    let output = cosmolkit_smiles::SmilesRecordView {
                        topology: &topology,
                        coordinates: &coordinates,
                        properties: &properties,
                        rings: None,
                    };
                    let actual = cosmolkit_smiles::write_smiles_with_params(
                        output,
                        &cosmolkit_smiles::SmilesWriteParams {
                            isomeric_smiles: true,
                            canonical: true,
                            ..Default::default()
                        },
                    )
                    .unwrap();
                    let expected = record["result_smiles"].as_str().unwrap();
                    if actual.as_bytes() != expected.as_bytes() {
                        failures.push(format!(
                            "{label}: SMILES actual{actual:?} expected{expected:?}"
                        ));
                    }
                    if topology.atoms.len() as u64 != record["num_atoms"].as_u64().unwrap() {
                        failures.push(format!("{label}: atom count"));
                    }
                    if topology.bonds.len() as u64 != record["num_bonds"].as_u64().unwrap() {
                        failures.push(format!("{label}: bond count"));
                    }
                }
                Err(error) => failures.push(format!("{label}: failed closed {error}")),
            }
            assert_eq!(
                fixture.topology, before,
                "{label} original caller unchanged"
            );
            compared += 1;
        }
        assert_eq!(compared, 15);
        assert!(
            failures.is_empty(),
            "original full deletion matrix failures:\n{}",
            failures.join("\n")
        );
    }
    #[test]
    fn smarts_consumer_descriptor_patterns() {
        assert_eq!(structural_alert_hits("C=C"), vec![19]);
        assert_eq!(structural_alert_hits("N#C"), Vec::<usize>::new());
        assert_eq!(structural_alert_hits("c1ccsc1"), Vec::<usize>::new());
        assert_eq!(structural_alert_hits("c1cc[se]c1"), vec![26]);
        assert_eq!(structural_alert_hits("c1cc[te]c1"), vec![26]);
        assert_eq!(structural_alert_hits("CC(=O)O"), Vec::<usize>::new());
        assert_eq!(structural_alert_hits("F[C@@H]1O[C@H](Cl)S1"), vec![2]);
        assert_eq!(
            structural_alert_hits(
                "NC(=O)CNC(=O)[C@H](CC(C)C)NC(=O)[C@@H]1CCCN1C(=O)[C@@H](NC(=O)[C@H](CC(=O)N)NC(=O)[C@@H](N2)CCC(=O)N)CSCCCC(=O)N(C)[C@H](C(=O)N[C@H](C2=O)[C@@H](C)CC)Cc3ccc(O)cc3"
            ),
            Vec::<usize>::new()
        );
        assert_eq!(
            structural_alert_hits("O=[S](=O)(CCC(=O)N/C1=C/C=C(/NC(=O)C)C=C1)C2=CC=CC3=NON=C23"),
            Vec::<usize>::new()
        );
    }
}
