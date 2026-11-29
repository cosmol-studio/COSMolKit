//! Named functional-group counts from RDKit `Chem/Fragments.py` and
//! `Data/FragmentDescriptors.csv` (2026.09.2, f86b7dc9).
//! RDKit replaces `=` and `-` with `_` in function names and compiles
//! the third (SMARTS) column, not the alternative MOE pattern.
use cosmolkit_search::{SearchTarget, SubstructMatchParams, try_get_substruct_matches_with_params};

use crate::{DescriptorError, DescriptorResult, DescriptorSearchCause, patterns::retained_pattern};

/// Project each fixed catalog entry into the native API and its language bindings.
#[doc(hidden)]
#[macro_export]
macro_rules! for_each_rdkit_fragment_descriptor {
    ($project:ident) => {
        $project! {
            fr_c_o, fr_c_o_with_params, frCO, "fr_C_O", "[CX3]=[OX1]", "Number of carbonyl O";
            fr_c_o_no_coo, fr_c_o_no_coo_with_params, frCONoCoo, "fr_C_O_noCOO", "[C!$(C-[OH])]=O", "Number of carbonyl O, excluding COOH";
            fr_al_oh, fr_al_oh_with_params, frAlOh, "fr_Al_OH", "[C!$(C=O)]-[OH]", "Number of aliphatic hydroxyl groups";
            fr_ar_oh, fr_ar_oh_with_params, frArOh, "fr_Ar_OH", "c[OH1]", "Number of aromatic hydroxyl groups";
            fr_methoxy, fr_methoxy_with_params, frMethoxy, "fr_methoxy", "[OX2](-[#6])-[CH3]", "Number of methoxy groups -OCH3";
            fr_oxime, fr_oxime_with_params, frOxime, "fr_oxime", "[CX3]=[NX2]-[OX2]", "Number of oxime groups";
            fr_ester, fr_ester_with_params, frEster, "fr_ester", "[#6][CX3](=O)[OX2H0][#6]", "Number of esters";
            fr_al_coo, fr_al_coo_with_params, frAlCoo, "fr_Al_COO", "C-C(=O)[O;H1,-]", "Number of aliphatic carboxylic acids";
            fr_ar_coo, fr_ar_coo_with_params, frArCoo, "fr_Ar_COO", "c-C(=O)[O;H1,-]", "Number of aromatic carboxylic acids";
            fr_coo, fr_coo_with_params, frCoo, "fr_COO", "[#6]C(=O)[O;H,-1]", "Number of carboxylic acids";
            fr_coo2, fr_coo2_with_params, frCoo2, "fr_COO2", "[CX3](=O)[OX1H0-,OX2H1]", "Number of carboxylic acids";
            fr_ketone, fr_ketone_with_params, frKetone, "fr_ketone", "[#6][CX3](=O)[#6]", "Number of ketones";
            fr_ether, fr_ether_with_params, frEther, "fr_ether", "[OD2]([#6])[#6]", "Number of ether oxygens (including phenoxy)";
            fr_phenol, fr_phenol_with_params, frPhenol, "fr_phenol", "[OX2H]-c1ccccc1", "Number of phenols";
            fr_aldehyde, fr_aldehyde_with_params, frAldehyde, "fr_aldehyde", "[CX3H1](=O)[#6]", "Number of aldehydes";
            fr_quat_n, fr_quat_n_with_params, frQuatN, "fr_quatN", "[$([NX4+]),$([NX4]=*)]", "Number of quaternary nitrogens";
            fr_nh2, fr_nh2_with_params, frNh2, "fr_NH2", "[NH2,nH2]", "Number of nitrogen atoms with two hydrogens, including primary amide nitrogens";
            fr_nh1, fr_nh1_with_params, frNh1, "fr_NH1", "[NH1,nH1]", "Number of nitrogen atoms with one hydrogen";
            fr_nh0, fr_nh0_with_params, frNh0, "fr_NH0", "[NH0,nH0]", "Number of nitrogen atoms with no hydrogens";
            fr_ar_n, fr_ar_n_with_params, frArN, "fr_Ar_N", "n", "Number of aromatic nitrogens";
            fr_ar_nh, fr_ar_nh_with_params, frArNh, "fr_Ar_NH", "[nH]", "Number of aromatic nitrogen atoms with one hydrogen";
            fr_aniline, fr_aniline_with_params, frAniline, "fr_aniline", "c-[NX3;!$(N=*)]", "Number of anilines";
            fr_imine, fr_imine_with_params, frImine, "fr_Imine", "[Nv3](=C)-[#6]", "Number of Imines";
            fr_nitrile, fr_nitrile_with_params, frNitrile, "fr_nitrile", "[NX1]#[CX2]", "Number of nitriles";
            fr_hdrzine, fr_hdrzine_with_params, frHdrzine, "fr_hdrzine", "[NX3]-[NX3]", "Number of hydrazine groups";
            fr_hdrzone, fr_hdrzone_with_params, frHdrzone, "fr_hdrzone", "C=N-[NX3]", "Number of hydrazone groups";
            fr_nitroso, fr_nitroso_with_params, frNitroso, "fr_nitroso", "[N!$(N-O)]=O", "Number of nitroso groups, excluding NO2";
            fr_n_o, fr_n_o_with_params, frNO, "fr_N_O", "[N!$(N=O)](-O)-C", "Number of hydroxylamine groups";
            fr_nitro, fr_nitro_with_params, frNitro, "fr_nitro", "[$([NX3](=O)=O),$([NX3+](=O)[O-])][!#8]", "Number of nitro groups";
            fr_azo, fr_azo_with_params, frAzo, "fr_azo", "[#6]-N=N-[#6]", "Number of azo groups";
            fr_diazo, fr_diazo_with_params, frDiazo, "fr_diazo", "[N+]#N", "Number of diazo groups";
            fr_azide, fr_azide_with_params, frAzide, "fr_azide", "[$(*-[NX2-]-[NX2+]#[NX1]),$(*-[NX2]=[NX2+]=[NX1-])]", "Number of azide groups";
            fr_amide, fr_amide_with_params, frAmide, "fr_amide", "C(=O)-N", "Number of amides";
            fr_priamide, fr_priamide_with_params, frPriamide, "fr_priamide", "C(=O)-[NH2]", "Number of primary amides";
            fr_amidine, fr_amidine_with_params, frAmidine, "fr_amidine", "C(=N)(-N)-[!#7]", "Number of amidine groups";
            fr_guanido, fr_guanido_with_params, frGuanido, "fr_guanido", "C(=N)(N)N", "Number of guanidine groups";
            fr_nh_pyrrole, fr_nh_pyrrole_with_params, frNhPyrrole, "fr_Nhpyrrole", "[nH]", "Number of H-pyrrole nitrogens";
            fr_imide, fr_imide_with_params, frImide, "fr_imide", "N(-C(=O))-C=O", "Number of imide groups";
            fr_isocyan, fr_isocyan_with_params, frIsocyan, "fr_isocyan", "N=C=O", "Number of isocyanates";
            fr_isothiocyan, fr_isothiocyan_with_params, frIsothiocyan, "fr_isothiocyan", "N=C=S", "Number of isothiocyanates";
            fr_thiocyan, fr_thiocyan_with_params, frThiocyan, "fr_thiocyan", "S-C#N", "Number of thiocyanates";
            fr_halogen, fr_halogen_with_params, frHalogen, "fr_halogen", "[#9,#17,#35,#53]", "Number of halogens";
            fr_alkyl_halide, fr_alkyl_halide_with_params, frAlkylHalide, "fr_alkyl_halide", "[CX4]-[Cl,Br,I,F]", "Number of alkyl halides";
            fr_sulfide, fr_sulfide_with_params, frSulfide, "fr_sulfide", "[SX2](-[#6])-C", "Number of thioether";
            fr_sh, fr_sh_with_params, frSh, "fr_SH", "[SH]", "Number of thiol groups";
            fr_c_s, fr_c_s_with_params, frCS, "fr_C_S", "C=[SX1]", "Number of thiocarbonyl";
            fr_sulfone, fr_sulfone_with_params, frSulfone, "fr_sulfone", "S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])(-[#6])-[#6]", "Number of sulfone groups";
            fr_sulfonamd, fr_sulfonamd_with_params, frSulfonamd, "fr_sulfonamd", "N-S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])-[#6]", "Number of sulfonamides";
            fr_prisulfonamd, fr_prisulfonamd_with_params, frPrisulfonamd, "fr_prisulfonamd", "[NH2]-S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])-[#6]", "Number of primary sulfonamides";
            fr_barbitur, fr_barbitur_with_params, frBarbitur, "fr_barbitur", "C1C(=O)NC(=O)NC1=O", "Number of barbiturate groups";
            fr_urea, fr_urea_with_params, frUrea, "fr_urea", "C(=O)(-N)-N", "Number of urea groups";
            fr_term_acetylene, fr_term_acetylene_with_params, frTermAcetylene, "fr_term_acetylene", "C#[CH]", "Number of terminal acetylenes";
            fr_imidazole, fr_imidazole_with_params, frImidazole, "fr_imidazole", "n1cncc1", "Number of imidazole rings";
            fr_furan, fr_furan_with_params, frFuran, "fr_furan", "o1cccc1", "Number of furan rings";
            fr_thiophene, fr_thiophene_with_params, frThiophene, "fr_thiophene", "s1cccc1", "Number of thiophene rings";
            fr_thiazole, fr_thiazole_with_params, frThiazole, "fr_thiazole", "c1scnc1", "Number of thiazole rings";
            fr_oxazole, fr_oxazole_with_params, frOxazole, "fr_oxazole", "c1ocnc1", "Number of oxazole rings";
            fr_pyridine, fr_pyridine_with_params, frPyridine, "fr_pyridine", "n1ccccc1", "Number of pyridine rings";
            fr_piperdine, fr_piperdine_with_params, frPiperdine, "fr_piperdine", "N1CCCCC1", "Number of piperdine rings";
            fr_piperzine, fr_piperzine_with_params, frPiperzine, "fr_piperzine", "N1CCNCC1", "Number of piperzine rings";
            fr_morpholine, fr_morpholine_with_params, frMorpholine, "fr_morpholine", "O1CCNCC1", "Number of morpholine rings";
            fr_lactam, fr_lactam_with_params, frLactam, "fr_lactam", "N1C(=O)CC1", "Number of beta lactams";
            fr_lactone, fr_lactone_with_params, frLactone, "fr_lactone", "[C&R1](=O)[O&R1][C&R1]", "Number of cyclic esters (lactones)";
            fr_tetrazole, fr_tetrazole_with_params, frTetrazole, "fr_tetrazole", "c1nnnn1", "Number of tetrazole rings";
            fr_epoxide, fr_epoxide_with_params, frEpoxide, "fr_epoxide", "O1CC1", "Number of epoxide rings";
            fr_unbrch_alkane, fr_unbrch_alkane_with_params, frUnbrchAlkane, "fr_unbrch_alkane", "[CR0;D2,D1][CR0;D2][CR0;D2][CR0;D2,D1]", "Number of four-carbon paths of single-bonded, non-ring aliphatic carbons. Each middle carbon has two neighbors; each end has one or two, which may include a halogen";
            fr_bicyclic, fr_bicyclic_with_params, frBicyclic, "fr_bicyclic", "[R2][R2]", "Bicyclic";
            fr_benzene, fr_benzene_with_params, frBenzene, "fr_benzene", "c1ccccc1", "Number of benzene rings";
            fr_phos_acid, fr_phos_acid_with_params, frPhosAcid, "fr_phos_acid", "[$(P(=[OX1])([$([OX2H]),$([OX1-]),$([OX2]P)])([$([OX2H]),$([OX1-]),$([OX2]P)])[$([OX2H]),$([OX1-]),$([OX2]P)]),$([P+]([OX1-])([$([OX2H]),$([OX1-]),$([OX2]P)])([$([OX2H]),$([OX1-]),$([OX2]P)])[$([OX2H]),$([OX1-]),$([OX2]P)])]", "Number of phosphoric acid groups";
            fr_phos_ester, fr_phos_ester_with_params, frPhosEster, "fr_phos_ester", "[$(P(=[OX1])([OX2][#6])([$([OX2H]),$([OX1-]),$([OX2][#6])])[$([OX2H]),$([OX1-]),$([OX2][#6]),$([OX2]P)]),$([P+]([OX1-])([OX2][#6])([$([OX2H]),$([OX1-]),$([OX2][#6])])[$([OX2H]),$([OX1-]),$([OX2][#6]),$([OX2]P)])]", "Number of phosphoric ester groups";
            fr_nitro_arom, fr_nitro_arom_with_params, frNitroArom, "fr_nitro_arom", "[$(c1(-[$([NX3](=O)=O),$([NX3+](=O)[O-])])ccccc1)]", "Number of nitro benzene ring substituents";
            fr_nitro_arom_nonortho, fr_nitro_arom_nonortho_with_params, frNitroAromNonortho, "fr_nitro_arom_nonortho", "[$(c1(-[$([NX3](=O)=O),$([NX3+](=O)[O-])])ccccc1);!$(cc-!:*)]", "Number of non-ortho nitro benzene ring substituents";
            fr_dihydropyridine, fr_dihydropyridine_with_params, frDihydropyridine, "fr_dihydropyridine", "[$([NX3H1]1-C=C-C-C=C1),$([Nv3]1=C-C-C=C-C1),$([Nv3]1=C-C=C-C-C1),$([NX3H1]1-C-C=C-C=C1)]", "Number of dihydropyridines";
            fr_phenol_no_ortho_hbond, fr_phenol_no_ortho_hbond_with_params, frPhenolNoOrthoHbond, "fr_phenol_noOrthoHbond", "[$(c1(-[OX2H])ccccc1);!$(cc-!:[CH2]-[OX2H]);!$(cc-!:C(=O)[O;H1,-]);!$(cc-!:C(=O)-[NH2])]", "Number of phenolic OH excluding ortho intramolecular Hbond substituents";
            fr_al_oh_no_tert, fr_al_oh_no_tert_with_params, frAlOhNoTert, "fr_Al_OH_noTert", "[$(C-[OX2H]);!$([CX3](-[OX2H])=[OX1]);!$([CD4]-[OX2H])]", "Number of aliphatic hydroxyl groups excluding tert-OH";
            fr_benzodiazepine, fr_benzodiazepine_with_params, frBenzodiazepine, "fr_benzodiazepine", "[c&R2]12[c&R1][c&R1][c&R1][c&R1][c&R2]1[N&R1][C&R1][C&R1][N&R1]=[C&R1]2", "Number of benzodiazepines with no additional fused rings";
            fr_para_hydroxylation, fr_para_hydroxylation_with_params, frParaHydroxylation, "fr_para_hydroxylation", "[$([cH]1[cH]cc(c[cH]1)~[$([#8,$([#8]~[H,c,C])])]),$([cH]1[cH]cc(c[cH]1)~[$([#7X3,$([#7](~[H,c,C])~[H,c,C])])]),$([cH]1[cH]cc(c[cH]1)-!:[$([NX3H,$(NC(=O)[H,c,C])])])]", "Number of para-hydroxylation sites";
            fr_allylic_oxid, fr_allylic_oxid_with_params, frAllylicOxid, "fr_allylic_oxid", "[$(C=C-C);!$(C=C-C-[N,O,S]);!$(C=C-C-C-[N,O]);!$(C12=CC(=O)CCC1C3C(C4C(CCC4)CC3)CC2)]", "Number of allylic oxidation sites excluding steroid dienone";
            fr_aryl_methyl, fr_aryl_methyl_with_params, frArylMethyl, "fr_aryl_methyl", "[$(a-[CH3]),$(a-[CH2]-[CH3]),$(a-[CH2]-[CH2]~[!N;!O]);!$(a(:a!:*):a!:*)]", "Number of aryl methyl sites for hydroxylation";
            fr_n_dealkylation_1, fr_n_dealkylation_1_with_params, frNDealkylation1, "fr_Ndealkylation1", "[$(N(-[CH3])-C-[$(C~O),$(C-a),$(C-N),$(C=C)]),$(N(-[CH2][CH3])-C-[$(C~O),$(C-a),$(C-N),$(C=C)])]", "Number of XCCNR groups";
            fr_n_dealkylation_2, fr_n_dealkylation_2_with_params, frNDealkylation2, "fr_Ndealkylation2", "[$([N&R1]1(-C)CCC1),$([N&R1]1(-C)CCCC1),$([N&R1]1(-C)CCCCC1),$([N&R1]1(-C)CCCCCC1),$([N&R1]1(-C)CCCCCCC1)]", "Number of tert-alicyclic amines (no heteroatoms, not quinine-like bridged N)";
            fr_alkyl_carbamate, fr_alkyl_carbamate_with_params, frAlkylCarbamate, "fr_alkyl_carbamate", "C[NH1]C(=O)OC", "Number of alkyl carbamates (subject to hydrolysis)";
            fr_ketone_topliss, fr_ketone_topliss_with_params, frKetoneTopliss, "fr_ketone_Topliss", "[$([CX3](=[OX1])(C)([c,C]));!$([CX3](=[OX1])([CH1]=C)[c,C])]", "Number of ketones excluding diaryl, a,b-unsat. dienones, heteroatom on Calpha";
            fr_arn, fr_arn_with_params, frArn, "fr_ArN", "[$(a-[NX3H2]),$(a-[NH1][NH2]),$(a-C(=[OX1])[NH1][NH2]),$(a-C(=[NH])[NH2])]", "Number of N functional groups attached to aromatics";
            fr_hoccn, fr_hoccn_with_params, frHoccn, "fr_HOCCN", "[$([OX2H1][CX4][CX4H2][NX3&R1]),$([OH1][CX4][CX4H2][NX3][CX4](C)(C)C)]", "Number of C(OH)CCN-Ctert-alkyl or  C(OH)CCNcyclic";
        }
    };
}

fn count_matches(
    target: &SearchTarget<'_>,
    name: &'static str,
    smarts: &'static str,
    count_unique: bool,
) -> DescriptorResult<u32> {
    // RDKit✔️✔️: def _CountMatches(mol, patt, unique=True):
    // RDKit✔️✔️:   return len(mol.GetSubstructMatches(patt, uniquify=unique))
    // Reuse the compiled query; the matcher owns deduplication and its 1000-match cap.
    let query = retained_pattern(name, smarts)?;
    let params = SubstructMatchParams {
        uniquify: count_unique,
        ..Default::default()
    };
    let matches = try_get_substruct_matches_with_params(target, query.as_ref(), &params).map_err(
        |source| DescriptorError::Search {
            function: name,
            source: DescriptorSearchCause::Match(source),
        },
    )?;
    u32::try_from(matches.len()).map_err(|_| DescriptorError::CountOverflow {
        function: name,
        field: "matches",
    })
}

macro_rules! fragment_counts {
    ($($name:ident, $configured:ident, $js:ident, $upstream:literal, $pattern:literal, $description:literal;)+) => {$(
        #[doc = concat!($description, " (RDKit `", $upstream, "`).")]
        pub fn $name(target: &SearchTarget<'_>, count_unique: bool) -> DescriptorResult<u32> {
            count_matches(target, stringify!($name), $pattern, count_unique)
        }
    )+};
}

for_each_rdkit_fragment_descriptor!(fragment_counts);
