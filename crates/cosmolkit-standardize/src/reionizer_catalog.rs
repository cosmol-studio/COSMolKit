// BEGIN RDKIT SOURCE: third_party/rdkit/Code/GraphMol/MolStandardize/AcidBaseCatalog/acid_base_pairs.in
// RDKit❗✔️: // The default list of AcidBasePairs, sorted from strongest to weakest.
// RDKit❗✔️: // This list is derived from the Food and Drug: Administration Substance
// RDKit❗✔️: // Registration System Standard Operating Procedure guide.
// RDKit❗✔️: //
// RDKit❗✔️: //	Name	Acid	Base
// RDKit❗✔️: const std::vector<std::tuple<std::string, std::string, std::string>>
// RDKit❗✔️:     defaultAcidBasePairs{
// RDKit❗✔️:         std::make_tuple(std::string("-OSO3H"), std::string("OS(=O)(=O)[OH]"), std::string("OS(=O)(=O)[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-SO3H"), std::string("[!O]S(=O)(=O)[OH]"), std::string("[!O]S(=O)(=O)[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-OSO2H"), std::string("O[SD3](=O)[OH]"), std::string("O[SD3](=O)[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-SO2H"), std::string("[!O][SD3](=O)[OH]"), std::string("[!O][SD3](=O)[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-OPO3H2"), std::string("OP(=O)([OH])[OH]"), std::string("OP(=O)([OH])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-PO3H2"), std::string("[!O]P(=O)([OH])[OH]"), std::string("[!O]P(=O)([OH])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-CO2H"), std::string("C(=O)[OH]"), std::string("C(=O)[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("thiophenol"), std::string("c[SH]"), std::string("c[S-]")),
// RDKit❗✔️:         std::make_tuple(std::string("(-OPO3H)-"), std::string("OP(=O)([O-])[OH]"), std::string("OP(=O)([O-])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("(-PO3H)-"), std::string("[!O]P(=O)([O-])[OH]"), std::string("[!O]P(=O)([O-])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("phthalimide"), std::string("O=C2c1ccccc1C(=O)[NH]2"), std::string("O=C2c1ccccc1C(=O)[N-]2")),
// RDKit❗✔️:         std::make_tuple(std::string("CO3H (peracetyl)"), std::string("C(=O)O[OH]"), std::string("C(=O)O[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("alpha-carbon-hydrogen-nitro group"), std::string("O=N(O)[CH]"), std::string("O=N(O)[C-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-SO2NH2"), std::string("S(=O)(=O)[NH2]"), std::string("S(=O)(=O)[NH-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-OBO2H2"), std::string("OB([OH])[OH]"), std::string("OB([OH])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-BO2H2"), std::string("[!O]B([OH])[OH]"), std::string("[!O]B([OH])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("phenol"), std::string("c[OH]"), std::string("c[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("SH (aliphatic)"), std::string("C[SH]"), std::string("C[S-]")),
// RDKit❗✔️:         std::make_tuple(std::string("(-OBO2H)-"), std::string("OB([O-])[OH]"), std::string("OB([O-])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("(-BO2H)-"), std::string("[!O]B([O-])[OH]"), std::string("[!O]B([O-])[O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("cyclopentadiene"), std::string("C1=CC=C[CH2]1"), std::string("c1ccc[cH-]1")),
// RDKit❗✔️:         std::make_tuple(std::string("-CONH2"), std::string("C(=O)[NH2]"), std::string("C(=O)[NH-]")),
// RDKit❗✔️:         std::make_tuple(std::string("imidazole"), std::string("c1cnc[nH]1"), std::string("c1cnc[n-]1")),
// RDKit❗✔️:         std::make_tuple(std::string("-OH (aliphatic alcohol)"), std::string("[CX4][OH]"), std::string("[CX4][O-]")),
// RDKit❗✔️:         std::make_tuple(std::string("alpha-carbon-hydrogen-keto group"), std::string("O=C([!O])[C!H0+0]"),
// RDKit❗✔️:          std::string("O=C([!O])[C-]")),
// RDKit❗✔️:         std::make_tuple(std::string("alpha-carbon-hydrogen-acetyl ester group"), std::string("OC(=O)[C!H0+0]"),
// RDKit❗✔️:          std::string("OC(=O)[C-]")),
// RDKit❗✔️:         std::make_tuple(std::string("sp carbon hydrogen"), std::string("C#[CH]"), std::string("C#[C-]")),
// RDKit❗✔️:         std::make_tuple(std::string("alpha-carbon-hydrogen-sulfone group"), std::string("CS(=O)(=O)[C!H0+0]"),
// RDKit❗✔️:          std::string("CS(=O)(=O)[C-]")),
// RDKit❗✔️:         std::make_tuple(std::string("alpha-carbon-hydrogen-sulfoxide group"), std::string("C[SD3](=O)[C!H0+0]"),
// RDKit❗✔️:          std::string("C[SD3](=O)[C-]")),
// RDKit❗✔️:         std::make_tuple(std::string("-NH2"), std::string("[CX4][NH2]"), std::string("[CX4][NH-]")),
// RDKit❗✔️:         std::make_tuple(std::string("benzyl hydrogen"), std::string("c[CX4H2]"), std::string("c[CX3H-]")),
// RDKit❗✔️:         std::make_tuple(std::string("sp2-carbon hydrogen"), std::string("[CX3]=[CX3!H0+0]"), std::string("[CX3]=[CX2-]")),
// END RDKIT SOURCE
pub(super) const ACID_BASE_PAIRS: &[(&str, &str, &str)] = &[
    ("-OSO3H", "OS(=O)(=O)[OH]", "OS(=O)(=O)[O-]"),
    ("-SO3H", "[!O]S(=O)(=O)[OH]", "[!O]S(=O)(=O)[O-]"),
    ("-OSO2H", "O[SD3](=O)[OH]", "O[SD3](=O)[O-]"),
    ("-SO2H", "[!O][SD3](=O)[OH]", "[!O][SD3](=O)[O-]"),
    ("-OPO3H2", "OP(=O)([OH])[OH]", "OP(=O)([OH])[O-]"),
    ("-PO3H2", "[!O]P(=O)([OH])[OH]", "[!O]P(=O)([OH])[O-]"),
    ("-CO2H", "C(=O)[OH]", "C(=O)[O-]"),
    ("thiophenol", "c[SH]", "c[S-]"),
    ("(-OPO3H)-", "OP(=O)([O-])[OH]", "OP(=O)([O-])[O-]"),
    ("(-PO3H)-", "[!O]P(=O)([O-])[OH]", "[!O]P(=O)([O-])[O-]"),
    (
        "phthalimide",
        "O=C2c1ccccc1C(=O)[NH]2",
        "O=C2c1ccccc1C(=O)[N-]2",
    ),
    ("CO3H (peracetyl)", "C(=O)O[OH]", "C(=O)O[O-]"),
    (
        "alpha-carbon-hydrogen-nitro group",
        "O=N(O)[CH]",
        "O=N(O)[C-]",
    ),
    ("-SO2NH2", "S(=O)(=O)[NH2]", "S(=O)(=O)[NH-]"),
    ("-OBO2H2", "OB([OH])[OH]", "OB([OH])[O-]"),
    ("-BO2H2", "[!O]B([OH])[OH]", "[!O]B([OH])[O-]"),
    ("phenol", "c[OH]", "c[O-]"),
    ("SH (aliphatic)", "C[SH]", "C[S-]"),
    ("(-OBO2H)-", "OB([O-])[OH]", "OB([O-])[O-]"),
    ("(-BO2H)-", "[!O]B([O-])[OH]", "[!O]B([O-])[O-]"),
    ("cyclopentadiene", "C1=CC=C[CH2]1", "c1ccc[cH-]1"),
    ("-CONH2", "C(=O)[NH2]", "C(=O)[NH-]"),
    ("imidazole", "c1cnc[nH]1", "c1cnc[n-]1"),
    ("-OH (aliphatic alcohol)", "[CX4][OH]", "[CX4][O-]"),
    (
        "alpha-carbon-hydrogen-keto group",
        "O=C([!O])[C!H0+0]",
        "O=C([!O])[C-]",
    ),
    (
        "alpha-carbon-hydrogen-acetyl ester group",
        "OC(=O)[C!H0+0]",
        "OC(=O)[C-]",
    ),
    ("sp carbon hydrogen", "C#[CH]", "C#[C-]"),
    (
        "alpha-carbon-hydrogen-sulfone group",
        "CS(=O)(=O)[C!H0+0]",
        "CS(=O)(=O)[C-]",
    ),
    (
        "alpha-carbon-hydrogen-sulfoxide group",
        "C[SD3](=O)[C!H0+0]",
        "C[SD3](=O)[C-]",
    ),
    ("-NH2", "[CX4][NH2]", "[CX4][NH-]"),
    ("benzyl hydrogen", "c[CX4H2]", "c[CX3H-]"),
    ("sp2-carbon hydrogen", "[CX3]=[CX3!H0+0]", "[CX3]=[CX2-]"),
    ("sp3-carbon hydrogen", "[CX4!H0+0]", "[CX3-]"),
];

// BEGIN RDKIT SOURCE: third_party/rdkit/Code/GraphMol/MolStandardize/Charge.cpp
// RDKit❗✔️: // The default list of ChargeCorrections.
// RDKit❗✔️: std::vector<ChargeCorrection> CHARGE_CORRECTIONS = {
// RDKit❗✔️:     ChargeCorrection("[Li,Na,K]", "[Li,Na,K;X0+0]", 1),
// RDKit❗✔️:     ChargeCorrection("[Mg,Ca]", "[Mg,Ca;X0+0]", 2),
// RDKit❗✔️:     ChargeCorrection("[Cl]", "[Cl;X0+0]", -1)};
// END RDKIT SOURCE
pub(super) const CHARGE_CORRECTIONS: &[(&str, &str, i8)] = &[
    ("[Li,Na,K]", "[Li,Na,K;X0+0]", 1),
    ("[Mg,Ca]", "[Mg,Ca;X0+0]", 2),
    ("[Cl]", "[Cl;X0+0]", -1),
];
