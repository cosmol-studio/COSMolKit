//! Default MolStandardize fragment names and SMARTS in reference order.
//! Source: RDKit f86b7dc9, Code/GraphMol/MolStandardize/FragmentCatalog/fragmentPatterns.in.

// Copyright (C) 2021 Greg Landrum.
// Fragment selection/removal: Copyright (C) 2018 Susan H. Leung.
// BSD 3-Clause License
//
// Copyright (c) 2006-2015, Rational Discovery LLC, Greg Landrum, and Julie Penzotti and others
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// 1. Redistributions of source code must retain the above copyright notice, this
//    list of conditions and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above copyright notice,
//    this list of conditions and the following disclaimer in the documentation
//    and/or other materials provided with the distribution.
//
// 3. Neither the name of the copyright holder nor the names of its
//    contributors may be used to endorse or promote products derived from
//    this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
// DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
// FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
// DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
// SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
// CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
// OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

pub(crate) const BUILTIN: &[(&str, &str)] = &[
    ("hydrogen", "[H]"),
    ("fluorine", "[F]"),
    ("chlorine", "[Cl]"),
    ("bromine", "[Br]"),
    ("iodine", "[I]"),
    ("lithium", "[Li]"),
    ("sodium", "[Na]"),
    ("potassium", "[K]"),
    ("calcium", "[Ca]"),
    ("magnesium", "[Mg]"),
    ("aluminium", "[Al]"),
    ("barium", "[Ba]"),
    ("bismuth", "[Bi]"),
    ("silver", "[Ag]"),
    ("strontium", "[Sr]"),
    ("zinc", "[Zn]"),
    ("ammonia/ammonium", "[#7]"),
    ("water/hydroxide", "[#8]"),
    ("methyl amine", "[#6]-[#7]"),
    ("sulfide", "S"),
    ("nitrate", "[#7](=[#8])(-[#8])-[#8]"),
    ("phosphate", "[P](=[#8])(-[#8])(-[#8])-[#8]"),
    (
        "hexafluorophosphate",
        "[P](-[#9])(-[#9])(-[#9])(-[#9])(-[#9])-[#9]",
    ),
    ("sulfate", "[S](=[#8])(=[#8])(-[#8])-[#8]"),
    ("methyl sulfonate", "[#6]-[S](=[#8])(=[#8])(-[#8])"),
    (
        "trifluoromethanesulfonic acid",
        "[#8]-[S](=[#8])(=[#8])-[#6](-[#9])(-[#9])-[#9]",
    ),
    (
        "trifluoroacetic acid",
        "[#9]-[#6](-[#9])(-[#9])-[#6](=[#8])-[#8]",
    ),
    ("1,2-dichloroethane", "[Cl]-[#6]-[#6]-[Cl]"),
    ("1,2-dimethoxyethane", "[#6]-[#8]-[#6]-[#6]-[#8]-[#6]"),
    ("1,4-dioxane", "[#6]-1-[#6]-[#8]-[#6]-[#6]-[#8]-1"),
    (
        "1-methyl-2-pyrrolidinone",
        "[#6]-[#7]-1-[#6]-[#6]-[#6]-[#6]-1=[#8]",
    ),
    ("2-butanone", "[#6]-[#6]-[#6](-[#6])=[#8]"),
    ("acetate/acetic acid", "[#8]-[#6](-[#6])=[#8]"),
    ("acetone", "[#6]-[#6](-[#6])=[#8]"),
    ("acetonitrile", "[#6]-[#6]#[N]"),
    ("benzene", "[#6]1[#6][#6][#6][#6][#6]1"),
    ("butanol", "[#8]-[#6]-[#6]-[#6]-[#6]"),
    ("t-butanol", "[#8]-[#6](-[#6])(-[#6])-[#6]"),
    ("chloroform", "[Cl]-[#6](-[Cl])-[Cl]"),
    ("cycloheptane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
    ("cyclohexane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
    ("dichloromethane", "[Cl]-[#6]-[Cl]"),
    ("diethyl ether", "[#6]-[#6]-[#8]-[#6]-[#6]"),
    (
        "diisopropyl ether",
        "[#6]-[#6](-[#6])-[#8]-[#6](-[#6])-[#6]",
    ),
    ("dimethyl formamide", "[#6]-[#7](-[#6])-[#6]=[#8]"),
    ("dimethyl sulfoxide", "[#6]-[S](-[#6])=[#8]"),
    ("ethanol", "[#8]-[#6]-[#6]"),
    ("ethyl acetate", "[#6]-[#6]-[#8]-[#6](-[#6])=[#8]"),
    ("formic acid", "[#8]-[#6]=[#8]"),
    ("heptane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
    ("hexane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
    ("isopropanol", "[#8]-[#6](-[#6])-[#6]"),
    ("methanol", "[#8]-[#6]"),
    ("N,N-dimethylacetamide", "[#6]-[#7](-[#6])-[#6](-[#6])=[#8]"),
    ("pentane", "[#6]-[#6]-[#6]-[#6]-[#6]"),
    ("propanol", "[#8]-[#6]-[#6]-[#6]"),
    ("pyridine", "[#6]-1=[#6]-[#6]=[#7]-[#6]=[#6]-1"),
    ("t-butyl methyl ether", "[#6]-[#8]-[#6](-[#6])(-[#6])-[#6]"),
    ("tetrahydrofurane", "[#6]-1-[#6]-[#6]-[#8]-[#6]-1"),
    ("toluene", "[#6]-[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~1"),
    ("xylene", "[#6]-[#6]~1~[#6](-[#6])~[#6]~[#6]~[#6]~[#6]~1"),
];
