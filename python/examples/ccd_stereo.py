"""Run with: python python/examples/ccd_stereo.py (requires cosmolkit)."""

import cosmolkit as ck

# One carbon bonded to F, Cl, Br and H. The two coordinate sets are mirror
# images: Model (first three numbers) is R, Ideal (last three) is S.
CCD = """data_FX
_chem_comp.id FX
_chem_comp.name 'Bromochlorofluoromethane'
_chem_comp.type NON-POLYMER
_chem_comp.formula 'C H Br Cl F'
_chem_comp.mon_nstd_parent_comp_id ?
_chem_comp.pdbx_modified_date ?
_chem_comp.pdbx_release_status REL
_chem_comp.formula_weight .
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.alt_atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_leaving_atom_flag
_chem_comp_atom.pdbx_stereo_config
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
FX C  C  C  0 N {label}   0  0  0    0  0  0
FX F  F  F  0 N N        -1  1  1    {ideal_f}
FX Cl Cl CL 0 N N         1 -1  1   -1 -1  1
FX Br Br BR 0 N N         1  1 -1   -1  1 -1
FX H  H  H  0 N N        -1 -1 -1    1 -1 -1
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
FX C F  SING N
FX C Cl SING N
FX C Br SING N
FX C H  SING N
#
"""


def show(label: str, ideal_f: str) -> None:
    text = CCD.format(label=label, ideal_f=ideal_f)
    entry = ck.CcdDictionary.from_cif(text).get("FX")
    assert entry is not None

    # The file declaration and the computed CIP label are independent.
    # Carbon is the first atom in this example.
    column = entry.raw_column("_chem_comp_atom.pdbx_stereo_config")
    assert column is not None
    declared = column[0]
    result = entry.to_molecule()
    cip = result.molecule.atoms[0].cip_descriptor
    assigned = cip.name if cip is not None else "unassigned"
    print(f"Declared: {declared}  Calculated: {assigned}  "
          f"sanitized={result.sanitized}  errors={result.errors}")
    checked = entry.to_molecule(stereo_source=ck.CcdStereoSource.CoordinatesChecked)
    print("Additional stereo warnings:", checked.warnings[len(result.warnings):])
    graph = entry.to_molecule(stereo_source=ck.CcdStereoSource.Declared)
    print("Using the declaration:", graph.molecule.atoms[0].cip_descriptor,
          "errors:", graph.errors)


if __name__ == "__main__":
    print("1. Ideal coordinates give S, although the file declares R.")
    show(label="R", ideal_f="1 1 1")

    print("2. Change only the declaration. The calculated label stays S.")
    show(label="S", ideal_f="1 1 1")

    # C and F now both lie at the origin in Ideal. CCDUtils considers
    # this conformer degenerate, so CK uses the entire Model conformer.
    print("3. Keep the declaration S, make Ideal unusable. Model gives R.")
    show(label="S", ideal_f="0 0 0")
