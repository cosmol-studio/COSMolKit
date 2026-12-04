import json
import unittest
from pathlib import Path

from rdkit import rdBase

import special

INPUT = Path(__file__).resolve().parents[1] / "testdata/special"


class SpecialTests(unittest.TestCase):
    def test_custom_flag_rules_reject_lossy_stream_records(self):
        for smarts in (
            " [Na+]",
            "[Na+]\t",
            "[Na+]\n[Cl-]",
            "[Na+]\x00",
            "é",
            "x" * 505,
        ):
            with self.subTest(smarts=repr(smarts)), self.assertRaises(ValueError):
                special.observe("fragment_policy_cases", json.dumps({
                    "format": "smiles",
                    "text": "C.[Na+]",
                    "sanitize": True,
                    "remove_hs": True,
                    "in_place": False,
                    "policy": {
                        "method": "remove",
                        "rules": [["sodium", smarts]],
                        "leave_last": False,
                        "skip_if_all_match": False,
                    },
                }))

    def test_charge_policy_mol_input_keeps_atom_indexed_hydrogen_state(self):
        rows = [
            json.loads(line)
            for line in (INPUT / "charge_policy_cases.jsonl").read_text().splitlines()
        ]
        phenolate = next(
            row for row in rows
            if row["case"] == "reionize_molblock_implicit_phenolate"
        )

        results = []
        for in_place in (False, True):
            result = special.observe(
                "charge_policy_cases",
                json.dumps({**phenolate, "in_place": in_place}),
            )
            if in_place:
                self.assertEqual(result[1], result[2][0])
            else:
                self.assertEqual(result[0], result[1])
            results.append(result[2])

        self.assertEqual(results[0], results[1])
        state, atoms = results[0]
        self.assertEqual(state[0][4][1:5], [0, 0, 1, False])
        self.assertEqual(atoms[4][:5], [4, 2, 0, 1, 2])

    def test_charge_state_preserves_uninitialized_cache_as_absent(self):
        options = special.Chem.SmilesParserParams()
        options.sanitize = False
        options.removeHs = False
        molecule = special.Chem.MolFromSmiles("C", options)

        with rdBase.BlockLogs():
            state, atoms = special.charge_state(molecule)

        self.assertEqual(len(state), 2)
        self.assertEqual(atoms, [[0, None, None, None, None, None]])

    def test_structure_keeps_all_77_actual_constructions(self):
        rows = [json.loads(line) for line in (INPUT / "structure_tags.jsonl").read_text().splitlines()]
        self.assertEqual(len(rows), 77)
        for row in rows:
            before = special.Chem.GetAllowNontetrahedralChirality()
            result = special.structure_tags(row)
            self.assertEqual(len(result), 3)
            self.assertEqual(len(result[1][0]), len(row["atoms"]))
            self.assertEqual(special.Chem.GetAllowNontetrahedralChirality(), before)

    def test_optimizer_keeps_native_molecule_owner_alive(self):
        row = json.loads((INPUT / "forcefield_optimizers.jsonl").read_text().splitlines()[0])
        for _ in range(3):
            result = special.optimizer(row)
            self.assertTrue(result[0])
            self.assertEqual(len(result[1][1]), 3 * len(result[1][2][0][2]))
            self.assertEqual(len(result[4][0]), 2)

    def test_alignment_retains_all_14_calls(self):
        rows = [json.loads(line) for line in (INPUT / "molalign_focused.jsonl").read_text().splitlines()]
        self.assertEqual(sum(len(row["case"]["calls"]) for row in rows), 14)
        for row in rows:
            self.assertEqual(len(special.alignment(row["case"])), len(row["case"]["calls"]))


if __name__ == "__main__":
    unittest.main()
