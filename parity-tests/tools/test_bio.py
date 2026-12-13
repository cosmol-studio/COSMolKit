import gzip
import hashlib
import io
import itertools
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import bio
import ccd_snapshot


class BioTests(unittest.TestCase):
    def test_ccd_snapshot_preserves_blocks_and_recovers_from_local_archive(self):
        blocks = [b"data_A\n_tag\n;first\ndata_not_a_header\n;\n#\n", b"data_B\n#\n"]
        source = b"".join(blocks)
        archive = gzip.compress(source)
        encoded = b"".join(
            json.dumps(dict(id=name, block=name, text=block.decode()), separators=(",", ":")).encode() + b"\n"
            for name, block in zip(("A", "B"), blocks, strict=True)
        )
        pin = dict(urls=["first", "second"], archive_bytes=len(archive), records=2,
                   archive_sha256=hashlib.sha256(archive).hexdigest(),
                   cif_sha256=hashlib.sha256(source).hexdigest(),
                   jsonl_sha256=hashlib.sha256(encoded).hexdigest())
        with tempfile.TemporaryDirectory() as folder, patch.object(ccd_snapshot, "urlopen") as get:
            directory = Path(folder)
            get.side_effect = [io.BytesIO(b"truncated"), io.BytesIO(archive)]
            ccd_snapshot.prepare(directory, pin)
            self.assertEqual(get.call_count, 2)
            output = directory / "components.jsonl"
            self.assertEqual(output.read_bytes(), encoded)
            with self.assertRaisesRegex(ValueError, "count"):
                ccd_snapshot.prepare(directory, dict(pin, records=3))
            self.assertEqual(output.read_bytes(), encoded)
            output.write_bytes(b"partial")
            ccd_snapshot.prepare(directory, pin)
            self.assertEqual(output.read_bytes(), encoded)
            self.assertEqual(get.call_count, 2)

    def test_complete_inputs_and_pdb_switches(self):
        rows = (Path(__file__).parents[1] / "testdata/bio/small.jsonl").read_text().splitlines()
        names = ("ter_records", "numbered_ter", "ter_ignores_type", "preserve_serial", "end_record")
        count = 0
        for row in rows:
            structure = bio.parse(row)
            for flags in itertools.product((False, True), repeat=5):
                profile = dict(zip(names, flags), gemmi_version=bio.GEMMI)
                result = bio.pdb(structure, profile)
                self.assertIn(b"ATOM", result)
                self.assertEqual(result.endswith(b"END                                                                             \n"), profile["end_record"])
                count += 1
        self.assertEqual(count, 64)


if __name__ == "__main__":
    unittest.main()
