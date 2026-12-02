"""Release-policy regressions; no publication or remote calls."""

import unittest
import importlib.util
from pathlib import Path
from types import SimpleNamespace

from publish_policy import check_versions

SPEC = importlib.util.spec_from_file_location(
    "package_wheels", Path(__file__).resolve().parents[1] / "conda/package_wheels.py",
)
wheels = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(wheels)


class PublishPolicyTests(unittest.TestCase):
    def test_dev_manual_and_tagged_publication(self):
        for number in (1, 4, 6):
            rust, python = f"0.6.0-dev.{number}", f"0.6.0.dev{number}"
            self.assertTrue(check_versions(rust, python, rust, "workflow_dispatch", "refs/heads/main", True))
            self.assertTrue(check_versions(rust, python, rust, "push", f"refs/tags/v{rust}", False))

    def test_manual_rc_publish_and_dry_run(self):
        for requested in (False, True):
            self.assertTrue(check_versions("0.5.0-rc.13", "0.5.0rc13", "0.5.0-rc.13", "workflow_dispatch", "refs/heads/main", requested))

    def test_manual_stable_build_but_not_publish(self):
        self.assertFalse(check_versions("0.5.0", "0.5.0", "0.5.0", "workflow_dispatch", "refs/heads/main", False))
        with self.assertRaisesRegex(ValueError, "RC-only"):
            check_versions("0.5.0", "0.5.0", "0.5.0", "workflow_dispatch", "refs/heads/main", True)

    def test_matching_tags_allow_stable_and_rc(self):
        self.assertFalse(check_versions("0.5.0", "0.5.0", "0.5.0", "push", "refs/tags/v0.5.0", False))
        self.assertTrue(check_versions("0.5.0-rc.13", "0.5.0rc13", "0.5.0-rc.13", "push", "refs/tags/v0.5.0-rc.13", False))

    def test_mismatched_versions_and_tags_fail(self):
        for python, wasm in (("0.5.0rc12", "0.5.0-rc.13"), ("0.5.0rc13", "0.5.0-rc.12")):
            with self.subTest(python=python, wasm=wasm), self.assertRaisesRegex(ValueError, "must match"):
                check_versions("0.5.0-rc.13", python, wasm, "workflow_dispatch", "", True)
        with self.assertRaisesRegex(ValueError, "Release tag"):
            check_versions("0.5.0", "0.5.0", "0.5.0", "push", "refs/tags/v0.4.0", False)

    def test_other_prerelease_versions_are_not_rc(self):
        with self.assertRaisesRegex(ValueError, "stable or RC"):
            check_versions("0.5.0-beta.1", "0.5.0b1", "0.5.0-beta.1", "workflow_dispatch", "", True)


class CondaWheelSelectionTests(unittest.TestCase):
    def test_new_pypi_platforms_preserve_existing_conda_targets(self):
        self.assertEqual(wheels.subdirs("manylinux_2_17_x86_64"), ["linux-64"])
        self.assertEqual(wheels.subdirs("manylinux2014_aarch64"), ["linux-aarch64"])
        self.assertEqual(wheels.subdirs("macosx_11_0_universal2"), ["osx-64", "osx-arm64"])
        self.assertEqual(wheels.subdirs("win_amd64"), ["win-64"])
        for platform in ("win_arm64", "musllinux_1_2_x86_64", "musllinux_1_2_aarch64"):
            self.assertEqual(wheels.subdirs(platform), [])
        with self.assertRaises(ValueError):
            wheels.subdirs("unrecognized_platform")

    def test_highest_compatible_abi_floor_wins_independent_of_order(self):
        low = SimpleNamespace(interpreter="cp39", abi="abi3")
        high = SimpleNamespace(interpreter="cp312", abi="abi3")
        self.assertIsNotNone(wheels.wheel_priority(low, 9))
        self.assertIsNone(wheels.wheel_priority(high, 11))
        for minor in (12, 13, 14):
            for tags in ((low, high), (high, low)):
                selected = max(tags, key=lambda tag: wheels.wheel_priority(tag, minor))
                self.assertIs(selected, high)


if __name__ == "__main__":
    unittest.main()
