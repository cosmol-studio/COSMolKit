"""Check coverage-stage shell syntax and the shared instrumentation boundary."""

from pathlib import Path
import os
import subprocess
import tomllib
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]


def shell_steps(workflow="coverage.yml"):
    # This workflow's literal run blocks have fixed YAML indentation. Do not
    # execute expressions or provision dependencies to inspect shell syntax.
    steps = {}
    name = None
    script = None
    for line in (ROOT / ".github/workflows" / workflow).read_text().splitlines():
        if script is not None and line and not line.startswith("                  "):
            steps[name] = "\n".join(script) + "\n"
            script = None
        if line.startswith("            - name: "):
            name = line.removeprefix("            - name: ")
        elif line == "              run: |":
            script = []
        elif script is not None:
            script.append(line[18:] if line else "")
    if script is not None:
        steps[name] = "\n".join(script) + "\n"
    return steps


class CoverageWorkflowTests(unittest.TestCase):
    def test_core_has_no_runtime_features_or_forwarders(self):
        core = tomllib.loads((ROOT / "crates/cosmolkit-core/Cargo.toml").read_text())
        self.assertEqual(core["features"], {"ctrl-c": []})
        facade = tomllib.loads((ROOT / "crates/cosmolkit/Cargo.toml").read_text())
        self.assertEqual(
            facade["features"]["op-contracts-strict"],
            ["runtime-invariants", "op-contracts"],
        )
        for feature_values in facade["features"].values():
            self.assertFalse(any("cosmolkit-core" in value and "/op-contracts" in value for value in feature_values))

    def test_feature_matrix_uses_declared_leaf_capabilities_and_user_bundles(self):
        workflow = (ROOT / ".github/workflows/features.yml").read_text()
        self.assertIn("cargo test -p cosmolkit --no-default-features --features op-contracts-strict", workflow)
        self.assertIn("cargo test -p cosmolkit --no-default-features --features core,op-contracts-strict --test feature_selection", workflow)
        self.assertNotIn("--profile dev-test", workflow)
        self.assertIn('CARGO_PROFILE_DEV_DEBUG: "0"', workflow)
        self.assertIn('CARGO_PROFILE_TEST_DEBUG: "0"', workflow)
        manual = workflow.split("            EXTRA_FEATURE_CHECKS: >-\n", 1)[1].split("\n\n", 1)[0].split()
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "environment"
            result = subprocess.run(
                ["bash", "-euo", "pipefail"],
                input=shell_steps("features.yml")["Select feature checks"],
                cwd=ROOT, text=True, capture_output=True,
                env={**os.environ, "GITHUB_ENV": str(output), "EXTRA_FEATURE_CHECKS": " ".join(manual)},
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            selected = output.read_text().removeprefix("FEATURE_CHECKS=").split()
        self.assertEqual(workflow.count("for feature in $FEATURE_CHECKS"), 2)
        wasm = workflow.split("            - name: Check WASM leaf and composed features\n", 1)[1].split("            - name:", 1)[0]
        self.assertIn("for feature in $FEATURE_CHECKS", wasm)
        self.assertIn("cargo check --locked --manifest-path wasm/Cargo.toml", wasm)
        self.assertIn("--target wasm32-unknown-unknown", wasm)
        self.assertIn("--no-default-features", wasm)
        self.assertIn('--features "$feature"', wasm)
        self.assertLess(workflow.index("- name: Check leaf and composed features"), workflow.index("- name: Check WASM leaf and composed features"))
        features = tomllib.loads((ROOT / "crates/cosmolkit/Cargo.toml").read_text())["features"]
        self.assertEqual(len(selected), len(set(selected)))
        controls = {"default", "ctrl-c", "runtime-invariants", "op-contracts", "op-contracts-strict"}
        singles = {value for value in selected if "," not in value}
        self.assertEqual(singles, features.keys() - controls)
        self.assertTrue({name for name in features if name.startswith("cap-")} <= singles)
        self.assertTrue(set(features["full"]) <= singles)
        self.assertTrue(set(manual) <= set(selected))
        for combination in selected:
            self.assertTrue(set(combination.split(",")) <= features.keys(), combination)

    def test_instrumented_build_and_profile_directories_agree_before_show_env(self):
        text = (ROOT / ".github/workflows/coverage.yml").read_text()
        rust_job = text.split("    rust-coverage:\n", 1)[1]
        env = rust_job.split("        env:\n", 1)[1].split("        steps:\n", 1)[0]
        values = {}
        for line in env.splitlines():
            if line.strip() and not line.strip().startswith("#"):
                key, value = line.strip().split(":", 1)
                values[key] = value.strip()
        self.assertEqual(values["CARGO_TARGET_DIR"], values["CARGO_LLVM_COV_TARGET_DIR"])
        self.assertEqual(values["CARGO_TARGET_DIR"], "target/coverage-build")
        self.assertEqual(values["RUSTFLAGS"], '"-C link-dead-code"')

    def test_every_multiline_shell_step_parses(self):
        for workflow in ("coverage.yml", "features.yml"):
            steps = shell_steps(workflow)
            self.assertGreaterEqual(len(steps), 7 if workflow == "coverage.yml" else 5)
            for name, script in steps.items():
                with self.subTest(workflow=workflow, step=name):
                    result = subprocess.run(["bash", "-n"], input=script, text=True, capture_output=True)
                    self.assertEqual(result.returncode, 0, result.stderr)

    def test_build_regressions_preparation_and_corpus_share_instrumentation(self):
        steps = shell_steps()
        stages = {
            "Build libraries before fetching third-party test sources": "cargo build",
            "Run all default crate regression suites with coverage": "cargo test",
            "Prepare and validate small-corpus reference values": "cargo build",
            "Run small-corpus parity with coverage": "cargo test",
        }
        for name, command in stages.items():
            with self.subTest(step=name):
                script = steps[name]
                self.assertEqual(script.count("cargo llvm-cov show-env --sh"), 1)
                self.assertIn('eval "$coverage_env"', script)
                self.assertLess(script.index('export CARGO_TARGET_DIR="$CARGO_LLVM_COV_TARGET_DIR"'), script.index(command))
                self.assertIn("--profile dev-test", script)
                self.assertNotIn("--release", script)
                self.assertIn("cosmolkit/op-contracts-strict", script)
                self.assertNotIn("--no-clean", script)
                self.assertNotIn("--no-report", script)
        self.assertNotIn("--test reference_parity", steps["Run all default crate regression suites with coverage"])
        parity = steps["Run small-corpus parity with coverage"]
        self.assertIn("cargo test -p cosmolkit-parity-tests ", parity)
        self.assertIn("--test corpus --no-fail-fast", parity)
        self.assertNotIn("--test special_regression", parity)
        self.assertIn('-- --corpus smiles_small --threads "$(nproc)"', parity)
        self.assertIn('--suite "${{ steps.prepare.outputs.suites }}"', parity)
        prepare = steps["Prepare and validate small-corpus reference values"]
        self.assertIn('$CARGO_TARGET_DIR/dev-test/cosmolkit-parity-tests', prepare)
        self.assertIn('--corpus smiles_small --threads "$(nproc)"', prepare)
        self.assertIn('awk \'$2 != "bio" && $2 != "special" {print $2}\'', prepare)
        self.assertIn('echo "suites=$suites" >> "$GITHUB_OUTPUT"', prepare)
        self.assertIn("^[a-z0-9_]+: prepare ", prepare)
        for command in (prepare, parity):
            self.assertNotIn("smiles_5000", command)
            self.assertNotIn("bio_small", command)
            self.assertNotIn("--special", command)
        corpus = (ROOT / "parity-tests/testdata/corpora/smiles_small.smi").read_text()
        self.assertEqual(sum(bool(line.strip()) and not line.lstrip().startswith("#") for line in corpus.splitlines()), 152)
        self.assertNotIn(" preflight ", prepare)
        self.assertNotIn('$CARGO_TARGET_DIR/release/', prepare)

    def test_workspace_and_workflow_use_only_the_current_runner(self):
        workspace = tomllib.loads((ROOT / "Cargo.toml").read_text())["workspace"]
        self.assertIn("parity-tests", workspace["members"])
        self.assertNotIn("parity-tests_fixed", workspace["members"])
        self.assertNotIn("parity-tests_fixed", workspace["exclude"])
        lock = tomllib.loads((ROOT / "Cargo.lock").read_text())
        packages = {package["name"] for package in lock["package"]}
        self.assertIn("cosmolkit-parity-tests", packages)
        self.assertNotIn("cosmolkit-parity-tests-fixed", packages)
        workflow = (ROOT / ".github/workflows/coverage.yml").read_text()
        self.assertNotIn("parity-tests_fixed", workflow)
        self.assertNotIn("cosmolkit-parity-tests-fixed", workflow)
        self.assertNotIn("PARITY_DATA", workflow)
        self.assertNotIn("PARITY_CORPUS", workflow)
        self.assertEqual(workflow.count("path: parity-tests/expected/v1"), 2)
        self.assertIn("parity-tests/reports/**/*.json", workflow)
        self.assertIn("parity-tests/reports/**/*.jsonl", workflow)
        development = (ROOT / "dev/README.md").read_text()
        self.assertIn("--exclude cosmolkit-parity-tests ", development)
        self.assertNotIn("--exclude cosmolkit-parity-tests-fixed", development)

    def test_report_is_separate_and_test_failures_remain_failures(self):
        steps = shell_steps()
        build = steps["Build libraries before fetching third-party test sources"]
        self.assertIn("cargo llvm-cov clean --workspace\n", build)
        self.assertNotIn("--profraw-only", build)
        self.assertIn('cargo clean "${packages[@]}" --profile dev-test', build)
        self.assertLess(build.index('export CARGO_TARGET_DIR='), build.index('cargo clean '))
        self.assertIn("cargo llvm-cov report", steps["Generate coverage reports"])
        self.assertIn("--profile dev-test", steps["Generate coverage reports"])
        self.assertIn('exit "$status"', steps["Run all default crate regression suites with coverage"])
        self.assertIn("set -euo pipefail", steps["Run small-corpus parity with coverage"])
        self.assertIn("run: exit 1", (ROOT / ".github/workflows/coverage.yml").read_text())

    def test_development_tests_and_distribution_have_separate_profiles(self):
        profiles = tomllib.loads((ROOT / "Cargo.toml").read_text())["profile"]
        self.assertEqual(profiles["release"]["opt-level"], 3)
        self.assertEqual(profiles["release"]["lto"], "fat")
        self.assertEqual(profiles["release"]["codegen-units"], 1)
        self.assertEqual(profiles["dev-test"]["inherits"], "release")
        self.assertEqual(profiles["dev-test"]["lto"], "off")
        self.assertEqual(profiles["dev-test"]["codegen-units"], 16)
        workflow = (ROOT / ".github/workflows/publish.yml").read_text()
        self.assertIn('wasm-pack build wasm --release --target web', workflow)
        wasm_profiles = tomllib.loads((ROOT / "wasm/Cargo.toml").read_text())["profile"]
        for setting in ("opt-level", "lto", "codegen-units"):
            self.assertEqual(wasm_profiles["release"][setting], profiles["release"][setting])
        self.assertNotIn("--profile dist", workflow)
        self.assertNotIn("--profile dev-test", workflow)

    def test_each_wheel_build_uses_release_and_the_inherited_sccache_wrapper(self):
        workflow = (ROOT / ".github/workflows/publish.yml").read_text()
        wheel_steps = workflow.split("    build-wheels:\n", 1)[1].split("    build-sdist:\n", 1)[0]
        builds = wheel_steps.split("uses: PyO3/maturin-action@v1")[1:]
        self.assertTrue(builds)
        for build in builds:
            with self.subTest(step=build.split("args:", 1)[0]):
                self.assertIn("sccache: ${{ !endsWith(matrix.target, '-musl') }}", build.split("args:", 1)[0])
                self.assertIn("--release", build.split("args:", 1)[1])


if __name__ == "__main__":
    unittest.main()
