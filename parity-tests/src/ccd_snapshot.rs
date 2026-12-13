//! Explicit annual wwPDB input. Ordinary BIO runs keep their bundled fixtures.
use crate::{
    Result, bio,
    cli::{Command, Options},
    storage::{Identity, hex},
};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{Read, Write},
    path::{Path, PathBuf},
    process::{Command as Process, Stdio},
};

const NAME: &str = "ccd_20260101";
const PIN: &str = include_str!("../testdata/bio/ccd_20260101.json");

pub fn resolve(root: &Path, options: &Options, tasks: &mut Vec<&str>) -> Result<Option<PathBuf>> {
    if options.corpus != Path::new(NAME) {
        return Ok(None);
    }
    if !options.tasks.is_empty() && tasks.iter().any(|task| !bio::is_ccd(task)) {
        return Err(format!("--corpus {NAME} accepts only CCD dictionary tasks").into());
    }
    tasks.retain(|task| bio::is_ccd(task));
    if tasks.is_empty() {
        return Err(format!("no CCD dictionary tasks selected for {NAME}").into());
    }
    input(root, &options.command).map(Some)
}

fn checksum(path: &Path) -> Result<String> {
    let mut hash = Sha256::new();
    let mut file = File::open(path)?;
    let mut buffer = [0; 65536];
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hash.update(&buffer[..n]);
    }
    Ok(hex(&hash.finalize()))
}

fn input(root: &Path, command: &Command) -> Result<PathBuf> {
    let dir = root.join("cache").join(NAME);
    let path = dir.join("components.jsonl");
    let pin: serde_json::Value = serde_json::from_str(PIN)?;
    // Check the whole shard even for --offset/--limit. The runner separately
    // hashes the selected rows for the existing reference cache.
    if path.is_file() && pin["jsonl_sha256"] == checksum(&path)? {
        return Ok(path);
    }
    if *command != Command::Prepare {
        return Err(format!("missing or corrupt {NAME} input, run prepare --corpus {NAME}").into());
    }
    let mut process = Process::new(root.parent().unwrap().join(".venv/bin/python"))
        .arg(root.join("tools/ccd_snapshot.py"))
        .arg(dir)
        .stdin(Stdio::piped())
        .spawn()?;
    process.stdin.take().unwrap().write_all(PIN.as_bytes())?;
    if !process.wait()?.success() || pin["jsonl_sha256"] != checksum(&path)? {
        return Err(format!("failed to prepare verified {NAME} input").into());
    }
    Ok(path)
}

/// Bind this external corpus run to the existing reference manifests and reports.
pub fn record_run<'a>(
    root: &Path,
    reports: &Path,
    options: &Options,
    tasks: impl Iterator<Item = (&'a Identity, &'a Path)>,
) -> Result<()> {
    let mut results = Vec::new();
    for (identity, folder) in tasks {
        results.push(json!({
            "identity": identity,
            "reference_manifest_sha256": checksum(&folder.join("manifest.json"))?,
            "summary_sha256": checksum(&reports.join(format!("{}.summary.json", identity.task)))?,
            "report_sha256": checksum(&reports.join(format!("{}.jsonl", identity.task)))?,
        }));
    }
    let git = |args: &[&str]| {
        Process::new("git")
            .arg("--no-optional-locks")
            .args(args)
            .current_dir(root)
            .output()
            .ok()
            .filter(|p| p.status.success())
            .map(|p| p.stdout)
    };
    let pin: serde_json::Value = serde_json::from_str(PIN)?;
    let receipt = json!({
        "corpus": pin, "offset": options.offset, "limit": options.limit,
        "git_head": git(&["rev-parse", "HEAD"]).map(|s| String::from_utf8_lossy(&s).trim().to_owned()),
        "tracked_diff_sha256": git(&["diff", "--binary", "HEAD"]).map(|s| hex(&Sha256::digest(s))),
        "runner_sha256": checksum(&std::env::current_exe()?)?,
        "snapshot_tool_sha256": checksum(&root.join("tools/ccd_snapshot.py"))?,
        "reference_lock_sha256": checksum(&root.join("../uv.lock"))?,
        "tasks": results,
    });
    serde_json::to_writer_pretty(File::create(reports.join("manifest.json"))?, &receipt)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{cli, tasks};

    #[test]
    fn snapshot_selects_only_dictionary_tasks_and_compare_stays_offline() {
        let dir = tempfile::tempdir().unwrap();
        let options = Options::parse(["--corpus".to_owned(), NAME.to_owned()]).unwrap();
        let registered = tasks::available();
        let mut tasks = cli::select(&registered, &options).unwrap();
        let error = resolve(dir.path(), &options, &mut tasks).unwrap_err();
        assert!(error.to_string().contains("run prepare"));
        assert_eq!(
            tasks,
            [
                "ccd_entry",
                "ccd_component",
                "ccd_molecule",
                "ccd_molecule_sanitized"
            ]
        );
        assert!(!dir.path().join("cache").exists());

        let mixed = Options::parse(
            ["prepare", "--corpus", NAME, "--task", "ccd_cases,ccd_entry"].map(String::from),
        )
        .unwrap();
        let mut tasks = cli::select(&registered, &mixed).unwrap();
        assert!(
            resolve(dir.path(), &mixed, &mut tasks)
                .unwrap_err()
                .to_string()
                .contains("only CCD")
        );
        assert!(!dir.path().join("cache").exists());
    }
}
