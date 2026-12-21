use anyhow::Context;
use serde_json::Value;
use std::collections::BTreeMap;
use std::path::Path;

use crate::flow::{artifact_manifest::sha256_file, counting::StagingDir};

fn hashes(dir: &Path, files: &[&str]) -> anyhow::Result<BTreeMap<String, String>> {
    files
        .iter()
        .map(|name| Ok((name.to_string(), sha256_file(&dir.join(name))?)))
        .collect()
}

/// Publish a complete directory atomically. Reuse requires identical input settings
/// and output bytes, including when two workers finish the same request concurrently.
pub(super) fn publish(
    dest: &Path,
    request: &Value,
    files: &[&str],
    write: impl FnOnce(&Path) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let verify = || -> anyhow::Result<()> {
        let raw = std::fs::File::open(dest.join("run.json"))
            .with_context(|| format!("read saved manifest at {dest:?}"))?;
        let saved: Value = serde_json::from_reader(raw)?;
        anyhow::ensure!(
            &saved["request"] == request,
            "inputs or settings differ at {dest:?}"
        );
        anyhow::ensure!(
            saved["files"] == serde_json::to_value(hashes(dest, files)?)?,
            "output hashes differ at {dest:?}"
        );
        Ok(())
    };
    if dest.try_exists()? {
        return verify();
    }
    let stage = StagingDir::create(dest)?;
    write(stage.path())?;
    let record = serde_json::json!({"request":request, "files":hashes(stage.path(), files)?});
    std::fs::write(
        stage.path().join("run.json"),
        serde_json::to_vec_pretty(&record)?,
    )?;
    match std::fs::rename(stage.path(), dest) {
        Ok(()) => Ok(()),
        Err(_) if dest.try_exists()? => verify(),
        Err(e) => Err(e).with_context(|| format!("publish outputs to {dest:?}")),
    }
}
