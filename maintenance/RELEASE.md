# Genomepipe 2.0.0-rc.2 evaluation record

| Candidate | Scope | Local result |
|---|---|---|
| Storage | Existing paths, conflicts, repeated attachment and CSV checks | 6 passed |
| Dashboard | Empty workspace, history and file confirmation | 3 passed |
| Maintenance | Release switching and settings backup | 2 passed |
| Documentation | All three groups rerun in a fresh Linux Python 3.12 environment | 11 passed |

The four release branches are cumulative. All five remote branch tips inspected at the baseline were ancestors of ebc75d8. No branch was force-updated. The initial storage and dashboard branches are development milestones. Use release/publication-v2 for evaluation.

The synthetic benchmark launches five independent CSV audit processes with 10,000 inventory rows each. Timing includes interpreter startup, parsing, input checksums and report writing. See benchmark-linux.json. Host load, hardware and filesystem caching can influence these observations. These timings cannot be extrapolated to genome analysis.

Before a stable release, validate the previous scientific results in the original environment, review the dependency and license inventory, test upgrades on representative installations, confirm author metadata and choose a license. Reserve the archive identifier only after approval. The local manuscript is excluded.
