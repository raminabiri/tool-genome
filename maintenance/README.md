# Dashboard release management

Test target: Linux x86-64, Python 3.12, Git and venv. In Windows use Ubuntu 24.04 in WSL2 with storage inside the Linux filesystem. On macOS the independent CSV audit runs in Python. Use a Linux VM for managed installations. The commands below start in a checkout of release/publication-v2. Use a filesystem supporting symlinks, Unix permissions and executable files. Never use sudo to run the manager.

On the home screen, choose Import previous project. Browse to the folder containing config/project.yaml. Confirm only trusted projects. Linking leaves data in place. Later writes affect the original project. Use Open existing project for registered folders.

## Install

Choose a new location outside the source tree. Installation uses the committed revision. Uncommitted changes are excluded.

    BASE="$HOME/Genomepipe-app"
    python3 -m maintenance.manage install --base "$BASE"
    (cd "$BASE/current" && .venv/bin/python -m streamlit run webapp/app.py)

Alternatively add --projects "/path/to/projects" --databases "/path/to/databases" on the first install. Use existing separate parent directories, not a single project. For evaluation use empty storage. Opening existing projects can cause the original dashboard to write caches. Preserve separate backups. The links preserve legacy relative paths. Absolute paths in older configurations are not rewritten.

## Check, update and revert

Stop the running app first. From the source checkout:

    python3 -m maintenance.manage check
    git status --short
    git fetch origin release/publication-v2
    git log --oneline HEAD..FETCH_HEAD

Review changes and proceed only with a clean checkout on the release branch.

    git merge --ff-only FETCH_HEAD
    python3 -m maintenance.manage install --base "$BASE"

An unsuccessful install leaves the active link unchanged. Each installation retains its environment and a full Git clone. Keep enough disk space. Never edit files in releases directly. To switch back:

    python3 -m maintenance.manage rollback --base "$BASE"

Restart using the same current command. Rollback changes code and environment only. Shared data is not reverted. Run a health check inside the installation:

    (cd "$BASE/current" && .venv/bin/python -m maintenance.manage doctor)
    python3 -m maintenance.manage backup --base "$BASE"
    python3 -m maintenance.manage clear-cache --base "$BASE"

Settings snapshots contain Streamlit config, storage locations and version only. Protect them as local data. Cache preview lists only .pyc files for the UI, audit and manager. Add --confirm only after reviewing the list. No project cache is removed.

## Verification

    .venv/bin/python -m unittest maintenance.test_storage maintenance.test_manage maintenance.test_dashboard table_audit.test_audit
    .venv/bin/python -m maintenance.benchmark

The lock file records the tested Python environment on Linux x86-64 with Python 3.12. It excludes third-party analysis executables and databases. This build is a release candidate. License selection, author approval, broader tests and archival deposit remain open.

## Choose tools and register downloads

Click a blue tool to select it. Click a green checkmarked tool to remove it. Save selection stores the list in config/dashboard-tools.json in the project. This is independent of Run Selected. A saved project list takes priority over the start-page draft. Use the draft button to switch. Open individual results under Tool details. Prerequisites are shown separately.

New project → Projects directory lists folders missing config/project.yaml. For files elsewhere use Local folder. Enter the organism, verify the project name, and choose Create project. The supported input extensions are .fa, .fna and .fasta, uncompressed. Use a separate folder per collection. A project folder containing input/genomes, input or genomes can receive its configuration in place under the projects directory. Flat directories keep inputs separate from a newly registered workspace. Loose files immediately under projects are linked as one group only after confirmation. Review the list before creating that group. Keep linked paths available. Registration does not launch a run or check biological contents.

## Local desktop and reporting

For a managed Ubuntu installation, run from the active release:

    cd "$HOME/Genomepipe-app/current"
    .venv/bin/python -m maintenance.desktop
    bash launch_webapp.sh

The installer backs up the previous Genomepipe desktop and application menu entries. The launcher uses the current managed version. It starts the loopback service on demand and opens http://genomepipe.localhost:8513/ in the default browser. The fallback URL is http://127.0.0.1:8513/. Closing a tab leaves the service running. Before switching releases, stop the service with `systemctl --user stop genomepipe-dashboard.service` when no work is active. Reopen the shortcut after the switch. For direct Git installs the launch script uses the checkout's own .venv. The managed desktop installer expects the default installation directory.

**Project review** reads saved summary files. Input counts refer to discovered files. The saved ID list, QC statuses and integrated table can have different modification dates. Timestamps and header-only checks flag items for inspection. Confirm every conclusion before publication. The offline HTML report contains expandable sections. The ZIP includes HTML, JSON and checksums. Draft and provenance attachments are opt-in and could contain local paths or private information.

**Plugin Manager** toggles report sections and defines count-only table reports. Export JSON definitions to reuse in another session. No uploaded program is executed. Database versions are reported only from available local VERSION or version.txt files. Recorded tool versions come from the manuscript inventory. Neither proves the specific database release used in a historical analysis.

**Table audit** accepts an upload or selection from the current project. The menu lists summary tables at the project root and within input and output to one directory below them. Per-assembly GCA/GCF filenames are excluded. The in-memory chooser limit is 50 MiB.

**Stage accounting** in output/logs/stage_usage.jsonl covers new runner invocations. CPU seconds include waited-for child processes. Memory is a sampled sum of process RSS, which can miss short peaks or count shared pages more than once. Project review groups successful returns by release. Do not infer differences in software performance across unequal workloads.

**Manuscript** stays stage 18 for compatibility and runs last in a selected batch. ML is optional and manual. Review existing ML reports before the draft. Selecting a draft does not train a model or incorporate model predictions automatically.
