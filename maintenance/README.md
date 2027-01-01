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
