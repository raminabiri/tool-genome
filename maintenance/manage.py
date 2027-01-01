"""Side-by-side dashboard installations for Linux. Never removes a release."""
import argparse
from datetime import datetime, timezone
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from maintenance.storage import ROOT, NAMES, attach, paths

REMOTE = "https://github.com/raminabiri/tool-genome.git"
CHANNEL = "release/publication-v2"
MODULES = ("streamlit", "streamlit_autorefresh", "psutil", "pandas", "sklearn", "docx",
           "Bio", "requests", "tqdm", "yaml")


def git(*args, root=ROOT):
    return subprocess.check_output(["git", "-C", str(root), *args], text=True, timeout=60).strip()


def check():
    local = git("rev-parse", "HEAD")
    line = git("ls-remote", "--exit-code", REMOTE, "refs/heads/"+CHANNEL)
    remote = line.split()[0]
    return {"installed": local, "channel": remote, "same_revision": local == remote}


def health(root=ROOT):
    errors = []
    for module in MODULES:
        if importlib.util.find_spec(module) is None:
            errors.append("Missing Python module: " + module)
    for name in ["VERSION", "webapp/app.py", ".streamlit/config.toml"]:
        if not (root / name).is_file():
            errors.append("Missing file: " + name)
    for name in NAMES:
        path = root / name
        if path.is_symlink() and not path.is_dir():
            errors.append("Disconnected: " + name)
    return errors


def snapshot(root, destination):
    destination.mkdir(parents=True, exist_ok=False, mode=0o700)
    shutil.copy2(root / ".streamlit/config.toml", destination / "config.toml")
    (destination / "storage.json").write_text(json.dumps(paths(root), indent=2))
    (destination / "VERSION").write_text((root / "VERSION").read_text())


def active(base, label):
    link = base / label
    if not link.is_symlink():
        return None
    path = link.resolve(strict=True)
    if path.parent != base / "releases" or not (path / ".ready").is_file():
        raise ValueError("Unrecognized release link: " + str(link))
    return path


def switch(base, target):
    previous = active(base, "current")
    if target is None or not (target / ".ready").is_file() or target.parent != base / "releases":
        raise ValueError("No ready release to activate")
    if target == previous:
        return
    for name in ("current", "previous"):
        if (base / name).exists() and not (base / name).is_symlink():
            raise ValueError("Reserved path already exists: " + name)
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        for name, release in (("previous", previous), ("current", target)):
            if release:
                link = Path(tmp) / name
                link.symlink_to(release, target_is_directory=True)
                link.replace(base / name)


def install(base, projects, databases):
    if ROOT == base or ROOT in base.parents:
        raise ValueError("Choose a destination outside the source checkout")
    old = active(base, "current")
    revision = git("rev-parse", "HEAD")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest = base / "releases" / (stamp + "-" + revision[:10])
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.parent.is_symlink():
        raise ValueError("The releases folder must be local to the installation")
    if old:
        snapshot(old, base / "backups" / stamp)
    settings = {}
    for name, requested in zip(NAMES, (projects, databases)):
        if old:
            current = (old / name).resolve()
            if requested and requested.expanduser().resolve() != current:
                raise ValueError("Use a new installation for different storage")
            settings[name] = current
        elif requested:
            settings[name] = requested.expanduser().resolve()
        else:
            settings[name] = base / "data" / name
            settings[name].mkdir(exist_ok=True, parents=True)
    subprocess.run(["git", "clone", "--quiet", "--no-checkout", "--no-hardlinks",
                    str(ROOT), str(dest)], check=True)
    git("checkout", "-q", "--detach", revision, root=dest)
    git("remote", "set-url", "origin", REMOTE, root=dest)
    attach(dest, **settings)
    if old:
        shutil.copy2(old / ".streamlit/config.toml", dest / ".streamlit/config.toml")
    python = dest / ".venv/bin/python"
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    def run(*cmd):
        subprocess.run(cmd, check=True, cwd=dest, env=env)
    run(sys.executable, "-m", "venv", ".venv")
    deps = ["-r", "requirements.txt", "-r", "webapp/requirements.txt"]
    if (dest / "maintenance/linux-py312.lock").is_file() and sys.version_info[:2] == (3,12) and sys.platform == "linux":
        deps = ["-r", "maintenance/linux-py312.lock"]
    run(python, "-m", "pip", "install", *deps)
    run(python, "-m", "pip", "check")
    run(python, "-m", "maintenance.manage", "doctor")
    run(python, "-m", "unittest", "maintenance.test_storage", "table_audit.test_audit")
    (dest / ".ready").write_text(revision)
    switch(base, dest)
    print("Active:", dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["install", "check", "doctor", "rollback", "backup", "clear-cache"])
    parser.add_argument("--base", type=Path, default=Path.home()/"Genomepipe-app")
    for name in NAMES:
        parser.add_argument("--"+name, type=Path)
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    base = args.base.expanduser().resolve()
    if args.action == "install":
        install(base, args.projects, args.databases)
    elif args.action == "check":
        print(json.dumps(check(), indent=2))
    elif args.action == "doctor":
        issues = health()
        print(json.dumps({"problems": issues, "storage": paths()}, indent=2))
        return int(bool(issues))
    elif args.action == "rollback":
        switch(base, active(base, "previous"))
    elif args.action == "backup":
        snapshot(active(base, "current") or ROOT, base / "backups" / str(datetime.now().timestamp()))
    else:
        root = active(base, "current") or ROOT
        for folder in ("webapp", "maintenance", "table_audit"):
            path = root / folder / "__pycache__"
            if path.is_dir() and not path.is_symlink() and path.resolve() == path:
                for item in path.glob("*.pyc"):
                    if item.is_file() and not item.is_symlink():
                        print(item)
                        if args.confirm:
                            item.unlink()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        sys.exit("Maintenance stopped: " + str(exc))
