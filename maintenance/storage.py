"""Keep the historical projects/ and databases/ interface, without moving files."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NAMES = ("projects", "databases")


def paths(root=ROOT):
    return {name: str((root / name).resolve()) for name in NAMES}


def attach(root, **targets):
    root = root.resolve()
    final = {k: Path(v).expanduser().resolve() if v else (root / k).resolve()
             for k, v in targets.items()}
    if set(final) != set(NAMES):
        raise ValueError("Expected project and database paths")
    a, b = final.values()
    if a == b or a in b.parents or b in a.parents:
        raise ValueError("Choose separate storage directories")
    pending = []
    for name, target in final.items():
        link = root / name
        if not targets[name]:
            continue
        if not target.is_dir() or root == target or root in target.parents or target in root.parents:
            raise ValueError(f"Choose an existing independent folder for {name}")
        if link.is_symlink() and link.resolve() == target:
            continue
        if link.is_symlink() or link.exists():
            raise FileExistsError(f"Keeping {link}. Use a fresh installation.")
        pending.append((link, target))
    created = []
    try:
        for link, target in pending:
            link.symlink_to(target, target_is_directory=True)
            created.append((link, target))
    except OSError:
        for link, target in created:
            if link.is_symlink() and link.readlink() == target:
                link.unlink()
        raise
    return paths(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in NAMES:
        parser.add_argument("--" + name)
    print(json.dumps(attach(ROOT, **vars(parser.parse_args())), indent=2))
