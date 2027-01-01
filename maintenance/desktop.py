"""Install a user-level Linux launcher. Keep managed paths stable across upgrades."""
from datetime import datetime
from pathlib import Path
import shutil
import subprocess


def install():
    base = Path.home() / "Genomepipe-app"
    root = base / "current"
    launcher = root / "launch_webapp.sh"
    icon = root / "webapp/assets/icon.png"
    if not all(p.is_file() for p in (launcher, icon, root / ".venv/bin/python")):
        raise SystemExit("Managed installation missing")
    desk = Path(subprocess.check_output(["xdg-user-dir", "DESKTOP"], text=True).strip())
    if not desk.is_absolute() or not desk.is_dir() or desk == Path.home():
        raise SystemExit("No active desktop directory")
    backup = base / "backups" / ("desktop-" + datetime.now().strftime("%Y%m%d-%H%M%S-%f"))
    backup.mkdir(parents=True)
    for i, folder in enumerate((desk, Path.home()/".local/share/applications")):
        folder.mkdir(parents=True, exist_ok=True)
        dest = folder/"Genomepipe.desktop"
        if dest.is_symlink():
            raise SystemExit(f"Refusing to replace a symbolic link: {dest}")
        if dest.exists():
            shutil.copy2(dest, backup/f"{i}-Genomepipe.desktop")
        dest.write_text(f"""[Desktop Entry]
Type=Application
Name=Genomepipe
Comment=Open the local Genomepipe dashboard
Exec=/bin/bash "{launcher}"
Icon={icon}
Terminal=false
Categories=Science;Biology;
StartupNotify=false
""", encoding="utf8")
        dest.chmod(0o755)
        if folder == desk:
            gio = "/usr/bin/gio" if Path("/usr/bin/gio").is_file() else shutil.which("gio")
            if not gio or subprocess.run([gio,"set",str(dest),"metadata::trusted","true"]).returncode:
                print("Right-click the desktop shortcut and choose Allow Launching.")
    print("Previous launchers:", backup)


if __name__ == "__main__":
    install()
