#!/usr/bin/env bash
# Start the active local version once, then open a browser on each click.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
cd "$root"
python="$root/.venv/bin/python"
port=8513
url="http://genomepipe.localhost:$port/"
state="${XDG_STATE_HOME:-$HOME/.local/state}/genomepipe"
mkdir -p "$state"
exec 9>"$state/launch.lock"
flock -w 45 9
fail() {
    printf '%s\n' "$*" >&2
    if command -v notify-send >/dev/null; then notify-send Genomepipe "$*" || true; fi
    exit 1
}
[[ -x "$python" ]] || fail "Missing .venv. Complete the dashboard installation first."
healthy() {
    [[ "$(curl --noproxy '*' -fsS --max-time 2 "http://127.0.0.1:$port/_stcore/health" 2>/dev/null)" == ok ]]
}
if ! healthy; then
    cmd=("$python" -m streamlit run webapp/app.py --server.address 127.0.0.1 --server.port "$port" --server.headless true --browser.gatherUsageStats false)
    if command -v systemd-run >/dev/null && systemctl --user show-environment >/dev/null 2>&1; then
        if ! systemctl --user is-active --quiet genomepipe-dashboard.service; then
            systemd-run --user --quiet --collect --unit=genomepipe-dashboard --working-directory="$root" "${cmd[@]}" ||
                fail "Could not start Genomepipe. Check journalctl --user -u genomepipe-dashboard."
        fi
    else
        nohup "${cmd[@]}" 9>&- </dev/null >>"$state/dashboard.log" 2>&1 &
    fi
    for ((n=0; n<60; n++)); do
        healthy && break
        sleep .5
    done
    healthy || fail "Dashboard unavailable. Check port $port and the dashboard logs."
fi
exec 9>&-
echo "$url"
if [[ "${1:-}" != "--no-browser" ]]; then
    xdg-open "$url" || fail "Open $url in your browser."
fi
