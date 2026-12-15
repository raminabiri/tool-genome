#!/bin/bash
# Launches the Genomepipe web dashboard if it isn't already running, then
# opens it in the default browser. Meant to be double-clicked from a
# desktop icon -- see webapp/Genomepipe.desktop, which points here.
#
# Fully offline-capable: this only starts a LOCAL server (localhost:8501)
# and opens a browser tab to it -- no internet needed to view status,
# navigate stages, or browse results. Internet is only needed later, by
# you, if you actually use Get Genomes' "Download from a public database"
# option.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PORT=8501
URL="http://localhost:${PORT}"
LOG_FILE="/tmp/genomepipe_webapp.log"

cd "$REPO_ROOT"

if ! curl -s -o /dev/null "$URL"; then
    nohup "$HOME/genomepipe-venv/bin/python3" -m streamlit run "$REPO_ROOT/webapp/app.py" \
        --server.headless true --server.port "$PORT" > "$LOG_FILE" 2>&1 &
    disown

    # Real startup can take a few seconds -- wait for it rather than
    # opening the browser to a server that isn't answering yet.
    for _ in $(seq 1 30); do
        if curl -s -o /dev/null "$URL"; then
            break
        fi
        sleep 1
    done
fi

xdg-open "$URL" >/dev/null 2>&1 &
