# Genomepipe web dashboard -- Stage 1 of 3

A local, single-user, read-only dashboard: a password gate, live
progress for whichever project's `run_full_pipeline_phased.py` is
currently running (parsed from its real log file), and a browser for
the real TSV outputs already written to `output/`.

It does **not** start or control pipeline runs -- it only reads state
already on disk, so it is always safe to run alongside an in-progress
run without any risk of interfering with it.

## Run it

```bash
.venv/bin/python3 -m pip install -r webapp/requirements.txt   # once
.venv/bin/streamlit run webapp/app.py
```

Open the URL it prints (usually `http://localhost:8501`).

## Password

Generated automatically on first run into `webapp/password.txt` (not
committed -- gitignored) and printed on the login page. Delete that
file to get a fresh random password, or edit it directly to set your
own.

## The three stages (as discussed, in order)

1. **This app** -- Streamlit, local-only, minimal effort, functional now.
2. Replace this UI with a fully custom-designed frontend, keeping the
   same underlying real data sources (the log file, `output/*.tsv`) and
   adding real run-triggering (not just monitoring) once useful.
3. Package as deployable, web-hosted software (its own decision point:
   still single-user, or opened up to others -- changes what real
   authentication/hosting is required).
