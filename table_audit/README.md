# Standalone table audit

Requires Python 3.11+ with no third-party packages. Run from this folder.

    python3 audit.py inventory.csv report --key item --consistent color
    cd .. && python3 -B -m unittest table_audit.test_audit

Use a new directory for each report. Accepts UTF-8 CSV or .tsv with a header.
The optional key identifies repeated entries. Repeat --consistent for fields
expected to agree within a key. Missing keys and missing comparison values
do not establish conflicts. Exact duplicates use parsed cells before trimming.
Other checks trim whitespace and recognize the missing tokens in audit.json
without regard to case. Review these assumptions before quoting summary.md.
The JSON records input and script hashes, options, Python version and audit
duration. It cannot establish upstream provenance or clinical validity.
Memory grows with distinct rows and keys. No pipeline integration is required.
