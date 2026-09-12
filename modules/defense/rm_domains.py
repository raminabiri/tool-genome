"""Curated Pfam domain list for HMM-based Restriction-Modification (R-M)
system detection, Genomepipe Phase 7.5.

Every name below was verified against the real Pfam-A database (via
hmmfetch + reading each model's actual DESC field). One plausible-looking
candidate, "TP_methylase", was excluded after checking -- its real DESC
is "Tetrapyrrole (Corrin/Porphyrin) Methylases", a heme/vitamin-B12
biosynthesis enzyme with nothing to do with DNA restriction-modification;
it only matched a naive "methylase" name search.

Known limitation, worth stating plainly: restriction ENDONUCLEASES
(the "R" side) are famously poorly conserved at the sequence/domain level
even between enzymes with the same recognition specificity -- REBASE
itself is built on curated BLAST against known sequences rather than a
handful of Pfam domains, precisely because of this. Real REBASE BLAST
integration was attempted here but blocked by the reference FTP server
being unreachable for bulk transfer from this environment (HEAD requests
succeeded, GET/download attempts consistently timed out or failed with a
network error -- see commit history). This Pfam-based layer therefore
detects methyltransferases (the "M" side, much better conserved) and the
specificity/restriction domains that do have recognizable Pfam families
(Type I HsdM/HsdS/HsdR) reliably; it will under-detect Type II
restriction endonucleases specifically. This is a real, documented
sensitivity gap, not a bug -- revisit if REBASE access becomes available.
"""

from __future__ import annotations

RM_PFAM_DOMAINS: tuple[str, ...] = (
    "DNA_methylase",   # C-5 cytosine-specific DNA methylase (M)
    "HsdM_N",          # Type I R-M, M subunit N-terminal
    "Methylase_S",     # Type I R-M, S (specificity) subunit
    "HSDR_N_2",        # Type I R-M, R (restriction) subunit N-terminal
    "Eco57I",          # Type IIG R-M methylase
    "M_Eco57I_C",      # Type II methyltransferase, C-terminal
)

# Coarse mechanism grouping, for the same reason CRISPR-Cas hits are
# grouped by type: several of these domains are fragments of the same
# multi-subunit Type I system rather than independent gene families.
RM_MECHANISM_DOMAINS: dict[str, tuple[str, ...]] = {
    "type_I": ("HsdM_N", "Methylase_S", "HSDR_N_2"),
    "type_II": ("Eco57I", "M_Eco57I_C", "DNA_methylase"),
}


def rm_mechanisms_for_domains(domain_names: frozenset[str]) -> tuple[str, ...]:
    return tuple(
        mechanism
        for mechanism, domains in RM_MECHANISM_DOMAINS.items()
        if domain_names & set(domains)
    )
