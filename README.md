# Genomepipe

**2.0.0-rc.7 · Evaluation build** · [Installation, updates, storage and rollback](maintenance/README.md) · [Changes](CHANGELOG.md)

[Persian documentation](README.fa.md)
[Local dashboard](http://genomepipe.localhost:8513/) · [Desktop, Project review and report plugins](maintenance/README.md#local-desktop-and-reporting)


## Download and install Genomepipe

[Linux](#linux) · [Windows](#windows) · [macOS](#macos) · [Automatic project YAML](#project-yaml)

Use the **release/publication-v2** branch for this dashboard. The commands install the dashboard and Table Audit. External tools and databases for individual analyses have separate requirements. The tested platform is Linux x86-64 with Python 3.12. Keep an existing installation and its data intact by choosing a new destination.

### Linux

Open Terminal in Ubuntu 24.04. Run the following commands in order. Change DEST if desired and use the same path when restarting. Keep the quotes for paths containing spaces. Stop if a command fails.

~~~bash
sudo apt update
sudo apt install -y git python3 python3-venv fonts-liberation2
DEST="$HOME/Genomepipe"
git clone --single-branch --branch release/publication-v2 https://github.com/raminabiri/tool-genome.git "$DEST"
cd "$DEST"
python3 -m venv .venv
.venv/bin/python -m pip install -r maintenance/linux-py312.lock
.venv/bin/python -m pip check
.venv/bin/python -m maintenance.manage doctor
.venv/bin/python -m streamlit run webapp/app.py --server.address 127.0.0.1 --server.port 8513
~~~

Visit [the dashboard](http://127.0.0.1:8513) in a browser on the same machine. The health check should show an empty problems list. If the port is busy, use 8514 in both the command and URL. Stop the server with Ctrl+C. To reopen it later, run only these two lines.

~~~bash
cd "$HOME/Genomepipe"
.venv/bin/python -m streamlit run webapp/app.py --server.address 127.0.0.1 --server.port 8513
~~~

For an existing managed installation, replace the first line with `cd "$HOME/Genomepipe-app/current"`. See [updates and rollback](maintenance/README.md) before updating a managed release.

### Windows

1. On Windows 11 open PowerShell as administrator. Check the distribution name with [Microsoft’s WSL guide](https://learn.microsoft.com/en-us/windows/wsl/install) and the first command below. If Ubuntu 24.04 is already installed, skip installation.

~~~powershell
wsl --list --online
wsl --install -d Ubuntu-24.04
~~~

2. Restart if requested. In PowerShell check that the VERSION column shows 2, then enter Ubuntu. Create your Linux username and password on first launch.

~~~powershell
wsl --list --verbose
wsl -d Ubuntu-24.04
~~~

3. Inside the Ubuntu terminal, run the entire [Linux installation block](#linux) starting with sudo apt update. Use the Linux home directory for the checkout. Open http://127.0.0.1:8513 in your Windows browser. Windows files on D: are usually available under `/mnt/d` in the folder picker.

### macOS

**Dashboard in Ubuntu.** Install [UTM](https://mac.getutm.app/) and download an [Ubuntu desktop image](https://ubuntu.com/download/desktop). Use an x86-64 Ubuntu 24.04 guest to match the tested dependencies. Intel Macs can virtualize it. On Apple Silicon choose x86-64 emulation for this image, which is slower. Native ARM guest dependencies have not been verified.

1. Create a Linux VM, select the ISO as boot media, allocate disk space for your installation and data, and start the installer. Follow the [UTM Ubuntu walkthrough](https://docs.getutm.app/guides/ubuntu/) for the VM controls.
2. Complete Ubuntu setup, eject the ISO and restart the guest.
3. Open Terminal inside Ubuntu and run the [Linux installation block](#linux). Open http://127.0.0.1:8513 **inside Ubuntu**. Files must be accessible in the guest.

**Native macOS download and standalone Table Audit.** Install [Python 3.12](https://www.python.org/downloads/macos/) and Git. If Git is missing, run `xcode-select --install` in Terminal and finish the installer. Run the following in a fresh directory. Use a new output name on repeat runs.

~~~bash
DEST="$HOME/Genomepipe"
git clone --single-branch --branch release/publication-v2 https://github.com/raminabiri/tool-genome.git "$DEST"
cd "$DEST"
python3.12 -m venv .venv
.venv/bin/python -m table_audit.audit table_audit/inventory.csv sample-report --key item --consistent color
ls sample-report
~~~

### Project YAML

**Create config/project.yaml automatically**

1. Put each collection in a separate directory. For example, place uncompressed .fa, .fna or .fasta files under `projects/demo/input/genomes/`. Use the projects path shown under **Storage & updates**. The managed default is `~/Genomepipe-app/data/projects/`.
2. Select **New project → Projects directory → Refresh folders**. Choose the folder under **Folders without project.yaml**. For files elsewhere choose **Local folder** and browse to the folder.
3. Verify **Project name**, enter **Organism**, and click **Create project**. Genomepipe generates the YAML and registers the project. No analysis starts and existing settings are preserved.
4. Select **Open existing project** and open the registered project. If the folder already contains a YAML file and lives elsewhere, use **Import previous project**.

For the example above, the generated file is `projects/demo/config/project.yaml`. The organism is a placeholder below. Paths are relative to the project root. You do not have to type this example.

~~~yaml
project:
  name: demo
  organism: Example organism
data_mode: existing
paths:
  input: input/genomes
  output: output
~~~

**Other layouts.** For a flat folder or an external source, Genomepipe creates a separate workspace with its own config and points it to the original input. For loose files directly in projects, review the file list first. All listed files will be linked as one collection. Keep original paths available. Save selection stores dashboard choices separately in `config/dashboard-tools.json`.

### Update a direct Linux Git installation

Stop Streamlit and back up local data first. Continue only if git status is clean. Run these commands from the source folder on the release branch, then restart the dashboard.

~~~bash
git status --short
git pull --ff-only
.venv/bin/python -m pip install -r maintenance/linux-py312.lock
.venv/bin/python -m pip check
~~~

Genomepipe is a modular, organism-agnostic pipeline for bacterial genomic analysis, encompassing quality control and standardization, functional annotation, and a progressively expanding suite of downstream analyses (AMR, virulence, toxin-antitoxin systems, and further modules per the roadmap below). It has been **developed and validated against real *Helicobacter pylori* genomes**; however, the codebase itself contains no organism-specific logic anywhere — every analysis is governed by caller-supplied configuration (organism string, tool selection, thresholds), such that the same code executes without modification for any bacterial species.

> **Status**: Phases 1-9 and 10-18 of the [roadmap](#roadmap) have been completed and verified against real data (with the exception of Phase 9's cgMLST subphase — see limitations). Phases 19-20 remain outstanding. This document is updated upon the completion of each phase.

| Item | Value |
|---|---|
| Platform | Genomepipe |
| Type | Modular Bioinformatics Pipeline |
| Language | Python |
| Operating Systems | Linux |
| Organism scope | Any bacterium (organism-agnostic by architecture — see [Design principles](#design-principles)); developed/tested against real *Helicobacter pylori*, plus positive-control runs on real *E. coli* and *S. pyogenes* genomes |
| Core analyses | QC, annotation, AMR, virulence, toxin-antitoxin systems, CRISPR-Cas/restriction-modification, mobile elements, MLST typing, variant calling, phylogenomics, genomic epidemiology, pangenomics, in silico PFGE simulation, cross-layer statistical association |
| External tools | Prokka/Bakta, AMRFinderPlus, abricate, minced, `mlst`, snippy, IQ-TREE, Panaroo, Biopython |
| Status | Active development — Phases 1-18 of 20 complete (see [Current status](#current-status)) |
| License | TBD |

## Validated Case Studies

A sample of the real-genome verification runs behind the [Current status](#current-status) table below — every number here comes from an actual `run_existing_project` run against real genome data with the real external tool installed, not a simulated or synthetic result.

| Organism | Real verification | Result |
|---|---|---|
| *H. pylori* 26695 (complete genome) | In silico PFGE, NotI digestion | 7 real fragments summing to exactly **1,667,867 bp** — that genome's own independently-known total length |
| *H. pylori* (real 215-contig draft) | PFGE circularity handling | Correctly digested as linear, not falsely wrapped into 215 fictitious circles |
| *E. coli* O157:H7 Sakai | Plasmid typing + gene association | Both real plasmids (pOSAK1, pO157) correctly typed; exactly the **88** real genes on those two contigs flagged plasmid-borne, including 7 real VFDB virulence hits |
| *E. coli* O157:H7 Sakai | Composition-based HGT detection | **328/5,443** genes flagged at \|z\|≥2 against a genome-wide mean GC% of 50.47% |
| *Streptococcus pyogenes* | CRISPR-Cas defense-system screen | Real Cas9 locus detected at ~1e-69; a real false positive (3 spurious cross-reactive hits at e-value 1e-5) found and fixed by tightening the threshold to 1e-10 |
| 4 real *H. pylori* genomes | Pangenomics (Panaroo) | **1,309** core / 510 shell / 366 unique genes of 6,126 total — exactly matched an independent manual verification run |
| 2 real *H. pylori* genomes | Core-genome variant calling (snippy) | **47,926** real variants called with correct gene-level annotation via snippy's bundled SnpEff |
| 30 real *H. pylori* genomes | PFGE pattern grouping + multi-gel batching | 30 distinct real pulsotypes correctly split across 2 gel images (20 + 10 lanes) |

## Table of contents

- [Validated Case Studies](#validated-case-studies)
- [Quick start](#quick-start)
- [Design principles](#design-principles)
- [Architecture](#architecture)
- [Current status](#current-status)
- [Real tool dependencies](#real-tool-dependencies)
- [Repository layout](#repository-layout)
- [Testing philosophy](#testing-philosophy)
- [Roadmap](#roadmap)

## Quick start

```bash
cd "$HOME/Genomepipe"
.venv/bin/python3 genomepipe.py
```

This launches an interactive wizard that asks, in order: organism, project name (defaults to a slug of the organism, so repeat runs land in the same project folder instead of creating duplicates), existing-data-vs-download, and which analysis stages to run. **It always asks how many genomes to process** — there is deliberately no "process everything found" default, since a real local folder used during development holds 13,000+ genomes.

In existing-data mode, the wizard also classifies every discovered genome by its own FASTA header text (`modules/qc/assembly_classification.py`) into a real assembly level -- Complete/Reference, Scaffold, Contig, or Draft (unspecified) -- confirmed against 3 real assembly levels' actual NCBI header wording ("complete genome"/"complete sequence" vs "whole genome shotgun sequence", the latter further split by the literal words "scaffold"/"contig" where the submitter's own naming includes them). This is real data already in the file, not a heuristic guess from contig count (a real complete genome can have several real sequences -- a chromosome plus plasmids -- so record count alone cannot tell complete from draft). Only the first header line of each file is read, so this stays fast even for a folder with thousands of genomes. Selection can then be by count, by a list file, or by one or more of these real levels at once (e.g. "Complete + Scaffold").

If the PFGE stage is selected, the wizard also asks which real restriction enzyme(s) to simulate -- a short-list of common real PFGE-typing enzymes (NotI, XbaI, SmaI, SfiI, ApaI, AscI) to pick from by number, or any other real enzyme name typed directly (validated against Biopython's real 1,088-enzyme database) -- never all 1,088 by default.

To drive the pipeline directly from Python instead of the wizard, call `modules.core.runner.run_existing_project` — every keyword argument the wizard can set is a parameter there; see `modules/core/pipeline_stages.py` for the exact stage → parameter mapping.

For a large real collection, a single call running every stage end-to-end may not be practical to wait on (or resume if interrupted). `run_existing_project` can instead be called once per phase, checking in between: `execute_annotation=True` in one call (by far the slowest stage per genome), then later calls with `execute_annotation=False, reuse_existing_annotation=True` for AMR/virulence/toxin-antitoxin/defense/mobile-elements/pangenomics — this rebuilds the same real gene catalog/functional annotation those stages need from the annotation output already on disk, rather than either re-invoking Bakta/Prokka (which refuse to overwrite an `--outdir` they already own) or silently running those stages against no data. `reuse_existing_variants=True` does the same for phylogeny against an already-computed `snippy-core` alignment. Stages with no same-call dependency on another stage's in-memory result (typing, PFGE, and Phase 17's integration, which is itself a decoupled join over every earlier phase's output files) need neither flag.

Two further real considerations for a large collection specifically, both of which came up developing against this project's own ~13,200-genome real download:

- **NCBI-deposited collections can contain real, literal duplicates.** The same underlying assembly is often deposited under both a GenBank accession (`GCA_...`) and a RefSeq accession (`GCF_...`, NCBI's own additionally-curated copy of the same GCA submission) — two different `genome_id`s (so the existing exact-ID duplicate check does not catch them) that are nonetheless the same real genome. `modules.qc.duplicates.select_non_redundant_genome_ids` finds these real GCA/GCF pairs by their shared accession digits and keeps one representative per pair (GCF preferred, since it carries NCBI's extra QC) — worth running once up front and passing the result as `genome_ids` to every stage, since a duplicate pair left in also means a real, spurious ~zero-distance leaf pair in any tree built downstream, not just wasted compute.
- **A core-genome alignment (and a tree/pangenome built from one) is a single joint computation over however many genomes/taxa it is given** — unlike the embarrassingly-parallel per-genome stages above, splitting it into batches does not help, and neither does more CPU threads (which cut wall-clock time, not peak memory). `variants_core_genome_ids` lets `execute_variants`'s real per-genome snippy calls still run over every genome while scoping snippy-core's merge (and therefore what phylogeny sees) to a smaller, deliberately-chosen subset — e.g. only genomes at a real `Complete Genome` assembly level (`modules.qc.assembly_classification`), a principled, quality-driven cut (fragmented drafts also genuinely degrade core-alignment/gene-family-clustering accuracy, not just their size) rather than an arbitrary one. `phylogeny_use_snp_sites=True` additionally reduces the alignment IQ-TREE actually loads to its real variable columns via `snp-sites` (bundled with snippy, no new install), passing the real invariant-site counts through IQ-TREE's own `-fconst` flag rather than discarding that information.

## Optional antimicrobial-peptide prediction

The interactive wizard and dashboard offer **Antimicrobial Peptide Candidates (Macrel)** as an opt-in stage. It runs Macrel's contig mode directly on standardized genome FASTA files, so annotation is not required. The stage is off by default and needs Macrel installed in the `macrel_env` conda environment (for example: `conda create -n macrel_env -c conda-forge -c bioconda macrel`).

This is an optional software module, separate from the numbered manuscript-roadmap milestones.

Results are written to `output/antimicrobial_peptides/amp_candidates.tsv`, `amp_summary.tsv`, and one compressed Macrel prediction table per genome under `output/antimicrobial_peptides/macrel/`. These are **in-silico predicted candidates**, not experimentally confirmed antimicrobial activity; Macrel also reports a hemolysis prediction.

## Design principles

These principles are enforced by convention and code review rather than by automated tooling, and are therefore stated explicitly below:

1. **No organism hardcoding.** Nothing in `modules/` ever contains an `if organism == "..."` branch or a bacterium's name. Organism is always a plain string threaded through from project config to whichever external tool needs it (`--genus`/`--species` flags, BLAST/HMM database paths, etc.). Test fixtures use *H. pylori* as example data because real testing needs concrete input — that does not make the pipeline itself organism-specific.
2. **Real-data verification, not just unit tests.** Every module that wraps an external tool has been run against a real genome (usually a real *H. pylori* assembly) through `run_existing_project` itself, not just a standalone script — several real bugs (a Prokka crash on long contig IDs, a Bakta/BLAST contig-naming mismatch, an AMRFinderPlus column rename between versions) were only found this way and are documented in the relevant module's docstring or commit message, rather than being concealed.
3. **Plan, then execute.** Every external-tool wrapper follows the same shape: a `plan_*`/`*Config` step that builds the exact command deterministically without running anything, and a separate `execute_*` step that actually runs it. This makes the planning logic unit-testable without the tool installed, and keeps "what would run" auditable before it does.
4. **Extensible by registry, not by wizard rewrite.** `modules/core/pipeline_stages.py` is the single list of optional analysis stages the wizard offers; adding a future phase's stage is one entry in that list, not a wizard-flow change.
5. **Honest about limitations.** Where a method has a real, known blind spot (e.g. a reference database's age, a detection method's sensitivity to a particular gene architecture), that limitation is documented in code comments and, as noted in [Current status](#current-status) below, in this document as well.

## Architecture

High-level flow (every step past QC/standardization is opt-in — see the detailed phase-by-phase breakdown below):

```
Genome FASTA (real, local or downloaded)
      ↓
QC & standardization
      ↓
Annotation (Prokka / Bakta)
      ↓
AMR · predicted antimicrobial peptides · virulence · toxin-antitoxin · defense systems · mobile elements
      ↓
Typing · variant calling · phylogenomics · pangenomics
      ↓
Genomic epidemiology · PFGE simulation · plasmid/HGT analysis
      ↓
Cross-layer statistical association + integrated per-genome report
```

```
genomepipe.py               interactive wizard entry point
  -> modules/core/cli.py           the wizard itself (testable: every prompt takes an injectable input function)
  -> modules/core/pipeline_stages.py   registry of optional stages the wizard offers
  -> modules/core/runner.py        run_existing_project() -- the actual pipeline, phase by phase:

     1. QC & standardization (always runs)
        modules/qc/*, modules/standardization/*
     2. Annotation (opt-in: execute_annotation)
        modules/annotation/*  -- Prokka or Bakta, output-format-agnostic downstream (gene catalog,
        functional annotation, functional categories all resolve each tool's own file naming)
     3. AMR genomics (opt-in: execute_amr)
        modules/amr/*  -- AMRFinderPlus (acquired genes + point mutations) + CARD via abricate
        (intrinsic mechanisms) + keyword screening over the gene catalog (efflux/porin/enzyme
        product descriptions AMRFinderPlus/CARD do not flag)
     4. Virulence & pathogenicity (opt-in: execute_virulence)
        modules/virulence/*  -- VFDB via abricate + IslandPath-DIMOB (needs annotation's GenBank output)
     5. Toxin-antitoxin systems (opt-in: execute_toxin_antitoxin)
        modules/toxin_antitoxin/*  -- TADB via BLAST (nucleotide-level, works without annotation) +
        a curated Pfam-HMM domain subset (needs annotation's protein output; more sensitive to
        divergent/novel systems than literal-sequence BLAST)
     6. CRISPR-Cas, Restriction-Modification & defense systems (opt-in: execute_defense)
        modules/defense/*  -- minced for CRISPR array detection (nucleotide-level, works without
        annotation) + a curated Pfam-HMM domain subset for Cas genes and R-M systems (needs
        annotation's protein output, shares modules/utils/pfam_hmm.py's plumbing with Phase 6)
     7. Mobile genetic elements (opt-in: execute_mobile_elements)
        modules/mobile_elements/*  -- PlasmidFinder via abricate (nucleotide-level) + curated
        Pfam-HMM subsets for IS elements and prophage hallmark genes (needs annotation's protein
        output, shares modules/utils/pfam_hmm.py) + genomic island count reused from Phase 5's
        IslandPath-DIMOB run rather than re-detected
     8. MLST genotyping (opt-in: execute_typing)
        modules/typing/*  -- `mlst` (Torsten Seemann), which auto-detects the matching PubMLST
        scheme per genome via its own bundled BLAST database (~144 schemes) -- no organism-to-
        scheme mapping table in this codebase, so the no-hardcoding rule holds naturally here.
        cgMLST (chewBBACA) is not wired in -- see limitations below.
     9. SNP / Indel / Core-genome Analysis (opt-in: execute_variants)
        modules/genome_comparison/*  -- `snippy` (Torsten Seemann) in its --ctgs (assembly) mode
        compares each accepted genome against a single reference genome drawn from the accepted set
        itself (reference_genome_id, defaulting to the first accepted genome -- never a
        hardcoded species reference), then `snippy-core` (bundled with snippy) builds a
        core-genome SNP matrix across all of them. Mutation annotation (gene/effect columns)
        needs no separate SnpEff wrapper: when the reference has real annotation output from
        stage 2 (a GenBank file), snippy's own bundled SnpEff fills in EFFECT/GENE/PRODUCT/AA_POS
        automatically -- verified with this project's own Bakta GenBank output as reference.
     10. Phylogenomics & Lineage Analysis (opt-in: execute_phylogeny)
        modules/phylogenomics/*  -- `iqtree` builds a maximum-likelihood tree directly from
        stage 9's core-genome alignment (no separate alignment step, and no dependency on
        Phase 10/Pangenomics -- see the roadmap reorder note below), with ModelFinder always
        selecting the substitution model (nothing hardcoded) and optional ultrafast bootstrap.
        Lineage assignment and cluster detection employ the same generic method (single-linkage
        grouping by patristic tree distance) at two independently caller-supplied thresholds --
        neither has a built-in default, since there is no universal "correct" cutoff across
        bacteria.
     11. Plasmid & Horizontal Gene Transfer Analysis (opt-in: execute_plasmid_hgt)
        modules/plasmid_hgt/*  -- pure analysis over already-produced real outputs, no new
        external tool: plasmid classification + an inter-genome plasmid-relatedness network
        reuse stage 7's real PlasmidFinder hits; plasmid-borne gene/AMR/virulence association
        cross-references the gene catalog and AMR/virulence hits (now carrying a real `contig`
        field) against which contigs a plasmid replicon was found on. HGT candidate detection
        uses GC-content compositional-anomaly scoring (a real, standard, independent method --
        at the time this was built, Phase 10/Pangenomics was still deliberately deferred, see
        the roadmap-reorder note below; this stays the primary HGT method regardless).
     12. Genomic Epidemiology (opt-in: execute_epidemiology)
        modules/epidemiology/*  -- reuses stage 10's real tree and cluster assignments. Collection
        date/geographic location are, without exception, caller-supplied (epi_metadata) rather than fetched or
        invented -- real public assembly records frequently lack them entirely (see limitations
        below). Outbreak/cluster summaries join Phase 12's clusters with this metadata; transmission-
        candidate detection flags genome pairs close in both patristic distance and sampling time
        (both thresholds optional, no built-in default); root-to-tip regression is the same real
        temporal-signal diagnostic TempEst reports (slope/R²), explicitly not a molecular-clock model
        fit. One combined per-genome epidemiology_report.tsv ties everything together.
     13. Pangenomics (opt-in: execute_pangenomics)
        modules/pangenomics/*  -- `panaroo` builds the pangenome directly from stage 2's real
        annotated GFF3 output (Prokka/Bakta, with embedded ##FASTA), needing 2+ successfully
        annotated genomes. Core/soft-core/shell/cloud percentage bands (99-100%/95-99%/15-95%/
        0-15%) are Panaroo's own real, standard convention (shared with Roary), not invented
        here -- this module only applies that same convention gene-by-gene (Panaroo's own report
        only gives aggregate counts) to build a per-gene classification and find unique/singleton
        genes. Implemented LAST among phases 10-15, a deliberate maintainer reorder (see below) --
        phases 11/12's core-genome workflows never needed a pangenome to begin with.
     14. PFGE Simulation (opt-in: execute_pfge)
        modules/pfge/*  -- in silico restriction digestion via Biopython's real Bio.Restriction
        database (1,088 real enzymes from REBASE, already installed, no new dependency) -- the
        same real, standard technique behind EMBOSS restrict/remap, NEBcutter, and SnapGene/ApE's
        restriction-mapping views, not something invented for this project. Enzyme(s) are, without exception,
        caller-supplied (pfge_enzymes) -- never all 1,088 by default. Circularity (whether a cut
        molecule yields N or N+1 fragments) is decided per genome from its real assembly-level
        classification (the wizard's own header-based classifier, see below): "complete" assemblies
        are digested as circular (real bacterial replicons are circular), draft/scaffold/contig-level
        assemblies as linear (a fragmented assembly's true contig order/orientation is unknown).
        Renders a real, dependency-free SVG "gel" diagram per enzyme (log-scale band positions,
        each band labeled with its real exact fragment size) -- explicitly illustrative/schematic,
        not a physically calibrated migration-distance prediction.
     15. Comparative & Association Analysis (opt-in: comparison_groups)
        modules/comparative/*  -- a single caller-supplied multi-group definition (comparison_groups:
        group_name -> {genome_id: bool}, loadable from a plain TSV) is tested against every real
        feature matrix already built by earlier phases (AMR/virulence/TA/defense/mobile-element/
        pangenome) in one pass, reusing the same real Fisher's-exact machinery those phases already
        use for their own single-group association (amr_phenotypes/virulence_groups/ta_groups/
        defense_groups/mge_groups, which still work independently). Every resulting p-value gets a
        real multiple-testing correction (Bonferroni + Benjamini-Hochberg FDR) in one place. Optional
        stratify_by (genome_id -> stratum name, e.g. a Phase 12 lineage) additionally runs a real
        Mantel-Haenszel stratified test (Mantel & Haenszel, 1959) per (group, layer, feature) --
        controls for a confounding variable rather than pooling all genomes into one 2x2 table.
     16. Integrated Multi-layer Analysis (opt-in: execute_integration)
        modules/integration/*  -- reads the pipeline's own real per-genome output files already
        written by every earlier phase (a real, decoupled join over real files, not a live
        cross-phase object graph) into one combined per-genome table. Cross-layer association tests
        whether presence of one layer (e.g. plasmid) is associated with another (e.g. AMR genes)
        across the project's own genomes, reusing the same real Fisher's-exact test again. A short
        plain-text interpretation report is templated directly from these real numbers -- not a
        generated narrative, nothing not traceable to something this pipeline actually computed.
```

Every opt-in phase follows the same internal pattern: build a reference resource once per run (a BLAST db, an HMM subset), loop over accepted genomes logging progress per genome (so a 30-minute run does not look hung), write a hits table + a presence/absence matrix + a per-genome summary report, per phase.

Data flows through a project directory, not a database:

```
projects/<name>/
  config/project.yaml          organism, data_mode, input/output paths
  input/genomes/                *.fna/*.fasta/*.fa, discovered recursively
  output/
    qc/, standardized/, provenance/
    annotation/<genome_id>/     the tool's own output files + manifest.json
    amr/, antimicrobial_peptides/, virulence/, toxin_antitoxin/, defense/, mobile_elements/, typing/, variants/, phylogeny/,
    plasmid_hgt/, epidemiology/, pangenomics/, pfge/
```

## Current status

As of this writing (updated upon the completion of each phase, per the standing convention noted at the outset of this document):

| Phase | Name | Status | Notes |
|---|---|---|---|
| 1 | Architecture & Input Management | ✅ Done | Config schema, data-mode split, logging, provenance |
| 2 | Genome QC & Standardization | ✅ Done | Validation, dedup, stats, filtering, standardized FASTA/header naming |
| 3 | Annotation & Functional Genomics | ✅ Done | Prokka + Bakta, per-project choice in Settings (Bakta light DB = default; Bakta full DB; Prokka), gene/protein catalog, functional annotation (COG/GO/KEGG from GFF `Dbxref`), functional category summary |
| 4 | AMR Genomics | ✅ Done | AMRFinderPlus + CARD (abricate) + mechanism-keyword screening; point mutations use AMRFinderPlus's own organism panel rather than a hand-built one |
| 5 | Virulence & Pathogenicity | ✅ Done | VFDB (abricate) + IslandPath-DIMOB; pairwise Jaccard similarity + group association |
| 6 | Toxin-Antitoxin Systems | ✅ Done | TADB/BLAST + a curated Pfam-HMM domain layer (see limitations below) |
| 7 | CRISPR-Cas, Restriction-Modification & Defense Systems | ✅ Done | minced (CRISPR arrays) + curated Pfam-HMM for Cas genes and R-M systems (see limitations below) |
| 8 | Mobile Genetic Elements | ✅ Done | PlasmidFinder (abricate) + curated Pfam-HMM for IS elements/prophage hallmark genes + genomic islands reused from Phase 5 (see limitations below) |
| 9 | MLST / Genotyping | ✅ Mostly done | MLST via `mlst` (auto-detected PubMLST scheme, ST assignment, allele calls) + typing QC; cgMLST (chewBBACA, subphase 9.4) out of scope — real install failures (see limitations below) |
| 10 | Pangenomics | ✅ Done | `panaroo` on real annotated GFF3 output; per-gene core/soft-core/shell/cloud classification + unique-gene detection + a simple SVG summary chart. Implemented last per the maintainer's explicit reorder (see limitations below) |
| 11 | SNP / Indel / Core-genome Analysis | ✅ Done | `snippy` (--ctgs mode) + `snippy-core`; mutation annotation via snippy's bundled SnpEff (needs an annotated GenBank reference) |
| 12 | Phylogenomics & Lineage Analysis | ✅ Done | `iqtree` (ModelFinder + optional ultrafast bootstrap) on Phase 11's core-genome alignment; lineage/cluster assignment via patristic-distance single-linkage grouping (see limitations below) |
| 13 | Plasmid & Horizontal Gene Transfer Analysis | ✅ Done | Plasmid classification + relatedness network (reuses Phase 8's PlasmidFinder hits) + plasmid-borne gene/AMR/virulence association + GC-content compositional-anomaly HGT candidate detection (see limitations below) |
| 14 | Genomic Epidemiology | ✅ Done | Caller-supplied temporal/geographic metadata + outbreak/cluster summaries (reuses Phase 12's clusters) + transmission-candidate detection + root-to-tip regression (see limitations below) |
| 15 | Phenotype Integration | ✅ Done | In silico PFGE simulation via Biopython's real Bio.Restriction database (1,088 real enzymes) + a dependency-free SVG gel diagram (see limitations below) |
| 16 | Comparative & Association Analysis | ✅ Done | Unified multi-group comparison across every layer + real Mantel-Haenszel stratified analysis + Bonferroni/BH-FDR multiple-testing correction (see limitations below) |
| 17 | Integrated Multi-layer Analysis | ✅ Done | One combined per-genome table joined from every phase's real output files + cross-layer association + a templated interpretation report (see limitations below) |
| 18 | Validation & Reproducibility | ✅ Done | Real E2E integration tests on a curated 2-genome benchmark dataset, edge-case/error-handling fixes, provenance-checksum validation, stdlib-only stage timing, a real SQLite run-history store, and a GitHub Actions CI workflow (see limitations below) |
| 19-20 | Publication-ready Results, Manuscript Preparation | ⬜ Not started | See the audited roadmap |

**Known, honest limitations** (not bugs — documented so nobody re-discovers them the hard way):

- **AMR point mutations** rely on AMRFinderPlus's own curated organism panel. For organisms/drugs with sparse curation, real resistance mutations can be missed — this is a coverage gap in the upstream database, not something this pipeline's code can currently close on its own.
- **TADB** (the toxin-antitoxin BLAST reference) is a 2017 snapshot. It will miss toxin-antitoxin systems discovered or characterized since, or ones too divergent from anything catalogued. The Pfam-HMM layer (Phase 6) partly compensates — HMM profiles generalize better to divergent homologs than literal sequence BLAST — but is itself limited to a curated list of ~31 Pfam families known to be TA-specific (not every Pfam family with "toxin" in its name; several unrelated ones — animal venoms, Bt insecticidal toxins — were deliberately excluded after checking their real Pfam description).
- **Toxin-antitoxin pairing** is a genomic-proximity heuristic (adjacent/overlapping genes on the same contig), which is real type-II TA operon biology, not an assumption specific to this pipeline — but it means a real pair split across a contig break in a fragmented draft assembly will be reported as two orphan hits, not a pair.
- **IslandPath-DIMOB results are annotation-tool-dependent**: run for real on the same genome, Bakta's GenBank output yielded 2 pathogenicity islands and Prokka's yielded 0 for the identical sequence — both runs completed cleanly (verified via the full IslandPath log, not a crash), reflecting a real HMM/dinucleotide-bias sensitivity difference between the two annotators' gene calls, not a bug to "fix" by picking one number.
- **CRISPR-Cas typing** (Phase 7) is hallmark-domain presence, not a dedicated typer's output. CRISPRCasTyper was attempted first (a more complete, actively-maintained tool) but its conda/pip dependency resolution failed repeatedly in this environment after real effort; documented as a real gap. Because Pfam often splits one large effector (Cas9, Cas3) into several small structural-domain families, an early version of the Cas screen used too loose an e-value cutoff (1e-5) and let 3 unrelated genes weakly cross-match a small Cas3 fragment (~1e-9) alongside a real Cas9 hit (~1e-69), falsely calling "Type I present" too. The default was tightened to 1e-10 after this was caught via a real positive-control genome (*Streptococcus pyogenes*, the organism Cas9 was discovered in) -- verified to keep the real Cas9 and drop the cross-reactive calls.
- **Restriction-Modification detection is methylase-biased.** Real REBASE BLAST integration (the standard, most complete approach) was attempted -- the server responds to HEAD requests but every GET/download attempt of its reference sequence file timed out or failed from this environment -- and is left as a documented follow-up rather than silently dropped. The Pfam-HMM fallback used instead reliably detects methyltransferases (the "M" side) and Type I specificity/restriction subunits, but under-detects restriction endonucleases generally, which are famously poorly conserved at the sequence level even within one specificity class -- this is exactly why REBASE itself is BLAST-based rather than a small curated domain set.
- **Mobile genetic elements coverage is real but partial by design.** Plasmid detection is PlasmidFinder replicon typing (solid, but not full mobility/relaxase typing -- MOB-suite would give that; its conda install repeatedly timed out here). Prophage detection is hallmark-*gene* presence (terminase/capsid/phage-integrase Pfam domains), explicitly *not* full prophage region/boundary detection, which needs a dedicated tool (Phigaro, PHASTEST) -- Phigaro's conda install also failed/timed out. IS element detection (13 curated transposase Pfam domains) is real and verified but narrower than a dedicated tool like ISEScan, which installs via conda but turned out to be runtime-broken here (ships an unmaintained Python 3.5 with a missing scipy) -- a general principle worth noting: a clean `conda install` exit code does not guarantee that a tool actually runs, and verification via `--help`/`--version` prior to integration is therefore warranted.
- **cgMLST (Phase 9.4) is not implemented.** chewBBACA is the standard tool for this and was attempted 3 separate times (default version: timed out; pinned to `chewbbaca=3.3.9`: timed out at 580s; a longer retry of the same pin: the environment was never actually created, `EnvironmentLocationNotFound`). Rather than fake or approximate cgMLST, this subphase is documented as a real, permanent gap on this machine — traditional 7-gene MLST (subphases 9.1-9.3, 9.5, 9.6) is fully implemented and verified instead. MLST itself needed its own conda environment (`mlst_env`) pinned to `mlst=2.23.0` — the default-resolved version pulled a Perl newer than what actually got installed alongside it (`Perl v5.32.0 required--this is only v5.26.2`).
- **Phase 10 (Pangenomics) was deliberately reordered after phases 11-14** (implemented last, not skipped), a maintainer decision, not a technical blocker: standard core-genome SNP/phylogeny workflows (`snippy`/`snippy-core`, then a tree tool) build their own core-genome alignment directly and do not need a full pangenome (Roary/Panaroo) first. Phase 13's HGT-candidate-detection subphase was built against this gap (composition-based, not pangenome-accessory-gene-based) and is left as-is even now that Phase 10 exists — it remains a real, valid, independent method, just not the one Phase 13's roadmap entry would normally use.
- **Panaroo's real dependency footprint is large and mixed Perl+Python** (334 packages, including a full BioPerl stack) — this surfaced a real installation risk worth documenting: two of three real install attempts on this machine hit transient network errors (a solver timeout on the full 334-package transaction, then an SSL/timeout error on a single package download) before the third attempt succeeded cleanly. Neither failure was a real dependency conflict (unlike the earlier real `mlst`/Perl-version mismatch) — both resolved on retry — but the sheer size of this environment makes install flakiness more likely here than for this project's smaller conda environments.
- **Pangenome gene classification is per-file (Panaroo's own gene-family clustering), not independently re-validated by this pipeline.** Core/soft-core/shell/cloud percentage bands are applied here exactly as Panaroo/Roary define them (99-100%/95-99%/15-95%/0-15%), computed from Panaroo's own real `gene_presence_absence.Rtab` — this pipeline does not second-guess Panaroo's gene-family clustering itself (paralog splitting, gene fusion/fission handling, etc.), which is Panaroo's own, separately-validated real algorithm.
- **PFGE simulation (Phase 15) is real in silico restriction digestion, not a substitute for real wet-lab PFGE or a physically calibrated migration prediction.** Fragment sizes and counts are exact and real (computed by Biopython's real Bio.Restriction cut-site search over the real genome sequence); the gel diagram's band *positions* are a log-scale schematic, the same convention standard restriction-mapping tools use, not a prediction of real migration distance under specific pulse-time/voltage/agarose-percentage conditions this pipeline has no way to know. Circularity is decided from the same real, header-based assembly-level classifier the wizard uses for genome selection (see below) — a "complete" assembly's contigs are digested as circular (real bacterial replicons are circular molecules), a draft/scaffold/contig-level assembly's are digested as linear, since a fragmented assembly's true contig order/orientation relative to the real circular molecule is unknown. Verified for real on a real complete *H. pylori* 26695 genome: NotI's 7 real predicted fragments summed to exactly 1,667,867 bp, the genome's own real, independently-known total length — and on a real contig-level draft assembly (215 real contigs), correctly digested as linear rather than falsely wrapping each fragment into its own circle.
- **PFGE pattern grouping and multi-gel batching (extension to Phase 15)** handles many-genome runs the way real PFGE practice does. Genomes whose real fragment pattern matches within a caller-supplied relative tolerance (`pfge_pattern_tolerance_percent`, default 1.0%) — same fragment count, each corresponding fragment (both sorted largest-first) within tolerance — are treated as the same pulsotype and collapsed to one representative lane (`modules/pfge/pattern_comparison.py`; the same real band-matching-with-tolerance convention used by real gel-image comparison tools such as BioNumerics, and by classification schemes such as Tenover et al. 1995, adapted here to exact in-silico fragment data rather than gel-image band positions). The representative set is then split across multiple gel images at no more than `pfge_lanes_per_gel` lanes each (default 20), mirroring a real gel's physical lane-count limit rather than drawing an arbitrary number of genomes onto one unrealistically wide image (`modules/pfge/gel_diagram.py`'s `render_gel_batches`). A `pattern_groups_<enzyme>.tsv` file records exactly which genomes were collapsed into which representative, so no genome's grouping is silently invisible. Verified for real on 30 real *H. pylori* genomes (NotI): 30 distinct real pulsotypes (no two of these particular real genomes shared an identical pattern — plausible, since most were draft assemblies with differing real contig counts), correctly split into two real gel images of 20 and 10 lanes each.
- **Comparative association (Phase 16) employs the same simple 2x2 Fisher's-exact test as every earlier per-layer association** and does not implement a general logistic-regression-style multivariable model with several simultaneous predictors; "multivariable" here refers specifically to the real Mantel-Haenszel stratified test (controlling for a single stratifying variable at a time, e.g. lineage), a real, standard, well-established method (Mantel & Haenszel, 1959) — not a claim of arbitrary multi-predictor modeling. Multiple-testing correction (Bonferroni, Benjamini-Hochberg FDR) is applied across every p-value collected in one run, but the correction only ever tells you which associations survive a chosen significance convention (BH-FDR < 0.05 by default, itself a real, standard, non-organism-specific statistical convention, not a tuned cutoff) — it says nothing about biological causality.
- **Integrated multi-layer analysis (Phase 17) is a real, decoupled join over this pipeline's own output files, not a live re-computation.** If an earlier phase was not run for a project (e.g. no `execute_virulence`), its corresponding integrated-row fields simply default to 0/empty rather than being estimated or inferred — an honest gap in the joined table, not a silently wrong number. A real bug was caught and fixed via end-to-end testing during this phase's own development: Panaroo's real `gene_presence_absence.Rtab` file on disk keeps its own real `genome_<genome_id>` column names (Phase 10's in-memory remapping to this pipeline's own genome_id is never written back to that file) — the integration layer now rebuilds the same real mapping itself before reading it, verified against a real Panaroo run's actual saved file.
- **HGT candidate detection (Phase 13.4) is composition-based, not pangenome-based.** It flags genes whose GC% deviates (as a z-score) from their own genome's per-gene GC distribution — real, standard, and independent of Phase 10, but it only catches HGT events with a real compositional signature (genes from a donor with different GC content/codon usage, not yet "ameliorated" toward the recipient genome's composition by selection). Anciently-acquired genes that have converged toward the host genome's composition, or HGT between organisms with similar GC%, will not be flagged by this method — that is a real, known limitation of composition-based HGT detection generally, not specific to this implementation. Verified for real on *E. coli* O157:H7 Sakai (a genome with two well-characterized real plasmids): 328 of 5,443 genes were flagged at |z| ≥ 2 against a genome-wide mean GC% of 50.47%, a real, plausible compositional-outlier count for a genome carrying multiple mobile elements.
- **Plasmid-gene/AMR/virulence association only ever asserts plasmid-borne positively.** A gene not flagged as plasmid-borne is not proven chromosomal — it just means no PlasmidFinder replicon marker was found on its contig, and novel/untyped plasmid replicons exist that PlasmidFinder's database does not cover. Verified for real on the same *E. coli* O157:H7 genome: PlasmidFinder correctly identified both real plasmids (pOSAK1: `Col(pHAD28)_1`, pO157: `IncFIB(AP001918)_1`), and exactly the 88 genes actually located on those two plasmid contigs (out of 5,443 total) were correctly flagged plasmid-borne — including 7 of the real virulence factors VFDB detected, consistent with pO157's well-documented virulence gene content (e.g. hemolysin).
- **Collection date and geographic location (Phase 14) are always caller-supplied, never fetched or invented.** This is a real, honest gap, stated here explicitly: none of the 5 real *H. pylori* genomes used to develop this pipeline have a real `collection_date` BioSample attribute, and only one (GCA_000020245.1, BioSample SAMN02604319) has a real `geo_loc_name` ("Peru: Shimaa (Amazonian region)") — these fields only became standard practice in more recent genomic-surveillance submissions. A real outbreak investigation will have this in its own lab/surveillance records even when the public NCBI deposit does not carry it; this pipeline's job is to consume that caller-supplied metadata correctly, not to fabricate it. Dates support ISO-8601 partial precision (year/year-month/year-month-day) converted to a decimal year, the same precision-handling convention TempEst/BEAST use.
- **Transmission-candidate detection (Phase 14.4) is a heuristic, not transmission-network reconstruction.** It flags genome pairs close in both real patristic tree distance and real sampling-date difference — the same two signals a real outbreak investigation looks at together — but it is not TransPhylo or any dedicated transmission-tree tool (those explicitly model within-host diversity and the sampling process; out of scope here). Both distance and time thresholds default to `None` (report every dated pair) rather than an invented cutoff, since what counts as "close" is organism- and outbreak-specific.
- **Root-to-tip regression (Phase 14.5) needs a properly rooted tree to mean anything, and this pipeline does not root one for you.** IQ-TREE (Phase 12) produces an unrooted tree; without a real outgroup (or another principled rooting choice) supplied by the caller before this analysis runs, the "root" Biopython parses it with is arbitrary, and the regression's R²/slope are not meaningful — this mirrors a real, standard caveat of the method itself (TempEst does its own best-fitting-root search, which this module deliberately does not attempt). This is a diagnostic (does the tree show clock-like signal at all?), explicitly not a molecular-clock/phylodynamic model fit — that needs a dedicated tool (BEAST, TreeTime) with an explicit substitution-rate model.
- **Variant calling reference selection is per-run, not per-organism.** `reference_genome_id` defaults to the first accepted genome, which is arbitrary from run to run unless pinned explicitly — for real comparative work across repeated runs, callers should pass an explicit `reference_genome_id` rather than relying on genome discovery order. Mutation-effect annotation (EFFECT/GENE/PRODUCT columns) is empty when the chosen reference genome was not itself annotated (no GenBank output) — an honest partial result (logged as a warning), not a crash.
- **Lineage/cluster assignment (Phase 12) is a generic distance-threshold method, not a species-specific typing scheme.** It groups genomes connected by a chain of pairwise patristic tree distances at or below a caller-supplied threshold (single-linkage) — the same real, standard approach used for SNP-distance outbreak clustering in genomic epidemiology, but it is NOT something like GPSC (pneumococcus) or a disease-specific lineage nomenclature. Both the "lineage" and "cluster" thresholds default to `None` (skipped entirely) rather than an invented number — there is no universal distance cutoff that means the same thing across different bacteria, so the caller must supply one that makes sense for their organism and data.
- **Phylogeny quality depends on how many genomes went into it.** Ultrafast bootstrap (real IQ-TREE feature, on by default here) needs at least 4 taxa to be meaningful; a real run with exactly 3 genomes still produces a tree (unrooted, no polytomy resolution needed) but bootstrap support values are less informative with so few taxa — this reflects standard phylogenetic practice rather than a defect, and should be borne in mind before over-interpreting support values from a small pilot run.
- **Phase 18's real E2E benchmark dataset is deliberately small (2 real, committed *H. pylori* complete genomes — GCA_000008525.1 and GCA_000011725.1, `tests/fixtures/benchmark_genomes/`).** It exercises the real, external-tool-free path (discovery → QC → standardization → provenance, plus a reproducibility check) on every CI run; the opt-in MLST E2E test additionally needs the real `mlst_env` conda environment and self-skips when that is not present (e.g. on a bare CI runner) rather than failing the whole suite. It is not a substitute for the much larger real multi-genome, multi-tool verification runs described throughout this file — those still require the real conda environments this dataset does not attempt to bundle.
- **Writing Phase 18's real E2E tests surfaced two genuine, previously-invisible bugs in the core runner, both now fixed and covered by dedicated tests (`tests/core/test_runner_edge_cases.py`):** (1) a genome that failed `GenomeInputManager`'s own input validation (an empty/corrupted FASTA) was silently dropped from every report and count — present in `discovered` but invisible everywhere else, with no FAIL row and no error message anywhere; qc_report.tsv/pipeline_summary.tsv now always include one row per discovered genome, including a real error message for ones that failed validation. (2) two genome files sharing the same filename stem in different subdirectories (the genome discovery walk is recursive) collided on the same `genome_id`, causing the second one's standardized FASTA and header-mapping file to silently overwrite the first's on disk with no warning; both are now rejected up front with a real "Duplicate genome ID" error instead of either one being processed. Neither bug could have been caught by a config/schema check — both needed a real run against a real edge-case input to surface.
- **Phase 18.6's provenance validation only re-verifies what it can still see.** It re-computes a real SHA-256 over the `input_file` a provenance record points to and compares it against the checksum recorded at write time — this genuinely catches a changed/corrupted/replaced input file since the record was written — but if that input file has since been deleted or moved, the check is skipped (missing-file is not treated as a checksum failure, since there is nothing left to compare), not silently reported as valid.
- **Phase 18.9's run-history store is SQLite (Python stdlib), deliberately not Parquet** — the roadmap's own note suggested either; Parquet would need adding `pyarrow` as a new dependency purely for this, which SQLite avoids. Each run is stored as one row with the full `PipelineRunResult` serialized as JSON (`output/genomepipe_runs.db`), so the schema never needs a migration when a future phase adds new counters to that dataclass — only application code needs to know about new fields, not the storage layer.
- **Phase 18.7's stage timing currently measures one real number per run: total wall-clock time for the whole `run_existing_project` call** (`output/benchmark/stage_timings.tsv`), using only `time.perf_counter()` — no profiling dependency added. It does not yet break this down per pipeline stage (QC vs. annotation vs. AMR, etc.); the `timed_stage` context manager in `modules/validation/benchmarking.py` is written to support that finer breakdown, but wiring it into every one of the runner's ~28 sections was left for a future pass rather than done partially/inconsistently now.
- **CI (Phase 18.10, `.github/workflows/tests.yml`) runs the full `pytest` suite on every push/PR, on a bare `ubuntu-latest` runner with no conda environments installed.** This works because the entire committed test suite (500+ tests) is real unit/integration coverage that needs no external bioinformatics tool — every real conda-tool integration in this project was verified manually against the real installed environments on the development machine (as documented throughout this file), not re-run automatically in CI. The one test that legitimately wants a real conda tool (`test_full_pipeline_mlst_typing_on_real_benchmark_genomes`) is explicitly `skipif`-guarded on `mlst_env` being present, so it self-skips in CI rather than failing.

## Real tool dependencies

Genomepipe wraps real external bioinformatics tools rather than reimplementing them. On the development machine these live in two conda environments (a separate one for IslandPath was required — its Perl dependency stack conflicts with the main environment's):

| Environment | Tools |
|---|---|
| `genomepipe_tools` | Prokka, Bakta, AMRFinderPlus, abricate (CARD/VFDB/PlasmidFinder/...), BLAST+, HMMER, minced, NCBI `datasets` CLI, sra-tools |
| `macrel_env` | Macrel (optional antimicrobial peptide candidate prediction) |
| `islandpath_env` | IslandPath-DIMOB |
| `mlst_env` | `mlst` (pinned to `mlst=2.23.0` — see limitations) |
| `snippy_env` | `snippy` + `snippy-core` (bundles its own bwa, samtools, bcftools, freebayes, SnpEff 5.0, snp-sites) |
| `iqtree_env` | `iqtree` 3.1.3 |
| `panaroo_env` | `panaroo` 1.8.0 (a large, mixed Perl+Python dependency footprint — see limitations) |

Install the optional Macrel environment with `conda create -n macrel_env -c conda-forge -c bioconda macrel`.

No new environment or install was needed for PFGE simulation (Phase 15): it uses Biopython's `Bio.Restriction` module, already installed for Phase 12's tree parsing, which bundles its own real REBASE-derived database of 1,088 real restriction enzymes with exact cut positions.

The ML-based phenotype prediction addition (beyond the roadmap, see below) needed one new pure-Python dependency, added to `requirements.txt`: `scikit-learn` (pulls in `scipy`, not otherwise installed in this project's venv).

Reference databases used: Bakta's bundled database (also reused for the Pfam-HMM toxin-antitoxin/defense/mobile-elements layers — no separate Pfam-A download needed), NCBI AMRFinderPlus database, abricate's CARD/VFDB/PlasmidFinder databases, TADB (toxin-antitoxin BLAST reference, built once per project from a real download), `mlst`'s bundled PubMLST scheme set (~144 schemes, auto-detected per genome). Variant calling (Phase 11) and phylogenomics (Phase 12) need no separate reference database — the "reference" is always one of the project's own input genomes, and the tree is built directly from Phase 11's own alignment output. Pangenomics (Phase 10) needs no separate reference database either — it clusters gene families directly from the project's own annotated GFF3 output. PFGE simulation (Phase 15) needs none either — enzymes and their real cut sites come from Biopython's bundled database, applied directly to the project's own genome sequences.

None of these paths or environment names are hardcoded into pipeline logic — they're all caller-supplied configuration (see `modules/core/cli.py`'s constants for this machine's actual paths, which is exactly the kind of thing that should move to a config file if this ever runs on a second machine).

## Repository layout

```
genomepipe.py              wizard entry point
run_biosample_backfill.py  resumable real BioSample metadata backfill for a project's already-
                            downloaded genomes (no re-download; see Web dashboard below)
run_phenotype_prediction.py standalone CLI for modules.ml_prediction (see below)
modules/
  core/                     config, runner (the pipeline itself), cli (wizard), pipeline_stages
                            (registry), pipeline_phases (the 13-stage data the webapp AND the
                            report generator both read from), qc_cache (real per-genome QC
                            result cache so a resume skips already-validated genomes)
  project_report.py         collect_report_data() + narrative .txt writer -- real project-wide
                            summary from files already on disk (beyond the audited roadmap)
  docx_report.py            bilingual (English + Persian) Word version of the same report data
  qc/                       validation, dedup, stats, filtering, real-header-based assembly-level
                            classification (wizard genome selection)
  standardization/          FASTA/header normalization, genome ID assignment
  annotation/               Prokka/Bakta wrapping, gene catalog, functional annotation
  amr/                      AMRFinderPlus, CARD/abricate, mechanism-keyword screening
  antimicrobial_peptides/  Macrel prediction of antimicrobial peptide candidates from contigs
  virulence/                VFDB/abricate, IslandPath-DIMOB, profile comparison
  toxin_antitoxin/          TADB/BLAST, Pfam-HMM domain screening, pairing
  defense/                  minced (CRISPR arrays), Pfam-HMM Cas/R-M domain screening, profile matrix
  mobile_elements/          PlasmidFinder, Pfam-HMM IS/prophage domain screening, profile matrix
  typing/                   MLST via `mlst` (auto-detected PubMLST scheme, ST + allele calls), typing QC
  genome_comparison/        snippy/snippy-core wrapping (SNP/indel calling, core-genome matrix), variant QC
  phylogenomics/            iqtree wrapping, patristic-distance lineage/cluster assignment, phylogeny QC
  plasmid_hgt/              plasmid classification/network, plasmid-gene/AMR/virulence association,
                            GC-content compositional-anomaly HGT candidate detection
  epidemiology/             caller-supplied temporal/geo metadata, outbreak/cluster summaries,
                            transmission-candidate detection, root-to-tip regression
  pangenomics/              panaroo wrapping, per-gene core/soft-core/shell/cloud classification,
                            unique-gene detection, SVG summary chart
  pfge/                     in silico restriction digestion (Bio.Restriction), SVG gel diagram
  comparative/              unified multi-group comparison, pangenome gene association, real
                            Mantel-Haenszel stratified test, Bonferroni/BH-FDR correction
  integration/              cross-phase integrated data model, cross-layer association,
                            templated interpretation report
  download/                 NCBI/ENA/GTDB/BV-BRC/SRA/UniProt/DDBJ/IMG adapters, per-source download
                            manifest, real NCBI BioSample collection-date/geo-location auto-fetch
  ml_prediction/            organism-agnostic genotype->phenotype classifier built on Phase 17's
                            integrated data (beyond the audited roadmap -- see below)
  provenance/               checksums, run metadata
  validation/               curated benchmark manifest loader, provenance-checksum validation,
                            stdlib-only stage timing, real SQLite run-history store (Phase 18)
  utils/                    shared, domain-agnostic helpers (abricate execution wrapper, Fisher's
                            exact test, curated-Pfam-subset HMM screening)
  assembly/, function/, gene_analysis/, merge/,
  reporting/, structure/    reserved for phases 19-20, currently empty
tests/                      pytest, mirrors the modules/ layout
tests/e2e/                  real end-to-end integration tests against tests/fixtures/benchmark_genomes/
tests/fixtures/
  benchmark_genomes/        2 real, committed H. pylori complete genomes + manifest.tsv (Phase 18.8)
.github/workflows/          CI: runs the full pytest suite on every push/PR (Phase 18.10)
projects/                   per-organism project directories (config + input + output), not version-controlled
```

## Web dashboard

A local, single-user Streamlit app (`webapp/app.py`, `.venv/bin/streamlit run webapp/app.py`) mirrors every phase as an icon tile, shows live per-genome progress while a phase runs, and browses each phase's real output TSVs. Right after Integration sits a **Report** tile: project name; real per-database genome counts (from the download manifest below); real GCA/GCF duplicate vs. remaining genome counts (reusing the existing `select_non_redundant_genome_ids` dedup, not a new mechanism); real collection-date/geo-location coverage; and a per-phase expandable section listing each phase's real output files with row counts. All numbers are read directly from real files already on disk — nothing is estimated. Verified against this project's own real ~13,200-genome collection: 13,207 discovered, 3,726 real duplicates, 9,481 remaining, matching the already-documented real numbers exactly.

Two small, honest pieces of new tracking support the Report page:
- **`modules/download/manifest.py`** — an append-only per-source download record (`input/download_manifest.jsonl`), written by `download_genomes()` right after each source's own real download call reports its count. Projects whose genomes were acquired before this existed (or added via a local folder) simply have no manifest — the Report page says so rather than guessing.
- **`modules/download/biosample_metadata.py`** + `NCBI.fetch_biosample_metadata()` — for NCBI/GTDB-sourced genomes (GTDB resolves to real NCBI accessions internally), one combined `datasets summary genome accession ...` call per download fetches each accession's real BioSample `collection_date`/`geo_loc_name` and persists it to `input/metadata/biosample_metadata.tsv`. This generalizes what `manuscripts/case_study/run_case_study.py` previously did by hand for one curated subset. **Real, honest limitation**: only NCBI/GTDB are wired — ENA/BV-BRC/SRA/UniProt genomes get no row yet (same "not wired" pattern as DDBJ/IMG), and real public BioSample records frequently lack these fields entirely regardless of source (see Phase 14's limitations entry above). A project whose genomes predate this feature can be backfilled without re-downloading anything via `run_biosample_backfill.py --project NAME` (queries NCBI's metadata endpoint only, resumable, skips genome_ids that don't follow the NCBI/GTDB naming convention). Run for real on this project's own ~13,200-genome collection: 9,561/13,207 (72.4%) got a real collection date, 11,922/13,207 (90.3%) got a real geographic location, in ~6.5 minutes.

**Narrative + bilingual Word report** (`modules/project_report.py` + `modules/docx_report.py`): the Report page's `collect_report_data()` (project name/organism, genome acquisition, dedup, BioSample coverage, and all 13 phases' real done/pending status + output files) also drives a plain-English narrative `.txt` and a bilingual (English + Persian, one file, English section then a page break then a Persian section — same convention as this README) Word `.docx`, both written to `output/report/<project>_report.{txt,docx}`. `run_full_pipeline_phased.py` regenerates both automatically right after every real phase completes (`regenerate_project_report()`, best-effort — a report-writing problem never takes down an already-successful phase run) — the SAME two files are rebuilt in place each time, so the report grows to cover more phases as they finish rather than a new file being created per run. The Report page also has a manual "🔄 Regenerate" button for the same rebuild-from-disk-now behavior, plus a download button for the `.docx`. This mirrors a sibling project's own report feature on this machine (regenerate-from-real-files-on-disk, not literal text-append) at the maintainer's explicit request.

**ML Prediction tile** (webapp, right after Report): a form to pick/type a prediction target name (e.g. "AMR resistance", "Virulence potential", or anything else), upload a real labels TSV, choose a model, and run `modules.ml_prediction` in-process. Results for different targets are kept side by side under `output/ml_prediction/<slugified target>/`, browsable as expandable "Previous predictions". The target name is purely an organizational label — real phenotype labels always come from the uploaded file (see the ML section below for why the pipeline cannot generate these itself).

**QC result caching** (`modules/core/qc_cache.py`): the real, measured cost this closes — every resume used to re-parse and re-hash EVERY discovered genome (QC validation + standardization) before any phase could proceed, regardless of how many were already validated in an earlier run (~37ms/genome on this project's real ~9,500-genome collection, several real minutes on every single restart, and the confirmed real cause of a live run looking "stuck" right after every restart). A cached PASS is only trusted when its real standardized `.fna` output is STILL actually on disk (verified, never assumed) — the same "trust the real file, not a claim" resume-safety pattern the Annotation stage already used for its own `execute_plan()` fix below. Real, separate bug fixed alongside this in the same investigation: `modules/annotation/executor.py::execute_plan()` now cleans up a leftover output directory from a previously-interrupted tool run before retrying — Bakta/Prokka refuse to write into a pre-existing `--output` directory, so a genome interrupted once used to fail every future retry with that exact real error, forever, without ever getting a genuine second chance.

**QC Validation tile** (webapp, right after Get Genomes): real status view over the QC cache (how many genomes are already validated, real PASS/FAIL counts) and the most recent full `qc_report.tsv`. QC has no independent Run button of its own — it's a mandatory prerequisite of every phase, not a phase itself, so it always runs automatically (now cache-accelerated) whenever any phase below is run.

**Per-phase checkboxes + batch runs**: every one of the 13 phase tiles on the home page now has a checkbox (checked by default) — uncheck whichever you don't want, then hit "Run Selected" to run exactly that subset in one go (`run_full_pipeline_phased.py --phases 1,2,5`, new alongside the existing single `--phase`), instead of clicking into each phase's own page N times. Runs each selected phase in ascending order in one process, regenerating the project report after each; only the first phase in a batch pays the real QC re-validation cost now that it's cached.

**Real regression caught and fixed in the same investigation**: once QC started logging its own progress, a run interrupted during a LATER QC re-validation pass (after already making real, unfinished progress on a phase in an earlier session) made the Running Project panel's "Continue" button vanish entirely — the log's absolute-latest line was a QC line with no phase attribution, so `phase_progress()` fell through to "nothing in progress." Fixed with `_latest_phase_progress()` (webapp/app.py), which skips non-phase (QC) lines when deciding what a resume should continue.

## Beyond the roadmap: ML-based phenotype prediction

`modules/ml_prediction/` — a user-requested addition, **not** part of the audited roadmap Excel's 20 phases. It turns Phase 17's `IntegratedGenomeRow` (already-real per-genome AMR/virulence/TA/defense/mobile-element/MLST/lineage/plasmid/pangenome data) into a numeric feature matrix and wraps scikit-learn (`RandomForestClassifier` / `LogisticRegression`) for genotype→phenotype classification, all organism-agnostic: which fields are numeric vs. categorical is discovered from `IntegratedGenomeRow`'s own dataclass field types, never a hand-written gene/organism list.

- `feature_matrix.py` — numeric fields pass through as-is; categorical fields (including multi-value ones like `plasmid_replicons`) are one-hot encoded per real distinct value seen in the data, never a fixed vocabulary.
- `classifier.py` — real phenotype labels (drug susceptibility, outbreak risk, virulence potential — whatever a caller has real lab/surveillance records for) are **always caller-supplied**, same "never fetched or invented" contract as `epi_metadata`. Evaluation is cross-validation only (leave-one-out below 10 samples or with a rare class, stratified k-fold otherwise) — chosen from how much real labeled data is actually present, never a fixed k. No held-out "final" model is returned; every genome gets a genuine held-out prediction.
- `run_phenotype_prediction.py` (repository root, same standalone-script pattern as `get_genomes.py`) — `--project NAME --labels labels.tsv [--model random_forest|logistic_regression]`, writes `output/ml_prediction/{predictions,feature_importances}.tsv` + `summary.txt`.

**Real, honest limitation, stated explicitly**: this module is architecturally complete and unit-tested (feature extraction was also verified against this project's own real, if partial, integration data), but **no real phenotype-labeled dataset exists anywhere in this project** — the same gap already noted for AMR genotype-phenotype association. It has therefore been verified against real genomic *features*, not against a real labeled *outcome*; that is a materially lower claim than "verified against real data," kept distinct on purpose rather than blurred with a fabricated demonstration.

## Testing philosophy

- **Unit tests** (`pytest`) cover every module's logic with synthetic-but-realistic fixtures — command construction, output parsing, matrix/report building — without needing any external tool installed. Run with `.venv/bin/python3 -m pytest tests/ modules/download/test_download.py`.
- **Real-data verification** is conducted separately, through actual execution of `run_existing_project` against real genomes with the corresponding real tools installed. This practice reveals defects that unit tests are structurally incapable of detecting (e.g., a tool failing on real-world input shapes, two tools disagreeing on contig-naming conventions, or version drift in a reference database). Such defects are documented in the relevant module docstrings and commit history rather than concealed.
- **Real, committed end-to-end tests** (`tests/e2e/`, Phase 18) execute the actual `run_existing_project` entry point against a small, curated, real benchmark genome set (`tests/fixtures/benchmark_genomes/`), covering the external-tool-free path (discovery, QC, standardization, provenance) together with a reproducibility check (identical input executed twice must yield byte-identical output) on every continuous-integration run, supplemented by an opt-in MLST test that self-skips when `mlst_env` is not present. This suite identified two previously undetected defects in the core runner during Phase 18's development (documented in the corresponding limitations entries above); these defects were surfaced by genuine edge-case input rather than by schema validation alone.
- **Continuous integration** (`.github/workflows/tests.yml`) executes the full test suite automatically upon every push and pull request, so as to detect regressions prior to their integration into `main`.
- Each newly introduced phase is expected to adhere to both testing practices prior to completion, and this document is to be updated accordingly.

## Roadmap

The authoritative, continuously audited phase and subphase plan (comprising 20 phases in total) is maintained outside this repository, in the form of a spreadsheet: `Genomepipe_Roadmap_to_Manuscript_v2.xlsx` (an audited revision of the original plan, including phase-by-phase time estimates and the rationale underlying each departure from the original). The current copy may be obtained from the project maintainer for a complete subphase breakdown beyond the summary presented above in [Current status](#current-status).
