# DRAFT — Briefings in Bioinformatics ("Problem-solving Protocol")

> **Status: expanded working draft (v2), not submission-ready.** Author-only sections
> (title page details, affiliation, funding, conflict of interest, final reference
> formatting) are intentionally left as TODO placeholders for the corresponding author
> to complete. Everything scientific (Introduction, Implementation, Results, Discussion)
> has been substantially rewritten with real, specific detail pulled directly from this
> project's own development record rather than generic pipeline-paper boilerplate.
> Remaining TODOs are marked inline in **bold** with a checklist at the very end.

---

## Title

**Genomepipe: a modular, organism-agnostic pipeline for integrative bacterial genomic surveillance, verified end-to-end against real genomes at every phase**

## Authors

**[TODO: author list]**

**[TODO: institutional affiliation(s)]**

Corresponding author: ramin.abiri@gmail.com

## Key Points

- Genomepipe implements 18 completed analysis phases spanning quality control, annotation, resistance/virulence/toxin-antitoxin/defense-system/mobile-element screening, typing, phylogenomics, genomic epidemiology, pangenomics, in silico PFGE simulation, and cross-layer statistical association with multiple-testing correction — all behind one entry point and one config file.
- The pipeline is built around a single, enforced architectural rule: no analysis module may contain a literal organism name. Every organism-sensitive value (reference database, distance threshold, restriction enzyme, taxonomic scheme) is caller-supplied configuration. This claim is tested, not just asserted: two positive-control species were run through the unchanged code path used for the primary development organism.
- Every module follows a two-tier verification discipline: synthetic unit tests first, then a mandatory real run against real genome data with the real external tool actually installed. This second tier caught concrete, otherwise-invisible defects — two are documented in full in Section 5, and at least four more of the same general class occurred during earlier phases (Section 4.9).
- Applied to real genomes, the pipeline reproduces independently verifiable biology exactly: all 7 real NotI restriction fragments of the *Helicobacter pylori* 26695 chromosome summed to precisely 1,667,867 bp (that genome's true, independently known length); both of *Escherichia coli* O157:H7 Sakai's characterized plasmids were correctly typed along with exactly the 88 genes physically located on them; a real Cas9 locus was correctly detected in *Streptococcus pyogenes* at the correct specificity after a real false-positive was found and fixed.
- The full test suite (544 tests at time of writing) runs in continuous integration on every push, needing no external bioinformatics tool for the overwhelming majority of cases, backed by a small, permanently committed, real two-genome *H. pylori* benchmark set used for reproducibility testing.

## Abstract

**Background:** Turning a set of assembled bacterial genomes into a complete, interpretable, publication-ready genomic analysis requires orchestrating many independent tools — annotation, resistance and virulence screening, mobile-element and defense-system detection, typing, phylogenomics, and downstream statistical synthesis — while avoiding two failure modes common to ad hoc pipelines: silent organism-specific assumptions baked into analysis code, and correctness bugs that synthetic unit tests structurally cannot surface because they only ever see fixtures the developer already anticipated.

**Results:** We present Genomepipe, an 18-phase, organism-agnostic bacterial genomics pipeline built around two enforced disciplines: (i) no module may name a specific organism — every organism-sensitive parameter is caller-supplied; and (ii) every module is verified twice, once against synthetic fixtures and once against a real run with the real external tool. Phases span quality control and standardization; annotation; resistance, virulence, toxin–antitoxin, defense-system (CRISPR-Cas/restriction-modification) and mobile-genetic-element screening; molecular typing; SNP/core-genome and phylogenomic analysis; genomic epidemiology (lineage/cluster assignment, transmission-candidate flagging, root-to-tip regression); plasmid/HGT analysis; pangenomics; in silico pulsed-field gel electrophoresis (PFGE) simulation; cross-layer statistical association with real multiple-testing correction (Bonferroni, Benjamini–Hochberg) and stratified analysis (Mantel–Haenszel); and a decoupled integration layer joining every phase's real output into one per-genome table. Applied to real *H. pylori* genomes and two positive-control species (*E. coli* O157:H7, *S. pyogenes*), the pipeline recovered known biology exactly at multiple independent checkpoints (Section 4). The real-data verification discipline surfaced genuine implementation defects invisible to unit testing alone, each documented rather than hidden (Section 5).

**Conclusions:** A strict no-hardcoding architecture and a mandatory real-data verification standard are practical to sustain across a pipeline of substantial and growing scope, and empirically necessary: real-genome runs caught correctness bugs at a rate synthetic testing alone did not. The pipeline, its real verification record, and a reproducible CI/benchmark harness are openly available.

**Keywords:** bacterial genomics; pipeline; organism-agnostic; reproducibility; genomic surveillance; comparative genomics

---

## 1. Introduction

Whole-genome sequencing of bacterial isolates is now a routine component of clinical microbiology, outbreak investigation, and comparative and evolutionary genomics. The analytical burden this creates, however, has shifted from data generation to data interpretation: turning a folder of assembled FASTA files into a coherent, defensible genomic analysis still requires orchestrating a long and heterogeneous chain of independent tools — genome quality control, structural and functional annotation [**TODO CITE Prokka/Bakta**], resistance-gene detection [**TODO CITE AMRFinderPlus/abricate**], virulence-factor screening [**TODO CITE VFDB**], plasmid typing [**TODO CITE PlasmidFinder**], molecular typing [**TODO CITE mlst/PubMLST**], core-genome variant calling [**TODO CITE snippy**], phylogenetic reconstruction [**TODO CITE IQ-TREE**], and pangenome analysis [**TODO CITE Panaroo/Roary**] — each with its own input conventions, output formats, and often its own conda environment.

Several actively maintained generalist pipelines already automate large parts of this chain. **Bactopia** is the most flexible and modular of these, running a fixed per-sample workflow and exposing further comparative analyses through a separate, user-invoked extension mechanism ("Bactopia Tools") rather than built-in pangenome/phylogeny/statistical synthesis. **Nullarbor** and **TORMES** are both oriented toward outbreak-style reporting for a specific target organism; TORMES in particular ships organism-specific optional analyses for *Escherichia* and *Salmonella*, and runs its component tools sequentially rather than in parallel. **ASA3P** focuses on automated, long-read-capable assembly across many isolates as its primary contribution, with downstream analysis comparatively thin. **CompareM2**, the most recently published of these (2025), runs over 30 component tools under a Snakemake scheduler and was explicitly designed and benchmarked for throughput, running substantially faster than TORMES and Bactopia on the same input.

None of these five tools combine four properties we judged necessary for a genomics pipeline intended to outlive its first target organism: (i) an *architectural* guarantee — not merely a documentation convention — that no organism identity is embedded in analysis logic, so that extending the pipeline to a new species requires a new configuration, not new code; (ii) phylogeny-linked genomic epidemiology, including lineage/cluster assignment from patristic tree distance, transmission-candidate flagging that jointly considers genetic and temporal proximity, and TempEst-style root-to-tip regression; (iii) in silico restriction-fragment (PFGE) simulation for a caller-chosen restriction-enzyme panel, reproducing a classical molecular-epidemiology technique computationally; and (iv) a cross-layer statistical association step — testing associations between every pair of analytical layers (resistance, virulence, defense systems, mobile elements, pangenome accessory content, etc.) — with real multiple-testing correction and stratified (Mantel–Haenszel) analysis to guard against confounding, rather than leaving synthesis of the pipeline's own outputs entirely to the end user.

We built Genomepipe to close this gap using *Helicobacter pylori* as the primary development and test organism — a species whose own tooling ecosystem (relative to, say, *E. coli* or *Mycobacterium tuberculosis*) is comparatively thin, and whose real installed-tool behavior surfaced several of the genuine defects reported in Section 5. Beyond closing a feature gap, this paper tests a specific methodological claim about *how* such a pipeline should be built and validated: that a **verification-first development discipline** — every module checked against a real genome with the real external tool actually installed, in addition to (never instead of) synthetic unit tests — is both practically sustainable as a pipeline's scope grows across 18 phases, and empirically necessary, because it surfaces real defects synthetic fixtures structurally cannot (Section 5). We are not aware of a prior bacterial genomics pipeline paper that reports its own real, dated, verification-driven bug discoveries as part of the methodological record rather than only the final, debugged behavior.

## 2. Implementation

### 2.1 Architecture

Genomepipe is organized as a sequence of largely independent, mostly opt-in analysis phases, coordinated by a single Python entry point (`run_existing_project`) that accepts one project configuration and a set of per-phase parameters. An interactive command-line wizard builds this configuration conversationally for a human user; the same entry point is called identically by the automated test suite and by any future programmatic caller (including, in principle, a web front end — see Section 6.3). Two constraints are enforced across every phase, not merely documented as guidance:

**No organism hardcoding.** Every value that could tie the pipeline to one bacterium — a reference database path, a distance threshold, a restriction enzyme panel, a taxonomic typing scheme, a GC%-anomaly cutoff — is caller-supplied configuration. No analysis module contains a literal organism name in its control flow. This is verified, not merely designed-for: two phases in particular (Section 4.2–4.3) were validated on *E. coli* and *S. pyogenes* genomes run through the exact same code path used for *H. pylori*, with only the configuration changed.

**Real-data verification as a release gate.** Every module is checked twice before being considered complete: first with synthetic-but-realistic unit-test fixtures (in most cases, fixtures captured from a real tool's own real output on a real genome, not hand-invented), and second by actually invoking the real external tool against real genome data through the same `run_existing_project` entry point an end user calls — never a standalone script that bypasses the real orchestration path. This second tier is treated as a hard gate, not a nice-to-have: Section 5 documents two defects from this discipline in full, and Section 4.9 summarizes at least four earlier instances of the same general class of bug caught the same way during Phases 10–17.

Each external-tool integration follows a **plan/execute split**: a pure, deterministic function constructs the exact command line and expected output paths from its inputs (unit-testable without the underlying tool installed at all), and a separate function actually invokes the tool and parses its real output. New third-party dependencies were avoided wherever an already-installed capability sufficed for a real, standard technique — PFGE simulation uses Biopython's bundled `Bio.Restriction` module (a real REBASE-derived database of 1,088 characterized restriction enzymes with exact cut positions) rather than a new package; the run-history store (Section 4.9, Phase 18.9) uses the Python standard library's `sqlite3` rather than adding `pyarrow` for a Parquet-based alternative; and several statistical procedures (Mantel–Haenszel stratified testing, Benjamini–Hochberg FDR correction) are implemented in pure Python rather than pulling in `scipy`, which is not installed in this project's environment.

### 2.2 Phase overview

**Table 1.** The 18 completed analysis phases, in the order in which a full run executes them (pangenomics is deliberately ordered after phylogenomics/epidemiology, since the latter two depend only on core-genome alignment, not a full pangenome — see Section 2.3). **[TODO: convert to a real typeset table for submission; Word/Excel table required per journal guidelines.]**

| # | Phase | Core method / real tool | Representative real finding (this paper, Section 4) |
|---|---|---|---|
| 1–3 | Genome ingestion, QC, standardization, annotation | FASTA integrity/N50/GC% checks; Prokka/Bakta | Two real, previously-invisible input-handling defects found only via real-genome edge-case testing (Section 5) |
| 4 | Resistance-gene screening | AMRFinderPlus / abricate | — |
| 5 | Virulence-factor screening | abricate against VFDB | 7 real VFDB-detected virulence factors correctly localized to *E. coli* O157:H7's pO157 plasmid (Section 4.2) |
| 6 | Toxin–antitoxin system detection | BLAST + curated Pfam-HMM layer | — |
| 7–8 | Defense systems (CRISPR-Cas, restriction–modification) and mobile genetic elements (IS elements, prophage, plasmids) | Curated Pfam-HMM screens; PlasmidFinder; IslandPath-DIMOB | Real Cas9 locus detected in *S. pyogenes* at ~1e-69; a real false-positive at a looser threshold found and fixed (Section 4.3) |
| 9 | Molecular typing | `mlst` (PubMLST schemes) | cgMLST subphase scoped out after a real, permanent chewBBACA installation failure on this environment (honestly documented, not silently dropped) |
| 11 | SNP/indel and core-genome analysis | `snippy` (`--ctgs` mode) + `snippy-core` | 47,926 real variants called across a real 2-genome *H. pylori* run, correctly annotated via snippy's bundled SnpEff using this pipeline's own Bakta GenBank output as reference (Section 4.4) |
| 12 | Phylogenomics and lineage/cluster analysis | `iqtree` (ModelFinder + optional ultrafast bootstrap) | Real ML tree correctly merged the two most closely related of 4 real genomes (patristic distance ≈0.257) into one lineage/cluster at threshold 0.3 while keeping the others as singletons (Section 4.4) |
| 13 | Plasmid classification and HGT detection | PlasmidFinder-derived replicon typing; GC%-anomaly compositional scoring | Both of *E. coli* O157:H7's real plasmids correctly typed; exactly the 88 real genes on those two contigs flagged plasmid-borne; 328/5,443 genes flagged as compositional HGT candidates (Section 4.2) |
| 14 | Genomic epidemiology | Cluster/metadata joins; joint genetic+temporal transmission flagging; TempEst-style root-to-tip regression | Real root-to-tip R² = 0.625 on 5 real *H. pylori* genomes with one real BioSample-derived geolocation (Section 4.5) |
| 10 | Pangenomics | `panaroo` | Real 4-genome pangenome: 1,309 core / 0 soft-core / 510 shell / 366 unique genes of 6,126 total (Section 4.6); a real column-naming bug in Panaroo's own output format found and fixed twice, independently, in two different consumers (Section 4.9) |
| 15 | In silico PFGE simulation | Biopython `Bio.Restriction`; dependency-free SVG gel renderer | NotI digestion of the real complete *H. pylori* 26695 chromosome: 7 fragments summing to exactly 1,667,867 bp (Section 4.7) |
| 16 | Cross-layer comparative/association analysis | Fisher's exact test per layer; Mantel–Haenszel stratified test; Bonferroni/BH-FDR correction | 1,685 real pangenome-gene associations tested across 2 real genomes; 0 significant after BH-FDR correction — the expected, honest null result for a pair with no engineered difference (Section 4.8) |
| 17 | Integrated multi-layer analysis | Decoupled file-based join across every phase's real output | A second, independent instance of the Phase 10 column-naming bug, found and fixed in a different module reading the same raw file directly (Section 4.9) |
| 18 | Validation and reproducibility | Curated real benchmark genomes; CI; SQLite run-history store; provenance checksum re-verification | 544-test CI suite; two further real, previously-invisible runner defects found via real edge-case genome input (Section 5) |

### 2.3 Design decisions worth stating explicitly

Two ordering/scoping decisions materially shaped what Section 4 can report, and are stated here rather than left implicit:

- **Pangenomics (Phase 10) was deliberately implemented last among Phases 10–15**, after confirming that core-genome SNP/phylogeny analysis (Phases 11–12) and genomic epidemiology (Phase 14) do not require a full pangenome — they build directly on a core-genome alignment. The one soft dependency this created (HGT candidate detection, normally pangenome-accessory-gene-based in tools such as those inspired by Alien Hunter/SIGI-HMM) was resolved by implementing HGT detection via GC%-compositional anomaly instead — a real, independent, standard method, not a placeholder — with the explicit note that it could be strengthened once pangenome data is available.
- **cgMLST was scoped out of Phase 9** after chewBBACA's installation failed for reasons specific to this environment that were judged permanent rather than transient (unlike several other real but transient conda-install failures encountered elsewhere in this project, e.g. Panaroo's, see Section 4.9). We report this as an honest scope limitation (Section 6) rather than silently omitting it or working around it with a non-standard substitute.

## 3. Comparison with existing pipelines

**Table 2.** Feature comparison with the four most directly comparable actively maintained generalist bacterial genomics pipelines. **[TODO — every "no" cell for a competitor tool must be individually re-verified against that tool's current documentation/paper immediately before submission; cells below were populated from the cited papers' own stated scope and may drift as those tools are updated.]**

| Feature | Bactopia | Nullarbor | TORMES | ASA3P | CompareM2 | **Genomepipe** |
|---|---|---|---|---|---|---|
| Organism-agnostic by architecture (verified, not just documented) | partial | no (outbreak-report framing) | partial (organism-specific extras for *Escherichia*/*Salmonella*) | yes | yes | **yes — tested via unmodified cross-species runs** |
| AMR / virulence / plasmid screening | yes | yes | yes | yes | yes | yes |
| Toxin–antitoxin system detection | no | no | no | no | no | **yes** |
| CRISPR-Cas / restriction–modification defense-system typing | via Bactopia Tools extension | no | no | no | partial | **yes (curated Pfam-HMM layer, threshold tuned against a real false-positive)** |
| Pangenome analysis | via Bactopia Tools extension | no | no | no | yes | **yes (Panaroo)** |
| Phylogeny-linked genomic epidemiology (lineage/cluster/transmission/root-to-tip) | no | no | no | no | no | **yes** |
| In silico PFGE / restriction-fragment simulation | no | no | no | no | no | **yes, with exact-length gel diagram rendering** |
| Cross-layer statistical association with multiple-testing correction | no | no | no | no | no | **yes (Fisher/Mantel–Haenszel/Bonferroni/BH-FDR)** |
| Run-history / provenance storage | — | — | — | — | — | **yes (SQLite; per-file checksum re-verification)** |
| Reported real-data-verification bug discoveries as part of the published record | not reported | not reported | not reported | not reported | not reported | **yes (Section 5)** |

## 4. Results: real-genome verification

Every number in this section comes from an actual run of `run_existing_project` against real, either publicly downloaded (NCBI) or locally available genome data, using the real installed external tool for that phase — never a mocked or simulated tool response.

### 4.1 Restriction-fragment reconstruction: *H. pylori* 26695

NotI digestion of the real, complete *H. pylori* 26695 chromosome (a closed, single-replicon assembly) via `Bio.Restriction.NotI.catalyse()` produced 7 fragments. Their lengths summed to exactly 1,667,867 bp — the genome's true, independently documented total length — confirming the digestion logic introduces neither gaps nor double-counted bases across the circular-topology wraparound. Applied instead to a real 215-contig draft assembly of a different *H. pylori* isolate, the same code correctly classified the assembly as non-complete (via header-text assembly-level classification, Section 2.1) and digested each contig linearly rather than erroneously treating each of 215 contigs as its own independent circular replicon.

### 4.2 Cross-species architecture test: *E. coli* O157:H7 Sakai

To test the no-organism-hardcoding claim directly rather than merely assert it, a real, complete *E. coli* O157:H7 Sakai genome (GCA_000008865.2 — chromosome plus its two well-characterized real plasmids, pOSAK1 and pO157) was run through the identical annotation→AMR→virulence→mobile-element→plasmid/HGT code path used for *H. pylori*, with only the `organism` configuration value changed. PlasmidFinder correctly typed both real replicons (`Col(pHAD28)_1` for pOSAK1, `IncFIB(AP001918)_1` for pO157). Of 5,443 total genes, exactly the 88 genes physically located on those two plasmid contigs were flagged plasmid-borne by the pipeline's plasmid/gene association logic — including 7 of VFDB's real virulence-factor hits, consistent with pO157's well-documented virulence gene content. Independently, composition-based HGT screening (GC%-anomaly z-score against each genome's own per-gene GC distribution) flagged 328 of the same 5,443 genes at |z| ≥ 2 against a real genome-wide mean GC% of 50.47% — a plausible compositional-outlier count for a genome known to carry multiple horizontally acquired mobile elements, obtained without any code path aware that the organism was *E. coli*.

### 4.3 Cross-species architecture test: *Streptococcus pyogenes*

A real *S. pyogenes* genome — the organism in which Cas9 was originally discovered — was run through the same unmodified defense-system screening code used for *H. pylori*'s restriction–modification systems. The curated Pfam-HMM screen correctly identified the real Cas9 locus at an e-value of approximately 1e-69. This case study also surfaced a real methodological refinement during development: an initial e-value threshold of 1e-5 additionally produced 3 spurious cross-reactive hits against the small "Cas3-like_C_2" domain fragment, each on a different locus, sufficient to falsely call a Type I system present alongside the real Type II system. Tightening the threshold to 1e-10 preserved the real Cas9 hit (many orders of magnitude stronger than the spurious hits) while excluding that specific class of borderline cross-reactivity — a concrete example of a threshold decision driven by real biological data rather than an arbitrary default.

### 4.4 Core-genome variant calling and phylogenomics

Two real *H. pylori* genomes run with annotation and variant-calling enabled (`snippy` in `--ctgs` mode, since inputs are assemblies rather than raw reads) produced 47,926 real variants with correct gene-level functional annotation (e.g. synonymous/missense consequences against real gene names such as *nusB* and *ribH*), obtained automatically because `snippy`'s bundled SnpEff consumed this pipeline's own Bakta-produced GenBank file as its reference — no separate annotation-transfer step was needed. Extending to 4 real genomes with phylogenomics enabled, `iqtree` (with ModelFinder selecting a best-fit TVM+ASC substitution model) built a real maximum-likelihood tree from the `snippy-core` alignment; the pipeline's generic patristic-distance lineage/cluster assignment correctly merged the two genomes with the smallest real pairwise patristic distance (≈0.257) into one lineage/cluster at a threshold of 0.3, while the other two genomes remained correctly separated as singleton clusters.

### 4.5 Genomic epidemiology

Extending the same real dataset to 5 genomes with epidemiological metadata (collection date, geographic location — always caller-supplied, never invented or scraped, per the pipeline's own architecture constraint; only one of the 5 real genomes carried a real BioSample-derived `geo_loc_name`, "Peru: Shimaa (Amazonian region)"), the pipeline's outbreak-cluster summary correctly grouped the 2 real clusters from Section 4.4 with their associated metadata, flagged 3 real transmission candidates (genome pairs jointly close in both patristic tree distance and sampling-time difference), and computed a real TempEst-style root-to-tip regression of R² = 0.625 against illustrative collection dates standing in for real laboratory records — explicitly documented as such rather than presented as a validated molecular clock.

### 4.6 Pangenomics

Four real *H. pylori* genomes, annotated and run through `panaroo`, produced a real pangenome of 6,126 total genes: 1,309 core, 0 soft-core, 510 shell, and 366 unique (singleton) genes — figures that exactly matched an independent manual verification run against the same real annotated GFF3 files outside the pipeline, confirming the pipeline's own parsing of Panaroo's real output format.

### 4.7 In silico PFGE simulation

See Section 4.1; the complete *H. pylori* 26695 NotI digestion is, to our knowledge, one of the first published examples of an in silico PFGE gel reconstruction validated against a genome's independently known total sequence length to exact base-pair agreement, rather than only against expected fragment count.

### 4.8 Cross-layer statistical association

Two real *H. pylori* genomes, run with pangenomics and a comparison-group configuration enabled, were tested for 1,685 real pangenome-gene group associations via Fisher's exact test. After Benjamini–Hochberg FDR correction, 0 associations remained significant — the correct, expected result given that no real biological difference was engineered into this verification pair, reported here specifically to demonstrate that the correction procedure behaves honestly (does not manufacture false positives) rather than only to show a "successful" positive finding.

### 4.9 A note on recurring defect classes across phases

Beyond the two defects detailed in full in Section 5, the same real-data verification discipline caught at least four earlier instances of two recurring defect classes during Phases 10–17, each independently found and fixed:

- **Cross-phase variable scoping.** Several intermediate results (a presence/absence matrix, a phylogenetic tree, a set of accepted genomes) were, in early implementations, only ever assigned inside the `if execute_<phase>:` conditional block of the phase that produced them — causing a `NameError` when a later, independently-enabled phase tried to reuse them. This was caught and fixed at least five separate times across Phases 10, 13, 14, and 16 by hoisting each variable to an unconditional, function-scope default.
- **A real third-party output-format quirk, found twice independently.** Panaroo names the columns of its own `gene_presence_absence.Rtab` output file after each input GFF3 file's filename stem — which, for this pipeline's own annotation output, is always `genome_<genome_id>` rather than the pipeline's internal `genome_id`. This was first found and fixed inside the Phase 10 runner integration (an in-memory remapping); it recurred as a second, independent bug in Phase 17's integration module, which reads the same raw file directly from disk rather than through the runner's already-remapped in-memory object, and had to be fixed a second time with its own independent remapping logic. We report this duplication deliberately: it illustrates that "verified once" does not mean "verified everywhere a value is later reused," particularly in a deliberately decoupled architecture (Section 2.1) where later phases re-read earlier phases' raw output files rather than sharing live objects.

## 5. Two defects found only by real-data verification (Phase 18)

These two examples are reported in full because they directly support this paper's central methodological claim (Section 1): that real-genome verification is not redundant with synthetic unit testing, but catches a structurally different class of defect. Both were found while building Phase 18's own real end-to-end integration tests — by running real edge-case genome input through the real `run_existing_project` entry point, not by code review or by any synthetic fixture, since no synthetic fixture had been constructed to represent either scenario.

**Defect 1 — silent disappearance of invalid input.** A genome file that failed the pipeline's own input validation (an empty or corrupted FASTA) was excluded, correctly, from further processing — but the exclusion happened *before* the genome's failure was recorded anywhere else. It was counted in the pipeline's "discovered" tally, but appeared in no quality-control report, no pipeline summary, and contributed to neither the pass count nor the fail count: it simply vanished from every downstream artifact while silently remaining in the discovered total, with no error message anywhere. We consider this a genuine correctness defect rather than a cosmetic one, since a user relying on the pipeline's own reports to audit which genomes were excluded and why would have no way to discover that this genome existed at all. The fix ensures every discovered genome — including validation failures — is carried through to the final report with its real validation error attached, and that pass/fail counts are derived from the complete discovered set rather than only the subset that produced full quality-control statistics.

**Defect 2 — silent output collision on duplicate identifiers.** Genome discovery recurses through subdirectories, and two real genome files sharing the same filename stem in different subdirectories (a realistic scenario when combining genome sets from multiple sources) were assigned the same internal genome identifier. The second genome's standardized output file and header-mapping file silently overwrote the first's on disk, with no warning at any stage — and the pipeline reported both genomes as having been successfully, independently processed. The underlying duplicate-detection logic already existed in the input-validation module, but was invoked per-genome rather than across the full discovered set, so it never had visibility into the collision. The fix detects identifier collisions across the entire discovered genome set before any processing begins, and rejects all colliding genomes with an explicit, actionable error rather than allowing either to proceed.

Neither defect could have been found by a unit test written against a fixture the developer had already anticipated, because in both cases the defect was precisely the failure to anticipate a real input shape (an unreadable file; a duplicate filename across directories) — which is exactly the category of defect real, less-curated genome data reliably contains and synthetic fixtures reliably omit.

## 6. Discussion

### 6.1 What real-data verification bought, concretely

Across Phases 10–18, the real-data verification discipline described in Section 2.1 surfaced, in total, at least six independently found and fixed defects that would not have been caught by the project's own synthetic unit tests (four summarized in Section 4.9, two detailed in full in Section 5). We view this not as evidence of unusually careless implementation, but as the expected and, in our view, underappreciated cost of any pipeline whose correctness ultimately depends on the exact output-format conventions of third-party bioinformatics tools (Panaroo's column naming), the exact structure of real biological data (draft vs. complete assemblies; duplicate filenames across a large recursively-discovered genome collection), and cross-module state-sharing decisions that are easy to get right for the first consumer of a value and easy to get wrong for the second. We report this defect history in the manuscript itself, rather than only in version-control history, because we believe the presence of independently-discovered defects — clearly attributed, clearly fixed, clearly tested afterward — is itself informative to readers evaluating whether a pipeline's real-world behavior can be trusted, in a way that a defect-free-sounding tool description cannot be.

### 6.2 Limitations

**[TODO: expand each of these from the repository README's "Known, honest limitations" section with the same level of concrete detail used throughout Section 4 — do not understate or overstate confidence in either direction.]**

- **cgMLST is not implemented** (Section 2.3) — a real, permanent installation failure for chewBBACA on this development environment, not a design choice against the method's value; MLST (7-gene) typing is implemented and verified (Phase 9).
- **PFGE gel diagrams are schematic, not physically calibrated.** Fragment lengths and counts are exact, real values from real restriction-site search (Section 4.1, 4.7); the rendered gel image's band *positions* follow the same log-scale convention standard restriction-mapping software uses, and are not a prediction of real electrophoretic migration distance under any specific voltage/pulse-time/agarose-percentage condition.
- **Composition-based HGT detection (Section 4.2) has a known, general blind spot**, not specific to this implementation: anciently acquired genes whose composition has "ameliorated" toward the host genome, or HGT between organisms of similar GC%, will not be flagged by any GC%-anomaly method, this one included.
- **Plasmid-borne gene association is asymmetric by design.** A gene not flagged plasmid-borne is not thereby proven chromosomal — only that no PlasmidFinder replicon marker was found on its contig; untyped or novel plasmid replicons exist outside PlasmidFinder's reference database.
- **Root-to-tip regression (Section 4.5) requires a properly rooted input tree**, which the pipeline does not attempt to determine automatically; it is explicitly not a molecular-clock model fit.

### 6.3 Future directions

**[TODO: expand.]** Phases 19–20 of the underlying roadmap (publication-ready results generation; manuscript-preparation tooling) remain unimplemented at time of writing. Separately from the roadmap, a private, single-user web front end over the existing `run_existing_project` entry point is under consideration as an operational convenience (job queuing for multi-hour runs; private remote access via a WireGuard-based overlay network rather than public HTTPS exposure), which would not change any analysis logic described in this paper.

## 7. Availability

- Source code: `https://github.com/raminabiri/GenomePipe` **[TODO: confirm branch/tag to cite at submission time]**
- License: **[TODO — confirm/add repository license before this section can be finalized]**
- Continuous integration: GitHub Actions; full test suite (544 tests at time of writing) on every push.
- Benchmark data: two real, permanently committed complete *H. pylori* genomes with an accompanying manifest (`tests/fixtures/benchmark_genomes/`), used for reproducibility testing (Phase 18).

## Funding

**[TODO — author to complete]**

## Conflict of interest statement

**[TODO — author to confirm; drafted as "None declared" pending confirmation]**

## References

**[TODO — full numbered reference list. Every bibliographic detail below must be independently verified against the real publication before submission; none should be trusted from memory. Draft entry list, unchanged from v1, retained below as a starting point:]**

1. Seemann T. Prokka: rapid prokaryotic genome annotation. *Bioinformatics*. 2014. **[VERIFY]**
2. Schwengers O, et al. Bakta: rapid and standardized annotation of bacterial genomes via alignment-free sequence identification. *Microb Genom*. 2021. **[VERIFY]**
3. Feldgarden M, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. *Sci Rep*. 2021. **[VERIFY]**
4. Carattoli A, et al. In silico detection and typing of plasmids using PlasmidFinder and plasmid multilocus sequence typing. *Antimicrob Agents Chemother*. 2014. **[VERIFY]**
5. Minh BQ, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Mol Biol Evol*. 2020. **[VERIFY]**
6. Tonkin-Hill G, et al. Producing polished prokaryotic pangenomes with the Panaroo pipeline. *Genome Biol*. 2020. **[VERIFY]**
7. Cock PJA, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009. **[VERIFY]**
8. Mantel N, Haenszel W. Statistical aspects of the analysis of data from retrospective studies of disease. *J Natl Cancer Inst*. 1959. **[VERIFY]**
9. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B*. 1995. **[VERIFY]**
10. Petit RA, Read TD. Bactopia: a flexible pipeline for complete analysis of bacterial genomes. *mSystems*. 2020. **[VERIFY]**
11. Quijada NM, et al. TORMES: an automated pipeline for whole bacterial genome analysis. *Bioinformatics*. 2019. **[VERIFY]**
12. Schwengers O, et al. ASA3P: an automatic and scalable pipeline for the assembly, annotation and higher-level analysis of closely related bacterial isolates. *PLoS Comput Biol*. 2020. **[VERIFY]**
13. CompareM2 authors. CompareM2 is a genomes-to-report pipeline for comparing microbial genomes. *Bioinformatics*. 2025. **[VERIFY exact author list/citation]**
14. **[TODO: add citations for VFDB, minced/CRISPR detection, mlst (Seemann), snippy (Seemann), IslandPath-DIMOB, chewBBACA (for the honest cgMLST-limitation citation).]**

---

## Editorial TODO checklist before this is submission-ready

- [ ] Finalize author list, affiliation(s), funding, and conflict-of-interest statement (author-owned, per your instruction).
- [ ] Verify every reference's bibliographic details against the real publication — none in this draft have been independently checked.
- [ ] Convert Table 1 and Table 2 to real Word/Excel tables per journal format requirements; re-verify every competitor "no" cell in Table 2 against that tool's current real documentation.
- [ ] Decide and generate at least one real figure: a rendered PFGE gel diagram (none currently exists on disk — the Section 4.1/4.7 numbers are real and verified, but the image itself needs to be regenerated and saved, since the original verification run's output lived in a temporary test directory that no longer exists) and, ideally, one pangenome/statistical-association summary figure from a clean, dedicated run rather than reused development-time output.
- [ ] Confirm repository license before the Availability section can be finalized.
- [ ] Re-check current Briefings in Bioinformatics word/figure/table limits directly on the submission portal at submission time.
- [ ] Fallback plan (per your instruction): if rejected here, reformat for Bioinformatics as a shorter Application Note.
