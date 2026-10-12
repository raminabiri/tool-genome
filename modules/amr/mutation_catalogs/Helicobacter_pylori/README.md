# Helicobacter pylori mutation catalog

1. Reference: H. pylori 26695 (`GCF_000008525.1`), Bakta coordinates on contig 1:
   rrl 445337-448223 (+), rrs 1207581-1209081 (-), gyrA 752512-754995 (+),
   rdxA 1013553-1014185 (-), frxA 687928-688581 (+), rpoB(C) 1268377-1277049 (-).
2. Rebuild: `scripts/build_mutation_reference.py --genome <26695.fna> --gene rrl:1:445337:448223:+ ... -o reference_genes.fna`
3. Numbering checked on 400 real genomes (2026-10-09): rrl 2058/2059 sit in the
   macrolide motif `GACGG[A]AAGAC` (= H. pylori A2142/A2143); A2143G 15%, A2142G 2.5%,
   neighbours 2057/2060 invariant. gyrA N87/D91 = reference N/D, 19% / 8% changed.
4. Catalog rows must be reviewed by the researcher before publication.
