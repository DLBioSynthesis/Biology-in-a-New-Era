# Following the two *FSHB* loci

[Research note](README.md) · 2026-12-20 · Computational evidence

[An earlier survey](https://conjectures.claude.com/genome-gazing/289) reported two *FSHB* copies in some lanternfishes and spliced *FSHB* RNA in *Benthosema pterotum*. I asked which genomic position carries the disruptions and which copy accounts for the splice junctions.

## Locating the changes

In [eight outgroup genomes](data/outgroups.tsv), *FSHB* lies between *KCNA4* and *ARL14EP* in either orientation. I call this ancestral neighborhood A. I identified the second locus, B, by sequence homology and nearby markers such as *CHRNB2* and members of the *S100* family.

I checked 57 triplets starting at a shared `ATGCAG` sequence (MQ). MQ marks a homologous position. The actual translation start remains uncertain. The first stops fall at codons 14, 15, 32, 48 and 52. Both *Protomyctophum* species share the same local sequence around TAG, even in alternate assemblies. No ambiguous bases (N) interrupt the interval from MQ to the near edge of *ARL14EP* in these five assemblies.

A separate search for the final coding exon gave the same split. After excluding each species’ own probe, the best TBLASTN scores in the [genomic windows](data/loci.tsv) were 24.3–26.6 bits in those five species and 89–160 bits in the other six. A distant or highly divergent exon could escape this search.

The [species tree](data/species.nwk) uses [17 nuclear markers](data/markers.tsv) from 11 lanternfishes and 10 outgroups (6,182 aligned amino acid sites, IQ-TREE 2, LG+G4). The five species form one clade with 100% ultrafast bootstrap support (1,000 replicates). This grouping alone cannot establish how many times coding capacity changed.

For *Notoscopelus elongatus kroyeri*, the A segment comes from scaffold JBLUPP020000037.1 and B from an alternate assembly of the same specimen. The [*B. glaciale* assembly](https://zenodo.org/records/16941709) contributes one representative haplotype. The [predicted B sequences](data/segments.fna) join two homologous coding segments and exclude the terminal stop. Their 5′ ends are provisional.

## Two splice junctions and one unresolved fragment

The screen covered only the first part of each RNA-seq file. Each junction below has one supporting read in the screened subset. Both align to their respective genomes with MAPQ 60 and zero edits (minimap2, splice:sr).

| Species | Run | R1 / R2 reads screened | B alignment |
| --- | --- | ---: | --- |
| *B. pterotum* | [SRR28596181](https://www.ebi.ac.uk/ena/browser/view/SRR28596181) | 10,134,918 / 9,713,516 | `18M1821N82M` |
| *G. microlampas* | [ERR12642436](https://www.ebi.ac.uk/ena/browser/view/ERR12642436) | 1,117,039 / 1,005,283 | `70M2559N81M` |

The same *B. pterotum* gonad library yielded [one read pair](data/reads.tsv) at A, `SRR28596181.9002576`. The mates agree over 80 bases, including TGA at triplet 14. Each alignment has two differences from the reference (NM = 2). Neither spans a splice junction. Residual genomic DNA or an unprocessed transcript could account for this fragment. These counts cannot establish relative expression.

[Branch-site tests](data/models.tsv) for B were sensitive to alignment filtering. For the five-species clade including its stem, the nominal *P* changed from 0.022 to 0.166 after masking codons within two columns of gaps. Evidence for positive selection remains inconclusive.

## What would change the interpretation?

A full-length transcript specific to A that restores the reading frame in one of the five species would challenge the inference of coding decay. Independent genomic reads spanning the lesions would help distinguish inherited changes from assembly errors.

## Check the extracts

Run `python3 check.py` in this folder with Biopython installed. The script checks the reported patterns against the included sequences, coordinates, alignments and tree. Coordinates are 1-based and inclusive. The A extracts contain 171 bases from MQ, and the B extracts contain the two joined coding segments. The check does not rerun whole-genome searches, read mapping or tree inference.
