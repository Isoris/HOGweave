# How HOGweave works, on one real case

*Gar* = haplotype of *Clarias gariepinus*, *Mac* = haplotype of *C. macrocephalus*, both from one F1 hybrid assembly (fClaHyb). Results are COMPUTED on unpublished data and may change with the next gene-family catalogue.

## Eight steps, from copies to clusters

![Eight steps, from copies to clusters](method_eight_steps.png)

Steps and counts of one run (1 December 2026) on the TRIM16-like and related copies (purple) and the C-type lectins (green). The pictures in steps 2, 4, 5 and 6 show the hatching enzymes; step 3 is a drawing. In step 4, a square is a duplication and a circle is a speciation (species overlap among the drawn copies); grey symbols have weak support. The tree is cut at the Gar-Mac ancestor.

Step 3 counts the matches supported by neighbouring genes. Step 4 counts include residual groups (22 of 99 and 26 of 90), which may hold more than one ancestral gene. Step 6 counts the links between cluster loci that share a tree group.

**Limit.** The counts are provisional: the run predates the root rule of 8 December 2026, and SPEC.md marks group tables of that age [METHOD NOT YET CORRECT]. No gain or loss is inferred from one assembly per species.

Source: `make_hog_eight_steps.py` of the slide folder (18 Dec 2026), md5 `38bd7f2c81e0281981c88a34d908163c`.

## From alike proteins to ancestral genes

![From alike proteins to ancestral genes](method_network.png)

**Problem.** 25 hatching-enzyme genes carried one family label. Likeness alone does not say whether they share one ancestor.

**1 Network.** 316 catfish proteins. A line joins two proteins that share 4-letter words (Jaccard at least 0.05). Position and distance in the drawing have no meaning. Orthogroup 2 runs into its grey relatives (3,817 lines to one other orthogroup), so the network draws no border between ancestors.

**2 Tree groups.** Each orthogroup is cut at the Gar–Mac ancestor of the gene tree. One label becomes four ancestral genes.

**3 Location.** The four groups are placed back on the chromosomes: two clusters and one pair of single genes.

**Limit.** The network was drawn by a script for this figure, not by a HOGweave command.

Source: `make_hog_method.py` of the slide folder (18 Dec 2026), md5 `fed142e03ba45a828df82193d165e346`.

## Duplication and speciation nodes

![Duplication and speciation nodes](method_tree.png)

A node is a duplication when the same species is found on both sides of it, and a speciation when it is not. Links between copies are not used for this.

Grey symbols are nodes below the support cutoffs (SH-aLRT 80, UFBoot 95). The split of gene 1 into Gar and Mac copies is one of them. A block of copies from one species can therefore mean copying after the split, or older copies made alike by gene conversion.

**Limit.** `hogweave family tree-figure` draws the same kind of figure for any family.

Source: `make_figures_v3.py` of the slide folder (18 Dec 2026), md5 `c28a91c29f2d51a9eee6e5bad1954e5c`.
