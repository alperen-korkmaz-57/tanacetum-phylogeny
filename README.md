# Nuclear vs. plastid phylogenies of *Tanacetum*

Do the nuclear (ITS) and plastid (trnH-psbA) markers tell the same story about
how *Tanacetum* species are related? This repository rebuilds both trees from
the published dataset of Sonboli et al. (2012), checks that the pipeline
reproduces the paper's key observations, and compares the two trees.

![Tanglegram of the ITS and trnH-psbA trees](results/figures/tanglegram.png)

**Figure.** Maximum-likelihood trees from ITS (left) and trnH-psbA (right) for
70 samples (66 *Tanacetum*, 2 control taxa, 2 outgroups). Branches below
SH-aLRT 80 % or UFBoot 95 % are collapsed. Lines connect the same sample in both
trees; grey lines that cross join samples whose position is unresolved in at
least one tree and are not conflicts. Red marks the two samples placed in
contradicting well-supported clades.

## Question

The nuclear and plastid genomes of a plant can record different histories.
In the tribe Anthemideae, to which *Tanacetum* belongs, nuclear and plastid
markers have produced conflicting trees, explained by hybridisation and
incomplete lineage sorting (Himmelreich et al. 2012; Konowalik et al. 2015).
Sonboli et al. (2012) sequenced one nuclear (ITS) and one plastid (trnH-psbA)
marker for the same *Tanacetum* specimens, but published only the tree from
the combined data. This repository analyses the two markers separately to ask
where they agree, where they conflict, and which marker carries the signal
behind the paper's groups. The project grew out of my work on *Tanacetum*
taxonomy in a TÜBİTAK STAR project.

## Data

- **Samples:** 66 *Tanacetum* samples, 2 control taxa (*T. tatsienense*,
  *T. microphyllum*) and 2 outgroups (*Tanacetopsis eriobasis*,
  *Sclerorhachis platyrhachis*), taken from the appendix of Sonboli et al.
  (2012). Both markers come from the same herbarium specimen for each sample.
  See [`data/sonboli2012_accessions.tsv`](data/sonboli2012_accessions.tsv).
- **Outgroups** follow Naderifar et al. (2023).
- All 169 accession numbers were checked against NCBI. One typo in the paper
  (*T. corymbosum*) was corrected; three taxa have since been renamed on NCBI
  (see the `note` column).
- Following the paper, the ITS dataset contains ITS1 + ITS2 only; the 5.8S gene
  was removed using motifs taken from the annotated outgroup record.

## Methods

| Step | Tool | Script |
|---|---|---|
| Marker survey on NCBI | Biopython (Entrez) | `analysis/01_count_sequences.py`, `analysis/02_download_sequences.py` |
| Dataset building, 5.8S removal | Biopython | `analysis/03_build_dataset.py` |
| Alignment | MAFFT v7.526, L-INS-i | `scripts/01_align.sh` |
| ITS2 deletion check | Biopython | `analysis/04_find_its2_deletion.py` |
| Trees | IQ-TREE 2.0.7, ModelFinder, 1000 UFBoot + 1000 SH-aLRT | `scripts/02_tree.sh` |
| Tree comparison | Biopython, matplotlib | `analysis/05_compare_trees.py` |

A clade is called *well supported* when SH-aLRT ≥ 80 % and UFBoot ≥ 95 %.

**Differences from the paper:** maximum likelihood instead of Bayesian
inference; markers analysed separately instead of combined; no manual
alignment editing; gaps treated as missing data instead of coded as characters.

## Results

**Reproducing the paper.**
- A 17-column gap in ITS2 is shared by all *Tanacetum* samples and absent from
  *T. tatsienense* and the outgroups, matching the ITS2 deletion reported by
  Sonboli et al. (2012; they give 19 bp).
- In the ITS tree, all samples except *T. tatsienense* form a well-supported
  clade (98.9/100), in line with the paper's exclusion of this species from
  *Tanacetum*.

**Comparing the markers.**

| | ITS | trnH-psbA |
|---|---|---|
| Aligned length (columns) | 494 | 420 |
| Best-fit model (BIC) | TNe+R2 | TPM3+F+R2 |
| Well-supported clades | 14 | 5 |
| Near-zero branches | 48 / 137 | 92 / 137 |

Two well-supported placements conflict between the trees
([`results/conflicts.tsv`](results/conflicts.tsv)):

| Sample | ITS clade | trnH-psbA clade |
|---|---|---|
| *T. joharchii* | with *T. kotschyi*, *T. griffithii*, *T. paleaceum* … (92.9/99) | with *T. bamianicum*, *T. turcomanicum*, *T. walteri* (92.7/96) |
| *T. nitens* | with *T. haussknechtii* (86.8/98) | with *T. germanicopolitanum* (82/98) |

**Interpretation.** Inside *Tanacetum* both markers vary little, which agrees
with the paper's finding of low sequence divergence and an unresolved tree
(Sonboli et al. 2012). The plastid marker is the weaker of the two: most of its
branches have near-zero length, and even two samples of the same species
(*T. balsamita*, *T. kotschyi*) do not group together. Its few well-supported
groups still matter. The *T. bamianicum*–*T. turcomanicum*–*T. walteri* group,
which the paper reports as a supported clade (section *Asterotricha*), appears
only in the trnH-psbA tree, which suggests that its support in the combined
analysis comes mainly from the plastid data. Both conflicts involve
well-supported placements, and for *T. joharchii* both markers come from the
same herbarium specimen, so mixed-up samples are an unlikely cause.
Hybridisation followed by chloroplast capture, incomplete lineage sorting
among recently diverged species, or chance support near the thresholds could
each explain them; two markers cannot tell these apart.

## Limitations

- Only two markers, both with little variation inside *Tanacetum*; most
  relationships stay unresolved.
- Gaps are treated as missing data, so indels such as the ITS2 deletion carry
  no weight in the trees (the paper coded them as characters).
- No Artemisiinae taxa are included, so the paper's placement of
  *T. tatsienense* in that subtribe cannot be tested here; the data only show
  that it falls outside the other *Tanacetum* samples.
- Some conflicting supports lie close to the thresholds (e.g. 82/98 for
  *T. nitens*); a formal topology test would be the next step.
- The trnH-psbA alignment (420 columns) is shorter than the paper's
  (544 columns) because the paper also aligned many distant genera.

## How to run

```bash
conda env create -f environment.yml -n phylo
conda activate phylo
export NCBI_EMAIL="you@example.com"   # required by NCBI

python analysis/03_build_dataset.py
bash scripts/01_align.sh
python analysis/04_find_its2_deletion.py
bash scripts/02_tree.sh
python analysis/05_compare_trees.py
```

Scripts 01 and 02 document the marker survey and are not needed to rebuild the
trees.

## References

- Sonboli A, Stroka K, Kazempour Osaloo S, Oberprieler C (2012). Molecular
  phylogeny and taxonomy of *Tanacetum* L. (Compositae, Anthemideae) inferred
  from nrDNA ITS and cpDNA trnH–psbA sequence variation. *Plant Syst Evol*
  298: 431–444. https://doi.org/10.1007/s00606-011-0556-6
- Naderifar M, Sonboli A, Kazempour Osaloo S (2023). *Tanacetum isfahanicum*
  (Compositae-Anthemideae), a new species from Iran and its phylogenetic
  position based on nrDNA ITS data. *Turk J Bot* 47: 323–330.
  https://doi.org/10.55730/1300-008X.2769
- Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software
  version 7. *Mol Biol Evol* 30: 772–780. https://doi.org/10.1093/molbev/mst010
- Minh BQ et al. (2020). IQ-TREE 2: new models and efficient methods for
  phylogenetic inference in the genomic era. *Mol Biol Evol* 37: 1530–1534.
  https://doi.org/10.1093/molbev/msaa015
- Kalyaanamoorthy S et al. (2017). ModelFinder: fast model selection for
  accurate phylogenetic estimates. *Nat Methods* 14: 587–589.
  https://doi.org/10.1038/nmeth.4285
- Hoang DT et al. (2018). UFBoot2: improving the ultrafast bootstrap
  approximation. *Mol Biol Evol* 35: 518–522.
  https://doi.org/10.1093/molbev/msx281
- Himmelreich S, Breitwieser I, Oberprieler C (2012). Phylogeny, biogeography,
  and evolution of sex expression in the southern hemisphere genus
  *Leptinella* (Compositae, Anthemideae). *Mol Phylogenet Evol* 65: 464–481.
  https://doi.org/10.1016/j.ympev.2012.07.001
- Konowalik K et al. (2015). Detecting reticulate relationships among diploid
  *Leucanthemum* Mill. (Compositae, Anthemideae) taxa using multilocus species
  tree reconstruction methods and AFLP fingerprinting. *Mol Phylogenet Evol*
  92: 308–328. https://doi.org/10.1016/j.ympev.2015.06.003
