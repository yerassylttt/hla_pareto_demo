# HLA alleles: Pareto task inference

Analysis notebooks exploring trade-offs in HLA binding/recognition, Pareto task inference, and validation with IEDB data.

## Contents
- `01_data_processing.ipynb` – preprocess inputs and generate intermediate data
- `02_pareto_task_inference.ipynb` – infer Pareto tasks and trade-offs
- `03_iedb_validation.ipynb` – validate against IEDB binding data
- `data/` – input and intermediate datasets
- `results/` – exported tables
- `figures/` – generated plots

## Setup

### Conda
```bash
conda env create -f environment.yaml
conda activate hla-parti
```

### Pip
```bash
python -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

## Run
Run the notebooks in order (1 → 3). Important plots are saved in the `figures/` folder.

## Data description

### Input file
`data/500nm_binding_proportions_raw.csv`

This file contains allele–dataset–level peptide binding proportions derived from predicted MHC class I binding affinities.

#### Peptide datasets

Peptide datasets were obtained from two sources listed in `data/meta_data/proteomes.csv`:

1. **TCIA** — Tumor-specific neoantigens for 19 tumor types.
2. **UniProt** — Proteomes of 47 human pathogens and human.

For UniProt proteomes, all possible 9-mer peptides were generated using a sliding window across all proteins.  
Datasets exceeding 100,000 peptides were randomly downsampled to 100,000 peptides; smaller datasets were kept intact.

TCIA datasets did not substantially exceed the 100,000-peptide threshold and therefore were not downsampled.  
Note that TCIA peptides are **not restricted to 9-mers**.

#### HLA allele dataset

HLA class I alleles were taken from the allele frequency resource and organized in `data/hla_frequent.csv`.  
Alleles were classified into four categories:

- widespread very frequent
- widespread frequent
- local frequent
- detected only

All **118 alleles** from the first three categories were included.  
Additionally, **500 alleles** from the *detected only* category were randomly sampled, resulting in a total of **618 alleles**.

#### Binding prediction and filtering

Binding affinities between all peptide–allele pairs were predicted using **MHCflurry 2.0** [1].  
Pairs with predicted affinity **≤ 500 nM** were considered binding; pairs with affinity > 500 nM were discarded.

#### Binding proportion calculation

For each allele–dataset pair, the binding proportion was calculated as

$$
\frac{\text{number of peptides bound by allele } X}
{\text{number of unique peptides bound by any allele}}
$$

This definition excludes peptides that are not bound by any allele and normalizes the binding signal by the effective size of the peptide set.

### IEDB binding scores
`data/IEDB_binding_scores.csv`

The same peptide sets used in the generation of binding proportions were used here.  
TCIA datasets were filtered to include only 9-mers.

The IEDB dataset was filtered to include class I allele–peptide pairs with binding affinity <500 nM. Alleles with fewer than 600 binding peptides were excluded. For each remaining allele, a position weight matrix (PWM) was calculated assuming positional independence:

$$
P(p \mid al) = \prod_{pos=1}^{9} P(aa_{pos} \mid al, pos).
$$

We also calculated a background amino-acid distribution from the pooled peptide datasets:

$$
P(p \mid bg) = \prod_{pos=1}^{9} P(aa_{pos} \mid bg, pos).
$$

For each peptide–allele pair, we computed the likelihood ratio:

$$
\frac{P(p \mid al)}{P(p \mid bg)} =
\prod_{pos=1}^{9}
\frac{P(aa_{pos} \mid al, pos)}{P(aa_{pos} \mid bg, pos)},
$$
which measures how much more compatible a peptide is with an allele-specific motif than with a generic peptide model.

This quantity was converted to a log-likelihood ratio (LLR):

$$
\log \frac{P(p \mid al)}{P(p \mid bg)} =
\sum_{pos=1}^{9}
\log \frac{P(aa_{pos} \mid al, pos)}{P(aa_{pos} \mid bg, pos)}.
$$

Before further analysis, low-information peptides were filtered. TCIA datasets are enriched for presented peptides, whereas UniProt-derived datasets contain many peptides unlikely to bind any allele. To reduce this bias, peptides were ranked by their maximum LLR across alleles, and the lowest 50% were removed using a global threshold.

For each peptide, LLR values were mean-centered across alleles, and a softmax transformation was applied to convert the vector of allele scores into a probability distribution over alleles. These values represent relative competitive weights of alleles for a given peptide.

For each allele, the softmax values were averaged across all peptides in a dataset to obtain a single allele–dataset value.

Finally, allele- and dataset-specific main effects were removed by centering the resulting matrix by mean allele and mean dataset scores, yielding an allele–dataset specialization matrix.

### Dataset distance
For multidimensional scaling (MDS), we estimate divergence between peptide sets. We do not use Jaccard distance because the datasets are very sparse (the combined datasets are on the order of $10^6$, while the entire universe of 9-mers is $20^9$). We first compute a PWM for each dataset and then compute divergence between the resulting probability distributions. We use Hellinger distance because it is among the simplest metrics for probability distributions:

$$
H(P, Q)=\frac{1}{\sqrt{2}}||\sqrt{P}-\sqrt{Q}||_2
$$

We then apply it position-wise and compute the average distance.

## Pareto task inference
For Pareto task inference, the ParTI MATLAB package [2,3] was used. Output archetype positions and t-ratio test results are presented in the notebooks and stored in `data/parti_output/HLA_parti_full.mat` for MHCflurry-based binding proportions and `data/parti_output/HLA_parti_IEDB.mat` for IEDB-based specialization scores.

## Viewing interactive figures

Some figures in this repository are saved as interactive **HTML files**. These files must be opened in a web browser to render correctly.

## References
1. O’Donnell, T. J., Rubinsteyn, A., & Laserson, U. (2020). *MHCflurry 2.0: improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing.* Cell systems, 11(1), 42-48.
2. Shoval, O., Sheftel, H., Shinar, G., Hart, Y., Ramote, O., Mayo, A., ... & Alon, U. (2012). *Evolutionary trade-offs, Pareto optimality, and the geometry of phenotype space.* Science, 336(6085), 1157-1160.
3. Hart, Y., Sheftel, H., Hausser, J., Szekely, P., Ben-Moshe, N. B., Korem, Y., ... & Alon, U. (2015). *Inferring biological tasks using Pareto analysis of high-dimensional data.* Nature methods, 12(3), 233-235.
4. Vita, R., Mahajan, S., Overton, J. A., Dhanda, S. K., Martini, S., Cantrell, J. R., ... & Peters, B. (2019). *The immune epitope database (IEDB): 2018 update.* Nucleic acids research, 47(D1), D339-D343.
5. Charoentong, P., Finotello, F., Angelova, M., Mayer, C., Efremova, M., Rieder, D., ... & Trajanoski, Z. (2017). *Pan-cancer immunogenomic analyses reveal genotype-immunophenotype relationships and predictors of response to checkpoint blockade.* Cell reports, 18(1), 248-262.
6. UniProt Consortium. (2015). *UniProt: a hub for protein information.* Nucleic acids research, 43(D1), D204-D212.
