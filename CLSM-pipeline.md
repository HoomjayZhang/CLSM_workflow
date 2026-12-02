
# 01.Trim reads
### Statistics of raw metagenome reads using seqkit v. 2.8.1
```bash
for i in *_R1.fastq.gz
do
	sample="${i%*_*.fastq.gz}"
	echo "${sample}"
	seqkit stats -a -b -j 6  "${sample}"_R1.fastq.gz "${sample}"_R2.fastq.gz >"${sample}".seqkit.stats.txt
done
```

### Trim raw metagenome reads using kneaddata v. 0.8.0
```bash
for i in *_R1.fastq.gz
do
	sample="${i%*_*.fastq.gz}"
	echo "${sample}"
	kneaddata --input "${sample}"_R1.fastq.gz --input "${sample}"_R2.fastq.gz --output PATH --threads 12 --output-prefix "${sample}" --trimmomatic /software/anaconda3/pkgs/trimmomatic-0.39-1/share/trimmomatic-0.39-1 --trimmomatic-options SLIDINGWINDOW:4:20 --trimmomatic-options MINLEN:50 --serial --sequencer-source ${adapter} --bypass-trf --run-fastqc-start --run-fastqc-end  --reorder
done
```


# 02. Assemble metagenomes
### Generate metagenome assemblies from paired trimmed reads using MEGAHIT v. 1.2.9.
```bash
megahit -t 64 -1 "${sample}".clean_R1.fastq -2 "${sample}".clean_R2.fastq -o PATH --out-prefix "${sample}" --presets meta-large --continue
```


# 03. Bin contigs
## 03_1. Perform binning
### Bin assembly contigs sample on depths of coverage using metawrap v. 1.3.2.
```bash
metawrap binning  -o  PATH/Initial_binning -t 32 --metabat2 --maxbin2 --concoct -a ${contigs_file} "${sample}".clean_R1.fastq "${sample}".clean_R2.fastq
metawrap bin_refinement -o PATH/Bin_refinement -t 32 -A PATH/Initial_binning/metabat2_bins/ -B PATH/Initial_binning/maxbin2_bins/  -C PATH/Initial_binning/concoct_bins/ -c 50 -x 10
```

## 03_2. Evaluate the quality of bins
### Evaluate quality assessments generated using CheckM v. 1.1.3.
#### Information on genome completeness, contamination, strain heterogeneity
```bash
checkm lineage_wf PATH/mags/ PATH/mags_checkm/ -x fa -t 8
```
#### Phylogenetic markers found in each bin
```bash
checkm tree_qa PATH/mags_checkm/ > PATH/mags_checkm_tree_qa.txt
```

## 03_3. Dereplicate MAGs
### Dereplicate MAGs at 95% ANI using dRep v. 3.4.0.
```bash
dRep dereplicate -g mags_paths.txt -comp 50 -con 10 -sa 0.95 -p 60 PATH/mags_drep/
```


# 04. Annotate MAGs
## 04_1. Predict MAGs genes
### Predict MAG genes with Prodigal v. 2.6.3.
```bash
for filename in *.fa
	do
	mag=`samplename $filename .fa`
	prodigal -i $filename -a ${mag}_prodigal/${mag}.faa -d ${mag}_prodigal/${mag}.fna -f gff -p meta >${mag}_prodigal/${mag}.gff
done
```

## 04_2. Annotate gene functions
### Annotate MAG gene functions with eggNOG-Mapper v. 2.1.12.
```bash
for filename in *.faa
	do
	faa=`samplename $filename .faa`
	emapper.py -i ${filename} -o PATH/${faa} --data_dir /path/to/eggnog-mapper/database /path/to/eggnog-mapper/database/eggnog_proteins.dmnd -m diamond --pident 30 --query_cover 30 --dbmem --cpu 24 --seed_ortholog_evalue 1e-10 --temp_dir PATH
done
```


# 05. Classify MAGs and construct phylogenetic trees
## 05_1. Classify MAGs
### Classify MAGs using GTDB-Tk v. 2.4.0.
```bash
gtdbtk classify --mash_db PATH/tmp_dir --genome_dir /path/to/mags/ --out_dir PATH/ -x fa --cpus 16 --pplacer_cpus 16
```

## 05_2. Calculate MAG size
### Count the number of A, C, G, and T nucleotides (excluding Ns) in MAG FASTA files using QUAST.
```bash
for mag in *.fa
do
	prefix=`samplename $mag .fa`
	quast.py ${mag} -o PATH/${prefix}.report -t 4
done
```

## 05_3. Construct phylogenetic trees
### Construct bacterial and archaeal phylogenomic trees from concatenated marker-gene alignments using GTDB-Tk v. 2.4.0.

```sh
# Bacteria: 120 marker genes
gtdbtk infer \
    --msa_file PATH/gtdb_classify/align/tax.bac120.user_msa.fasta.gz \
    --out_dir PATH/gtdb_inferBac \
    --prefix tax --cpus 3

# Archaea: 53 marker genes
gtdbtk infer \
    --msa_file PATH/gtdb_classify/align/tax.ar53.user_msa.fasta.gz \
    --out_dir PATH/gtdb_inferArc \
    --prefix tax --cpus 3
```

### Visualize the phylogenomic trees using iTOL(https://itol.embl.de/).



# 06. Quantify MAG abundances
### Calculate the abundances of representative MAGs using CoverM v. 0.6.1.
```bash
for bam in *_sort.bam
do
    sample="${bam%_sort.bam}"
    coverm genome --bam-files "${bam}" --genome-fasta-directory /path/to/representative_mags/ -x fa --methods mean trimmed_mean relative_abundance rpkm tpm -o PATH/"${sample}".ANI95.mags.abundance.xls
done
```

# 07. Identify biosynthetic gene clusters (BGCs) 
### Identify BGCs in MAGs using antiSMASH v. 7.1.0.
```bash
for filename in /path/to/mags/*.fa
do
    mag=$(basename "$filename" .fa)
    antismash --genefinding-tool prodigal --hmmdetection-strictness relaxed --cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go --smcog-trees --output-dir PATH/antismash/${mag} "${filename}"
done
```

# 08. Assess taxonomic novelty
## 08_1 Compare CLSM MAGs with existing catalogs
### Compare lake genomes using dRep v. 3.4.0

#### Compare CLSM genomes with lake-derived genomes from GEM (Genomes from Earth's Microbiomes; Nayfach et al., 2021), LakePulse (Canadian lake MAG catalog; Garner et al., 2023), TPMC (Tibetan Plateau Microbial Catalog; Cheng et al., 2024), Swedish urban lakes (Rodríguez-Gijón et al., 2023), and boreal and subarctic lakes (Buck et al., 2021), using a 95% average nucleotide identity (ANI) threshold and a minimum alignment coverage of 30%.

```sh
dRep compare PATH/lake_genome_comparison \
    -g PATH/combined_lake_genome_paths.txt \
    --S_algorithm fastANI \
    --clusterAlg average \
    -sa 0.95 -nc 0.30 \
    -p 60
```

## 08_2 Identify putatively novel genome-based species

#### Identify putatively novel genome-based species by integrating dRep clustering results and GTDB species-level assignments.
#### A CLSM representative genome was classified as novel only when its dRep cluster contained no genomes from any of the reference lake catalogs and it lacked a GTDB species-level assignment.

```sh
python3 - <<'PY'
import csv
import re
from pathlib import Path

data = Path("../data")
out = Path("../results")
out.mkdir(parents=True, exist_ok=True)

def read(name):
    with (data / name).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def genome_id(x):
    x = re.sub(r"\.(fa|fna|fasta)$", "", x.strip())
    return re.sub(r"\.bin\.?(\d+)$", r".bin.\1", x)

reps = [genome_id(r["genome"]) for r in read("catalog_lists/CLSM.csv")]
clusters = {genome_id(r["genome"]): r["cluster"]
            for r in read("novelty/Cdb_r.csv")}
species = {genome_id(r["genome"]): r["Species"].strip()
           for r in read("novelty/GTDB_species_assignments.csv")}

catalogs = ["GEM_lakes", "Canada_lakes", "TPMC_lakes",
            "Sweden_urban_lakes", "Boreal_and_subarctic_lakes"]
references = {genome_id(r["genome"])
              for catalog in catalogs
              for r in read(f"catalog_lists/{catalog}.csv")}

assert len(reps) == len(set(reps))
assert (set(reps) | references).issubset(clusters)
assert all(species.get(g, "").startswith("s__") for g in reps)

reference_clusters = {clusters[g] for g in references}
novel = [g for g in reps
         if clusters[g] not in reference_clusters and species[g] == "s__"]

with (out / "novel_species_representatives.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["genome"])
    writer.writerows([[g] for g in novel])

print("Number of novel genome-based species:", len(novel))
PY
```
#### The combined lake-genome comparison results were also used for subsequent filtering and representative-genome selection to construct the Global Non-redundant MAGs Catalog of Lakes (GNML).



# 09. Characterize the metabolic potential of novel species
### Characterize the metabolic potential of novel genome-based species using METABOLIC v. 4.0.0.

```sh
perl /path/to/METABOLIC/METABOLIC-G.pl -in-gn /path/to/novel_mags/ -t 40 -o PATH/METABOLIC_output
```


# 10. Statistical analyses
## 10_1. Identify unique and shared species
### Unique and shared species across the five climatic-geographical zones were identified and visualized using ′UpSetR′ package in R.

```r
library(UpSetR)

otu <- read.csv("species.csv", header = TRUE, row.names = 1)
otu1 <- otu
otu1[otu1 > 0] <- 1

pdf("SpeciesVenn.pdf", width = 18, height = 9)
upset(otu1, nintersects = 500, order.by = "freq", text.scale = 2)
dev.off()
```


## 10_2. Test differences among climatic-geographical zones

### Significant differences of gene abundances and environmental factors across the five zones were compared using one-way ANOVA followed by Tukey's HSD test (P < 0.05) in R.

```r
fit <- stats::aov(TPM ~ Group, data = dat)
tukey <- stats::TukeyHSD(fit, "Group", conf.level = 0.95)
multcompView::multcompLetters4(fit, tukey)
```

### Differences in community composition were assessed using PERMANOVA via ′vegan′ package in R.

```r
set.seed(123)
vegan::adonis2(
    otu ~ group, data = meta,
    permutations = 999, method = "jaccard"
)
```

## 10_3. Random forest models
### Random forest regression models were fitted using the ′randomForest′ package in R, with missing environmental values imputed beforehand using the ′missForest′ package.

```r
set.seed(123)
imputed <- missForest::missForest(
    xmis = env2,
    maxiter = 10,
    ntree = 500,
    mtry = floor(sqrt(ncol(env2))),
    replace = TRUE,
    decreasing = FALSE,
    backend = "randomForest",
    verbose = TRUE
)

set.seed(123)
rf_fit <- randomForest::randomForest(
    y ~ ., data = dat,
    importance = TRUE, ntree = 1000
)
randomForest::importance(rf_fit, type = 1)
```


## 10_4. Linear and quadratic regression and AIC model selection
### Linear and quadratic regression models were fitted using the lm() function in R, with the model having the lower Akaike information criterion (AIC) selected. 

```r
lm0 <- stats::lm(KO ~ 1, data = df)
lm1 <- stats::lm(KO ~ Env, data = df)
lm2 <- stats::lm(KO ~ Env + I(Env^2), data = df)

best_model <- if (AIC(lm2) < AIC(lm1)) lm2 else lm1
p_overall <- stats::anova(lm0, best_model)[["Pr(>F)"]][2]
```


## 10_5. Assess functional redundancy

## 10_5_1. Compare taxonomic and functional composition
#### Taxonomic and functional abundances were summarized at the phylum/subphylum and KEGG superpathway levels, respectively, using the ′dplyr′ package in R. Abundances were normalized to percentages within each sample and visualized using the ′ggalluvial′ and ′ggplot2′ packages.

```r
relative_abundance <- sweep(
    abundance_matrix, 2, colSums(abundance_matrix), "/"
) * 100

ggalluvial::geom_alluvium(
    ggplot2::aes(fill = phylumpro), alpha = 1
)
```


## 10_5_2. Construct taxon-function bipartite networks
#### Taxon (phylum/subphylum)-function (KEGG-superpathway) bipartite networks were visualized using ′bipartite′ package in R.

```r
otu <- t(read.csv("Total.csv", header = TRUE, row.names = 1))

bipartite::plotweb(
    otu, method = "normal", labsize = 1,
    y.width.low = 0.1, y.width.high = 0.1,
    arrow = "no", text.rot = 90
)
```

## 10_5_3. Relate taxonomic and functional diversity

```r
dat <- read.csv("Diversity.csv", check.names = FALSE)

fit <- stats::lm(Function ~ Tax, data = dat)
summary(fit)$r.squared
```

## 10_5_4. Null model
### The relative contributions of deterministic and stochastic processes in shaping microbial community composition were estimated using the ′NST′ package in R, with 1,000 randomizations and 999 bootstrap iterations.

```r
tnst <- NST::tNST(
    comm = comm, group = group,
    rand = 1000, output.rand = TRUE, nworker = 80
)

nst.bt <- NST::nst.boot(
    nst.result = tnst,
    group = NULL,
    rand = 999,
    trace = TRUE,
    two.tail = FALSE,
    out.detail = FALSE,
    between.group = FALSE,
    nworker = 80
)

stochastic_percent <- nst.bt$NST.summary[, "obs.NST"] * 100
deterministic_percent <- 100 - stochastic_percent
```

