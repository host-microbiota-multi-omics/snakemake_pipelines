# Snakemake pipelines

This repository contains a collection of snakemake pipelines optimised for Mjolnir.

## 0. Prepare the working directory

## Get the Snakemake profile config

```sh
mkdir my_working_dir
cd my_working_dir
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/config.yaml
```

## Create a screen session

Give it `hmmo` (host-microbiota multi-omics) or any other name.

```sh
screen -S hmmo
```

Ctr+a+d to get out from the screen session.

## 1. Preprocessing

### Get the code

```sh
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/1_preprocessing.smk
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/1_preprocessing.yaml
```

### Prepare the config file

```sh
nano 1_preprocessing.yaml
```

### Execute the pipeline

```sh
screen -r hmmo
module load snakemake/9.9.0 miniconda/py39_25.9.1-1
snakemake -s 1_preprocessing.smk --cores 8 --profile .
```

## 2. Host genomics

### Create the environments and scripts in your working directory

The pipeline creates its conda environments (skmer and plotting) from the files below the first time it runs.

```sh
mkdir environments scripts
wget -P environments https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/environments/skmer.yaml
wget -P environments https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/environments/plot.yaml
wget -P scripts https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/scripts/pcoa_from_distance.py
wget -P scripts https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/scripts/heatmap_from_distance.py
wget -P scripts https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/scripts/reads_per_sample.py
```

### Get the code

```sh
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/2_genomics.smk
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/2_genomics.yaml
```

### Prepare the config file

```sh
nano 2_genomics.yaml
```

### Execute the pipeline

```sh
screen -r hmmo
module load snakemake/9.9.0 miniconda/py39_25.9.1-1
snakemake -s 2_genomics.smk --cores 8 --profile .
```

If conda fails with a `CondaToSNonInteractiveError` (Terms of Service not accepted for `repo.anaconda.com`), tell conda to use only conda-forge before running snakemake. The environments of this pipeline only need conda-forge and bioconda, so the Anaconda default channels are not required, and this setting changes no configuration file.

```sh
export CONDA_DEFAULT_CHANNELS=conda-forge
```

## 3. Microbial metagenomics (MAG catalogue generation)

### Get the code

```sh
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/3_metagenomics.smk
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/3_metagenomics.yaml
```

### Prepare the config file

```sh
nano 3_metagenomics.yaml
```

### Execute the pipeline

```sh
screen -r hmmo
module load snakemake/9.9.0 miniconda/py39_25.9.1-1
snakemake -s 3_metagenomics.smk --cores 8 --profile .
```

## 4. Microbial metagenomics (MAG quantification)

### Get the code

```sh
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/4_metagenomics2.smk
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/4_metagenomics2.yaml
```

### Prepare the config file

```sh
nano 4_metagenomics2.yaml
```

### Execute the pipeline

```sh
screen -r hmmo
module load snakemake/9.9.0 miniconda/py39_25.9.1-1
snakemake -s 4_metagenomics2.smk --cores 8 --profile .
```

## 5. Microbial metagenomics (MAG annotation)

### Add the gtdbtk environment yaml to the environments directory

```sh
wget -P environments https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/environments/gtdbtk.yaml
```

### Get the code

```sh
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/5_metagenomics3.smk
wget https://raw.githubusercontent.com/host-microbiota-multi-omics/snakemake_pipelines/refs/heads/main/5_metagenomics3.yaml
```

### Download the KEGG KOfam profiles into your working directory

```sh
wget https://www.genome.jp/ftp/db/kofam/profiles.tar.gz
tar -xzf profiles.tar.gz
rm profiles.tar.gz
```

This creates the `profiles` folder, which the pipeline concatenates and indexes (`hmmpress`) into `profiles/kofams.hmm` before annotating the MAGs.

### Prepare the config file with the paths

```sh
nano 5_metagenomics3.yaml
```

### Execute the pipeline

```sh
screen -r hmmo
module load snakemake/9.9.0 miniconda/py39_25.9.1-1
snakemake -s 5_metagenomics3.smk --cores 8 --profile .
```
If conda fails with a `CondaToSNonInteractiveError` (Terms of Service not accepted for `repo.anaconda.com`), remember to tell conda to use only conda-forge before running snakemake.
