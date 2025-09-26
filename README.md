# Genotype calling on 16,891 _Mycobacterium tuberculosis_ isolates

This includes:

* 2659 isolates from the Wellcome Trust Sanger Institute pilot study, provided as FASTQs
* 3922 isolates from the NIH-NIAID TB Portals collection, provided as FASTQs
* 10,310 isolates from the CRyPTIC study, provided as genome assemblies in FASTA format

Since we were unable to run GATK HaplotypeCaller on the CRyPTIC data, an alternative
workflow was designed using BCFtools mpileup.

This pipeline was run on the Sasquatch High Performance Compute Cluster at
Seattle Children's Research Institute. The pipeline was developed by Lindsay
V. Clark at Research Scientific Computing, Seattle Children's Research Institute
in collaboration with Christoph Grundner and Vishant Boradia.

In some places in the code, analysis of the Wellcome Trust samples is labeled
as "ORIG3K".

## To run pipeline

The file `env/nextflow.yml` can be used to build the Nextflow environment if needed.

``` bash
mamba activate nextflow

nextflow run \
    from_fasta.nf \
    -profile sasquatch \
    -resume
```

## Obtaining the CRyPTIC dataset

``` bash
tmux new -s grundner

cd /data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gatk

mkdir -p data/cryptic

cd data/cryptic

wget --recursive --no-parent -R "index.html*" -e robots=off https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/pubs/gwas2022/data/velvet/
```

## Obtaining the TB Portals dataset

This is downloaded with fasterq-dump.  I checked to confirm that there is no overlap
of SRA IDs with the original dataset.

Some of the accessions took multiple tries to download.  I had to skip some just
for the sake of getting the pipeline run in a reasonable time.

Let's try getting a list of what is completed:

``` bash
grep "SRATOOLS_FASTERQDUMP" .nextflow.log | less

grep "Cached process > TBPORTAL:SRATOOLS_FASTERQDUMP" .nextflow.log > tbportal_cached.txt
grep "SRATOOLS_FASTERQDUMP" .nextflow.log | grep "exit: 0" > tbportal_completed.txt
```

## Copying FASTQs from Wellcome Trust dataset

FASTQs were copied over from an earlier analysis.

``` bash
mkdir -p fastq

rsync -rzP /data/rss/helens/grundner_c/grundner/BobMorrison/Drug.Resistance.Genomes.Search/FASTQ/ fastq
```
