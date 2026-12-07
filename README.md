# STOAT (Snarl Tree Orchestrated Association Test)

<p align="center">
    <a href="https://isocpp.org/"><img src="https://img.shields.io/badge/C++-17-blue.svg"></a>
    <a href="https://github.com/vgteam/libbdsg/releases/tag/v0.3"><img src="https://img.shields.io/badge/bdsg-0.3-green.svg"></a>
    <a href="https://quay.io/repository/patou/stoat"><img src="https://quay.io/repository/patou/stoat/status"></a>
</p>

## Overview

![](docs/stoat.overview.svg)

STOAT extracts the genotypes (~allele counts) of each snarl (~bubble) for a set of samples, and tests the association with a phenotype.
The samples can be either the haplotypes in the pangenome (`stoat graph`) or new samples genotyped using the pangenome beforehand (`stoat vcf`).

In the cartoon above, three paths/alleles are genotyped and tested for the *yellow* snarl. 
The *red* snarl is tested separately, even if not on the reference genome.
It would be the case if the *blue* path was the reference path and that *red* snarl represented a variant within an insertion (relative to the reference).

The two take-home messages are that:

1. Snarls (bubbles) are tested independently in their "simplified" form, i.e. without taking into account nested snarls. 
2. All snarls are tested, even if they are not on the reference path and deeply nested in the graph.

## Dependency

Manual installation : 

STOAT's dependencies (`jansson`, `Protobuf`, `Boost`, `htslib`, `valgrind`) can be installed by running

```
sudo apt-get install build-essential cmake pkg-config libjansson-dev protobuf-compiler libprotoc-dev libprotobuf-dev libboost-all-dev libhts-dev valgrind
```

- [vg](https://github.com/vgteam/vg) (optional)


## Docker

- [`Dockerfile`](https://github.com/Pa-Tou/stoat/blob/main/Dockerfile)
- Docker container on [Quay.io](https://quay.io/repository/patou/stoat?tab=tags): `quay.io/patou/stoat`

## Build

```bash
export STOAT_BUILD_DIR="$HOME/stoat-build"   
export STOAT_PB_DIR="$STOAT_BUILD_DIR/my_pb_dir"   
NPROC=$(sysctl -n hw.ncpu 2>/dev/null || nproc)  #MacOs || linux 

mkdir -p "$STOAT_BUILD_DIR"
cd "$STOAT_BUILD_DIR"

git clone --depth 1 --branch v3.21.12 https://github.com/protocolbuffers/protobuf.git protobuf
cd protobuf
mkdir -p build && cd build
cmake -DCMAKE_BUILD_TYPE=Release \
      -Dprotobuf_BUILD_TESTS=OFF \
      -Dprotobuf_BUILD_PROTOC_BINARIES=ON \
      -DCMAKE_INSTALL_PREFIX="$STOAT_PB_DIR" \
      ..
make -j "$NPROC"
make install

cd "$STOAT_BUILD_DIR"
git clone https://github.com/Pa-Tou/stoat.git stoat
cd stoat
git submodule update --init --recursive
mkdir -p build && cd build
cmake -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
      -DCMAKE_PREFIX_PATH="$STOAT_PB_DIR" \
      ..
make -j "$NPROC"
```

This will create a binary file `stoat` in `$STOAT_BUILD_DIR/stoat/bin`. 
It can be run from the main `stoat` directory with:

```bash
.$STOAT_BUILD_DIR/bin/stoat
```

The `bin` directory can be added to your `PATH` variable to allow `stoat` to be run from any directory.
From the `stoat` directory, run:

```bash
echo 'export PATH="${PATH}:'"$(pwd)"'/bin"' >>~/.bashrc
```

Then close your terminal and open it again, or run

```bash
source ~/.bashrc
```

## Running STOAT

STOAT is designed to test association across a pangenome graph. 
It tests each *snarl* (bubble variant site) to conduct a Genome-Wide Association Studies (GWAS). 
Hence, STOAT uses the [snarl decomposition](https://github.com/vgteam/vg/wiki/Snarls-and-chains) of a graph, which represents nested and overlapping variant patterns within a pangenome. 

STOAT can test the association between snarls genotypes across samples and 

- binary phenotypes (e.g. cases vs controls)
    -  without covariates using Fisher's exact test of chi-squared test
    -  with (or without) covariates using a logistic regression model. Penalized Firth regression is used when the first model fails to converge.
- quantitative phenotypes using a linear regression model.
    - Single quantitative phenotype (GWAS study)
    - Gene expression (expression QTL study)

      
**NOTE**: STOAT does not support distance indexes built with versions of vg more recent than v1.69.0

### Usage

STOAT has two steps:

1. Retrieve the genotypes of each snarl using `stoat graph` or `stoat vcf`
2. Test for the association using `stoat test`

#### Retrieving snarl genotypes

STOAT can either retrieve the snarl genotypes from [paths in the graph](https://github.com/Pa-Tou/stoat/wiki/stoat-graph) or from a [VCF file](https://github.com/Pa-Tou/stoat/wiki/stoat-vcf) from genotyping other samples with sequencing data.

##### `stoat graph` to test haplotypes embedded as paths in the pangenome

Use `stoat graph` with the pangenome index files. 
More information in the [`stoat graph` wiki page](https://github.com/Pa-Tou/stoat/wiki/stoat-graph).

A typical command looks like:

```bash
stoat graph -g <graph.[hg|pg|gbz]> -d <graph.dist> -o <output_directory>
```

##### `stoat vcf` to test samples genotyped from sequencing data

Use `stoat vcf` on the merged VCF. 
More information in the [`stoat vcf` wiki page](https://github.com/Pa-Tou/stoat/wiki/stoat-vcf).
Note: Sorting the VCF using `bcftools sort` before running `stoat vcf` can improve runtime and reduce memory usage.

A typical command looks like:

```bash
stoat vcf -g <graph.gbz> -G <graph.ri> -d <graph.dist> -v <genotypes.vcf.gz> --reference-file <ref_paths.txt> -o <output_directory>
```

#### Test for association

A typical command looks like:

```bash
stoat test -g <output_directory/snarl_genotypes.tsv.gz> -p <phenotype.tsv> -m chi2 -o <output_directory>
```

### Wiki

For more information about STOAT, see our [wiki documentation](https://github.com/Pa-Tou/stoat/wiki).
