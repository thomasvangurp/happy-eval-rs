# Installation

Choose whichever channel fits your workstation, HPC cluster, or pipeline:

## Static Binary (Recommended)

Installs the pre-built static binary (`linux-x86_64` musl, `linux-aarch64` musl, `macos-aarch64`, `macos-x86_64`) with SHA-256 verification:

```bash
curl -LsSf https://raw.githubusercontent.com/thomasvangurp/happy-eval-rs/main/install.sh | sh
```

Or download directly from [GitHub Releases](https://github.com/thomasvangurp/happy-eval-rs/releases/latest).

## Homebrew (macOS & Linux)

Pre-built binaries for macOS (Apple Silicon & Intel) and Linux (`x86_64` & `arm64`):

```bash
brew install thomasvangurp/tap/happy-eval
```

## Docker / Singularity / Nextflow

Multi-arch (`linux/amd64` + `linux/arm64`) Alpine image including `bash` and `procps` for full Nextflow and Snakemake compatibility:

```bash
# Docker
docker pull ghcr.io/thomasvangurp/happy-eval:0.2.3
docker run --rm ghcr.io/thomasvangurp/happy-eval:0.2.3 happy-eval --version

# Singularity / Apptainer
singularity exec docker://ghcr.io/thomasvangurp/happy-eval:0.2.3 happy-eval --version
```

## Cargo (`crates.io`)

Requires Rust 1.85+:

```bash
cargo install happy-eval
```

## PyPI (`pip` / `uv`)

Pre-built `manylinux` (`x86_64` & `aarch64`) and macOS wheels (powered by `maturin`):

```bash
uv tool install happy-eval
# or run without installing:
uvx happy-eval --version
# or with pip:
pip install happy-eval
```

## Bioconda

```bash
conda install -c conda-forge -c bioconda happy-eval
```

!!! note "Bioconda status"
    Initial recipe PR [`bioconda/bioconda-recipes#72835`](https://github.com/bioconda/bioconda-recipes/pull/72835) has passed all 4 platform checks and is awaiting maintainer merge.
