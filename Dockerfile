# Multi-stage Dockerfile for local builds (`docker build -t happy-eval .`)
# Multi-arch release images are built in .github/workflows/container.yml from
# the pre-built static musl release binaries and published to ghcr.io.

FROM rust:1.86-alpine AS builder
RUN apk add --no-cache build-base
WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN cargo build --locked --release && strip target/release/happy-eval

FROM alpine:3.21
# bash + procps ensure full Nextflow, Snakemake, and Singularity compatibility
RUN apk add --no-cache bash procps ca-certificates
COPY --from=builder /src/target/release/happy-eval /usr/local/bin/happy-eval

LABEL org.opencontainers.image.source="https://github.com/thomasvangurp/happy-eval-rs" \
      org.opencontainers.image.description="Fast, dependency-free Rust replacement for hap.py and rtg vcfeval variant benchmarking" \
      org.opencontainers.image.licenses="MIT"

CMD ["happy-eval", "--help"]
