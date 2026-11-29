# syntax=docker/dockerfile:1
ARG CICERO_BASE_IMAGE=ghcr.io/stjude/cicero@sha256:a015e7cf00b663c649fed39695d660711e96812a137b381d3464c4db43ae9e07
FROM rust:1.93-slim-bookworm AS rust-toolchain
FROM ubuntu:20.04 AS rust-scanner-builder
COPY --from=rust-toolchain /usr/local/rustup /usr/local/rustup
COPY --from=rust-toolchain /usr/local/cargo /usr/local/cargo
ENV RUSTUP_HOME=/usr/local/rustup CARGO_HOME=/usr/local/cargo
ENV PATH=/usr/local/cargo/bin:$PATH
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    ca-certificates gcc libc6-dev clang libclang-dev pkg-config zlib1g-dev && \
    rm -rf /var/lib/apt/lists/*
WORKDIR /build
COPY src/rust/Cargo.toml src/rust/Cargo.lock ./
COPY src/rust/src ./src
ENV PYO3_NO_PYTHON=1
RUN --mount=type=cache,id=cicero-cargo-registry,target=/usr/local/cargo/registry \
    --mount=type=cache,id=cicero-rust-target-ubuntu20,target=/build/target \
    cargo build --release --locked && cp target/release/libcicero_rust_scan.so /build/libcicero_rust_scan.so

FROM ubuntu:20.04 AS fermi-builder
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    gcc make libc6-dev zlib1g-dev && rm -rf /var/lib/apt/lists/*
COPY vendor/fermi-lite /build/fermi-lite
RUN make -C /build/fermi-lite -j2

FROM ${CICERO_BASE_IMAGE} AS runtime
USER root
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
    python3 python3-pip libstdc++6 zlib1g && rm -rf /var/lib/apt/lists/*
COPY src/python/requirements.txt /tmp/cicero-requirements.txt
RUN python3 -m pip install --no-cache-dir -r /tmp/cicero-requirements.txt
COPY src/python /opt/cicero/src/python
COPY --from=rust-scanner-builder /build/libcicero_rust_scan.so /opt/cicero/src/python/cicero_rust_scan.so
COPY src/scripts /opt/cicero/src/bin
COPY src/perllib /opt/cicero/src/perllib
COPY dependencies/lib/perl/ /opt/cicero/src/perllib/
COPY configs /opt/cicero/configs
COPY LICENSE /opt/cicero/LICENSE
ENV PATH=/opt/cicero/src/bin:/opt/conda/bin:${PATH}
ENV PYTHONPATH=/opt/cicero/src/python
ENV PERL5LIB=/opt/cicero/src/perllib
COPY --from=fermi-builder /build/fermi-lite/fml-asm /usr/local/bin/fml-asm
COPY vendor/fermi-lite/LICENSE.txt /opt/cicero/licenses/fermi-lite-LICENSE.txt
ENV CICERO_ASSEMBLER=cap3
ENTRYPOINT ["/opt/cicero/src/bin/Cicero.sh"]
CMD ["-h"]

# Build via tools/build_image.py to supply the sanitized reference context.
# CI can build --target runtime without downloading the reference bundle.
FROM runtime AS bundled
COPY --from=cicero-reference / /opt/cicero/reference/
COPY docker/entrypoint.sh /usr/local/bin/cicero-run
RUN chmod +x /usr/local/bin/cicero-run
ENV CICERO_ASSEMBLER=cap3
ENTRYPOINT ["/usr/local/bin/cicero-run"]
CMD ["-h"]
