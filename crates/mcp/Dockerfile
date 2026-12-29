# Build stage
FROM rust:1.85-slim AS build
WORKDIR /src

# Cache dependencies separately from sources where possible.
COPY Cargo.toml Cargo.lock ./
COPY crates ./crates
COPY xtask ./xtask
RUN cargo build --release -p plumb-mcp

# Runtime stage
FROM debian:bookworm-slim
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates \
 && rm -rf /var/lib/apt/lists/*
COPY --from=build /src/target/release/plumb-mcp /usr/local/bin/plumb-mcp

ENV PORT=8080
EXPOSE 8080
USER 65534:65534
ENTRYPOINT ["/usr/local/bin/plumb-mcp"]
