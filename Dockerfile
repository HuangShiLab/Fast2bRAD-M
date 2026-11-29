FROM rust:1.85-slim AS build
WORKDIR /src
RUN apt-get update && apt-get install -y --no-install-recommends build-essential && rm -rf /var/lib/apt/lists/*
COPY . .
RUN cargo build --release --locked

FROM debian:bookworm-slim
RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates && rm -rf /var/lib/apt/lists/*
COPY --from=build /src/target/release/fast2bRAD-M /usr/local/bin/fast2bRAD-M
COPY --from=build /src/target/release/f2brad-host /usr/local/bin/f2brad-host
COPY --from=build /src/target/release/f2brad-holo /usr/local/bin/f2brad-holo
ENTRYPOINT ["/usr/local/bin/fast2bRAD-M"]
