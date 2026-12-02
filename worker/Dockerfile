# Build context = repo root.  docker build -f worker/Dockerfile .
# ---- stage 1: compile SeqAn3 + pybind11 module and index builder
FROM python:3.11-bookworm AS builder
RUN apt-get update && apt-get install -y --no-install-recommends cmake git g++ zlib1g-dev libbz2-dev \
    && rm -rf /var/lib/apt/lists/*
COPY requirements-runtime.lock /tmp/requirements-runtime.lock
RUN pip install --no-cache-dir --require-hashes -r /tmp/requirements-runtime.lock
RUN git clone --recurse-submodules --depth 1 --branch 3.3.0 https://github.com/seqan/seqan3.git /opt/seqan3
COPY engine /src/engine
RUN cmake -S /src/engine -B /build -DCMAKE_BUILD_TYPE=Release \
      -Dseqan3_DIR=/opt/seqan3/build_system \
      -Dpybind11_DIR=$(python -m pybind11 --cmakedir) \
      -DCMAKE_CXX_FLAGS="-O3 -DNDEBUG -march=x86-64-v2" \
    && cmake --build /build -j"$(nproc)"

# ---- stage 2: runtime
FROM python:3.11-slim-bookworm
WORKDIR /app
COPY requirements-runtime.lock .
RUN pip install --no-cache-dir --require-hashes -r requirements-runtime.lock
COPY --from=builder /build/crispr_engine*.so /usr/local/lib/python3.11/site-packages/
COPY --from=builder /build/build_index /usr/local/bin/build_index
COPY worker/ /app/
ENV CRISPR_INDEX_DIR=/data/index PYTHONUNBUFFERED=1
RUN useradd -m worker
USER worker
# Threads pool: GIL is released inside the C++ search, and ONE copy of the multi-GB index is shared.
CMD ["celery", "-A", "celery_app", "worker", "-Q", "search", "--pool=threads", "--concurrency=4", "--loglevel=INFO"]
