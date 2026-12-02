#!/usr/bin/env bash
# Bootstrap the native build and container prerequisites on CachyOS/Arch.
# Run from the repository root: bash scripts/setup_cachyos.sh
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$PROJECT_ROOT"

echo "==> Installing system prerequisites (sudo password may be requested)"
sudo pacman -Syu --needed --noconfirm \
  base-devel git cmake gcc python python-pip bzip2 docker docker-compose

RUNNING_KERNEL="$(uname -r)"
if [[ ! -d "/lib/modules/$RUNNING_KERNEL" ]]; then
  echo
  echo "A newer kernel is installed, but the running kernel ($RUNNING_KERNEL) has no module directory."
  echo "Reboot now, then run this script again to finish Docker and project setup."
  exit 0
fi

echo "==> Loading Docker networking kernel modules"
# Docker's bridge network needs these modules to create its nftables NAT chains.
for module in br_netfilter ip_tables iptable_nat; do
  sudo modprobe "$module"
done
printf '%s\n' br_netfilter ip_tables iptable_nat | sudo tee /etc/modules-load.d/crispr-docker.conf >/dev/null

echo "==> Enabling Docker and granting $USER access for future shells"
sudo systemctl reset-failed docker
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"

echo "==> Creating a local Python 3.11 environment"
if [[ ! -x .setup-venv/bin/python ]]; then
  python3 -m venv .setup-venv
fi
.setup-venv/bin/python -m pip install --upgrade pip uv
.setup-venv/bin/uv venv --clear --seed .venv --python 3.11
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install --require-hashes -r requirements-runtime.lock
# Test-only packages: the validation step below runs the suite with pytest.
.venv/bin/python -m pip install -r requirements-dev.txt

echo "==> Fetching SeqAn3 v3.3.0"
if [[ ! -d .deps/seqan3/.git ]]; then
  mkdir -p .deps
  git clone --recurse-submodules --depth 1 --branch 3.3.0 \
    https://github.com/seqan/seqan3.git .deps/seqan3
else
  git -C .deps/seqan3 submodule update --init --recursive
fi

echo "==> Building the C++ engine"
PATH="$PROJECT_ROOT/.venv/bin:$PATH" cmake -S engine -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -Dseqan3_DIR="$PROJECT_ROOT/.deps/seqan3/build_system" \
  -Dpybind11_DIR="$(.venv/bin/python -m pybind11 --cmakedir)" \
  -DPYTHON_EXECUTABLE="$PROJECT_ROOT/.venv/bin/python"
cmake --build build -j"$(nproc)"

echo "==> Running toy-genome native validation"
.venv/bin/python scripts/prepare_fasta.py toy
.venv/bin/python scripts/test_engine.py --module-dir build --fasta data/fasta/toy.fa --rebuild
.venv/bin/python -m pytest tests/ -q

echo
echo "Setup and native validation completed."
echo "Open a new terminal (or run: newgrp docker) before running Docker without sudo."
echo "Then build services with: docker compose build"
