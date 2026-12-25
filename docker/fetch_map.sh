#!/usr/bin/env bash
# Fetch the authors' RoboCup 2019 RVRL grid map (600 x 600 cells, 0.2 m) and
# their result figures from the LaTeX sources of arXiv:2207.13604.
# Usage: fetch_map.sh <output folder>
set -euo pipefail
out="$1"
mkdir -p "$out"
curl -fL --retry 10 --retry-delay 5 --retry-connrefused -C - \
  -o "$out/src.tgz" https://arxiv.org/e-print/2207.13604
mkdir -p "$out/src"
tar -xzf "$out/src.tgz" -C "$out/src" \
  figures/new_exp/simu.png figures/ros_exp_with_goal
echo "68feff4557a4fe04dc29d66c7a77089d18d324e2a942cb4e1ac5bf60fb51064d  $out/src/figures/new_exp/simu.png" \
  | sha256sum -c -
rm "$out/src.tgz"
