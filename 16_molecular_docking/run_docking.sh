#!/usr/bin/env bash
set -euo pipefail

CONFIG_DIR="16_molecular_docking/config"
OUTPUT_DIR="16_molecular_docking/outputs"
mkdir -p "$OUTPUT_DIR"

for config in "$CONFIG_DIR"/*_config.txt; do
  vina --config "$config"
done
