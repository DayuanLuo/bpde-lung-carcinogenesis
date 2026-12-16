#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
gmx mdrun -deffnm md
