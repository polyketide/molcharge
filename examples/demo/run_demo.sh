#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
molcharge --smiles "N[C@@H](Cc1c[nH]cn1)C(=O)O" --at 6.0,7.4,8.5 --out examples/demo/histidine_pH
molcharge-props --smiles "N[C@@H](Cc1c[nH]cn1)C(=O)O" --with-charge --ph 7.4 --json --out examples/demo/histidine_props
