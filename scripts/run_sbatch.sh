#!/bin/bash

for file in ../data/gene_labels/261214_rewired_pairs/*; do
    if [[ "$file" =~ _([0-9]+)\.csv$ ]]; then
        seed="${BASH_REMATCH[1]}"
    fi
    source sbatch_w_risks.sh --input "$file" --output ../results/261214_gene/ --null gene --time 2:00:00 --seed "$seed"
done
