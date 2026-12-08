#!/bin/bash

for file in ../data/gene_labels/251224_pairs/*; do
    if [[ "$file" =~ _([0-9]+)\.csv$ ]]; then
        seed="${BASH_REMATCH[1]}"
    fi
    source sbatch_w_risks.sh --input "$file" --output ../results/261205_spatial_no_tiv/ --null spatial --time 0:30:00 --seed "$seed"
done
