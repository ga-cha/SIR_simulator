#!/bin/bash
# A job manager for SIR_SCZ simulation.
# Submits one SLURM job per (clearance gene, seed); each job runs all risk
# genes against that clearance gene and seed.
#
# Usage: submit_sir.sh clearance_genes.csv [PARC] [OUTPUT_DIR]
# Run from the code directory (main.m's ../data paths are relative to it).
# The CSV should have one clearance gene per line, with no header row.

MAX_JOBS=800

# Wall time per job. Expected ~20-25 min (8000 risk genes x ~0.17 s + startup);
# the default leaves a wide margin, because a job that hits the limit leaves no output.
# Override per run, e.g.:  JOB_TIME=2:00:00 SBATCH_EXTRA="--partition=X --qos=Y" ./submit_sir.sh ...
JOB_TIME="${JOB_TIME:-1:30:00}"
SBATCH_EXTRA="${SBATCH_EXTRA:-}"        # extra sbatch flags, e.g. partition/qos

# Block until the queue has room for one more job
function queue_jobs {
    while true; do
        n_jobs=$(squeue -h -u "$USER" | wc -l)
        if [ "$n_jobs" -lt "$MAX_JOBS" ]; then
            break
        fi
        sleep 10m
    done
}

function submit_job {
    clear_gene="$1"
    parc="$2"
    seed="$3"
    out_dir="$4"
    out_csv="${out_dir}${parc}_${clear_gene}_${seed}.csv"
    log="${out_dir}slurm_${parc}_${clear_gene}.log"

sbatch $SBATCH_EXTRA --output="$log" --job-name="${clear_gene}-seed${seed}" <<EOL
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=$JOB_TIME

module load matlab/r2024b
matlab -singleCompThread -batch 'main("$clear_gene", parc="$parc", seed=$seed, pf=false, out="$out_csv")'
EOL

    if [ $? -ne 0 ]; then
        echo "Failed to submit job for $clear_gene with seed $seed"
        exit 1
    fi
}

# Check arguments
if [ "$#" -lt 1 ]; then
    echo "Usage: $0 clearance_genes.csv [PARC] [OUTPUT_DIR]"
    exit 1
fi

input_csv="$1"
parc="${2:-S132}"                       # Default "S132"
yymmdd=$(date +%y%m%d)
out_dir="${3:-../results/$yymmdd/}"     # Default "../results/YYMMDD/"

# Check input
if [ ! -e "$input_csv" ]; then
    echo "Input CSV file not found: $input_csv"
    exit 1
fi
case "$parc" in
    DK) n_rois=41 ;;
    S132) n_rois=66 ;;
    S332) n_rois=166 ;;
    *)
        echo "Invalid PARC ID. Please use DK, S132, or S332."
        exit 1
        ;;
esac
if [[ "$out_dir" != */ ]]; then
    out_dir="$out_dir/"
fi
mkdir -p "$out_dir"

# Loop through each gene/seed and submit.
# '|| [ -n ... ]' keeps a last line that has no trailing newline.
while IFS=',' read -r clear_gene _ || [ -n "$clear_gene" ]; do
    clear_gene=${clear_gene//$'\r'/}    # strip Windows line endings
    clear_gene=${clear_gene//\"/}       # strip CSV quotes
    [ -z "$clear_gene" ] && continue    # skip blank lines

    queue_jobs                          # 800 + one gene's seeds (<=166) stays under the 1000 limit

    for seed in $(seq "$n_rois"); do
    # for seed in $(seq 1 22); do
        # Skip finished work so the script can be re-run after failures
        if [ -s "${out_dir}${parc}_${clear_gene}_${seed}.csv" ]; then
            continue
        fi
        submit_job "$clear_gene" "$parc" "$seed" "$out_dir"
    done
done < "$input_csv"
