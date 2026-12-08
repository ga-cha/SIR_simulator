#!/bin/bash
# A job manager for SIR_SCZ simulation (job-array version).
# Submits ONE SLURM job array per clearance gene. Array task k runs seed k:
# that clearance gene against all risk genes, for that seed.
#
# Usage: submit_sir_array.sh clearance_genes.csv [PARC] [OUTPUT_DIR]
# Run from the code directory (main.m's ../data paths are relative to it).
# The CSV should have one clearance gene per line, with no header row.
#
# Optional environment variables:
#   JOB_TIME         wall time per array task        (default 1:30:00)
#   SBATCH_EXTRA     extra sbatch flags, e.g. "--partition=X --qos=Y"
#   MAX_JOBS         max queued+running tasks        (default 800)
#   ARRAY_THROTTLE   max tasks of one array running at once (default: no limit)
#   MAIL_USER        email address; if set, sends one mail per array on END/FAIL

MAX_JOBS="${MAX_JOBS:-800}"
JOB_TIME="${JOB_TIME:-1:00:00}"     # expected ~20-25 min; wide margin, since a timeout leaves no output
SBATCH_EXTRA="${SBATCH_EXTRA:-}"
ARRAY_THROTTLE="${ARRAY_THROTTLE:-}"
MAIL_USER="${MAIL_USER:-}"

# Block until the queue has room for n_new more tasks.
# squeue -r lists every array task on its own line (pending arrays are
# otherwise collapsed into one line, which would undercount).
function queue_jobs {
    local n_new="$1"
    while true; do
        n_jobs=$(squeue -h -r -u "$USER" | wc -l)
        if [ $((n_jobs + n_new)) -le "$MAX_JOBS" ]; then
            break
        fi
        sleep 10m
    done
}

# Turn a list of seeds (ascending) into a compact spec: "3 4 6 7 8" -> "3-4,6-8"
function to_ranges {
    local first="$1" prev="$1" out="" x
    shift
    for x in "$@" "end"; do
        if [ "$x" != "end" ] && [ "$x" -eq $((prev + 1)) ]; then
            prev=$x
            continue
        fi
        if [ "$first" -eq "$prev" ]; then out+="${first},"; else out+="${first}-${prev},"; fi
        first=$x; prev=$x
    done
    echo "${out%,}"
}

# Submit one array for a clearance gene. $4 = array spec, e.g. "1-66" or "3-4,7,10-12"
function submit_array {
    clear_gene="$1"
    parc="$2"
    out_dir="$3"
    array_spec="$4"

    mail_opts=""
    if [ -n "$MAIL_USER" ]; then
        mail_opts="--mail-type=END,FAIL --mail-user=$MAIL_USER"
    fi
    if [ -n "$ARRAY_THROTTLE" ]; then
        array_spec="${array_spec}%${ARRAY_THROTTLE}"
    fi

# In the heredoc, unescaped variables are filled in now (at submission);
# \$SEED etc. are left for the job to evaluate when it runs.
# %a in the log name is the array task id (= seed).
sbatch $SBATCH_EXTRA $mail_opts --array="$array_spec" \
    --output="${out_dir}/log/slurm_${parc}_${clear_gene}.log" \
    --job-name="$clear_gene" <<EOL
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=$JOB_TIME
#SBATCH --account=hp04

module load matlab/r2024b
SEED=\$SLURM_ARRAY_TASK_ID
matlab -singleCompThread -batch "main(\"$clear_gene\", parc=\"$parc\", seed=\$SEED, pf=false, out=\"${out_dir}${parc}_${clear_gene}_\${SEED}.csv\");"
EOL

    if [ $? -ne 0 ]; then
        echo "Failed to submit array for $clear_gene"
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

# One array per clearance gene.
# '|| [ -n ... ]' keeps a last line that has no trailing newline.
while IFS=',' read -r clear_gene _ || [ -n "$clear_gene" ]; do
    clear_gene=${clear_gene//$'\r'/}    # strip Windows line endings
    clear_gene=${clear_gene//\"/}       # strip CSV quotes
    [ -z "$clear_gene" ] && continue    # skip blank lines

    # Only submit seeds whose output is missing, so re-running the script
    # after failures submits just the gaps.
    missing=()
    for seed in $(seq "$n_rois"); do
    # for seed in $(seq 1 22); do
        if [ ! -s "${out_dir}${parc}_${clear_gene}_${seed}.csv" ]; then
            missing+=("$seed")
        fi
    done

    n_missing=${#missing[@]}
    if [ "$n_missing" -eq 0 ]; then
        continue
    elif [ "$n_missing" -eq "$n_rois" ]; then
        array_spec="1-${n_rois}"
    else
        array_spec=$(to_ranges "${missing[@]}")
    fi

    queue_jobs "$n_missing"
    submit_array "$clear_gene" "$parc" "$out_dir" "$array_spec"
done < "$input_csv"
