#!/bin/bash
# A job manager for SIR_SCZ simulation
# This script submits SLURM array jobs in batches for each gene/seed combination

function queue_jobs {
    while true; do
        n_jobs=$(squeue -r -h -u "$USER" | wc -l)
        if [ "$n_jobs" -lt 800 ]; then
            break
        fi
        sleep 10m
    done
}

# Default values
input_csv=""
yymmdd=$(date +%y%m%d)
out_dir="../results/$yymmdd/"
null_="none"
seed="51"
parc="S132"
time="0:30:00"

# Parse flags
while [[ $# -gt 0 ]]; do
    case "$1" in
        --input) input_csv="$2"; shift 2 ;;
        --output) out_dir="$2"; shift 2 ;;
        --null) null_="$2"; shift 2 ;;
        --seed) seed="$2"; shift 2 ;;
        --parc) parc="$2"; shift 2 ;;
        --time) time="$2"; shift 2 ;;
        *)
            echo "Unknown option: $1"
            echo "Usage: $0 --input gene_pairs.csv [--output dir] [--null none] [--seed N] [--parc S132] [--time 1:00:00]"
            exit 1
            ;;
    esac
done

# Check required input
if [ -z "$input_csv" ]; then
    echo "Usage: $0 --input gene_pairs.csv [--output dir] [--null none] [--seed N] [--parc S132] [--time 1:00:00]"
    exit 1
fi

if [ ! -e "$input_csv" ]; then
    echo "Input CSV file not found: $input_csv"
    exit 1
fi

case "$parc" in
    DK) n_rois=41 ;;
    S132) n_rois=66 ;;
    S332) n_rois=132 ;;
    *)
        echo "Invalid PARC ID. Please use DK, S132, or S332."
        exit 1
        ;;
esac

if [[ "$out_dir" != */ ]]; then
    out_dir="$out_dir/"
fi
mkdir -p "$out_dir/log"

if [[ "$time" == "0:30:00" || "$time" < "0:30:00" ]]; then
    QOS="--qos=shortq"
else
    QOS=""
fi

# Collect line numbers of rows that still need to be run
pending_indices=()
line_num=0
while IFS=',' read -r clear_gene risk_genes || [ -n "$clear_gene" ]; do
    line_num=$((line_num + 1))
    # Take first risk gene to differentiate between repeats
    risk_id=$(echo "$risk_genes" | cut -d',' -f1)

    # Skip jobs with output
    if [ -f "${out_dir}${parc}_${clear_gene}_${risk_id}_${null_}_${seed}.csv" ]; then
        continue
    fi

    pending_indices+=("$line_num")
done < "$input_csv"

total_pending=${#pending_indices[@]}
if [ "$total_pending" -eq 0 ]; then
    echo "No jobs to submit for seed=$seed (read $line_num rows from $input_csv, checked $out_dir)."
fi

# Submit in chunks so total submitted jobs stay below AssocMaxSubmitJobLimit
# and array indices stay 1..batch_size (below MaxArraySize)
batch_size=100
for (( i=0; i<total_pending; i+=batch_size )); do
    queue_jobs

    chunk=("${pending_indices[@]:i:batch_size}")
    chunk_len=${#chunk[@]}
    chunk_list=$(IFS=' '; echo "${chunk[*]}")

    sbatch --array=1-"$chunk_len" \
           --output="${out_dir}/log/_slurm_${seed}_%A.log" \
           --job-name="SIR_SCZ_${seed}" $QOS <<EOL
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --time=$time
#SBATCH --account=hp04

# Map SLURM_ARRAY_TASK_ID (1..batch_size) to the actual CSV line number
line_arr=($chunk_list)
target_line=\${line_arr[\$((SLURM_ARRAY_TASK_ID - 1))]}

# Read the specific line matching target_line
line=\$(sed -n "\${target_line}p" "$input_csv")
IFS=',' read -r clear_gene risk_genes <<< "\$line"

# Take first risk gene to differentiate between repeats
risk_id=\$(echo "\$risk_genes" | cut -d',' -f1)
# Format risk_genes into MATLAB string array syntax
risk_names=\$(echo "\$risk_genes" | sed 's/,/","/g' | sed 's/^/["/' | sed 's/\$/"]/')

# scontrol update JobId="$SLURM_JOB_ID" JobName="${clear_gene}_${risk_id}_${seed}" 2>/dev/null || true

module load matlab/r2024b
matlab -singleCompThread -batch "main(\"\$clear_gene\", risk_names=\$risk_names, null=\"$null_\", pf=false, parc=\"$parc\", seed=$seed, out=\"${out_dir}${parc}_\${clear_gene}_\${risk_id}_${null_}_${seed}.csv\");"
EOL

    if [ $? -ne 0 ]; then
        echo "Failed to submit array job batch starting at index $i with seed $seed"
        exit 1
    fi
done