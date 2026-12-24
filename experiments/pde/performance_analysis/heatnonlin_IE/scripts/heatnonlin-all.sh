#!/bin/bash
#SBATCH --job-name=heatnonlin-all
#SBATCH --partition=cpu
#SBATCH --nodes=8
#SBATCH --ntasks=1024
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=heatnonlin-all-%j.out
#SBATCH --error=heatnonlin-all-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

ARTICLE_EXECUTABLE="./src/heatnonlin-article"
ORIGINAL_EXECUTABLE="./src/heatnonlin-original"
HERMITE_EXECUTABLE="./src/heatnonlin-hermite_harmonic"

NTIME="3500"
EPS="1e-9"
NX="1025"
MGRIT_TOL="1e-9"
MAX_ITER="20"
SC="0"
CF="2"
MC="256"

ARTICLE_RESULT_DIR="results/article"
ORIGINAL_RESULT_DIR="results/original"
HERMITE_RESULT_DIR="results/hermite_harmonic"

MAX_ATTEMPTS=3
RETRY_DELAY=30

P_VALUES=(1 2 4 8 16 32 64 128 256 512 1024)
R_VALUES=(2 3 4 5 6 7 8 9 10 20 30 40 50 60 70 80 90 100 200 300 400 500 600 700 800 900 1000)
REPETITIONS=(0 1 2)

mkdir -p \
   "$ARTICLE_RESULT_DIR" \
   "$ORIGINAL_RESULT_DIR" \
   "$HERMITE_RESULT_DIR"

for executable in \
   "$ARTICLE_EXECUTABLE" \
   "$ORIGINAL_EXECUTABLE" \
   "$HERMITE_EXECUTABLE"; do
   if [[ ! -x "$executable" ]]; then
      echo "A futtathato program nem talalhato vagy nem futtathato: $executable" >&2
      exit 1
   fi
done

TEMP_FILE=""

cleanup()
{
   if [[ -n "${TEMP_FILE:-}" ]]; then
      rm -f "$TEMP_FILE"
   fi
}

trap cleanup EXIT INT TERM

run_fixed_case()
{
   local executable="$1"
   local program_name="$2"
   local result_dir="$3"
   local test_id="$4"
   local process_count="$5"
   local run_nodes="$6"
   local tasks_per_node="$7"

   local result_file
   local attempt=1
   local success=0

   result_file=$(printf "%s/ntime_%04d_p_%04d_test_%d.dat" \
      "$result_dir" "$NTIME" "$process_count" "$test_id")

   if [[ -s "$result_file" ]]; then
      echo "Kihagyva: PROGRAM=$program_name TEST=$test_id P=$process_count, az eredmeny mar letezik." >&2
      return 0
   fi

   TEMP_FILE="${result_file}.tmp.${SLURM_JOB_ID}"

   while (( attempt <= MAX_ATTEMPTS )); do
      rm -f "$TEMP_FILE"

      echo "Inditas: PROGRAM=$program_name TEST=$test_id P=$process_count NTIME=$NTIME, probalkozas=$attempt/$MAX_ATTEMPTS" >&2

      if srun \
         --nodes="$run_nodes" \
         --ntasks="$process_count" \
         --ntasks-per-node="$tasks_per_node" \
         --cpus-per-task=1 \
         --distribution=block:block \
         --cpu-bind=cores \
         --exclusive \
         "$executable" \
         -ntime "$NTIME" \
         -eps "$EPS" \
         -nx "$NX" \
         -tol "$MGRIT_TOL" \
         -mi "$MAX_ITER" \
	 -sc "$SC" \
	 -cf "$CF" \
	 -mc "$MC" \
         > "$TEMP_FILE"
      then
         success=1
         break
      fi

      echo "Sikertelen srun: PROGRAM=$program_name TEST=$test_id P=$process_count, probalkozas=$attempt/$MAX_ATTEMPTS" >&2
      rm -f "$TEMP_FILE"

      if (( attempt < MAX_ATTEMPTS )); then
         echo "Ujraprobalkozas ${RETRY_DELAY} masodperc mulva." >&2
         sleep "$RETRY_DELAY"
      fi

      attempt=$((attempt + 1))
   done

   if (( success == 0 )); then
      echo "A futas $MAX_ATTEMPTS probalkozas utan is sikertelen: PROGRAM=$program_name TEST=$test_id P=$process_count" >&2
      return 1
   fi

   mv "$TEMP_FILE" "$result_file"
   TEMP_FILE=""
}

run_hermite_case()
{
   local test_id="$1"
   local process_count="$2"
   local run_nodes="$3"
   local tasks_per_node="$4"
   local r="$5"

   local eps0
   local result_file
   local attempt=1
   local success=0

   eps0=$(awk -v eps="$EPS" -v r="$r" \
      'BEGIN {printf "%.17g", eps*r*r}')

   result_file=$(printf "%s/r_%04d_p_%04d_test_%d.dat" \
      "$HERMITE_RESULT_DIR" "$r" "$process_count" "$test_id")

   if [[ -s "$result_file" ]]; then
      echo "Kihagyva: PROGRAM=heatnonlin-hermite_harmonic TEST=$test_id P=$process_count R=$r, az eredmeny mar letezik." >&2
      return 0
   fi

   TEMP_FILE="${result_file}.tmp.${SLURM_JOB_ID}"

   while (( attempt <= MAX_ATTEMPTS )); do
      rm -f "$TEMP_FILE"

      echo "Inditas: PROGRAM=heatnonlin-hermite_harmonic TEST=$test_id P=$process_count R=$r, probalkozas=$attempt/$MAX_ATTEMPTS" >&2

      if srun \
         --nodes="$run_nodes" \
         --ntasks="$process_count" \
         --ntasks-per-node="$tasks_per_node" \
         --cpus-per-task=1 \
         --distribution=block:block \
         --cpu-bind=cores \
         --exclusive \
         "$HERMITE_EXECUTABLE" \
         -eps0 "$eps0" \
         -eps "$EPS" \
         -nx "$NX" \
         -tol "$MGRIT_TOL" \
         -mi "$MAX_ITER" \
	 -sc "$SC" \
         -cf "$CF" \
	 -mc "$MC" \
         > "$TEMP_FILE"
      then
         success=1
         break
      fi

      echo "Sikertelen srun: PROGRAM=heatnonlin-hermite_harmonic TEST=$test_id P=$process_count R=$r, probalkozas=$attempt/$MAX_ATTEMPTS" >&2
      rm -f "$TEMP_FILE"

      if (( attempt < MAX_ATTEMPTS )); then
         echo "Ujraprobalkozas ${RETRY_DELAY} masodperc mulva." >&2
         sleep "$RETRY_DELAY"
      fi

      attempt=$((attempt + 1))
   done

   if (( success == 0 )); then
      echo "A futas $MAX_ATTEMPTS probalkozas utan is sikertelen: PROGRAM=heatnonlin-hermite_harmonic TEST=$test_id P=$process_count R=$r" >&2
      return 1
   fi

   mv "$TEMP_FILE" "$result_file"
   TEMP_FILE=""
}

for TEST in "${REPETITIONS[@]}"; do
   for P in "${P_VALUES[@]}"; do
      if (( P < 8 )); then
         RUN_NODES="$P"
         TASKS_PER_NODE=1
      else
         RUN_NODES=8
         TASKS_PER_NODE=$((P / 8))
      fi

      # Ugyanabban a SLURM-allokacioban, egymas utan futnak.
      run_fixed_case \
         "$ARTICLE_EXECUTABLE" \
         "heatnonlin-article" \
         "$ARTICLE_RESULT_DIR" \
         "$TEST" "$P" "$RUN_NODES" "$TASKS_PER_NODE"

      run_fixed_case \
         "$ORIGINAL_EXECUTABLE" \
         "heatnonlin-original" \
         "$ORIGINAL_RESULT_DIR" \
         "$TEST" "$P" "$RUN_NODES" "$TASKS_PER_NODE"

      for R in "${R_VALUES[@]}"; do
         run_hermite_case \
            "$TEST" "$P" "$RUN_NODES" "$TASKS_PER_NODE" "$R"
      done
   done
done
