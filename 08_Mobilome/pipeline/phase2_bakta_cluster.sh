#!/bin/bash
#SBATCH -J bakta
#SBATCH -p long
#SBATCH --array=1-2
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -o /kcgmSTO/userdata/bakta_run/slurm_%x.o.%A_%a
#SBATCH -e /kcgmSTO/userdata/bakta_run/slurm_%x.e.%A_%a
#
# Bakta on the 1,909 strains, split across two compute nodes.
#
# Two rather than four, to leave the other nodes free.
#
# Prokka named 340 transposases in 20 test genomes where Bakta named 906, on
# essentially the same gene predictions (54,940 CDS against 54,528). Most of the
# difference is real — IS3, IS110, IS1182, IS1634, IS481, IS91 families that
# Prokka left as hypothetical. What forces the reannotation rather than a
# footnote is that the shortfall is uneven: the Bakta-to-Prokka ratio has a
# coefficient of variation of 0.84 and correlates with N50 at +0.44, so the
# Prokka count partly measures assembly quality.
#
# --keep-contig-headers is not optional. Bakta renames contigs to contig_1 by
# default and every coordinate comparison against geNomad and CONJScan output
# would break without a visible error.
#
# The compute nodes do not share a home directory with minion-super, so
# everything lives under /kcgmSTO: inputs, database and output. Genomes are
# split by array index rather than by a shared queue, which needs no
# coordination between nodes.
#
# usage, from anode0:
#   1. copy the input FASTA to /kcgmSTO/userdata/bakta_run/fna/  (see below)
#   2. sbatch phase2_bakta_cluster.sh
#   3. squeue -u $USER
#
# raising the node count is a one-line change to --array; the slicing adapts.
#
# preparing the inputs, once, from minion-super:
#   mkdir -p /kcgmSTO/userdata/bakta_run/fna
#   cp ~/Analysis/CRISPRome/phase2/fna/*.fna /kcgmSTO/userdata/bakta_run/fna/

set -euo pipefail

WORK=/kcgmSTO/userdata/bakta_run
DB=/kcgmSTO/userdata/db/bakta_v6
# -n above requests 32 tasks; the node reports 80 cores but slurm would not
# grant --cpus-per-task=80, so this asks in the form the other jobs on this
# cluster use. 8 genomes at 4 threads fits inside it.
JOBS=8                 # parallel genomes per node
THREADS=4              # threads per genome

cd "$WORK"
mkdir -p bakta logs

[ -f "$DB/bakta.db" ] || { echo "DB not found: $DB"; exit 1; }
[ -d fna ] || { echo "fna/ not found under $WORK"; exit 1; }

# every node sees the same list; each takes the slice matching its array index
ls fna/*.fna | sed 's|fna/||; s|\.fna$||' | sort > all_genomes.txt
TOTAL=$(wc -l < all_genomes.txt)
NTASK=${SLURM_ARRAY_TASK_COUNT:-4}
IDX=${SLURM_ARRAY_TASK_ID:-1}

awk -v n="$NTASK" -v i="$IDX" 'NR % n == (i % n)' all_genomes.txt > "logs/slice_${IDX}.txt"
MINE=$(wc -l < "logs/slice_${IDX}.txt")

echo "host $(hostname), task $IDX of $NTASK"
echo "genomes total $TOTAL, this task $MINE"
echo "parallel $JOBS x $THREADS threads"

export DB THREADS
run_one() {
  g="$1"
  [ -s "bakta/$g/${g}.tsv" ] && return 0
  rm -rf "bakta/$g"
  bakta --db "$DB" --output "bakta/$g" --prefix "$g" \
        --threads "$THREADS" --keep-contig-headers \
        --skip-plot --skip-crispr \
        "fna/${g}.fna" > "logs/${g}.log" 2>&1 || echo "failed: $g"
}
export -f run_one

xargs -P "$JOBS" -n 1 -a "logs/slice_${IDX}.txt" bash -c 'run_one "$0"'

echo "task $IDX done, $(ls -d bakta/*/ 2>/dev/null | wc -l) genomes present overall"
