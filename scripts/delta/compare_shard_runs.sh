#!/bin/bash
# Compare two sharded whole-genome runs of genome_array.sbatch, made with the same shards,
# config and seeds but different binaries (#883 section 4: v4.0.1 against develop).
#
# Question: does develop's target_bed budget scale leave a whole-genome sharded run unchanged?
# A 25 Mb window is far wider than a fragment, so the scale should be within 0.01% of 1 (a unit
# test pins that on a synthetic window) and the read count per shard should match v4.0.1.
#
# Criterion: per shard, R1 read count NEW/OLD within 0.1% of 1 on full-size shards. Shards under
# 1 Mb (contig tails, small contigs) are reported apart, since a window near a fragment's width
# is scaled by design. Every shard must be complete in both runs; a missing one is a failure.
#
#   OLD=$SCRATCH/wg_v401 NEW=$SCRATCH/wg_dev SHARD_DIR=$SCRATCH/shards \
#     sbatch scripts/delta/compare_shard_runs.sh

#SBATCH --job-name=eidolon-shardcmp
#SBATCH --partition=cpu
#SBATCH --account=bhrd-delta-cpu
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.out

set -uo pipefail
OLD="${OLD:?set OLD to the v4.0.1 run root}"
NEW="${NEW:?set NEW to the develop run root}"
SHARD_DIR="${SHARD_DIR:?set SHARD_DIR to the shard BEDs}"
P="${SLURM_CPUS_PER_TASK:-8}"

fail() { echo "SHARDCMP: FAIL - $*" >&2; exit 1; }

n_shards="$(ls "$SHARD_DIR"/shard_*.bed 2>/dev/null | wc -l)"
[[ "$n_shards" -gt 0 ]] || fail "no shard BEDs in $SHARD_DIR"

# One line per shard: id width old_reads new_reads scale(new log, or NA).
count_one() {
    local bed="$1" id w o n s
    id="$(basename "$bed" .bed)"
    w="$(awk '{s+=$3-$2} END{print s}' "$bed")"
    for run in "$OLD" "$NEW"; do
        [[ -s "$run/$id/s_r1.fastq.gz" ]] || { echo "$id MISSING $run"; return; }
    done
    o=$(( $(zcat "$OLD/$id/s_r1.fastq.gz" | wc -l) / 4 ))
    n=$(( $(zcat "$NEW/$id/s_r1.fastq.gz" | wc -l) / 4 ))
    s="$(grep -o 'scaled [0-9.]*x' "$NEW/$id/run.log" 2>/dev/null | head -1 | tr -dc '0-9.')"
    echo "$id $w $o $n ${s:-NA}"
}
export -f count_one
export OLD NEW

ls "$SHARD_DIR"/shard_*.bed \
    | xargs -P "$P" -I{} bash -c 'count_one "$@"' _ {} | sort > "$NEW/shard_counts.tsv"

missing="$(grep -c MISSING "$NEW/shard_counts.tsv")"
[[ "$missing" -eq 0 ]] || { grep MISSING "$NEW/shard_counts.tsv" | head >&2; fail "$missing shard(s) incomplete"; }
n_scored="$(wc -l < "$NEW/shard_counts.tsv")"
echo "shards:  $n_scored scored of $n_shards"
[[ "$n_scored" -eq "$n_shards" ]] || fail "scored $n_scored of $n_shards"

awk -v TOL=0.001 '
  $3==0 { zero++; next }
  { r=$4/$3; big=($2>=1000000)
    if (big) { nb++; to+=$3; tn+=$4; if (r<bmin||nb==1) bmin=r; if (r>bmax||nb==1) bmax=r
               if (r<1-TOL||r>1+TOL) { out++; if (out<=10) printf "  outside 0.1%%: %s %d bp %d -> %d (%.5f)\n", $1,$2,$3,$4,r } }
    else { ns++; if (r<smin||ns==1) smin=r; if (r>smax||ns==1) smax=r }
    if ($5!="NA") { if ($5>scmax) scmax=$5; if ($5<scmin||scmin=="") scmin=$5; nsc++ } }
  END {
    printf "full-size shards (>=1 Mb): %d, reads %d -> %d (%.5f), per-shard ratio %.5f..%.5f, %d outside 0.1%%\n", nb, to, tn, tn/to, bmin, bmax, out+0
    if (ns) printf "small shards (<1 Mb): %d, per-shard ratio %.5f..%.5f\n", ns, smin, smax
    printf "logged scale (new): %d shards, %s..%s\n", nsc, scmin, scmax
    if (zero) printf "shards with zero reads in OLD: %d\n", zero
  }' "$NEW/shard_counts.tsv"
echo "per-shard table: $NEW/shard_counts.tsv"
