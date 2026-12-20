#!/bin/bash
# Mean on-target depth of a `target_bed` run on a real exome design (#883 section 4, #578).
#
# Question: does `coverage: 30` with the IDT exome BED give a mean on-target depth of about
# 30x on GRCh38? The chr22 subset gave 30.2x locally. This is the whole design, and it also
# records the logged budget scale, wall time and peak RSS.
#
# Criterion: mean depth over the target bases (samtools bedcov, golden BAM) within a few
# percent of 30. Falsified by anything else, or by a denominator that is not what was planted:
# the script fails if the BED has no contig in common with the reference, and reports how many
# targets it could use.
#
# Submit from the eidolon dir, after rebuilding (a stale binary ignores new behavior):
#   sbatch scripts/delta/exome_depth.sbatch
# Overrides: REFERENCE, EXOME_BED, OUTDIR, COVERAGE, SEED, EIDOLON_BIN.

#SBATCH --job-name=eidolon-exome
#SBATCH --partition=cpu
#SBATCH --account=bhrd-delta-cpu
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out

set -uo pipefail

REPO_ROOT="${EIDOLON_REPO:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/../.." && pwd)}}"
source "$REPO_ROOT/scripts/delta/lib_report.sh"   # resolves $SCRATCH

REFERENCE="${REFERENCE:-$SCRATCH/neat_data/GRCh38.fa}"
BED_URL="https://storage.googleapis.com/deepvariant/exome-case-study-testdata/idt_capture_novogene.grch38.bed"
BED_MD5="${BED_MD5:-2c7eccb08743c95da4a073db5ab7aaf0}"
EXOME_BED="${EXOME_BED:-$SCRATCH/neat_data/idt_capture_novogene.grch38.bed}"
COVERAGE="${COVERAGE:-30}"
SEED="${SEED:-exome_depth}"
OUTDIR="${OUTDIR:-$SCRATCH/exome_depth_$(date +%Y%m%d_%H%M%S)}"
CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$SCRATCH/cargo-target/eidolon}"
EIDOLON_BIN="${EIDOLON_BIN:-$CARGO_TARGET_DIR/release/eidolon}"
module load samtools/1.22-cce19.0.0 2>/dev/null || true

fail() { echo "EXOME: FAIL - $*" >&2; exit 1; }

[[ -x "$EIDOLON_BIN" ]] || fail "binary not found: $EIDOLON_BIN"
[[ -f "$REFERENCE" ]] || fail "reference not found: $REFERENCE"
[[ -f "$REFERENCE.fai" ]] || samtools faidx "$REFERENCE" || fail "cannot index reference"

# Provenance: which code produced the number.
echo "binary:  $EIDOLON_BIN ($("$EIDOLON_BIN" --version 2>/dev/null))"
echo "repo:    $(git -C "$REPO_ROOT" log -1 --format='%h %ci' 2>/dev/null)"
echo "binary mtime: $(stat -c %y "$EIDOLON_BIN")"

if [[ ! -f "$EXOME_BED" ]]; then
    mkdir -p "$(dirname "$EXOME_BED")"
    curl -fL -o "$EXOME_BED" "$BED_URL" || fail "download failed: $BED_URL"
fi
got="$(md5sum "$EXOME_BED" | cut -d' ' -f1)"
[[ "$got" == "$BED_MD5" ]] || fail "BED md5 $got, expected $BED_MD5"

# Denominator: targets whose contig is in the reference.
mkdir -p "$OUTDIR"
cut -f1 "$REFERENCE.fai" | sort -u > "$OUTDIR/ref_contigs.txt"
n_all="$(wc -l < "$EXOME_BED")"
n_usable="$(awk 'NR==FNR{c[$1]=1;next} ($1 in c)' "$OUTDIR/ref_contigs.txt" "$EXOME_BED" | wc -l)"
echo "targets: $n_usable usable of $n_all in the BED (contig present in the reference)"
[[ "$n_usable" -gt 0 ]] || fail "no BED contig matches the reference (BED: $(cut -f1 "$EXOME_BED" | sort -u | head -3 | tr '\n' ' ') ...)"
[[ "$n_usable" -eq "$n_all" ]] || echo "WARNING: $((n_all - n_usable)) targets are on contigs the reference lacks"
awk 'NR==FNR{c[$1]=1;next} ($1 in c)' "$OUTDIR/ref_contigs.txt" "$EXOME_BED" \
    | sort -k1,1 -k2,2n > "$OUTDIR/targets.bed"

cat > "$OUTDIR/run.yml" <<YAML
reference: $REFERENCE
target_bed: $OUTDIR/targets.bed
output_dir: $OUTDIR/out
output_basename: o
coverage: $COVERAGE
read_len: 150
ploidy: 2
paired_ended: true
fragment_mean: 350
fragment_st_dev: 35
produce_bam: true
produce_fastq: false
produce_vcf: false
mutation_rate: 0.0
sv_rate_scale: 0.0
overwrite_output: true
rng_seed: $SEED
num_threads: ${SLURM_CPUS_PER_TASK:-8}
YAML

# Peak RSS from a sampler (sacct and /usr/bin/time have not been trustworthy here).
t0=$(date +%s)
"$EIDOLON_BIN" --log-level info gen-reads -c "$OUTDIR/run.yml" > "$OUTDIR/run.log" 2>&1 &
pid=$!
peak=0
while kill -0 "$pid" 2>/dev/null; do
    rss="$(ps -o rss= -p "$pid" 2>/dev/null | tr -d ' ')"
    [[ -n "$rss" && "$rss" -gt "$peak" ]] && peak="$rss"
    sleep 5
done
wait "$pid"; rc=$?
t1=$(date +%s)
[[ "$rc" -eq 0 ]] || { tail -20 "$OUTDIR/run.log" >&2; fail "gen-reads rc=$rc"; }
echo "wall:    $((t1 - t0)) s   peak RSS (sampled): $((peak / 1024)) MiB"
grep "target_bed:" "$OUTDIR/run.log" || echo "WARNING: no target_bed scale line in the run log"
nwarn="$(grep -c "WARN" "$OUTDIR/run.log")"
echo "warnings: $nwarn in the run log (first 5 below; all in $OUTDIR/run.log)"
grep "WARN" "$OUTDIR/run.log" | head -5

BAM="$OUTDIR/out/o.bam"
[[ -f "$BAM" ]] || BAM="$(ls "$OUTDIR"/out/*.bam 2>/dev/null | head -1)"
[[ -f "$BAM" ]] || fail "no BAM produced in $OUTDIR/out"
echo "bam:     $BAM"
[[ -f "$BAM.bai" ]] || samtools index -@ "${SLURM_CPUS_PER_TASK:-4}" "$BAM" \
    || fail "cannot index $BAM (not coordinate sorted?)"

# bedcov: col4 is the summed depth over the target. Mean = sum / bases, weighted by width.
samtools bedcov "$OUTDIR/targets.bed" "$BAM" > "$OUTDIR/bedcov.tsv" || fail "bedcov failed"
awk '{w=$3-$2; s=$4; tw+=w; ts+=s; n++
      if (w<=150) {nw+=w; ns+=s; nn++} else {ww+=w; ws+=s; wn++}}
     END {
       if (tw==0) { print "EXOME: FAIL - zero target bases"; exit 1 }
       printf "scored:  %d targets, %d bases\n", n, tw
       printf "MEAN on-target depth: %.2f\n", ts/tw
       if (nw>0) printf "targets <=150 bp: %d (%d bases) mean %.2f\n", nn, nw, ns/nw
       if (ww>0) printf "targets  >150 bp: %d (%d bases) mean %.2f\n", wn, ww, ws/ww
     }' "$OUTDIR/bedcov.tsv"
echo "output:  $OUTDIR (delete the BAM when done: it is large)"
