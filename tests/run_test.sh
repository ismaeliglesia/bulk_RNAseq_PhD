#!/usr/bin/env bash
# End-to-end test of all 8 stages on a tiny synthetic genome: bash tests/run_test.sh
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d)"
python3 "$here/tests/make_test_data.py" "$tmp/data"
bash "$here/rnaseq_pipeline.sh" \
    --fastq-dir "$tmp/data/fastq" --outdir "$tmp/results" --index-dir "$tmp/index" \
    --fasta "$tmp/data/genome.fa" --gtf "$tmp/data/annotation.gtf" \
    --stages 1-8 --threads 2 --sjdb-overhang 74 --sa-nbases 6 --strandedness reverse

r="$tmp/results"
fail() { echo "TEST FAILED: $*" >&2; exit 1; }
[[ $(wc -l < "$r/samples.txt") -eq 2 ]]                     || fail "expected 2 samples"
[[ -s "$r/STAR_final/ctrl_S1_Aligned.sortedByCoord.out.bam.bai" ]] || fail "BAM index missing"
grep -q "^GENE2" "$r/counts/counts_reverse.tsv"             || fail "count matrix missing genes"
awk 'NR > 1 && $5 != "reverse" { exit 1 }' "$r/counts/strandedness_check.tsv" \
                                                            || fail "strandedness not detected as reverse"
[[ $(wc -l < "$r/STAR_pass1/SJ_novel_filtered.tab") -ge 1 ]] || fail "novel GENE2 junction not found"
# GENE1 is 4x higher in ctrl, GENE3 2x higher in treat
awk -F'\t' '$1 == "GENE1" { exit !($2 > 2 * $3) }' "$r/counts/counts_reverse.tsv" || fail "GENE1 counts"
awk -F'\t' '$1 == "GENE3" { exit !($3 > 1.5 * $2) }' "$r/counts/counts_reverse.tsv" || fail "GENE3 counts"
cat "$r/counts/counts_reverse.tsv"; cat "$r/counts/strandedness_check.tsv"
echo "All checks passed"
