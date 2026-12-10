#!/usr/bin/env python3
"""Tiny synthetic reference + reverse-stranded paired-end reads to test the pipeline.

Writes to <outdir>: genome.fa, annotation.gtf and fastq/<sample>_S<n>_L00<k>_R{1,2}_001.fastq.gz
for 2 samples x 2 lanes. Gene expression differs between samples, ~10% of fragments are shorter
than the read length (adapter read-through) and GENE2 has an unannotated exon-skipping isoform,
which STAR pass 1 should discover as a novel junction.
"""
import gzip, random, sys
from pathlib import Path

random.seed(1)
out = Path(sys.argv[1] if len(sys.argv) > 1 else "test_data")
(out / "fastq").mkdir(parents=True, exist_ok=True)
READ_LEN, ADAPTER = 75, "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]

chrom = "".join(random.choice("ACGT") for _ in range(30000))
mt = "".join(random.choice("ACGT") for _ in range(2000))
(out / "genome.fa").write_text(f">1\n{chrom}\n>MT\n{mt}\n")

# gene: (id, strand, exons as 1-based inclusive)  — introns start GT, end AG
genes = [("GENE1", "+", [(1001, 1600), (2601, 3000), (4001, 4800)]),
         ("GENE2", "+", [(8001, 8500), (9501, 9800), (11001, 11700)]),
         ("GENE3", "-", [(15001, 15700), (17001, 17600)]),
         ("GENE4", "+", [(22001, 23500)])]
seq = list(chrom)
for _, _, exons in genes:  # canonical splice motifs so STAR can call the junctions
    for (s1, e1), (s2, e2) in zip(exons, exons[1:]):
        seq[e1:e1 + 2] = "GT"
        seq[s2 - 3:s2 - 1] = "AG"
chrom = "".join(seq)
(out / "genome.fa").write_text(f">1\n{chrom}\n>MT\n{mt}\n")

with open(out / "annotation.gtf", "w") as g:
    for gid, strand, exons in genes:
        attr = f'gene_id "{gid}"; transcript_id "{gid}.1"; gene_name "{gid}";'
        g.write(f"1\ttest\tgene\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\t{attr}\n")
        g.write(f"1\ttest\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\t{attr}\n")
        for i, (s, e) in enumerate(exons, 1):
            g.write(f"1\ttest\texon\t{s}\t{e}\t.\t{strand}\t.\t{attr} exon_number \"{i}\";\n")

def transcript(exons, strand):
    t = "".join(chrom[s - 1:e] for s, e in exons)
    return t if strand == "+" else rc(t)

isoforms = {g[0]: [transcript(g[2], g[1])] for g in genes}
isoforms["GENE2"].append(transcript([genes[1][2][0], genes[1][2][2]], "+"))  # novel exon skip

expression = {"ctrl": {"GENE1": 400, "GENE2": 300, "GENE3": 300, "GENE4": 100},
              "treat": {"GENE1": 100, "GENE2": 300, "GENE3": 600, "GENE4": 100}}

def frag_reads(t):
    flen = random.randint(40, 60) if random.random() < 0.1 else random.randint(180, 300)
    flen = min(flen, len(t))
    start = random.randint(0, len(t) - flen)
    frag = t[start:start + flen]
    # dUTP / reverse-stranded: R1 is antisense to the transcript, R2 sense
    r1 = (rc(frag) + ADAPTER + "A" * READ_LEN)[:READ_LEN]
    r2 = (frag + ADAPTER + "A" * READ_LEN)[:READ_LEN]
    return r1, r2

for n, (sample, expr) in enumerate(expression.items(), 1):
    for lane in (1, 2):
        handles = {r: gzip.open(out / "fastq" / f"{sample}_S{n}_L00{lane}_{r}_001.fastq.gz", "wt")
                   for r in ("R1", "R2")}
        i = 0
        for gid, count in expr.items():
            for _ in range(count // 2):
                iso = isoforms[gid][1] if len(isoforms[gid]) > 1 and random.random() < 0.3 else isoforms[gid][0]
                r1, r2 = frag_reads(iso)
                i += 1
                for r, s in (("R1", r1), ("R2", r2)):
                    handles[r].write(f"@{sample}:{lane}:{i} {r[1]}\n{s}\n+\n{'I' * len(s)}\n")
        for h in handles.values():
            h.close()
print(f"Test data written to {out}")
