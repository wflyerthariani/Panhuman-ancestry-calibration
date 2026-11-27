"""Regenerate the synthetic test fixture (brief §7.4). Deterministic; needs bcftools on PATH.

    python tests/fixtures/make_fixture.py

Writes, next to this script:
- ``ref.fa`` (+ ``.fai``): chr21 and chr22, 60 kb each, random bases.
- ``fixture.chr21.bcf`` / ``fixture.chr22.bcf`` (+ ``.csi``): 21 samples, about 300 records each.
  Includes common SNVs (for kinship), rare SNVs, three multi-allelic records and some indels.
- ``panel.tsv``: awkward headers ("Sample Name", "Pop", "Super Population"); 20 of the 21 BCF
  samples plus one sample that is not in the BCF.
- ``alphamissense.tsv.gz``: licence preamble, AlphaMissense-style columns, chr-prefixed.
- ``clinvar.vcf.gz``: ClinVar-style VCF with chromosomes named ``21``/``22`` (no prefix), CLNSIG and MC.
- ``holdout.tsv``: a small already-drawn held-out list.

Relatedness planted for the kinship tests: A01 and A02 are identical (MZ twins); B02 is the
child of B01 (one haplotype from B01, one random).
"""

from __future__ import annotations

import gzip
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 20261127
LENGTH = 60_000
CHROMS = ("chr21", "chr22")
POPS = {"POPA": ("AFR", 8), "POPB": ("EUR", 7), "POPC": ("EUR", 6)}  # 21 samples in the BCF


def main() -> None:
    rng = np.random.default_rng(SEED)
    samples, pop_of = [], {}
    for pop, (_, n) in POPS.items():
        for i in range(1, n + 1):
            s = f"{pop[-1]}{i:02d}"
            samples.append(s)
            pop_of[s] = pop
    # reference
    seqs = {c: "".join(rng.choice(list("ACGT"), size=LENGTH)) for c in CHROMS}
    with open(HERE / "ref.fa", "w") as fh:
        fai = []
        off = 0
        for c in CHROMS:
            head = f">{c}\n"
            fh.write(head)
            off += len(head)
            lines = [seqs[c][i : i + 60] for i in range(0, LENGTH, 60)]
            fai.append(f"{c}\t{LENGTH}\t{off}\t60\t61")
            body = "\n".join(lines) + "\n"
            fh.write(body)
            off += len(body)
    (HERE / "ref.fa.fai").write_text("\n".join(fai) + "\n")

    am_rows, cv_rows = [], []
    for c in CHROMS:
        recs = []
        positions = np.sort(rng.choice(np.arange(100, LENGTH - 100), size=300, replace=False))
        for j, pos in enumerate(positions):
            ref = seqs[c][pos - 1]
            alts = [b for b in "ACGT" if b != ref]
            kind = "common" if j % 2 == 0 else "rare"
            if j % 97 == 5:
                alt = ",".join(rng.choice(alts, size=2, replace=False))
                kind = "multi"
            elif j % 61 == 7:
                alt = ref + "T"  # insertion
            else:
                alt = str(rng.choice(alts))
            # haplotypes: 2 per sample
            h = np.zeros((len(samples), 2), dtype=int)
            if kind == "common":
                f = rng.uniform(0.1, 0.5)
                h = (rng.random((len(samples), 2)) < f).astype(int)
            elif kind == "rare":
                # one to three carriers, possibly concentrated in one population
                k = int(rng.integers(1, 4))
                for s in rng.choice(len(samples), size=k, replace=False):
                    h[s, int(rng.integers(0, 2))] = 1
            else:
                h = (rng.random((len(samples), 2)) < 0.15).astype(int) * rng.integers(1, 3, size=(len(samples), 2))
            # relatedness: A02 = A01; B02 = (one hap of B01, random)
            ia, ib = samples.index("A01"), samples.index("A02")
            h[ib] = h[ia]
            p, ch = samples.index("B01"), samples.index("B02")
            h[ch, 0] = h[p, int(rng.integers(0, 2))]
            gts = [f"{a}|{b}" for a, b in h]
            recs.append((pos, ref, alt, gts))
            if kind != "multi" and len(alt) == 1 and rng.random() < 0.7:
                score = float(rng.random())
                cls = "likely_pathogenic" if score > 0.56 else ("likely_benign" if score < 0.34 else "ambiguous")
                am_rows.append((c, pos, ref, alt, score, cls))
            if kind != "multi" and len(alt) == 1 and rng.random() < 0.4:
                sig = str(rng.choice(["Pathogenic", "Likely_pathogenic", "Benign", "Likely_benign", "Uncertain_significance"]))
                cv_rows.append((c, pos, ref, alt, sig))
        vcf = HERE / f"fixture.{c}.vcf"
        with open(vcf, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            for cc in CHROMS:
                fh.write(f"##contig=<ID={cc},length={LENGTH}>\n")
            fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n')
            fh.write('##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n')
            fh.write('##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">\n')
            fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotypes">\n')
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
            for pos, ref, alt, gts in recs:
                n_alt = len(alt.split(","))
                alle = np.array([int(x) for g in gts for x in g.split("|")])
                acs = [int((alle == i).sum()) for i in range(1, n_alt + 1)]
                an = len(alle)
                info = f"AC={','.join(map(str, acs))};AN={an};AF={','.join(f'{a / an:.6g}' for a in acs)}"
                fh.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t" + "\t".join(gts) + "\n")
        bcf = HERE / f"fixture.{c}.bcf"
        subprocess.run(["bcftools", "view", "--no-version", "-Ob", "-o", str(bcf), str(vcf)], check=True)
        subprocess.run(["bcftools", "index", "-f", str(bcf)], check=True)
        vcf.unlink()

    # panel: 20 of 21 BCF samples (C06 left out -> BCF-only), plus X99 (panel-only)
    with open(HERE / "panel.tsv", "w") as fh:
        fh.write("Sample Name\tPop\tSuper Population\tSex\n")
        for s in samples:
            if s == "C06":
                continue
            fh.write(f"{s}\t{pop_of[s]}\t{POPS[pop_of[s]][0]}\t{'F' if rng.random() < 0.5 else 'M'}\n")
        fh.write("X99\tPOPC\tEUR\tF\n")

    with gzip.open(HERE / "alphamissense.tsv.gz", "wt") as fh:
        fh.write("# Copyright 2023 DeepMind Technologies Limited (synthetic fixture)\n#\n# Licensed under CC BY-NC-SA 4.0 license\n")
        fh.write("#CHROM\tPOS\tREF\tALT\tgenome\tuniprot_id\ttranscript_id\tprotein_variant\tam_pathogenicity\tam_class\n")
        for c, pos, ref, alt, score, cls in sorted(am_rows):
            fh.write(f"{c}\t{pos}\t{ref}\t{alt}\thg38\tP00000\tENST00000000000.1\tA1C\t{score:.4f}\t{cls}\n")

    with gzip.open(HERE / "clinvar.vcf.gz", "wt") as fh:
        fh.write("##fileformat=VCFv4.1\n##fileDate=2026-11-16\n##source=ClinVar (synthetic fixture)\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i, (c, pos, ref, alt, sig) in enumerate(sorted(cv_rows)):
            mc = "SO:0001583|missense_variant" if i % 5 else "SO:0001819|synonymous_variant"
            fh.write(f"{c[3:]}\t{pos}\t{1000 + i}\t{ref}\t{alt}\t.\t.\tALLELEID={i};CLNSIG={sig};CLNREVSTAT=criteria_provided;MC={mc}\n")

    with open(HERE / "holdout.tsv", "w") as fh:
        fh.write("id\tpopulation\tcomponent\trelated\n")
        for s in ("A03", "A04", "B03", "C01"):
            fh.write(f"{s}\t{pop_of[s]}\tsynthetic\tFalse\n")


if __name__ == "__main__":
    main()
