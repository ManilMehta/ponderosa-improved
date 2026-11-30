"""
Add phasing switch errors to a phased VCF (e.g. Ped-sim output).

Simulated genomes are perfectly phased, but real data (statistical phasing, imputation
with GLIMPSE, ...) carry switch errors that break true IBD into shorter pieces. Training
on perfectly phased simulations then makes real relatives look more distant. This tool
flips the phase of each sample at random switch points drawn as a Poisson process with
``switch_per_mb`` switches per Mb, independently per sample and chromosome.

    python -m ponderosa.simulation.phase_noise IN.vcf.gz OUT.vcf.gz --switch-per-mb 0.5 --seed 1

Only the GT subfield is changed; unphased or missing genotypes are left as they are.
"""

from __future__ import annotations

import argparse
import gzip
import sys

import numpy as np


def _open(path, mode):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode + "t", compresslevel=3)
    return open(path, mode)


def add_switch_errors(in_vcf: str, out_vcf: str, switch_per_mb: float, seed: int = 1) -> dict:
    rng = np.random.default_rng(seed)
    n_lines = n_switches = 0
    with _open(in_vcf, "r") as fin, _open(out_vcf, "w") as fout:
        n_samples = 0
        chrom = None
        next_switch = state = None
        for line in fin:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    n_samples = len(line.rstrip("\n").split("\t")) - 9
                fout.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            pos = int(fields[1])
            if fields[0] != chrom:                       # new chromosome: fresh switch processes
                chrom = fields[0]
                state = np.zeros(n_samples, dtype=bool)
                next_switch = pos + rng.exponential(1e6 / switch_per_mb, n_samples) if switch_per_mb > 0 \
                    else np.full(n_samples, np.inf)
            crossed = next_switch <= pos
            while crossed.any():                         # possibly several switches since last marker
                idx = np.nonzero(crossed)[0]
                state[idx] ^= True
                n_switches += len(idx)
                next_switch[idx] += rng.exponential(1e6 / switch_per_mb, len(idx))
                crossed = next_switch <= pos
            if state.any():
                gts = fields[9:]
                for i in np.nonzero(state)[0]:
                    g = gts[i]
                    gt, sep, rest = g.partition(":")
                    if len(gt) == 3 and gt[1] == "|":
                        gts[i] = gt[2] + "|" + gt[0] + (sep + rest if sep else "")
                fields[9:] = gts
            fout.write("\t".join(fields) + "\n")
            n_lines += 1
    return {"markers": n_lines, "switches": n_switches, "samples": n_samples}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="Add phasing switch errors to a phased VCF.")
    p.add_argument("in_vcf")
    p.add_argument("out_vcf")
    p.add_argument("--switch-per-mb", type=float, required=True, help="Switch errors per Mb per sample")
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args(argv)
    stats = add_switch_errors(a.in_vcf, a.out_vcf, a.switch_per_mb, a.seed)
    print(f"phase_noise: {stats['samples']} samples, {stats['markers']} markers, "
          f"{stats['switches']} switch errors added ({a.switch_per_mb}/Mb)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
