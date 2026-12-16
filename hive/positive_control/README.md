# Positive control: one 1000 Genomes population (YRI, PJL)

A small dataset with known relatives: everyone of one population (e.g. **YRI**, Yoruba; **PJL**,
Punjabi) pulled out with `plink2 --keep`, from a copy of 1000 Genomes on HIVE that has their documented
relatives and is not corrupted. PONDEROSA gets a blind FAM and is scored against the pedigree.

Run from `/quobyte/bmhenngrp/$USER/ponderosa_v3_run` (same layout as `hive/1kg_caapa`):

```bash
module load bcftools                                   # optional, makes the search faster
source venv/bin/activate
python ponderosa-improved/hive/positive_control/01_find.py --pops YRI PJL    # search (login node, read only)
column -t pc_work/candidates.tsv | less -S                                    # what was found
bash ponderosa-improved/hive/positive_control/run.sh YRI                      # best intact dataset
bash ponderosa-improved/hive/positive_control/run.sh PJL
```

1. `01_find.py`: population codes -> `pc_work/keep/<POP>.keep` (from the `Population` column of
   `integrated_call_samples_v3.20200731.ALL.ped`) and `<POP>_documented.tsv` (PO, siblings, 2nd, 3rd order).
   Then scores the lab's 1000 Genomes copies (1000G from CAAPA freeze 3, phase 3 GRCh37, CAAPA freeze 3)
   plus any per-chromosome VCF/BCF or PLINK set that `find` turns up under `--roots`: people of each
   population, documented relative pairs with both people present, and a quick corruption check of
   every chromosome (missing, empty, BGZF end-of-file block missing = truncated, header unreadable).
2. `02_verify.sbatch` (array 1-22): decompresses every record of every chromosome and checks the
   genotypes are phased. A failure here (like the bad chr4 of the phase 3 copy) stops the chain:
   `cat pc_work/verify/*.txt`, `scancel` the pending jobs, and run `run.sh POP '<next pattern>'`.
3. `03_subset_ibd.sbatch` (array 1-22): `plink2 --keep pc_work/keep/<POP>.keep`, biallelic ACGT SNPs,
   MAF >= 0.05 within the population, duplicates removed, SNPs inside the map range; phased VCF -> hap-IBD.
4. `04_finish.sbatch`: IBD pile-up mask (the GRCh38 regions from the 1kg_caapa run when available),
   KING with plink2, `05_make_dataset.py` builds `PC_<POP>/`, `ponderosa run PC_<POP> --local`, then
   `1kg_phase3/03_evaluate.py` -> `PC_<POP>/outputs/PC_<POP>_evaluation.txt`.

Any other population code from the pedigree works too (`--pops LWK GIH`). To search more places:
`--roots /some/dir /other/dir --maxdepth 9`; to check only the known copies: `--roots` with nothing after it.

Note: the 2,504-person phase 3 release left out most children of trios, so it has few parent-offspring
pairs. Copies that include the trio children (the 1000 Genomes subset of CAAPA freeze 3 has about 695
parents or children) make a much better positive control.
