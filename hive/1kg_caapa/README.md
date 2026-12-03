# 1000 Genomes from CAAPA freeze 3

1,072 1000 Genomes people subset from CAAPA freeze 3 (biallelic SNPs, no singletons, SHAPEIT5-phased),
in `/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/for_manil/` (read only, never modified).
About 695 of them are a parent or child in the 1000 Genomes pedigree, which is the truth set.

    bash ponderosa-improved/hive/1kg_caapa/run_all.sh

1. `00_maps.sh` (login node): detects GRCh37/GRCh38 from the data, fetches the matching Beagle PLINK maps,
   names chromosomes like the VCFs (`kgc_work/ref/maps/`).
2. `01_ibd.sbatch` (array 1-22, 2 CPUs / 12 GB): MAF >= 0.05 SNPs, hap-IBD -> `kgc_work/ibd/`.
3. `04_finish.sbatch`: `02_make_dataset.py` builds `KG_CAAPA/` with a **blind** FAM (sexes, no parent links)
   and the documented relationships; `ponderosa run KG_CAAPA --local`; `1kg_phase3/03_evaluate.py` scores it.
