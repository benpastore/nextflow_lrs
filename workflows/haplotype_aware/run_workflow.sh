#!/bin/bash

sh run.sh \
    --design /fs/ess/PAS0631/BEN_PIPELINE/nextflow_lrs/workflows/haplotype_aware/family_A_design.txt \
    --family_json /fs/ess/PAS0631/BEN_PIPELINE/nextflow_lrs/workflows/haplotype_aware/family.json \
    --run_trio_analysis true \
    --run_snpeff true \
    --run_methylation false \
    --results /fs/scratch/PAS0631/00_HAPLOTYPE_AWARE_ANALYSIS/FAMILIES_A_C_RUN3_JOINT_HMM_AF03_2026-12-18 \
    -resume