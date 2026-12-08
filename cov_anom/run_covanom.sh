#!/bin/bash
set -euo

sample_name=$1
bed_files=$2

SRCDIR=$( dirname "${BASH_SOURCE[0]}" )
bash ${SRCDIR}/bed_combine.sh ${sample_name} ${bed_files} > ${sample_name}.all_cov.bed

python ${SRCDIR}/tr_anomaly_pvalues.py ${sample_name}.all_cov.bed ${sample_name}

comb-p pipeline -c 4 --seed 0.01 --dist 500 -p ${sample_name} ${sample_name}.pvals.combp.bed

gunzip ${sample_name}.regions.bed.gz

bgzip ${sample_name}.regions.bed

tabix -p bed ${sample_name}.regions.bed.gz
