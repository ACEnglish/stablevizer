mkdir -p cnv_results

reads=/users/u233287/fritz/english/SMaHT_TR/catalog_v2/no_segdupard_reads_mincovdrop.txt
mkdir -p jobs
mkdir -p logs

for donor in SMHT001 SMHT004 SMHT005 SMHT006 SMHT007 SMHT008 SMHT009 SMHT012 SMHT015 SMHT016 SMHT017 SMHT018 SMHT020 SMHT022 SMHT023 SMHT024 SMHT027 SMHT028 SMHT029 SMHT031 SMHT035 SMHT039 SMHT040 SMHT042 SMHT043
do
    job=jobs/${donor}.cnv.sh
    echo '#!/bin/bash' > ${job}
    echo "cd cnv_results" >> ${job}
    echo "bash /users/u233287/fritz/english/SMaHT_donors/TR_Work/cnv_toy/run_cnv.sh ${donor} ${reads}" >> ${job}
done
