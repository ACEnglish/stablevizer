
mkdir -p scan_results
mkdir -p jobs
mkdir -p logs

THREADS=8

for donor in SMHT001 SMHT004 SMHT005 SMHT006 SMHT007 SMHT008 SMHT009 SMHT012 SMHT015 SMHT016 SMHT017 SMHT018 SMHT020 SMHT022 SMHT023 SMHT024 SMHT027 SMHT028 SMHT029 SMHT031 SMHT035 SMHT039 SMHT040 SMHT042 SMHT043
do
    job=jobs/${donor}.scan.sh
    file_list=scan_results/${donor}.inputs.txt
    ls `pwd`/reads_balanced/${donor}*.bed.gz > ${file_list}
    echo '#!/bin/bash' > ${job}
    echo "pastri scan -o scan_results/${donor} -t ${THREADS} ${file_list}" >> ${job}
done
