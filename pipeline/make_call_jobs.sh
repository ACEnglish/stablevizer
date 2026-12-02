
for donor in SMHT001 SMHT004 SMHT005 SMHT006 SMHT007 SMHT008 SMHT009 SMHT012 SMHT015 SMHT016 SMHT017 SMHT018 SMHT020 SMHT022 SMHT023 SMHT024 SMHT027 SMHT028 SMHT029 SMHT031 SMHT035 SMHT039 SMHT040 SMHT042 SMHT043
do
    job=jobs/${donor}.calls.sh
    echo '#!/bin/bash' > ${job}
    echo "python super_msa.py -t 8 -o results/${donor} reads_sequences/${donor}*.fa" >> ${job}
done

