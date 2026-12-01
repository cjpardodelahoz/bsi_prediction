#!/bin/bash
# Move batch_NN directories from mags/ to directly under the uploads root on NCBI FTP
# Uses server-side rename — no data re-transfer

UPLOAD='uploads/cjpardodelahoz_gmail.com_1jNUQYBV'
export SSHPASS='Eg8FrojfichDymhadfok'

sshpass -e sftp \
    -o PreferredAuthentications=keyboard-interactive,password \
    -o StrictHostKeyChecking=no \
    subftp@sftp-private.ncbi.nlm.nih.gov <<SFTP_EOF
rename ${UPLOAD}/mags/batch_01 ${UPLOAD}/batch_01
rename ${UPLOAD}/mags/batch_02 ${UPLOAD}/batch_02
rename ${UPLOAD}/mags/batch_03 ${UPLOAD}/batch_03
rename ${UPLOAD}/mags/batch_04 ${UPLOAD}/batch_04
rename ${UPLOAD}/mags/batch_05 ${UPLOAD}/batch_05
rename ${UPLOAD}/mags/batch_06 ${UPLOAD}/batch_06
rename ${UPLOAD}/mags/batch_07 ${UPLOAD}/batch_07
rename ${UPLOAD}/mags/batch_08 ${UPLOAD}/batch_08
rename ${UPLOAD}/mags/batch_09 ${UPLOAD}/batch_09
rename ${UPLOAD}/mags/batch_10 ${UPLOAD}/batch_10
rename ${UPLOAD}/mags/batch_11 ${UPLOAD}/batch_11
rename ${UPLOAD}/mags/batch_12 ${UPLOAD}/batch_12
rename ${UPLOAD}/mags/batch_13 ${UPLOAD}/batch_13
rename ${UPLOAD}/mags/batch_14 ${UPLOAD}/batch_14
rename ${UPLOAD}/mags/batch_15 ${UPLOAD}/batch_15
rename ${UPLOAD}/mags/batch_16 ${UPLOAD}/batch_16
rename ${UPLOAD}/mags/batch_17 ${UPLOAD}/batch_17
rename ${UPLOAD}/mags/batch_18 ${UPLOAD}/batch_18
rename ${UPLOAD}/mags/batch_19 ${UPLOAD}/batch_19
rename ${UPLOAD}/mags/batch_20 ${UPLOAD}/batch_20
rename ${UPLOAD}/mags/batch_21 ${UPLOAD}/batch_21
rename ${UPLOAD}/mags/batch_22 ${UPLOAD}/batch_22
rename ${UPLOAD}/mags/batch_23 ${UPLOAD}/batch_23
rename ${UPLOAD}/mags/batch_24 ${UPLOAD}/batch_24
rename ${UPLOAD}/mags/batch_25 ${UPLOAD}/batch_25
rename ${UPLOAD}/mags/batch_26 ${UPLOAD}/batch_26
rmdir ${UPLOAD}/mags
SFTP_EOF

echo "Exit: $?"
