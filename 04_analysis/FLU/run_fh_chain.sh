#!/bin/bash
# Runs the Fay-Herriot model chain sequentially (one R process, one INLA thread).

L="$(cd "$(dirname "$0")" && pwd)"; J=$L/run_one.sh; V=std3
echo "$(date '+%F %T') rc=0 chain_start v1" >> $L/run_fh_rc.log
$J main $V S0,S2,S3
$J minsens $V S8,S12,S19,S50,S51
$J sensA $V S4,S5,S6,S9,S10
$J mvspec $V S7 ST_MV_STOP=1
$J mv1 $V S7 ST_MV_RANGE=1-100
$J mv2 $V S7 ST_MV_RANGE=101-200
$J final $V S7,S17,S44
$J sensB $V S11,S13,S14,S16,S18,S20
echo "$(date '+%F %T') ALLDONE" >> $L/run_fh_rc.log
