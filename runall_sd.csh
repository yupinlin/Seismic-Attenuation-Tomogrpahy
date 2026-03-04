#!/bin/csh

set ph = "S"
set ver = "3D_p40_v2"
set pri = "40"

./run_buildG_allf_sourdep.csh $ph $ver $pri

cd ../INV
invallf_sd.csh $ph $ver
cp try.simple_kern${ph}_${ver}_sd.txt ../RESULTS/
cat sum.simple_kern${ph}_${ver}_sd.txt


cd ../RESULTS/
cp ../BuildG_3Datt/kernel_${ph}_${ver}.dat .
runreadmodallf_sd.csh $ph $ver

#head -506 source${ph}_${ver}_sd.txt | awk '{sum+=$2} END { print sum/NR}'
#head -86 station${ph}_${ver}_sd.txt | awk '{sum+=$2} END { print sum/NR}'

plotmodmultid_sd.csh $ph $ver
#gv model${ph}_${ver}_sd_ppt.ps &
gv model${ph}_${ver}ref_sd.ps &
#plotsta_sd.csh 
#gv sta_term110ne_sd.ps &
