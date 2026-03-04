#!/bin/csh

set ph = "$1"
set ver = "$2"
#set f = "5"
set file = "pathfile${ph}_v2"
#set file = "pathfile${ph}_vtest"
#set dfile = "${f}Hz${ph}_data_v3.txt"
set nnp = `wc -l $file | awk '{print $1}'`
#set ne = `minmax -C 1Hz${ph}_data_v3.txt | awk '{print $2}'`
#set ns = `minmax -C 1Hz${ph}_data_v3.txt | awk '{print $4}'`
set ne = "615"
set ns = "88"
set minf = "1"
set maxf = "10"
set pri = "$3"
echo $ne $ns $nnp

if ($ph == "P") then
set p = "1"
else if ($ph == "S") then
set p = "2"
endif

ifort -132 -O -o find_w_for_node_allf_sourdep find_w_for_node_allf_sourdep.f90

./find_w_for_node_allf_sourdep << ! > out.txt
$file
$nnp
$p
$ne $ns
$minf $maxf
$pri
!

mv Gram.txt Gram_${ph}_${ver}_sd.txt
mv kernel.dat kernel_${ph}_${ver}.dat
