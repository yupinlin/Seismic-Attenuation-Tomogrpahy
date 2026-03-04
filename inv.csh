#!/bin/csh
rm -f log.solver
set ph = "S"
set f = "5"
set PD = "/home/jasper/yupinlin/3Dmultiscaleinv/INV"
set pdG = "/home/jasper/yupinlin/3Dmultiscaleinv/BuildG_3Datt" 
#set ne = `minmax -C $pdG/1Hz${ph}_data_v3.txt | awk '{print $2}'`
#set ns = `minmax -C $pdG/1Hz${ph}_data_v3.txt | awk '{print $4}'`
set ne = "660"
set ns = "280"
@ mod  = 1
if ($mod == 1) then
set type = "simple"
else if ($mod == 2) then
set type = "multis"
endif 

#foreach damp ( 1000 2000 3000 4000 4500 5000 5500 6000 6500 7000 7500 8000 8500 9000 9500 10000 15000 20000 30000 50000 100000 )
#foreach damp (60 70 80 90 100 12 7.5 150 200 250 300 350 400 450 500 600 700 800 900 2000 3000 4000 5000 10000)
foreach damp (5)
echo "Inversioning....... $PD Damping:$damp"
$PD/solver_Att <<!>>& log.solver
$mod
$damp
$ne $ns
$pdG/Gram${f}_${ph}_660.txt
!
mv -f try.xyz try.${type}_kern${ph}_"$damp"f${f}_660.txt
mv -f try.sum sum.${type}_kern${ph}_"$damp"f${f}_660.txt
mv -f results results.${type}_kern${ph}_"$damp"f${f}_660.txt
mv -f pre.txt pre.${type}_${ph}_"$damp"f${f}_660.txt

#mv station_correction stacor.multis_kern_se"$weight"_"$damp".$F.$mdl
#mv event_correction evtcor.multis_kern_se"$weight"_"$damp".$F.$mdl
end #foreach damp
