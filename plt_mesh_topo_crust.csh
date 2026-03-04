#!/bin/csh
# GRDRASTER:
# 10: age of seafloor
# 11: half spreading rate
# 12: ETOPO5 relief 0/360/-90/90 2m
# 13: ETOPO2 relief -180/180/-90/80 2m
# 14: US topography -R234/294/24/50 30c
#set SUTURE = /home/shung/HICLIMB/Suture/ToNTU/topo/mtibet.lineation

gmtset LABEL_FONT_SIZE 18p ANOT_FONT_SIZE 16p
gmtset ANNOT_FONT_PRIMARY Times-Roman
gmtset PLOT_DEGREE_FORMAT ddd:mm:ss
gmtset FRAME_WIDTH 0.05i

#set gcp = ( 121. 25. 122.55 24.5 ) #mesh for model inversion
#set ngrid = ( 35 25 45 )
#set gcp = ( 121 21.4 121 23.6 )  #mesh for CBT_normal
set gcp = ( 119.8 22.5 122.2 22.5 )  #mesh for CBT_normal
set ngrid = ( 42 42 47 )
#set gcp = ( 121.5 24.2 121.9 25.3 )  #mesh for CBT_normal
#set ngrid = ( 30 35 45 )
set lon1 = $gcp[1]
set lon2 = $gcp[3]
set lonc = `echo $lon1 $lon2 | awk ' { print ($1+$2)*0.5 } '`
set lat1 = $gcp[2]
set lat2 = $gcp[4]
set latc = `echo $lat1 $lat2 | awk ' { print ($1+$2)*0.5 } '`
set ddep = 92. 
set ddep0 = 0.
#set topo = /home/yhpan/gridone.grd
#set DEM = /home/yhpan/DEM_screen.cpt
set PROJ = C$lonc/$latc/5.5
#set TGRD = topo_km.2m.grd
#set TILL = illum_topo.grd
set stfile = /home/ubuntu/mount/yupinlin/SALUTE/station_all.txt

# get topography using grdcut

#grdcut $topo -G$TGRD -R-121.5/-114/32/37

# create illumination to reveal topography complexity
#grdgradient -V $TGRD -Ne0.8 -A320 -M -G$TILL

# get crustal thickness from global CRUST2.0 model
#set CRUST = /home/userlibs/geoware/DATA/crust2/map2.thick.gmt
#set R = `echo $RANGE | awk -F/ ' { print $1, $2, $3, $4 } ' `
#cat $CRUST | awk '{ if ( $1 >= '$R[1]' && $1 <= '$R[2]' && $2 >= '$R[3]' && $2 <= '$R[4]' ) { print $0}}' > cthick.xyz
#blockmean -V -R$RANGE cthick.xyz -I2m > cthick.2m.xyz
#surface -V cthick.2m.xyz -G$CGRD -R$RANGE -I2m -T0.25 -C0.1
#grdgradient -V cthick.2m.grd -Ne0.8 -A315 -M -G$CILL

set PS = mesh_topo_crust.ps
#set CCPT = cthick.cpt
#set TCPT = bath.cpt
#set TCPTKM = bath.km.cpt
#makecpt -V -Ctopo -T0/6000/100 -D > $TCPT
#makecpt -V -Cocean -T-1500/0/100 -D > $TCPTKM
#makecpt -V -C$DEM -T0/4000/100 -D >> $TCPTKM
#makecpt -V -Chaxby -T20/80/1 >! $CCPT

set stsym = ( t0.3 s0.08 d0.08 c0.08 i0.08 a0.08 t0.1 )
set stcol = ( red 240/0/0 250/150/0 0/200/0 cyan purple yellow )

ifort -132 -O -o oblique_mesh oblique_mesh.f
/bin/rm $PS
./oblique_mesh<<!
$gcp[1] $gcp[2] $gcp[3] $gcp[4]
$ngrid[1] $ngrid[2] $ngrid[3]
$ddep0 $ddep
!
\cp oblique_mesh.config mesh.config

#set SCALE = C"$lonc"/$latc/6i
#set SCALE = B"$lonc"/$latc/20/40/5i #orig
set SCALE = M5i
set latf = `echo $lat1 $lat2 | awk ' { print $1-1 } '`
set TICK = a1f0.2/a1f0.2WeSn

#psbasemap -V -R-121.5/-114/31/38 -J$SCALE -B"$TICK" -K -P -X2.5 -Y5 > $PS
psbasemap -V -R119.3/122.6/21.3/23.7 -J$SCALE -Be -K -P -X1i -Y3i > $PS
makecpt -Cglobe -T-10000/10000/500 -Z > scalet.cpt
grdgradient /home/ubuntu/mount/yupinlin/SALUTE/TWTopo/Taidp200m.grd -A300 -Gtopo.grd.int -Ne0.4 -M -V
grdimage /home/ubuntu/mount/yupinlin/SALUTE/TWTopo/Taidp200m.grd -JM -Cscalet.cpt -Itopo.grd.int -R -K -O >> $PS

#awk '{if ($3 == 0.60265E+04) print $1-360,$2,$4}' ttttt | blockmean -R-123/-112/30/39 -I0.01/0.01 -F | surface -GM.grd -R-123/-112/30/39 -I0.01/0.01
#makecpt -Cseis -T-1.3041e-14/1.3041e-14/1e-15 -D -Z -I > M.cpt
#makecpt -Cseis -T-1.3041e-12/1.3041e-12/1e-13 -D -Z -I > M.cpt
#makecpt -Cseis -T-5.3041e-2/5.3041e-2/1e-3 -D -Z > M.cpt
#makecpt -Cseis -T-1.3041e-11/1.3041e-11/1e-12 -D -Z -I > M.cpt
#grdimage -J -R-123.5/-110/28/42 M.grd -CM.cpt -K -O >> $PS
#awk '{if ($3 == 0.60265E+04) print $1-360,$2,$4*10e9}' ADO_ker2_plot.txt | psxy -J -R -CM.cpt -Sc0.10 -K -O >> $PS

# with illumination with crust
#grdimage -V $TGRD -R -J -C$TCPTKM -I$TILL -B"$TICK" -O -K -V >> $PS 
pscoast -J -R -Dh -Na/2 -W1p/50 -O -K -V >> $PS
pscoast -J -R -Dh -I1/2/0/0/255 -I2/2/0/0/255 -I3/2/0/0/255 -O -K -V >> $PS
psxy /home/ubuntu/mount/yupinlin/fmarray_events/map/alls2.txt -R -JM -W3/50 -m -K -O >> $PS
#more +2 /data/yupinlin/Q_Taiwan2000-2018/cmtall0 | awk '{if ($1 >= 2000 && $7 >= 24) print $8,$7}' | psxy -J -R -Sa0.4 -G255/200/200 -K -O >> $fig
#psxy /home/ubuntu/mount/yupinlin/fmarray_events/pathformap.txt -R -J -W1/150 -m -K -O >> $PS
more +2 /home/ubuntu/mount/yupinlin/SALUTE/eventlist_v1.txt | awk '{print $4,$3}' | psxy -J -R -Sa0.4 -W1/50 -G255/0/0 -K -O >> $PS
more +1 $stfile | awk '{print $3,$2}' | psxy -J -R -St0.35 -W1/50 -G0/0/255 -K -O >> $PS



psxy -V mesh.xy -R -J -M -K -O -W3/0 >> $PS
#psxy  mesh.xy2 -R -J -M -K -O -Sc0.1 -G0 >> $PS



echo "0 0" | psxy -J -B"$TICK" -R -O >> $PS

gv $PS &
