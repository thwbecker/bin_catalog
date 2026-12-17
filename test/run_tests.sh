#!/bin/bash
#
# checks for binning and sampling conventions of bin_catalog, nsample_catalog
# and psample_catalog. run from anywhere:
#
#   test/run_tests.sh [bin_dir]
#
# prints PASS/FAIL per check and returns the number of failures
#
sdir=$(dirname "$(readlink -f "$0")")	# this test directory
bdir=${1-$sdir/../bin}

tdir=$(mktemp -d)
trap "rm -rf $tdir" EXIT
cd $tdir || exit 1
nfail=0

check(){			# name condition(0/1)
    if [ "$2" = 1 ];then
	echo "PASS: $1"
    else
	echo "FAIL: $1"
	((nfail++))
    fi
}
# a cluster of events with a range of strike-slip mechanisms around lon lat
cluster(){			# lon lat n
    gawk -v x=$1 -v y=$2 -v n=$3 'BEGIN{srand(1);
	for(i=0;i<n;i++){
	    lon=x+(rand()-0.5)*0.004;lat=y+(rand()-0.5)*0.004;
	    printf("%.5f %.5f 8.0 %.1f %.1f %.1f 3.0 %.5f %.5f %i\n",
		   lon,lat,rand()*360,70+rand()*20,(rand()<0.5)?(rand()*20-10):(180-rand()*20),lon,lat,1e9+i*3600)}}'
}
common="-m 0 -M 10 -z 30 -Z -10"
#
# 1: bin_catalog reports the node that events are assigned to
#
cluster -117.5 34.0 30 > c1.aki
$bdir/bin_catalog --dx 0.5 $common -l -118 -r -116 -b 33 -t 35 -o b1 c1.aki 2> /dev/null
check "bin_catalog cluster at node" \
      $(gawk '{if($7==-117.5 && $8==34 && $9==30)ok=1}END{print(ok+0)}' b1.0.5.0.5.0.norm.dat)
#
# 2: nsample_catalog reports the location it searched around
#
$bdir/nsample_catalog --dx 0.5 $common -l -118 -r -116 -b 33 -t 35 -p 10 -D 5 -o n1 c1.aki 2> /dev/null
check "nsample_catalog cluster at search point" \
      $(gawk '{n++;if($7==-117.5 && $8==34 && $9==30)ok=1}END{print((ok && n==1)?1:0)}' n1.0.5.0.5.0.norm.dat)
check "nsample_catalog stress at search point" \
      $(gawk '{n++;if($7==-117.5 && $8==34)ok=1}END{print((ok && n==1)?1:0)}' n1.0.5.0.5.s.dat)
#
# 3: psample_catalog at the cluster, with and without distance weighting, finite scaled output
#
for w in 0 1;do
    echo -117.5 34.0 | timeout 120 $bdir/psample_catalog $common -p 10 -D 5 -w $w -o p$w c1.aki 2> /dev/null
    check "psample_catalog weighting $w" \
	  $(gawk '{if($7==-117.5 && $8==34 && $9==30)ok=1}END{print(ok+0)}' p$w.0.norm.dat)
    check "psample_catalog weighting $w finite scaled and stress" \
	  $(cat p$w.0.scaled.dat p$w.s.dat | gawk '{for(i=1;i<=6;i++)if(tolower($i)~/nan/)bad=1}END{print((NR==2 && !bad)?1:0)}')
done
#
# 4: an event 0.8 dy south of the southern boundary is not used
#
echo "-117.0 32.60 8 0 85 0 3 -117.0 32.60 1000000000" > e1.aki
$bdir/bin_catalog --dx 0.5 $common -l -118 -r -116 -b 33 -t 35 -o e1 e1.aki 2> e1.log
check "bin_catalog southern edge" $(grep -c "used 0 out of 1" e1.log)
#
# 5: number of bins for a region that is not exactly representable
#
$bdir/bin_catalog --dx 0.1 $common -l -117.5 -r -117.2 -b 34.0 -t 34.3 -o g1 c1.aki 2> g1.log
check "bin_catalog nx=3 for 0.3/0.1" $(grep -c "nx: 3 ny 3" g1.log)
#
# 6: k nearest with fewer events than k gives no bins
#
cluster -117.5 34.0 20 > c2.aki
$bdir/nsample_catalog --dx 0.5 $common -l -118 -r -116 -b 33 -t 35 -p -50 -D 50 -o k1 c2.aki 2> /dev/null
check "nsample_catalog fewer events than k" $( [ ! -s k1.0.5.0.5.0.norm.dat ] && echo 1 || echo 0)
#
# 7: undefined friction mode is rejected
#
$bdir/bin_catalog --dx 0.5 $common -l -118 -r -116 -b 33 -t 35 -F 7 -o f1 c1.aki > /dev/null 2>&1
check "bin_catalog rejects -F 7" $( [ $? -ne 0 ] && echo 1 || echo 0)

#
# 8: malformed option arguments are rejected
#
for a in "--min-mag 5x" "--dx abc" "--min-events 3.5";do
    $bdir/bin_catalog $a $common -l -118 -r -116 -b 33 -t 35 -o o1 c1.aki > /dev/null 2>&1
    check "bin_catalog rejects $a" $( [ $? -ne 0 ] && echo 1 || echo 0)
done
#
# 9: Vavrycuk inversion for the 10 SoCal mechanisms of becker_subset_angles.dat,
#    compared with the MATLAB STRESSINVERSE result (R = 0.5893, mean
#    instability 0.99316 at friction 0.6, 0.99489 at the optimum near 0.5)
#
$bdir/solve_stress_one_bin stdin_sdr < $sdir/becker_subset_angles.dat > v1.log 2>&1
check "Vavrycuk fixed friction vs MATLAB" \
      $(gawk '/^Vav fixed/{if($5==0.5893 && $8==0.600 && $11==0.99316)ok=1}END{print(ok+0)}' v1.log)
check "Vavrycuk friction scan vs MATLAB" \
      $(gawk '/^Vav sweep/{if($5==0.5893 && $8>=0.49 && $8<=0.52 && $11==0.99489)ok=1}END{print(ok+0)}' v1.log)
#
# 10: stress outputs are reproducible
#
for i in 1 2;do
    $bdir/bin_catalog --dx 0.5 $common -l -121 -r -119 -b 33 -t 35 -F 4 -o r$i $sdir/test.aki > /dev/null 2>&1
done
same=1
for t in s ds bs;do
    cmp -s r1.0.5.0.5.$t.dat r2.0.5.0.5.$t.dat || same=0
done
check "bin_catalog stress output reproducible" $same

#
# 11: eigensystem of non-finite tensors returns (NaN) instead of hanging in EISPACK
#
if [ -x $bdir/test_eigen ];then
    for v in nan inf;do
	echo "0.3 0.1 0.2 $v 0.4 -1.3" | timeout 10 $bdir/test_eigen > /dev/null 2>&1
	check "eigensystem of tensor with $v terminates" $( [ $? -eq 0 ] && echo 1 || echo 0)
    done
else
    echo "SKIP: $bdir/test_eigen not built (make test_progs)"
fi

#
# 12: event weights in the Michael inversion enter the misfit linearly
#
if [ -x $bdir/test_weights ];then
    $bdir/test_weights > w1.log 2>&1
    check "Michael inversion event weights" $( [ $? -eq 0 ] && echo 1 || echo 0)
else
    echo "SKIP: $bdir/test_weights not built (make test_progs)"
fi

#
# 12b: known fault plane Michael inversion (fault-slip data) and helpers
#
if [ -x $bdir/test_known_plane ];then
    $bdir/test_known_plane > kp1.log 2>&1
    check "known plane Michael inversion unit checks" $( [ $? -eq 0 ] && echo 1 || echo 0)
else
    echo "SKIP: $bdir/test_known_plane not built (make test_progs)"
fi

#
# 13: events in the western half of the first column are used, also across the dateline
#
cluster -117.0 34.0 30 > c3.aki
$bdir/bin_catalog --dx 1.0 $common -l -117 -r -116 -b 34 -t 35 -o w1 c3.aki 2> w1.log
check "bin_catalog first column, western half" $(grep -c "used 30 out of 30" w1.log)
gawk '{$1=$1+297; $8=$8+297; print}' c3.aki > c4.aki	# cluster at 180.0
for r in "179 181" "-181 -179";do
    set -- $r
    $bdir/bin_catalog --dx 0.5 $common -l $1 -r $2 -b 33 -t 35 -o w2 c4.aki 2> w2.log
    check "bin_catalog dateline cluster, region $1/$2" $(grep -c "used 30 out of 30" w2.log)
done
#
# 14: inverted ranges are rejected, singular inversions give no output rows
#
$bdir/bin_catalog --dx 0.5 -m 5 -M 1 -l -118 -r -116 -b 33 -t 35 -o x1 c1.aki > /dev/null 2>&1
check "bin_catalog rejects inverted magnitude range" $( [ $? -ne 0 ] && echo 1 || echo 0)
gawk '{$4=45;$5=60;$6=90;print}' c1.aki > c5.aki	# identical mechanisms
$bdir/bin_catalog --dx 0.5 $common -l -118 -r -116 -b 33 -t 35 -p 5 -F 2 -o x2 c5.aki > /dev/null 2>&1
check "identical mechanisms give no stress rows" $( [ ! -s x2.0.5.0.5.s.dat ] && [ ! -s x2.0.5.0.5.bs.dat ] && echo 1 || echo 0)
#
# 15: duplicate handling. within one catalog, two entries within 0.2 km,
#     0.4 km depth, and 5 s are one event (larger magnitude kept); the
#     same location 6 s apart is two events. merge_catalog treats entries
#     within 1 km, 15 km depth, and 5 s as doubles.
#
cat > d1.aki << EOF2
-117.000 34.000 8.0 30 60 90 3.0 -117.000 34.000 1000000000
-117.001 34.000 8.2 30 60 90 3.5 -117.001 34.000 1000000002
-117.000 34.000 8.0 30 60 90 3.0 -117.000 34.000 1000000008
EOF2
$bdir/bin_catalog --dx 0.5 $common -l -118 -r -116 -b 33 -t 35 -o d1 d1.aki 2> d1.log
check "read_catalog merges duplicate within 5 s" $(grep -c "found 1 duplicates" d1.log)
check "read_catalog keeps 2 events" $(grep -c "read        2 events" d1.log)
cat > d2.aki << EOF2
-117.000 34.000 8.0 30 60 90 3.0 -117.000 34.000 1000000000
EOF2
cat > d3.aki << EOF2
-117.005 34.000 12.0 30 60 90 3.2 -117.005 34.000 1000000003
-117.500 34.500 8.0 30 60 90 3.0 -117.500 34.500 1000000000
EOF2
$bdir/merge_catalog d2.aki d3.aki d4.aki > /dev/null 2>&1
check "merge_catalog removes cross-catalog double" $( [ $(grep -c . d4.aki) -eq 2 ] && echo 1 || echo 0)
check "merge_catalog keeps larger magnitude" $(gawk '{if($7==3.2)ok=1}END{print(ok+0)}' d4.aki)

#
# 20: known fault planes (-K): synthetic Wallace-Bott fault-slip data
# from a normal faulting stress (s1 vertical, s3 horizontal at N30E),
# hanging wall slip parallel to the resolved shear traction
#
gawk 'BEGIN{srand(5); pi=atan2(0,-1); d2r=pi/180
    see=0.9*sin(30*d2r)^2-0.1*cos(30*d2r)^2; snn=0.9*cos(30*d2r)^2-0.1*sin(30*d2r)^2
    sen=(0.9+0.1)*sin(30*d2r)*cos(30*d2r); suu=-0.8; seu=snu=0
    for(i=0;i<40;i++){
	st=rand()*360; dp=30+rand()*50; z=(st+90)*d2r; d=dp*d2r
	ne=sin(z)*sin(d); nn=cos(z)*sin(d); nu=cos(d)
	te=see*ne+sen*nn+seu*nu; tn=sen*ne+snn*nn+snu*nu; tu=seu*ne+snu*nn+suu*nu
	sn=te*ne+tn*nn+tu*nu; he=te-sn*ne; hn=tn-sn*nn; hu=tu-sn*nu
	rk=atan2(-he*sin(z)*cos(d)-hn*cos(z)*cos(d)+hu*sin(d), he*sin(st*d2r)+hn*cos(st*d2r))/d2r
	printf("22.00000 38.00000 0 %.4f %.4f %.4f 5 22.00000 38.00000 %i\n",st,dp,rk,60*(i+1))}}' > k1.aki
echo 22 38 | $bdir/psample_catalog -m 0 -M 10 -z 30 -Z -10 -p 5 -D 50 -F 1 -K -o kp k1.aki 2> /dev/null
echo 22 38 | $bdir/psample_catalog -m 0 -M 10 -z 30 -Z -10 -p 5 -D 50 -F 1    -o kn k1.aki 2> /dev/null
check "known plane: .sk.dat with 21 columns" \
      $(gawk '{if(NF==21 && $7==22 && $8==38 && $9==40)ok=1}END{print(ok+0)}' kp.sk.dat 2> /dev/null)
check "known plane: small misfit and SHmax std" \
      $(gawk '{if($17 < 10 && $18 < 10 && $17 < $20)ok=1}END{print(ok+0)}' kp.sk.dat 2> /dev/null)
# horizontal part: most compressive horizontal axis at N120E
check "known plane: SHmax azimuth near N120E" \
      $(gawk '{snn=$4;see=$6;sne=-$5; a=0.5*atan2(2*sne,snn-see)*57.29578+90; a=(a%180+180)%180;
	      if(a>115 && a<125)ok=1}END{print(ok+0)}' kp.sk.dat 2> /dev/null)
check "known plane: fraction column added to .ds.dat" \
      $(gawk '{if(NF==12 && $12>=0 && $12<=1)ok=1}END{print(ok+0)}' kp.ds.dat 2> /dev/null)
check "no -K: no .sk.dat, .ds.dat unchanged in format" \
      $( [ ! -e kn.sk.dat ] && [ $(gawk '{print NF}' kn.ds.dat) -eq 11 ] && echo 1 || echo 0)
check "-K leaves the focal mechanism type output unchanged" \
      $(cmp -s kp.s.dat kn.s.dat && cmp -s <(gawk '{NF=11;print}' kp.ds.dat) <(gawk '{NF=11;print}' kn.ds.dat) && echo 1 || echo 0)
$bdir/bin_catalog -K -c k1.aki > /dev/null 2>&1
check "bin_catalog rejects -K with CMT input" $( [ $? -ne 0 ] && echo 1 || echo 0)
# several bins: -K must not change the focal mechanism type results of
# any bin (ran2 shares state between seeds, so the bootstrap has to
# run after all other inversions)
# three clusters at the grid nodes 22/38, 23/39, 24/38
gawk '{print}' k1.aki > k2.aki
gawk '{$1=$8=sprintf("%.5f",$1+1); $2=$9=sprintf("%.5f",$2+1); $4=($4+40)%360; print}' k1.aki >> k2.aki
gawk '{$1=$8=sprintf("%.5f",$1+2); $4=($4+80)%360; print}' k1.aki >> k2.aki
kreg="-m 0 -M 10 -z 30 -Z -10 -l 22 -r 25 -b 38 -t 40 -d 1 -p 5 -F 2"
$bdir/bin_catalog $kreg -K -o kb k2.aki 2> /dev/null
$bdir/bin_catalog $kreg    -o kn k2.aki 2> /dev/null
check "known plane: three bins in .sk.dat" $( [ $(grep -c . kb.1.1.sk.dat 2> /dev/null) -eq 3 ] && echo 1 || echo 0)
check "-K leaves multi-bin focal mechanism type output unchanged" \
      $(cmp -s kb.1.1.s.dat kn.1.1.s.dat && cmp -s kb.1.1.bs.dat kn.1.1.bs.dat && \
	cmp -s <(gawk '{NF=11;print}' kb.1.1.ds.dat) <(gawk '{NF=11;print}' kn.1.1.ds.dat) && echo 1 || echo 0)

echo "$nfail failure(s)"
exit $nfail
