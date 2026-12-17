#!/bin/bash
# usage: run_recip.sh k nproc outdir   -- all simple 3-connected planar graphs with k+1 edges and
# ceil((m+6)/3) <= V <= floor((m+2)/2), every edge distinguished, split into nproc plantri residue classes.
k=$1; np=$2; out=$3; m=$((k+1)); lo=$(( (m+6+2)/3 )); hi=$(( (m+2)/2 ))
mkdir -p $out
for r in $(seq 0 $((np-1))); do
  ( for V in $(seq $lo $hi); do /home/jacob/math/mondrian/tools/plantri -pa -e$m $V $r/$np 2>>$out/plantri.$r.err; done \
      | /home/jacob/math/mondrian/tools/${SOLVER:-recip_solve} $k > $out/sol.$r.txt 2> $out/stats.$r.txt ) &
done
wait
cat $out/stats.*.txt | awk -v k=$k '{for(i=2;i<=NF;i++){split($i,a,"=");s[a[1]]+=a[2]}} END{printf "k=%d",k; for(x in s) printf " %s=%d",x,s[x]; print ""}'
