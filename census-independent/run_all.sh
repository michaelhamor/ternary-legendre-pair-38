#!/bin/zsh
cd ~/workspace/research/legendre38/census-independent
run(){ a=$1; b=$2; /usr/bin/time ./mitm 19 $a $b > c38/case_${a}_${b}.txt 2> c38/case_${a}_${b}.err; echo "EXIT $? case $a $b" >> c38/case_${a}_${b}.err; }
run 12 0 &
run 11 1 &
run 10 2 &
run 9 3 &
run 8 4 &
run 7 5 &
run 6 6 &
wait
echo "ALL DONE"
