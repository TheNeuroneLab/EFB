#!/bin/zsh
# frozen confirmation pipeline: panel -> H1-H8 -> addendum -> secondary analyses (at most three jobs at once)
cd "${0:A:h}/.."; P=${1:-conf}; L=logs/pipe_$P; mkdir -p $L
for i in 0 1 2 3; do python3 code/07_build.py $P $i 8 > $L/build_$i.txt 2>&1 & done; wait
for i in 4 5 6 7; do python3 code/07_build.py $P $i 8 > $L/build_$i.txt 2>&1 & done; wait
python3 code/08_confirm.py $P > $L/confirm.txt 2>&1; python3 code/08b_addendum.py $P > $L/addendum.txt 2>&1
r(){ for j in $@; do python3 code/10_secondary.py $P $j > $L/$j.txt 2>&1 & done; wait; }
r size shape; r sens false; r mod capture; r flow path; r pathT sign; r density covar; r adj pathS
python3 code/11_model.py $P > $L/model.txt 2>&1; echo pipeline finished
