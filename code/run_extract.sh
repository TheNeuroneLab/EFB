#!/bin/zsh
# all shards of the discovery set, then the confirmation set
cd "${0:A:h}/.."
for part in disc conf; do
  for i in 0 1 2 3 4 5 6; do python3 code/01_extract.py $part $i 7 12 > logs/${part}_$i.log 2>&1 & done; wait
  touch logs/${part}.finished
done
