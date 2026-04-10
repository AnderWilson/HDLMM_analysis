#!/bin/bash


for ii in {1..10}
do
  nohup Rscript MSPE_ns.R 10 "$ii" > "Logs/MSPE_ns$ii.log" 2>&1 &
done
