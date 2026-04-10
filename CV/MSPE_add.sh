#!/bin/bash


for ii in {1..10}
do
  nohup Rscript MSPE_add.R 10 "$ii" > "Logs/MSPE_add$ii.log" 2>&1 &
done
