#!/usr/bin/env bash

cat SRR_Acc_List.txt | xargs -n 1 -P 2 fasterq-dump --progress
