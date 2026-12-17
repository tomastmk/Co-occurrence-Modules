#!/bin/bash

clust_type=$1
input_fasta=$2
output_file=$3
mem_limit=$4
identity=$5
coverage=$6
temp_dir=$7
dmnd_db=$"temp_dir"/"dmnd_db.dmnd"


diamond makedb --in $"input_fasta" --db $dmnd_db

if $clust_type =="linclust"; then
    diamond linclust \
        -d $dmnd_db \
        -o $output_file \
        -M $mem_limit \
        --header \
        --approx_id $identity \
        --mutual_cover $coverage \
        --parallel-tmpdir $tmp_dir

else if $clust_type == "cluster"; then
    diamond cluster \
        -d $dmnd_db \
        -o $output_file \
        -M $mem_limit \
        --header \
        --approx_id $identity \
        --mutual_cover $coverage \
        --parallel-tmpdir $tmp_dir

else if $clust_type == "deepclust"; then
    diamond deepclust \
        -d $dmnd_db \
        -o $output_file \
        -M $mem_limit \
        --header \
        --approx_id $identity \
        --mutual_cover $coverage \
        --parallel-tmpdir $tmp_dir





