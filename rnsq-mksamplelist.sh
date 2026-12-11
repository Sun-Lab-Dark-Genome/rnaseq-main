#!/bin/bash

if [ ! -f sample_list ]
then
    grep -v "^#" raw_file_list | awk '{print $3}' | sort -u > sample_list
    echo "===== sample_list ====="
    cat -b sample_list
    echo "===== end of sample list ====="
    echo "check the sample_list content (also printed above)"
else
    echo "sample_list exists, not overwriting"
    echo "manually delete the file if needed,"
    echo "then run the script again"
fi

