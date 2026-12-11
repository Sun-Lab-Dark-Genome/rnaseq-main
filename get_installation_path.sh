#!/bin/bash

progname="$1"
prefix=$(realpath $(dirname $(which "$progname"))/.. )
echo $prefix

