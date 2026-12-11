#!/bin/bash

dn=$(get_installation_path.sh "$0")

mkdir -p aux
mkdir -p debug
mkdir -p FX
mkdir -p CT
mkdir -p mapping

cp "$dn"/share/rnaseq/config.sh .

pwd=$(realpath $(pwd))
sed -i 's|SET_DATA_ROOT_HERE|'"$pwd"'|' config.sh
echo DATA_ROOT set to $pwd

INDEX_ROOT="$1"
if [ -z "$INDEX_ROOT" ]
then
  read -e -p "specify INDEX_ROOT (hint: tab completion works): " INDEX_ROOT
fi

if [ ! -z "$INDEX_ROOT" ]
then
  sed -i 's|SET_INDEX_ROOT_HERE|'"$INDEX_ROOT"'|' config.sh
fi

