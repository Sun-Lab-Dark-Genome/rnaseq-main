#!/bin/bash

# default installation path
PREFIX=${PREFIX:-/usr/local}

# make directories
mkdir -p $PREFIX/{bin,share/rnaseq}

# scripts
install -m755 rnsq-init.sh $PREFIX/bin
install -m755 rnsq-mksamplelist.sh $PREFIX/bin
install -m755 rnsq-mkrawsamplelist.sh $PREFIX/bin
install -m755 rnsq-mkbamlist.sh $PREFIX/bin
install -m755 rnsq-join_counts.sh $PREFIX/bin
install -m755 rnsq-write_expr.R $PREFIX/bin
install -m755 rnsq-de.sh $PREFIX/bin
install -m755 run_mapping.sh $PREFIX/bin
install -m755 run_heatmap.R $PREFIX/bin
install -m755 get_installation_path.sh $PREFIX/bin
install -m755 squire.sh $PREFIX/bin
install -m755 check_mapping_status.sh $PREFIX/bin

# configs etc.
install -m644 config.sh $PREFIX/share/rnaseq/config.sh

# auxiliary scripts
install -m 644 scripts/* $PREFIX/share/rnaseq/

