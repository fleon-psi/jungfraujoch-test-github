#!/bin/bash
# SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: CERN-OHL-S-2.0

for i in */; do
    if [ -e $i/solution1/syn/report ];
    then 
    printf "%30s %s\n" $i "`cat $i/solution1/syn/report/${i%%/}_csynth.rpt | grep -A23 "Utilization Estimates" |tail -n21 |grep Total|cut -c30-`"
    fi
done
