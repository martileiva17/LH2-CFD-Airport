#!/bin/bash
# Cola de corridas del caso 1 (una tras otra, 4 núcleos cada una). Uso: nohup ./cola_c1.sh > cola_c1.log 2>&1 &
source /usr/lib/openfoam/openfoam2506/etc/bashrc
CASES=~/cryo-foam/OpenFOAM/non_isobaric/multiphase/cvof/cases
for c in P37_c1_sin_descarga P37_c1_descarga P37_c1_descarga_4in; do
    echo "$(date '+%F %T') inicio $c"
    ( cd "$CASES/$c" && ./run_local.sh > log.run 2>&1 )
    echo "$(date '+%F %T') fin $c (exit $?); FOAM FATAL: $(grep -c 'FOAM FATAL' $CASES/$c/log.chtMultiRegionCompressibleInterFoam 2>/dev/null)"
done
echo "$(date '+%F %T') cola terminada"
