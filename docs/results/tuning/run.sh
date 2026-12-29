# uso: run.sh build gas corte threads imp arquivo
d=$(mktemp -d); mkdir $d/config; cp /src/config/*.csv $d/config
printf '1\t10\t20\t%s\t1000\t298.0\t%s\t0\t%s\n' $5 $2 $3 > $d/config/config.in; cd $d
export OMP_NUM_THREADS=$4 OMP_PLACES=cores OMP_PROC_BIND=close
/res/build/$1/hpccs "/src/pqr_files/extra/$6" > out 2>&1
echo "$1 gas=$2 cut=$3 t=$4 imp=$5 $6 $(grep -E 'cross section|Total Time' out | sed 's/.*[=:] //' | tr '\n' ' ')"
