set -e
# uso: build.sh <fonte> <destino>
b(){ mkdir -p /tmp/$1 "$2/$1"; cp -r /v0/src /v0/headers /v0/makefilegcc /tmp/$1/; cd /tmp/$1; make -f makefilegcc INC_DIR=/tmp/$1 CCFLAGS="$3" >/tmp/$1.log 2>&1 || { tail -30 /tmp/$1.log; exit 1; }; cp hpccs "$2/$1/"; echo "$1 ok: $3"; }
B="-std=c++0x -fopenmp -march=native -mtune=native -mfma -ffast-math"
b padrao /out "-O3 $B"
b o2 /out "-O2 $B"
b lto /out "-O3 $B -flto"
b v512 /out "-O3 $B -mprefer-vector-width=512"
