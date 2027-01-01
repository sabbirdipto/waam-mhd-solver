#!/bin/sh
cd "${0%/*}" || exit 1
set -e

usage()
{
    echo "Usage: ./run_case.sh [--setup-only] <case>"
    echo "Cases:"
    tail -n +2 caseMatrix.csv | cut -d, -f1 | sed 's/^/  /'
    exit 1
}

column()
{
    awk -F, -v c="$case" -v k="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==k) n=i} $1==c{print $n}' caseMatrix.csv
}

setup_only=false
if [ "$1" = "--setup-only" ]; then setup_only=true; shift; fi
case="$1"
[ -n "$case" ] && [ -d "cases/$case" ] && [ -n "$(column mesh)" ] || usage

run="runs/$case"
parent=$(column parent)
start=$(column start_s)
[ ! -e "$run" ] || { echo "$run already exists"; exit 1; }

mkdir -p "$run"
cp -r settings/. "$run/"
cp "materials/$(column material)/transportProperties" "$run/constant/"
cp "meshes/$(column mesh)/g" "$run/constant/"
cp "meshes/$(column mesh)/blockMeshDict" "$run/system/"
cp -r "cases/$case/." "$run/"
if $setup_only; then echo "$run is ready"; exit 0; fi

fail() { echo "$1"; rm -r "$run"; exit 1; }
[ -n "$WM_PROJECT_DIR" ] || fail "Source the OpenFOAM v2506 bashrc first"
np=$(foamDictionary -entry numberOfSubdomains -value "$run/system/decomposeParDict")

if [ -n "$parent" ]
then
    i=0
    while [ "$i" -lt "$np" ]
    do
        [ -d "runs/$parent/processor$i/$start" ] || fail "Run $parent first"
        i=$((i + 1))
    done
    cp -r "runs/$parent/constant/polyMesh" "$run/constant/"
    i=0
    while [ "$i" -lt "$np" ]
    do
        mkdir -p "$run/processor$i"
        cp -r "runs/$parent/processor$i/constant" "runs/$parent/processor$i/$start" "$run/processor$i/"
        i=$((i + 1))
    done
    cd "$run"
else
    cd "$run"
    cp -r initial 0
    blockMesh > log.blockMesh
    setFields > log.setFields
    decomposePar > log.decomposePar
fi
mpirun -np "$np" laserbeamFoam -parallel > log.laserbeamFoam
reconstructPar > log.reconstructPar
