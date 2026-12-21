#!/bin/bash
# One aegir plane_replay job on HTCondor.
# Usage: aegir_replay.sh <job number> <input URL> <first seed>
set -euo pipefail

JOB=$1
export POT=$2
export SEED=$(($3 + JOB))
TAG=$(printf 'seed%07d' "$SEED")

export AEGIR="/afs/cern.ch/work/a/aiuliano/public/amaru/aegir"
EOSHOST=eospublic.cern.ch
EOSDIR=/eos/experiment/ship/user/aiuliano
PIXI=/cvmfs/ship-nightlies.cern.ch/pixi/0.72.0-rattlerfs-layers-d5a7568/bin

PREPATH=$EOSDIR/inputs_gevgen_fnal
export GEOFILE=$PREPATH/geometry_files/2026_12_17_mainshipgeo/ship_geometry.db
export TUNE=G21_11a_00_000
export TOPVOLUME="_SHiP_neutrino_detector"
export GENIEFILE="ship_"$TOPVOLUME"_"$POT"_"$TUNE
export OUTPUTDIR=$EOSDIR/GENIE_sims/2026_12_17_gevgen_fnal_testpixi/$JOB

export IN="root://$EOSHOST/$OUTPUTDIR/$GENIEFILE.0.rootracker.root"

if xrdfs "$EOSHOST" stat "$OUTPUTDIR/$TAG.root" >/dev/null 2>&1; then
    echo "$TAG.root exists, nothing to do"
    exit 0
fi



xrdcp --nopbar $GEOFILE ship_geometry.db

export PATH=$PIXI:$PATH

pixi cvmfs "$AEGIR" bash -c '
    N=$(python3 "$AEGIR/scripts/count_entries.py" "$IN" "gRooTracker")
    jsonnet -J "workflows" --tla-str infile="$IN" \
    --tla-code seed="$SEED" --tla-code events="$N" \
    "$AEGIR/workflows/genie_reader_st_geomodel_field.jsonnet"  > job.json
    phlex -j 1 -c job.json
'
xrdcp --nopbar -f nu_field_genie_reader_st_output.root "root://$EOSHOST/$OUTPUTDIR/$TAG.root.part"
xrdfs "$EOSHOST" mv "$OUTPUTDIR/$TAG.root.part" "$OUTPUTDIR/$TAG.root"
