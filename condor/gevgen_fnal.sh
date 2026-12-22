#!/bin/bash
# One aegir fixed-target production job on HTCondor.
# Usage: aegir_job.sh <job number> <events> <first seed>
set -euo pipefail

JOB=$1
export POT=$2
export SEED=$(($3 + JOB))

AEGIRGENIE="/afs/cern.ch/work/a/aiuliano/public/amaru/aegir-genie/"
EOSHOST=eospublic.cern.ch
EOSDIR=/eos/experiment/ship/user/aiuliano
PIXI=/cvmfs/ship-nightlies.cern.ch/pixi/0.72.0-rattlerfs-layers-d5a7568/bin

PREPATH=$EOSDIR/inputs_gevgen_fnal
#inputs for gevgen_fnal
export GEOFILE=$PREPATH/geometry_files/2026_12_17_mainshipgeo/ship_geometry.gdml
#MPL="/afs/cern.ch/work/d/dannc/public/AdvSND/2024/auxiliary/mympl_plus.xml"
export XSECTION=$PREPATH/splines/G21_11a_00_000/xsec_ship_SNDactive.xml
export FLUX=$PREPATH/flux_gsimple_2026_10_22_finaltargetproduction/shuffled_Mbias2026_finaltarget_Cascade2026P8_merged_nuflux_gsimple.root
export TUNE=G21_11a_00_000
export TOPVOLUME="_SHiP_neutrino_detector"
export OUTPUTFILE="ship_"$TOPVOLUME"_"$POT"_"$TUNE".0.ghep.root"
OUTPUTDIR=$EOSDIR/GENIE_sims/2026_12_17_gevgen_fnal_testpixi/$JOB
#note: length unit is in cm even if Geometry uses mm. GENIE parses GDML with ROOT parser, which uses centimeters.
export PATH=$PIXI:$PATH
pixi cvmfs "$AEGIRGENIE" bash -c '
 gevgen_fnal -f "$FLUX,,-12,12" \
    -g $GEOFILE \
    -t $TOPVOLUME \
    -L "cm" \
    -D "g_cm3" \
    -e $POT \
    -o $(basename $OUTPUTFILE .0.ghep.root) \
    --message-thresholds $GENIE/config/Messenger_laconic.xml \
    --tune $TUNE \
    --cross-sections $XSECTION \
    --seed $SEED > /dev/null 2>&1 \
'

# Copy under a temporary name and rename, so that a partial file never
# looks like finished output.
xrdcp --nopbar -f $OUTPUTFILE "root://$EOSHOST/$OUTPUTDIR/$OUTPUTFILE.part"
xrdfs "$EOSHOST" mv "$OUTPUTDIR/$OUTPUTFILE.part" $OUTPUTDIR/$OUTPUTFILE
