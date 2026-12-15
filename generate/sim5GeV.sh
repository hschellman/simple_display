EVENTS=21

lar -n $EVENTS -c particles5GeV.fcl  -o gen_particles5GeV_$EVENTS.root >& gen_particles5GeV_$EVENTS.log
if [ $? -ne 0 ]; then
    echo "lar gen step failed"
    exit 1
fi

lar -n $EVENTS -c supernova_g4_dune10kt_1x2x6.fcl -o g4_particles5GeV_$EVENTS.root gen_particles5GeV_$EVENTS.root >& g4_particles5GeV_$EVENTS.log 

if  [ $? -ne 0 ]; then
    echo "lar g4 step failed"
    exit 1
fi

lar -n $EVENTS -c standard_detsim_dune10kt_1x2x6.fcl  -o detsim_particles5GeV_$EVENTS.root g4_particles5GeV_$EVENTS.root >& detsim_particles5GeV_$EVENTS.log
if [ $? -ne 0 ]; then
    echo "lar detsim step failed"
    exit 1
fi

lar -n $EVENTS -c reco1_supernova_dune10kt_1x2x6.fcl  -o reco_particles5GeV_$EVENTS.root detsim_particles5GeV_$EVENTS.root >& reco_particles5GeV_$EVENTS.log
if [ $? -ne 0 ]; then
    echo "lar reco step failed"
    exit 1
fi
