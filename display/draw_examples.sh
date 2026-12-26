./init_examples.sh

TRACKS=off

#with peak

./drawmany.sh $NUMUFILE 100 --onepdf --tracks=${TRACKS}  --peak 500 > numu_peak.log &
./drawmany.sh $NUEFILE 100 --onepdf --tracks=${TRACKS}  --peak 500 > nue_peak.log &
./drawmany.sh $NUTAUFILE 100 --onepdf --tracks=${TRACKS}  --peak 500 > nutau_peak.log &

sleep 600
./drawmany.sh $ANTINUMUFILE 100 --onepdf --tracks=${TRACKS}  --peak 500 > antinumu_peak.log &
./drawmany.sh $ANTINUEFILE 100 --onepdf --tracks=${TRACKS}  --peak 500 > antinue_peak.log &
./drawmany.sh $ANTINUTAUFILE 100 --onepdf --tracks=${TRACKS}  --peak 500 > antinutau_peak.log &

sleep 600
./drawmany.sh $SINGLEFILE 100 --onepdf --tracks=${TRACKS}  --peak 350 > single_peak.log &
./drawmany.sh $ATMOSFILE 100 --onepdf --tracks=${TRACKS}  --peak 500 > atmos_peak.log &

sleep 600

./drawmany.sh $SNBECFILE 50 --onepdf --tracks=${TRACKS}  --vmax 100 --peak 100 > ecpeak_peak.log &
./drawmany.sh $SNBCCFILE 50 --onepdf --tracks=${TRACKS}  --vmax 100 --peak 100 > ecpeak_peak.log &
./drawmany.sh $SNBCENTRALFILE 50 --onepdf --tracks=${TRACKS}  --vmax 100 --peak 100 > centralpeak_peak.log &

sleep 600


# without peak

./drawmany.sh $ATMOSFILE 100 --onepdf --tracks=${TRACKS}    > atmos.log &
./drawmany.sh $PDHDDATAFILE 30 --onepdf --tracks=${TRACKS}  --geom=pdhd > pdhd.log &
./drawmany.sh $SINGLEFILE 100 --onepdf --tracks=${TRACKS}   > single.log &

sleep 600

./drawmany.sh $NUMUFILE 100 --onepdf --tracks=${TRACKS}   > numu.log &
./drawmany.sh $NUEFILE 100 --onepdf --tracks=${TRACKS}    > nue.log &
./drawmany.sh $NUTAUFILE 100 --onepdf --tracks=${TRACKS}    > nutau.log &

sleep 600



./drawmany.sh $ANTINUMUFILE 100 --onepdf --tracks=${TRACKS}    > antinumu.log &
./drawmany.sh $ANTINUEFILE 100 --onepdf --tracks=${TRACKS}   > antinue.log &
./drawmany.sh $ANTINUTAUFILE 100 --onepdf --tracks=${TRACKS}    > antinutau.log &

sleep 600

./drawmany.sh $SNBECFILE 50 --onepdf --tracks=${TRACKS}  --vmax 100 > ec.log &
./drawmany.sh $SNBCCFILE 50 --onepdf --tracks=${TRACKS}  --vmax 100 > cc.log &
./drawmany.sh $SNBCENTRALFILE 50 --onepdf --tracks=${TRACKS}  --vmax 100 > central.log &


