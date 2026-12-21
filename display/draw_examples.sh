export LBL=/Volumes/DUNE_data/lbl
export ATMOS=/Volumes/DUNE_data/atmos
export PDHD=/Volumes/DUNE_data/pdhd
export SNB=/Volumes/DUNE_data/snb

export NUMUFILE=$LBL/nu_dune10kt_1x2x6_1062_200_20230823T120509Z_gen_g4_detsim_hitreco_20260713T131042Z_reco2_event_100.h5
export NUEFILE=$LBL/nue_dune10kt_1x2x6_1063_370_20230823T131333Z_gen_g4_detsim_hitreco_20260713T214517Z_reco2_event_100.h5
export NUTAUFILE=$LBL/nutau_dune10kt_1x2x6_1064_392_20230823T141620Z_gen_g4_detsim_hitreco_20260714T061351Z_reco2_event_100.h5

export ANTINUMUFILE=$LBL/anu_dune10kt_1x2x6_1091_399_20230825T070032Z_gen_g4_detsim_hitreco_20260709T155750Z_reco2_event_100.h5
export ANTINUEFILE=$LBL/anue_dune10kt_1x2x6_1395_643_20230825T061753Z_gen_g4_detsim_hitreco_20260723T160952Z_reco2_event_100.h5
export ANTINUTAUFILE=$LBL/anutau_dune10kt_1x2x6_1393_390_20230825T021628Z_gen_g4_detsim_hitreco_20260709T154920Z_reco2_event_100.h5

export ATMOSFILE=$ATMOS/atmnu_max_weighted_randompolicy_dune10kt_1x2x6_74574126_693_20231208T025614Z_gen_g4_detsim_hitreco_20260611T202809Z_reco2_event_100.h5

export PDHDDATAFILE=$PDHD/np04hd_raw_run028006_0099_dataflow5_datawriter_0_20240712T201554_20261120T231703_offline_30.h5

export SNBECFILE=$SNB/prodmarley_nue_es_flat_radiological_decay0_dune10kt_1x2x6_centralAPA_20241024T091335Z_gen_000006_supernova_g4_detsim_reco_20250724T205746Z_reco2_100.h5 
export SNBCCFILE=$SNB/prodmarley_nue_cc_flat_radiological_decay0_dune10kt_1x2x6_centralAPA_20241023T193457Z_gen_000007_supernova_g4_detsim_reco_20250724T074134Z_reco2_100.h5 
export SNBCENTRALFILE=$SNB/prodbackground_radiological_decay0_dune10kt_1x2x6_centralAPA_20241025T170855Z_gen_000460_supernova_g4_detsim_reco_20250810T062601Z_reco2_100.h5

./drawmany.sh $NUMUFILE 100 --onepdf --peak 500 > numu.log &
./drawmany.sh $NUEFILE 100 --onepdf --peak 500 > nue.log &
./drawmany.sh $NUTAUFILE 100 --onepdf --peak 500 > nutau.log &

sleep 600
./drawmany.sh $ANTINUMUFILE 100 --onepdf --peak 500 > antinumu.log &
./drawmany.sh $ANTINUEFILE 100 --onepdf --peak 500 > antinue.log &
./drawmany.sh $ANTINUTAUFILE 100 --onepdf --peak 500 > antinutau.log &

sleep 600
./drawmany.sh $ATMOSFILE 100 --onepdf --peak 500 > atmos.log &
./drawmany.sh $ATMOSFILE 100 --onepdf   > atmos.log &
./drawmany.sh $PDHDDATAFILE 30 --onepdf --geom=pdhd > pdhd.log &

sleep 600

./drawmany.sh $NUMUFILE 100 --onepdf  > numu.log &
./drawmany.sh $NUEFILE 100 --onepdf   > nue.log &
./drawmany.sh $NUTAUFILE 100 --onepdf   > nutau.log &

sleep 600

./drawmany.sh $ANTINUMUFILE 100 --onepdf   > antinumu.log &
./drawmany.sh $ANTINUEFILE 100 --onepdf  > antinue.log &
./drawmany.sh $ANTINUTAUFILE 100 --onepdf   > antinutau.log &

sleep 600

./drawmany.sh $SNBECFILE 50 --onepdf --vmax 100 > ec.log &
./drawmany.sh $SNBCCFILE 50 --onepdf --vmax 100 > cc.log &
./drawmany.sh $SNBCENTRALFILE 50 --onepdf --vmax 100 > central.log &

sleep 600

./drawmany.sh $SNBECFILE 50 --onepdf --vmax 100 --peak 100 > ecpeak.log &
./drawmany.sh $SNBCCFILE 50 --onepdf --vmax 100 --peak 100 > ecpeak.log &
./drawmany.sh $SNBCENTRALFILE 50 --onepdf --vmax 100 --peak 100 > centralpeak.log &

