export LBL=/Volumes/DUNE_data/lbl

export NUMUFILE=$LBL/nu_dune10kt_1x2x6_1062_200_20230823T120509Z_gen_g4_detsim_hitreco_20260713T131042Z_reco2_event_100.h5
export NUEFILE=$LBL/nue_dune10kt_1x2x6_1063_370_20230823T131333Z_gen_g4_detsim_hitreco_20260713T214517Z_reco2_event_100.h5
export NUTAUFILE=$LBL/nutau_dune10kt_1x2x6_1064_392_20230823T141620Z_gen_g4_detsim_hitreco_20260714T061351Z_reco2_event_100.h5

export ANTINUMUFILE=$LBL/anu_dune10kt_1x2x6_1091_399_20230825T070032Z_gen_g4_detsim_hitreco_20260709T155750Z_reco2_event_100.h5
export ANTINUEFILE=$LBL/anue_dune10kt_1x2x6_1395_643_20230825T061753Z_gen_g4_detsim_hitreco_20260723T160952Z_reco2_event_100.h5
export ANTINUTAUFILE=$LBL/anutau_dune10kt_1x2x6_1393_390_20230825T021628Z_gen_g4_detsim_hitreco_20260709T154920Z_reco2_event_100.h5



./drawmany.sh $NUMUFILE 100 --onepdf --peak 400 > numu.log &
./drawmany.sh $NUEFILE 100 --onepdf --peak 400 > nue.log &
./drawmany.sh $NUTAUFILE 100 --onepdf --peak 400 > nutau.log &

./drawmany.sh $ANTINUMUFILE 100 --onepdf --peak 400 > antinumu.log &
./drawmany.sh $ANTINUEFILE 100 --onepdf --peak 400 > antinue.log &
./drawmany.sh $ANTINUTAUFILE 100 --onepdf --peak 400 > antinutau.log &