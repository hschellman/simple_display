export PDHD=/Volumes/DUNE_data/pdhd
export PDHDDATAFILE=$PDHD/np04hd_raw_run028006_0099_dataflow5_datawriter_0_20240712T201554_20261120T231703_offline_30.h5
./drawmany.sh $PDHDDATAFILE 30 -onepdf --geom=pdhd > pdhd.log &
