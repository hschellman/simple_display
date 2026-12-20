# example that converts all of the example files

source ../examples/file.sh # set up the location pointers

./dump_datafile.sh $PDHDLOC 30 # has < 30 files

./dump_mcfile.sh $ATMOSLOC 100

./dump_mcfile.sh $NUELOC 100

./dump_mcfile.sh $NUMULOC 100

./dump_mcfile.sh $NUTAULOC 100

./dump_mcfile.sh $ANTINUELOC 100

./dump_mcfile.sh $ANTINUMULOC 100

./dump_mcfile.sh $ANTINUTAULOC 100
