## Gallery scripts for converting artroot to numpy/hdf5 format

H. Schellman 2026-12-15 - based on scripts by Jake Calcutt in the github.com/dune/protodunana package

The goal of this code is conversion of artroot files into something that is independent of both root and art. 

Only two scripts are currently in use

`dump_mctruths.py` reads in a root file and puts the primary particle(s) into a small hdf5 file

`dump_wires.py` reads in a root file and places all of the APA information into a big npy file. 

`evdump.txt` gives some idea of what is in a root file, useful for figuring out the tags needed for the dump programs

`dump_evt.sh` is a script which takes a root file and number of events as inputs and uses `gallery` to convert them using `dump_mctruths.py` and `dump_wires.py`. The output is an hdf5 file and a gzipped npy file which can then be fed into the event display program.  


