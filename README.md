# simple_display

event display scripts derived from Jake Calcutt's gallery-based event dump scheme. 

Main authors: Heidi Schellman with AI assist

The main goal of this project is to make event displays with minimal dependencies.  It knows about the 1x2x6 geometry for the far detector and the PD-HD geometry.  

The strategy is, translate `artroot` into `hdf5` and then draw the events in the resulting `.h5` files as either `png` or `pdf` event displays. 

0) (optional) use the fcls in the  `/generate` folder to generate simple files using larsoft.

Alternatively, you can source `/examples/files.sh` to get environmentals for some pre-existing file locations or choose your own file. 

1) use the `dump_mcfile.sh` and `dump_datafile.sh` scripts in `/gallery` to read an artroot input fule and extract information in hdf5 format. 

Those scripts call the `dump_many.py` script.  That script accepts configuration variables `fardet-hd-mc` and `pd-hd-data` which choose appropriate versions of data products and also get the correct metacat namespaces for those sample.  Individual parameters can also be set manually. 

The output of these scripts is an hdf5 digest of the contents of the input artroot file

2) use that information to produce displays offline using the scripts in the `/display` directory.

### example conversion from artroot to hdf5

This script uses `gallery` to convert the file

~~~
source example/files.sh # shortcuts for file locations
cd gallery
./dump_datafile.sh $PDHDLOC 30
./dump_mcfile.sh $NUMULOC 100
~~~

converts 30 events from $PDHDLOC into `.h5` file, same for the 100 files in an MC file.


### An example script for drawing the collection plane vs z is:

`drawmany.sh` which is a simple driver for `draw_views.py`

~~~
cd display
./drawmany.sh $HDF5FILE <num events> [--onepdf] [--peak 400]
~~~

`--onepdf` creates a single pdf file, if not there, you get individual png of each event.

`--peak <N>` zooms in on a window of NxN cm wide around the highest energy area. It shifts the window over if the edge falls off the detector. If `--peak` is not set, the full collection plane is shown.

### 3-view display

The main display is limited to the x-z view but one can visualize other views APA by APA.

~~~
cd display
./draw_views.sh $AFILE <num> --onepdf [--vmax=50] [--views=X,U] [--APAS=1,3]
~~~

this illustrates some options such as lowering `vmax` to fit the energy scale for protodune-hd data and overriding the default view list which is `U,V,X` and selecting only 2 APAs, where the default is all. 

### License information

Copyright © 2026 FERMI NATIONAL ACCELERATOR LABORATORY

This repository, and all software contained within, is licensed under the Apache License, Version 2.0 (the "License"); you may not use this file except in compliance with the License. You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Copyright is granted to FERMI NATIONAL ACCELERATOR LABORATORY on behalf of the Deep Underground Neutrino Experiment (DUNE). Unless required by applicable law or agreed to in writing, software distributed under the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the License for the specific language governing permissions and limitations under the License.
