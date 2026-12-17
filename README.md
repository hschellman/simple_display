# simple_display

event display scripts derived from Jake Calcutt's gallery-based event dump scheme. 

Main authors: Heidi Schellman with AI assist

The main goal of this project is to make event displays with minimal dependencies.  It knows about the 1x2x2 and 1x2x6 geometries for the far detector. 

Strategy is:  

0) (optional) use the fcls in the  `/generate` folder to generate simple files using art.

Otherwise you can pass file paths you find from rucio into the `dump_evt.sh` script in the gallery directory. 

1) use the `dump_evt.sh` script in `/gallery` to extract information in numpy and h5 format. Currently event by event.  

2) use that information to produce displays offline using the scripts in the `/display` directory.




Copyright © 2026 FERMI NATIONAL ACCELERATOR LABORATORY

This repository, and all software contained within, is licensed under the Apache License, Version 2.0 (the "License"); you may not use this file except in compliance with the License. You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Copyright is granted to FERMI NATIONAL ACCELERATOR LABORATORY on behalf of the Deep Underground Neutrino Experiment (DUNE). Unless required by applicable law or agreed to in writing, software distributed under the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the License for the specific language governing permissions and limitations under the License.
