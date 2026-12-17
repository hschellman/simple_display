from utils import read_header, provide_list, handle_header
from classes import mctruthv
from classes import mcpartv
from ROOT import vector, string
from ROOT.gallery import Event
from ROOT.art import InputTag
from argparse import ArgumentParser as ap
import h5py as h5
import numpy as np

# def create_datasets(group):
    # group.create_dataset()

if __name__ == '__main__':
    parser = ap()
    parser.add_argument('-i', type=str, required=True)
    parser.add_argument('-e', type=int, default=0)
    parser.add_argument('--tags', type=str, nargs='+')
    parser.add_argument('-o', type=str, default='dump_mctruth.h5')
    args = parser.parse_args()


    handle_header()
    provide_list(mctruthv)
    provide_list(mcpartv)
    
    ev = Event(vector(string)(1, args.i))
    ev.goToEntry(args.e)
    get_mctruth = ev.getValidHandle[mctruthv]
    get_mcpart = ev.getValidHandle[mcpartv]

    with h5.File(args.o, 'w') as f:
        aux = ev.eventAuxiliary()
        run, subrun, event, time = aux.run(), aux.subRun(), aux.event(), aux.time().value()/1e9
        #print (run,event,time)
        for tag in args.tags:
            tag_group = f.create_group(tag)
            mctruths = get_mctruth(InputTag(tag))
            mct = mctruths.product()[0]

            tag_group.create_dataset('origins', data=[mct.Origin()])
            tag_group.create_dataset('nparts', data=[mct.NParticles()])
            pdgs = []
            positions = []
            momenta = []
            processes = []
            trackids = []
            info = [run, subrun, event, time]
            for i in range(mct.NParticles()):
                part = mct.GetParticle(i)
                pdgs.append(part.PdgCode())
                positions.append([part.Position(0).X(), part.Position(0).Y(), part.Position(0).Z(), part.T()])
                momenta.append([part.Px(), part.Py(), part.Pz(), part.E()])
                processes.append(part.Process())
                trackids.append(part.TrackId())
            tag_group.create_dataset('PDGs', data=pdgs)
            tag_group.create_dataset('positions', data=positions)
            tag_group.create_dataset('momenta', data=momenta)
            tag_group.create_dataset('processes', data=processes)
            tag_group.create_dataset('trackids', data=trackids)
            tag_group.create_dataset('info', data=info)
            #print (f"info, {info}")
        for tag in ["largeant"]:
            tag_group = f.create_group(tag)
            mcparts = get_mcpart(InputTag(tag))

            pdgs = []
            trackids = []
            mothers = []
            processes = []
            ntrajpoints = []
            positions = []
            momenta = []
            for part in mcparts.product():
                pdgs.append(part.PdgCode())
                trackids.append(part.TrackId())
                mothers.append(part.Mother())
                processes.append(str(part.Process()))

                npts = part.NumberTrajectoryPoints()
                ntrajpoints.append(npts)

                for i in range(npts):
                    pos = part.Position(i)
                    mom = part.Momentum(i)
                    positions.append([pos.X(), pos.Y(), pos.Z(), pos.T()])
                    momenta.append([mom.Px(), mom.Py(), mom.Pz(), mom.E()])

            ntrajpoints = np.asarray(ntrajpoints, dtype='int32')
            offsets = np.zeros(len(ntrajpoints) + 1, dtype='int64')
            np.cumsum(ntrajpoints, out=offsets[1:])

            #Process names are written as fixed-width bytes rather than
            #variable-length strings so they land in the compressed chunks too
            maxproc = max([len(p) for p in processes] + [1])

            def make(name, data):
                #A chunk can't be bigger than an empty dataset, and there's
                #nothing to compress in one either
                if len(data) == 0:
                    return tag_group.create_dataset(name, data=data)
                chunk = (min(4096, len(data)),) + data.shape[1:]
                return tag_group.create_dataset(name, data=data, chunks=chunk,
                                                )

            make('PDGs', np.asarray(pdgs, dtype='int32'))
            make('trackids', np.asarray(trackids, dtype='int32'))
            make('mothers', np.asarray(mothers, dtype='int32'))
            make('processes', np.asarray(processes, dtype='S%d' % maxproc))
            make('ntrajpoints', ntrajpoints)
            make('offsets', offsets)
            make('positions', np.asarray(positions, dtype='float64').reshape(-1, 4))
            make('momenta', np.asarray(momenta, dtype='float64').reshape(-1, 4))
            print('pdg',pdgs)
            print('mothers',mothers)
            print('trackids',trackids)

