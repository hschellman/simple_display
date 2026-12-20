import os
from utils import handle_header, provide_list
from classes import trackv, showerv, wirev, mctruthv, mcpartv
from ROOT import vector, string
from ROOT.gallery import Event
from ROOT.art import InputTag
from argparse import ArgumentParser as ap
import numpy as np
import cppyy
import h5py as h5
import json

try:
    from metacat.webapi import MetaCatClient 
except cppyy.gbl.std.exception:
    print ("could not import metacat, just continuing without")


DEBUG=False # turn this on to debug structure

def getMeta(namespace,filepath):
    metacat = MetaCatClient(os.getenv("METACAT_SERVER_URL"))
    filename = os.path.basename(filepath)
    md = metacat.get_file(name=filename, namespace=namespace,  with_metadata=True, with_provenance=True, with_datasets=True)
    return md

def make(tag_group,name, data):
        #A chunk can't be bigger than an empty dataset, and there's
        #nothing to compress in one either
        if len(data) == 0:
            return tag_group.create_dataset(name, data=data)
        chunk = (min(4096, len(data)),) + data.shape[1:]
        return tag_group.create_dataset(name, data=data, chunks=chunk,
                                        compression='gzip'
                                        )

if __name__ == '__main__':
    parser = ap()
    parser.add_argument('-i', type=str, required=True)
    parser.add_argument('-e', type=int, default=0)
    parser.add_argument('-o', type=str, default='dump_reco.h5')
    #parser.add_argument('--mc_tag', type=str, default='generator')
    parser.add_argument('--wire_tag', type=str, default='wclsdatahd:gauss')
    parser.add_argument('--track_tag', type=str, default='pandoraTrack')
    parser.add_argument('--shower_tag', type=str, default='pandoraShower')
    parser.add_argument('--config', type=str, default='fardet-hd-mc',
                        help="[fardet-hd-mc],pd-hd-data")
    parser.add_argument('--namespace', type=str, default='fardet-hd', help='namespace for metadata')

    args = parser.parse_args()
    mc_tags = []
    if args.config == "fardet-hd-mc":
        mc_tags = ['generator']
        args.wire_tag = 'tpcrawdecoder:gauss'
        args.namespace = 'fardet-hd'

    if args.config == "fardet-hd-snb":
        mc_tags = [
        "Ar39GenInLAr",
        "Ar42GenInLAr",
        "CavernNGammasAtLAr1x2x6lowBgAPA",
        "CavernwallGammasAtLAr1x2x6lowBgAPA",
        "CavernwallNeutronsAtLAr1x2x6lowBgAPA",
        "Co60GenInAPA",
        "CryostatNGammasAtLAr1x2x6lowBgAPA",
        "foamGammasAtLAr1x2x6lowBgAPA",
        "K40GenInCPA",
        "K42From42ArGenInCPA",
        "K42From42ArGenInLAr",
        "Kr85GenInLAr",
        "marley",
        "Rn220ChainFromPb212GenInCPA",
        "Rn220ChainPb212GenInLAr",
        "Rn222ChainBi214GenInCPA",
        "Rn222ChainBi214GenInLAr",
        "Rn222ChainFromBi210GenInCPA",
        "Rn222ChainGenInPDS",
        "Rn222ChainPb210GenInCPA",
        "Rn222ChainPb210GenInLAr",
        "Rn222ChainPb214GenInCPA",
        "Rn222ChainPb214GenInLAr",
        "Rn222ChainPo218GenInCPA",
        "Rn222ChainPo218GenInLAr",
        "Rn222ChainRn222GenInLAr",
        "Th232ChainGenInAPA",
        "Th232ChainGenInCPA",
        "U238ChainGenInAPA",
        "U238ChainGenInCPA",
        "U238Th232K40GenInLArAPAboards1x2x6"
        ]
    
        args.wire_tag = 'tpcrawdecoder:gauss'
        args.namespace = 'fardet-hd'

    if args.config == 'pd-hd-data':
        mc_tags=[]
        args.wire_tag = 'wclsdatahd:gauss'
        args.namespace = 'hd-protodune-det-reco'


    handle_header()
    provide_list(trackv, showerv)
    provide_list(mctruthv)
    provide_list(mcpartv)
    provide_list(wirev)

    ev = Event(vector(string)(1, args.i))

    try:
        get_showers = ev.getValidHandle[showerv]
        get_tracks = ev.getValidHandle[trackv]
        get_wires = ev.getValidHandle[wirev]
        get_mctruth = ev.getValidHandle[mctruthv]
        get_mcpart = ev.getValidHandle[mcpartv]
    except cppyy.gbl.std.exception:
        print ("could not get handles to gallery objects")
    
    # grab metadata if possible

    try:
        md = getMeta(args.namespace,args.i)
    except cppyy.gbl.std.exception:
        print ("could not find file metadata")
        md = {}
        
    print ("metadata",json.dumps(md, indent=4))

    # loop over events
    evcount = args.e
    count = 0
    eventmap = []
    # read/write
    with h5.File(args.o, 'w') as f:
        if count == 0:
            file_info = f.create_group("file_info")
            mdstring = json.dumps(md)
            print ("mdstring",mdstring)
            ds = file_info.create_dataset('metadata',  dtype=h5.string_dtype(), data=mdstring)

        while (not ev.atEnd() and (count < evcount or evcount == 0)) :
            ev.goToEntry(count)
            count +=1
            aux = ev.eventAuxiliary()
            run, subrun, event, time = aux.run(), aux.subRun(), aux.event(), aux.time().value()/1e9
            print(f"Dumping run {run}, subrun {subrun}, event {event}, time {time}")
            
            header = f"{run:010d}/{event:010d}/"
            eventmap.append([run,subrun,event])
            print ("event header",header)
            # try:
            #     get_showers = ev.getValidHandle[showerv]
            # except cppyy.gbl.std.exception:
            #     print ("could not find showers")
            #     get_showers = None

            # try:
            #     get_wires = ev.getValidHandle[wirev]
            # except cppyy.gbl.std.exception:
            #     print ("could not find wires")
            #     get_wires = None
            
            # try:    
            #     get_tracks = ev.getValidHandle[trackv]
            # except cppyy.gbl.std.exception:
            #     print ("could not find tracks")
            #     get_tracks = None

            # try:
            #     get_mctruth = ev.getValidHandle[mctruthv]
            # except cppyy.gbl.std.exception:
            #     print ("could not find mctruths")
            #     get_mctruth = None

            # try:
            #     get_mcpart = ev.getValidHandle[mcpartv]
            # except cppyy.gbl.std.exception:
            #     print ("could not find mcparts")
            #     get_mcpart = None 


            tag_group = f.create_group(header+'info')
            info = [run,subrun,event,time]
            tag_group.create_dataset('info', data=info)

                # first MC
            #try:   
            for tag in mc_tags:  
                #print ("trying tag",tag)      
                tag_group = f.create_group(header+tag)
                try:
                    mctruths = get_mctruth(InputTag(tag))
                except cppyy.gbl.std.exception:
                    print (f"no mctruth found for tag {tag}") 
                    continue
                mct = mctruths.product()[0]
                tag_group.create_dataset('origins', data=[mct.Origin()])
                tag_group.create_dataset('nparts', data=[mct.NParticles()])
                pdgs = []
                positions = []
                momenta = []
                processes = []
                trackids = []
                # info = [run, subrun, event, time]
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
            #except cppyy.gbl.std.exception:
            #    print ("no mctruth found") 
                
            try:    
                if not DEBUG:   
                    for tag in ["largeant"]:
                        tag_group = f.create_group(header+tag)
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
                        make(tag_group,'PDGs', np.asarray(pdgs, dtype='int32'))
                        make(tag_group,'trackids', np.asarray(trackids, dtype='int32'))
                        make(tag_group,'mothers', np.asarray(mothers, dtype='int32'))
                        make(tag_group,'processes', np.asarray(processes, dtype='S%d' % maxproc))
                        make(tag_group,'ntrajpoints', ntrajpoints)
                        make(tag_group,'offsets', offsets)
                        make(tag_group,'positions', np.asarray(positions, dtype='float32').reshape(-1, 4))
                        make(tag_group,'momenta', np.asarray(momenta, dtype='float32').reshape(-1, 4))
            except cppyy.gbl.std.exception:
                print ("no mcpart found") 

            tag_group = f.create_group(header+"reco")
            try:
                track_pts = []
                tracks = get_tracks(InputTag(args.track_tag))
                starts = []
                counter = -1 
                for i, track in enumerate(tracks.product()):
                    for j in range(track.NumberTrajectoryPoints()):
                        counter += 1
                        if j == 0:
                            starts.append(counter)
                        
                        pt = track.TrajectoryPoint(j).position
                        
                        track_pts.append([pt.X(), pt.Y(), pt.Z()])
                        
                        #print("check track",i, j, counter, starts,[pt.X(), pt.Y(), pt.Z()])
                        if (pt.X(),pt.Y(), pt.Z()) == (-999.,-999.,-999.):
                            #print ("hit empty point")
                            break
                make(tag_group,'starts', np.asarray(starts, dtype='int32'))   
                make(tag_group,'tracks', np.asarray(track_pts, dtype='float32').reshape(-1, 3))
            except cppyy.gbl.std.exception:
                print ("no tracks found") 

            try:   
                shower_infos = []
                showers = get_showers(InputTag(args.shower_tag))
                big = 0
                for i, shower in enumerate(showers.product()):
                    local = [
                        shower.ShowerStart().X(), shower.ShowerStart().Y(), shower.ShowerStart().Z(),
                        shower.Direction().X(), shower.Direction().Y(), shower.Direction().Z(),
                        shower.Length(), shower.OpenAngle(),
                    ] + [e for e in shower.Energy()]
                    big = max(len(local),big) # need to oversize this. 
                    shower_infos.append(local)
                if (big > 0):    
                    make(tag_group,'showers', np.asarray(shower_infos, dtype='float32').reshape(-1, big))
            except cppyy.gbl.std.exception:
                print ("no showers found") 

            tag_group = f.create_group(header+"wires")
            print ("wire tag",args.wire_tag)
            try:
                wire_output = []
                wires = get_wires(InputTag(args.wire_tag))
                #print ("test",enumerate(wires.product()))
                output = {}
                if (not DEBUG):
                    for n, wire in enumerate(wires.product()):
                        #print(f'{n}/{len(wires.product())}', end='\r')
                        signals = wire.Signal()
                        output[wire.Channel()] = np.frombuffer(
                            signals.data(), dtype=np.float32, count=signals.size()
                        ).copy()
                    
                else:
                    output = []
                make(tag_group,'wires',np.asarray([output[k] for k in sorted(output)],dtype='float32'))
            except cppyy.gbl.std.exception:
                print ("no wires found") 
            # end of event loop
        file_info.create_dataset('eventlist',data=eventmap,shape=(count,3),dtype='int64',)
        # end of file write

