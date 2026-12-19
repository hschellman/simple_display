# script to dump events from a root file into numpy arrays and h5 files for display

input=$1
num=$2
if [ -z "$input" ]; then
    echo "Usage: $0 <input_file> <num_events>"
    exit 1
fi
if [ -z "$num   " ]; then
    echo "Usage: $0 <input_file> <num_events>"
    exit 1
fi

# make the output name
oname=$(basename -- "$input" .root)
echo "output will be ${oname}_event_index"
for event_index in $(seq 0 $num); do
    event=$((event_index + 0))
    #event = ${event_index}
    
    echo "Dumping event $event from $input to ${oname}_event_${event}.h5 "
    python dump_events.py -i $input -e $event -o ${oname}_event_${event}.h5 --config='fardet-hd-mc'
#    python dump_wires.py -i $input -e $event -o ${oname}_event_${event}.npy --tag=tpcrawdecoder:gauss
    gzip -f ${oname}_event_${event}.h5
done
