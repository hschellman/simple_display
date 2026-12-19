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
echo "Dumping # events $event from $input to ${oname}_${num}.h5 "
python dump_many.py -i $input -e $num -o ${oname}_event_${num}.h5 --config='fardet-hd-mc'
