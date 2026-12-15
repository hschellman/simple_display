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

for event_index in $(seq 0 $num); do
    event=$((event_index + 1))
    echo "Dumping event $event from $input"
    python dump_mctruth.py -i $input -e $event -o truth$event_index.h5 --tag=generator
    python dump_wires.py -i $input -e $event -o event$event_index --tag=tpcrawdecoder:gauss
done    
