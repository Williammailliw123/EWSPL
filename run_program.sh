#!/bin/bash
echo "Starting..."
# paths to required programs, edit if necessary.
pathTo_makeblastdb=makeblastdb;
pathTo_makembindex=makembindex;
pathTo_blastn=blastn;
pathTo_python=python;



# check if required program paths are okay to use.
command -v $pathTo_makeblastdb >/dev/null 2>&1 || { echo "I require blast, please provide the right path. Aborting." >&2; exit 1; }
command -v $pathTo_makembindex >/dev/null 2>&1 || { echo "I require blast, please provide the right path. Aborting." >&2; exit 1; }
command -v $pathTo_blastn >/dev/null 2>&1 || { echo "I require blastn, please provide the right path. Aborting." >&2; exit 1; }
command -v $pathTo_python >/dev/null 2>&1 || { echo "I require python, please provide the right path. Aborting." >&2; exit 1; }
echo "Required program path are okay to use"


DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
SRC=$DIR/src



echo "Checking provided input"

EXTANT_GENOMES="";
CONTIGS="";
GRAPH="";
TREE="";
WEIGHT="";
ANSWER="";

#read parameters from input and check if all parameters are provided
while [ $# -gt 0 ]
do
    case "$1" in
        -fasta) EXTANT_GENOMES="$2"; shift;;
        -contigs) CONTIGS="$2"; shift;;
        -dot) GRAPH="$2"; shift;;
        -tree) TREE="$2"; shift;;
        -weight) WEIGHT="$2"; shift;;
        -answer) ANSWER="$2"; shift;;
        --) shift; break;;
        -*)
            echo >&2 "Unknown option: $1"
            echo "usage: $0 -fasta <extant_genomes.fa> -contigs <contigs.fa> [-dot <assembly-graph.dot>] -tree <nwk-file> -weight <float> -answer <answer file>"
            exit 1;;
        *) break;; # terminate while loop
    esac
    shift
done

if [ -z "$EXTANT_GENOMES" ] || [ -z "$CONTIGS" ] || [ -z "$WEIGHT" ]; then
    echo "Missing required parameters!"
    echo "usage: $0 -fasta <extant_genomes.fa> -contigs <contigs.fa> [-dot <assembly-graph.dot>] -tree <nwk-file> -weight <float> -answer <answer file>"
    exit 1
fi



echo "creating file structure"

EXTANT_DIR=$(dirname $EXTANT_GENOMES)
INTERIM=$EXTANT_DIR/interim
RESULTS=$EXTANT_DIR/results
EXTANT_GENOMES_DB=$INTERIM/extant_genomes_db
MEGABLAST_HITS=$INTERIM/megablast_hits
MAPPED_IDS=$INTERIM/mapped_ids.txt
UNMAPPED_CONTIGS=$INTERIM/unmapped_contigs.fa
RESCUE_HITS=$INTERIM/rescue_hits
COMBINED_HITS=$INTERIM/combined_hits
FPSAC=/home/genome/William/EWRA/fpsac_1.0/src
ANCIENT_CONTIGS_LENGTH=$INTERIM/ancient_contigs_length
ANCIENT_EXTANT_HITS=$INTERIM/ancient_extant_hits
FAMILIES_WITH_CONTIG_NAMES=$INTERIM/families_with_contig_names
FAMILIES_PROFILES=$INTERIM/families_profiles
FAMILIES_WITH_CONTIG_NAMES_CORRECTED=$INTERIM/families_with_contig_names_corrected
FAMILIES_PROFILES_CORRECTED=$INTERIM/families_profiles_corrected
FAMILIES_ERRORS=$INTERIM/families_errors
FILTERED_CONTIGS=$INTERIM/filtered_contigs
FILTERED_CONTIGS_IDS=$INTERIM/filtered_contigs_ids
PRUNED_GRAPH=$INTERIM/pruned_graph.dot
ALL_ADJACENCIES=$INTERIM/all_adjacencies
OUTPUT_ADJACENCIES=$RESULTS/adjacencies/
OUTPUT_SCAFFOLDS=$RESULTS/scaffolds/
FILTERED_FAMILIES=$INTERIM/filtered_families
NOTEXIST_FAMILIES=$INTERIM/notexist_families
ANSWER_TRANSFORMED=$RESULTS/answerTransformed
RESULT_ADJACENCIES=$RESULTS/adjacencies/ancient
RESULT_SCAFFOLDS=$RESULTS/scaffolds/ancient


mkdir -p $INTERIM
mkdir -p $RESULTS
mkdir -p $OUTPUT_ADJACENCIES
mkdir -p $OUTPUT_SCAFFOLDS

start=$(date +%s)
echo "Filtering assembly contigs"

#filter contigs longer than 100bp
python $SRC/biggestContigs.py $CONTIGS $FILTERED_CONTIGS 100 $ANCIENT_CONTIGS_LENGTH

#store IDs of all filtered contigs
grep ">" $FILTERED_CONTIGS | cut -d " " -f 1 | cut -c 2- > $FILTERED_CONTIGS_IDS

#get all contig ids from original file
biggestContigID=`tail -n 2 $CONTIGS | grep ">" | awk '{ print $1 }' | cut -c 2-`

#prune assembly graph so that it only contains filtered contigs
if [ -n "$GRAPH" ]; then
    echo "Prune assembly graph to only include biggest contigs"
    python $SRC/pruneAssemblyGraph.py $GRAPH $FILTERED_CONTIGS_IDS $biggestContigID $PRUNED_GRAPH
else
    echo "No assembly graph (.dot) provided — skipping pruning step"
fi

echo "Preprocessing reads to find marker sequence"

echo "Index extant genomes"
#indexing extant genomes fasta
makembindex -input $EXTANT_GENOMES -old_style_index true -output $EXTANT_GENOMES_DB -verbosity quiet

echo "Create database from extant genomes"
#creating database from extant genomes
makeblastdb -in $EXTANT_GENOMES -dbtype nucl

echo "blast contigs with megablast (first pass)"
#blast contigs from ancient genome (assembly graph) against extant genomes
blastn -task megablast -db $EXTANT_GENOMES -query $FILTERED_CONTIGS -use_index True -index_name $EXTANT_GENOMES_DB -out $MEGABLAST_HITS -outfmt 6 
#blastn -task megablast -db $EXTANT_GENOMES -query $FILTERED_CONTIGS -out $MEGABLAST_HITS -outfmt 6 -word_size 16 -perc_identity 95 -max_target_seqs 50 -max_hsps 5

echo "Identifying unmapped contigs"
cut -f1 $MEGABLAST_HITS | sort | uniq > $MAPPED_IDS

python - <<EOF
from Bio import SeqIO
mapped = set(line.strip() for line in open("$MAPPED_IDS"))
with open("$FILTERED_CONTIGS") as infile, open("$UNMAPPED_CONTIGS", "w") as outfile:
    for record in SeqIO.parse(infile, "fasta"):
        if record.id not in mapped:
            SeqIO.write(record, outfile, "fasta")
EOF

echo "Running rescue BLAST for unmapped contigs"
blastn -task megablast -db $EXTANT_GENOMES -query $UNMAPPED_CONTIGS -out $RESCUE_HITS -outfmt 6 -max_target_seqs 3 -max_hsps 1
cat $MEGABLAST_HITS $RESCUE_HITS > $COMBINED_HITS

echo "format blast hits"
#format blast hits
python $FPSAC/fpsac_format_blast_hits.py \
    ${COMBINED_HITS} \
    ${ANCIENT_CONTIGS_LENGTH} \
    ${ANCIENT_EXTANT_HITS}


echo "find families"
#find families
python $FPSAC/fpsac_compute_families_coordinates_and_profiles.py $ANCIENT_EXTANT_HITS $FAMILIES_WITH_CONTIG_NAMES $FAMILIES_PROFILES 30 85

echo "error correction step"
#error correction
python $FPSAC/fpsac_correct_families.py $FAMILIES_WITH_CONTIG_NAMES $FAMILIES_PROFILES $FAMILIES_WITH_CONTIG_NAMES_CORRECTED $FAMILIES_PROFILES_CORRECTED $FAMILIES_ERRORS


python $SRC/correctFamilies.py $FAMILIES_WITH_CONTIG_NAMES_CORRECTED $FILTERED_FAMILIES $NOTEXIST_FAMILIES

end=$(date +%s)
echo "Marker finding time elapsed: $((end - start)) seconds"

echo "Compute adjacency set for internal nodes of the phylogeny"
#extract adjacencies for extant genomes and assembly graph
if [ -n "$GRAPH" ]; then
    python $SRC/extractAdjacencies.py $FILTERED_FAMILIES $NOTEXIST_FAMILIES $PRUNED_GRAPH $ALL_ADJACENCIES
else
    python $SRC/extractAdjacencies.py $FILTERED_FAMILIES $NOTEXIST_FAMILIES "none" $ALL_ADJACENCIES
fi

#transform original answer file to specific form
if [ -n "$ANSWER" ]; then
    python $SRC/answerTransform.py $FILTERED_FAMILIES $ANSWER $ANSWER_TRANSFORMED
fi

#Automatic construct tree file if not provided
if [ -z "$TREE" ]; then
    TREE=$RESULTS/tree.txt
    python $SRC/treefileConstruct_NJ_DCJ.py $ALL_ADJACENCIES $FILTERED_FAMILIES $EXTANT_GENOMES $TREE
fi

#compute Fitch on extracted adjacencies
python $SRC/Main.py $TREE $ALL_ADJACENCIES $FILTERED_FAMILIES $OUTPUT_ADJACENCIES $OUTPUT_SCAFFOLDS $WEIGHT

#result analysis if answer is applied
if [ -n "$ANSWER" ]; then
    python $SRC/resultAnalysis.py $RESULT_ADJACENCIES $RESULT_SCAFFOLDS $ANSWER_TRANSFORMED $ANSWER $FILTERED_FAMILIES
else
    echo "No answer file provided — skipping analysis step"
fi