# EWSPL: Edge Weighted Small Parsimony Labeling

The EWSPL algorithm computes a parsimonious reconstruction of marker adjacencies minimizing the Single-Cut-or-Join (SCJ) distance along a given phylogenetic tree, including the information provided by an assembly graph of ancient DNA (aDNA) data at one internal node of the tree.

## Requirements

The complete pipeline can be run with the provided bash-script. Additionally, the following programs are required:

* FPSAC
* python + networkx
* blast

## Input

* Assembled extant reference genomes (multiple-fasta file)
* phylogenetic tree in newick format, placement of the ancient sample marked with @
* aDNA assembly graph in dot format
* aDNA assembly contigs (multiple-fasta file)


## Running the pipeline
The following bash script runs through the process of computing marker families using FPSAC, extracting adjacencies from the provided assembly graph and running the reconstruction along the phylogenetic tree.

```
./run_program.sh -fasta <extant_genomes> -contigs <aDNA_contigs> -dot <assembly_graph> -tree <phylogenetic_tree> -weight <length of assembly graph leaf>
```

Note that if an alternative graph is used different from an assembly graph in dot format (produced by an assembly tool), the pipeline can easily be adapted by skipping steps in the bash script and providing alternative parsing.


## Reconstructing Yersinia pestis ancestral genomes [1]

The experiment presented in [1] can be run following the steps below. 

1) Run EWSPL with contig assembly graph

We provide all required input files to run EWSPL in this repository in the experiments folder.

```
./run_program.sh -tree ./experiments/input/pestis_tree.txt -contigs ./experiments/input/unitigsGreater500.fa -fasta ./experiments/input/extant_genomes.fa -dot ./experiments/input/pestis_k21.dot -weight 0.05
```

2) Run EWSPL with marker assembly graph

To infer the marker assembly graph, [AGapEs](https://github.com/nluhmann/AGapEs) can be used to analyse the gap coverage for all potentially adjacent marker pairs. Following the instructions for this tool, 
a coordinates file for all filled gaps will be produced, which can be parsed to use with EWSPL.


## Contact

For any questions or problems regarding the software, please contact me at n.luhmann[At]warwick.ac.uk.


## References
[1] Luhmann N, Chauve C, Stoye J, and Wittler R. "Scaffolding of Ancient Contigs and Ancestral Reconstruction in a Phylogenetic Framework". Under review. 2018.

[2] Bos KI, Schuenemann VJ, Golding GB, Burbano HA, Waglechner N, Coombes BK, McPhee JB, DeWitte SN, Meyer M, Schmedes S, Wood J. "A draft genome of Yersinia pestis from victims of the Black Death". Nature. 2011 Oct 27;478(7370):506-10.

## Additional changes

[v0] Expanded program execution freedom and added scoring function.
5/24 (run_program.sh) --> "-dot <assembly_graph>" now is optional.
5/25 () --> The contig name in "-contigs <aDNA_contigs>" has the specific form "$CONTIG_ID $CONTIG_LENGTH"
5/29 (extractAdjacencies.py) --> Extant genome in "-fasta <extant_genomes>" now can have multiple contigs, by using the form "$EXTANT_GENOME.$CONTIG_NAME".
5/29 (answerTransform.py) --> Change the anser file to the form like adjacencies file in result,by using the command "-answer <answer_file>" with run.sh.
5/30 (resultAnalysis.py) --> Add result analysis step.

[v1] Automatic tree building function.
6/8 (correctFamiliess.py, ectractAdjacencies.py) --> Recording species now does not depend on tree files.
6/9 (Tree.py) --> Now Reroot will no longer split the edge, but directly make the specified internal node the root.
6/9 (TreeReader.py) --> Now you can put ancient in the initial tree file, by adding '@' after ';'.
6/9 (treefileConstruct.py, run_program.sh) --> Automatic contruct tree file using UPGMA algorithm if tree file is not provided.
6/16 (treefileConstruct.py) --> Now can use single reference to construct tree file.
6/17 (run_program.sh) --> Change output file location.
6/17 (Main.py) --> Fix the error that the original scaffold result doesn't count single marker.

[v2] Fragmented reference genes do not bias the results towards fragmentation.
6/18 (extractAdjacencies.py) --> If neither of the two endpoints of the neighbor relationship provides a specific suggestion, the output is changed to -1
6/19 (Tree.py) --> Now if a leaf node is marked with "-1", it will not make any contribution.
6/26 (correctFamilies.py) --> Filter the family not necessarily unique in all extant genomes but some genomes.
6/26 (run_program.sh) --> Modify blastn to increase the number of filtered contig represented by marker. 
6/27 (resultAnalysis.py) --> Modify analysis step, now only focus on the adjacencies between contigs.

[v3] Testing different parameter
7/29 (treefileConstruct_NJ.py) --> Try neighbor joining tree construct method.

[v4] Testing different algorithm logic
3/25 (correctFamilies.py, extractAdjacencies.py, run_program.sh) --> Now adjacencies which contains disappear extremities will label 0.