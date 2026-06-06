#####
#automic construct using UPGMA
#####

import re
import numpy as np
import pandas as pd
import sys
from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform
from Bio import Phylo
from Bio.Phylo.Newick import Tree, Clade
from StringIO import StringIO
from collections import defaultdict

adjacencies = sys.argv[1]
filtered_families = sys.argv[2]
extant_genomes = sys.argv[3]
Outpath = sys.argv[4]

#adjacencies process
with open(adjacencies, "r") as f:
    lines = f.readlines()

species = lines[0].strip().split(",")
n = len(species)

adj_sets = {sp: set() for sp in species}

for line in lines[1:]:
    match = re.match(r">\((\d+),(\d+)\) \[(.*?)\]", line)
    if match:
        a, b, flags = match.groups()
        a, b = int(a), int(b)
        flags = flags.strip().split(",")[:-1]
        for i, val in enumerate(flags):
            if val.strip() == "1":
                adj_sets[species[i]].add((a, b))

def count_contigs_by_ref(fasta_path):
    ref_contig_count = defaultdict(int)

    with open(fasta_path, 'r') as f:
        for line in f:
            if line.startswith('>'):
                header = line[1:].strip().split()[0]
                ref_name = header.split('.')[0]
                ref_contig_count[ref_name] += 1

    values = list(ref_contig_count.values())
    mean = float(sum(values)) / len(values)

    normalized = {ref: count / mean for ref, count in ref_contig_count.items()}

    return normalized

ref_to_contig_count = count_contigs_by_ref(extant_genomes)

#print(ref_to_contig_count)

#coverage process
def parse_shared_marker_lengths(file_path):
    ref_lengths = defaultdict(int)

    with open(file_path, 'r') as f:
        lines = f.readlines()

    for line in lines:
        line = line.strip()
        if line.startswith('>'):
            continue
        elif line:
            match = re.match(r'(\S+):(\d+)-(\d+)\s+[+-]\s+\S+:(\d+)-(\d+)', line)
            if match:
                ref_full, start, end, _, _ = match.groups()
                start, end = int(start), int(end)
                ref = ref_full.split('.')[0]
                ref_lengths[ref] += abs(end - start)

    values = list(ref_lengths.values())
    mean = float(sum(values)) / len(values)
    normalized = {k: v / mean for k, v in ref_lengths.items()}

    return normalized

coverage = parse_shared_marker_lengths(filtered_families)

print(coverage)
    
#distance process
distance = np.zeros((n, n), dtype=int)
for i in range(n):
    for j in range(i + 1, n):
        si, sj = species[i], species[j]
        d = len(adj_sets[si].symmetric_difference(adj_sets[sj]))
        distance[i, j] = distance[j, i] = d

distance_df = pd.DataFrame(distance, index=species, columns=species)
#print(distance_df)

condensed = squareform(distance_df.values)

Z = linkage(condensed, method='average')

test = 0
def get_newick(node, labels, parent_dist, leaf_names):
    if node.is_leaf():
        if leaf_names[node.id] in ref_to_contig_count:
            return "{}:{:.6f}".format(leaf_names[node.id], (parent_dist - node.dist) * (ref_to_contig_count[leaf_names[node.id]]**0.2) / (coverage[leaf_names[node.id]])**0.2)
        else:
            return "{}:{:.6f}".format(leaf_names[node.id], (parent_dist - node.dist))
    else:
        left = get_newick(node.left, labels, node.dist, leaf_names)
        right = get_newick(node.right, labels, node.dist, leaf_names)
        return "({},{}):{:.6f}".format(left, right, parent_dist - node.dist)

tree = to_tree(Z, rd=False)
newick = get_newick(tree, Z, tree.dist, distance_df.index.tolist()) + ";"

#print("=== Newick Tree ===")
#print(newick)

print("=== Rerooted Newick ===")
tree_str = newick 

handle = StringIO(tree_str)
tree = Phylo.read(handle, "newick")

if len(tree.get_terminals()) > 2:
    tree.root_with_outgroup("AssemblyGraphLeaf")
    tree.prune("AssemblyGraphLeaf")
    Phylo.draw_ascii(tree)
    output = StringIO()
    Phylo.write(tree, output, "newick")
    newick_result = output.getvalue().strip() 

    if newick_result.endswith(":0.00000;"):
        newick_result = newick_result.replace(":0.00000;", ";@")
else:
    terminals = tree.get_terminals()
    only = [t for t in terminals if t.name != "AssemblyGraphLeaf"][0]
    length = only.branch_length if only.branch_length else 0.0
    tree = Tree(root=Clade(branch_length=length, name=only.name))
    handle = StringIO()
    Phylo.write(tree, handle, "newick")
    newick_result = handle.getvalue().strip()
    newick_result = "(" + newick_result.rstrip(";") + ");@"

with open(Outpath, "w") as f:
    f.write(newick_result)