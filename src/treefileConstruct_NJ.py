#!/usr/bin/env python
# -*- coding: utf-8 -*-

import re
import sys
import numpy as np
from StringIO import StringIO
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceTreeConstructor
from Bio.Phylo.TreeConstruction import _DistanceMatrix as DistanceMatrix
from Bio.Phylo.Newick import Tree, Clade
from collections import defaultdict

# === Remove internal node names ===
def strip_internal_node_names(clade):
    if not clade.is_terminal():
        clade.name = None
        for child in clade.clades:
            strip_internal_node_names(child)

# === Input arguments ===
adjacencies = sys.argv[1]
filtered_families = sys.argv[2]
extant_genomes = sys.argv[3]
Outpath = sys.argv[4]

# === Step 1: Read adjacency file ===
with open(adjacencies, "r") as f:
    lines = f.readlines()

species = lines[0].strip().split(",")
n = len(species)

adj_sets = {sp: set() for sp in species}

# === Step 2: Parse adjacency presence matrix ===
for line in lines[1:]:
    match = re.match(r">\((\d+),(\d+)\) \[(.*?)\]", line)
    if match:
        a, b, flags = match.groups()
        a, b = int(a), int(b)
        flags = flags.strip().split(",")[:-1]
        for i, val in enumerate(flags):
            if val.strip() == "1":
                adj_sets[species[i]].add((a, b))

'''def count_contigs_by_ref(fasta_path):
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
#print(coverage)'''

# === Step 3: Construct full lower triangle matrix with diagonals ===
matrix = []
for i in range(n):
    row = []
    for j in range(i):
        si, sj = species[i], species[j]
        dist = len(adj_sets[si].symmetric_difference(adj_sets[sj]))
        row.append(dist)
    row.append(0)  # self-distance
    matrix.append(row)

# === Step 4: Build NJ tree ===
dm = DistanceMatrix(names=species, matrix=matrix)
constructor = DistanceTreeConstructor()
tree = constructor.nj(dm)

'''for clade in tree.find_clades():
    if clade.name in ref_to_contig_count:
        #clade.branch_length *= ref_to_contig_count[clade.name]**0.2
        #clade.branch_length /= coverage[clade.name]'''

# === Step 5: Reroot and prune AssemblyGraphLeaf if exists ===
if len(tree.get_terminals()) > 2:
    try:
        tree.root_with_outgroup("AssemblyGraphLeaf")
        tree.prune("AssemblyGraphLeaf")
    except:
        pass

    # Strip internal names here
    strip_internal_node_names(tree.root)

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
    newick_result = "(" + handle.getvalue().strip().rstrip(";") + ");@"

# === Step 6: Write Newick output to file ===
with open(Outpath, "w") as f:
    f.write(newick_result)
