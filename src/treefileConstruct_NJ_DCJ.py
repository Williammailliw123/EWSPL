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

# === Step 3: Construct full lower triangle matrix with diagonals ===
def dcj_distance(adjs1, adjs2):
    """
    adjs1, adjs2: sets of 2-tuples (u, v), where u,v are extremity IDs (ints).
    Uses doubled-marker convention: marker k has extremities 2*k-1 and 2*k.
    """
    # 建每個基因組的「一對一」配對 map（極端點 -> 其鄰接端）
    def build_map(adjs):
        m = {}
        for a, b in adjs:
            m[a] = b
            m[b] = a
        return m

    m1 = build_map(adjs1)
    m2 = build_map(adjs2)

    # 節點集合（所有極端點）
    V = set(m1.keys()) | set(m2.keys())
    if not V:
        return 0.0

    # N = marker 數（由極端點還原：marker_id = (e+1)//2）
    markers = { (e + 1) // 2 for e in V }
    N = len(markers)

    # 兩色邊的度數（每色最多 1）
    deg_red  = {v: 1 if v in m1 else 0 for v in V}
    deg_blue = {v: 1 if v in m2 else 0 for v in V}

    # 建合併鄰接圖（不分顏色，只為了找連通分量）
    neigh = {v: set() for v in V}
    for v, u in m1.items():
        neigh[v].add(u)
        neigh[u].add(v)
    for v, u in m2.items():
        neigh[v].add(u)
        neigh[u].add(v)

    visited = set()
    C = 0         # cycles
    P_odd = 0     # odd paths

    for start in V:
        if start in visited:
            continue
        # 取一個連通分量
        stack = [start]
        comp = []
        edges_twice = 0  # 之後會除以 2 得到該分量的邊數
        is_cycle = True  # 若分量內每點 red/blue 度都為 1，則是 cycle

        while stack:
            v = stack.pop()
            if v in visited:
                continue
            visited.add(v)
            comp.append(v)
            edges_twice += len(neigh[v])

            # 任一節點若缺 red 或缺 blue，則不是 cycle（是 path 類分量）
            if deg_red.get(v, 0) != 1 or deg_blue.get(v, 0) != 1:
                is_cycle = False

            for w in neigh[v]:
                if w not in visited:
                    stack.append(w)

        # 該分量的邊數
        e_cnt = edges_twice // 2
        if is_cycle:
            C += 1
        else:
            # path：以邊數奇偶決定是否 odd path
            if e_cnt % 2 == 1:
                P_odd += 1

    return float(N - (C + P_odd / 2.0))


# 產生下三角距離矩陣（含對角 0）
matrix = []
for i in range(n):
    row = []
    for j in range(i):
        si, sj = species[i], species[j]
        dist = dcj_distance(adj_sets[si], adj_sets[sj])
        row.append(dist)
    row.append(0.0)  # self-distance
    matrix.append(row)


# === Step 4: Build NJ tree ===
dm = DistanceMatrix(names=species, matrix=matrix)
constructor = DistanceTreeConstructor()
tree = constructor.nj(dm)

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
