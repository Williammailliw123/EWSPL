#!/usr/bin/env python

#####
#remove all families that are not uniquely present in some extant genomes.
#####

import re
import sys
input = sys.argv[1]
output1 = sys.argv[2]
output2 = sys.argv[3]

def extract_unique_ids(filename):
    ids = set()
    with open(filename, 'r') as file:
        for line in file:
            if not line.startswith('>') and not line.startswith('\n'):
                parts = line.rstrip("\n").split(':')
                contigID = parts[1].split(' ')[2].split('(')[0]
                ids.add(contigID)
    return ids
	
print("#Original contig represented by marker in target: {}".format(len(extract_unique_ids(input))))

def readSpecies(input_path):
    species = []
    seen = set()
    with open(input_path, "r") as f:
        for line in f:
            if not line.startswith('>') and '.' in line:
                name = line.split('.')[0].strip()
                if name not in seen:
                    seen.add(name)
                    species.append(name)
    return species


specieslist = readSpecies(input)


datei = open(input, "r")
counter = [0 for i in range(len(specieslist))]
markerID = ""
savedLines = ["" for i in range(len(specieslist))]
file = open(output1, "w")
not_exist = open(output2, "w")
for line in datei:
        if line.startswith('>'):
            if 1 in counter:
                file.write(markerID)
                not_exist.write(markerID)
                for name in specieslist:
                    id = specieslist.index(name)
                    if counter[id] == 1:
                        file.write(savedLines[id])
                    elif counter[id] == 0:
                        l = name + '\n'
                        not_exist.write(l)
                        
				
            markerID = line
            counter = [0 for i in range(len(specieslist))]
            savedLines = ["" for i in range(len(specieslist))]
        elif len(line) > 1:
            parts = line.split(':')
            name = parts[0].split('.')[0]
            id = specieslist.index(name)
            counter[id] = counter[id] + 1
            if counter[id] == 1:
                savedLines[id] = line
		

if 1 in counter:
    file.write(markerID)
    for name in specieslist:
        id = specieslist.index(name)
        if counter[id] == 1:
            file.write(savedLines[id])
        elif counter[id] == 0:
            l = name + '\n'
            not_exist.write(l)			
file.close()




