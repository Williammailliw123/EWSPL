#####
#transform the answer file to the specific form
#####

from collections import defaultdict
from collections import OrderedDict
import re
import sys

filtered_families = sys.argv[1]
answer = sys.argv[2]
output = sys.argv[3]

contig_to_marker = defaultdict(list)
current_marker = None

with open(filtered_families, "r") as file:
    for line in file:
        if line.startswith(">"):
            current_marker = int(line[1:])
        elif line:
            line = line.strip()
            match = re.search(r"[+-] (\d+):(\d+)-(\d+)", line)
            if match:
                contig_id = match.group(1)
                start_pos = int(match.group(2))
                contig_to_marker[contig_id].append((start_pos, current_marker))

for contig in contig_to_marker:
    contig_to_marker[contig].sort()
    marker_ids = [marker for _, marker in contig_to_marker[contig]]
    contig_to_marker[contig] = list(OrderedDict.fromkeys(marker_ids))

'''for contig, markers in contig_to_marker.items():
    print("{}: {}".format(contig, markers))'''

outfile = open(output, "w")
with open(answer, "r") as ans_file:
    for line in ans_file:
        line = line.strip()
        if line.startswith(">"):
            prev_end = None
        elif not line.strip() == "":
            parts = line.strip().split()
            ID = parts[0]
            contig_sign = parts[1]
            if ID not in contig_to_marker:
                prev_end = None
                continue
            if contig_sign == '+':
                if prev_end != None:
                    outfile.write("{} -> {}\n".format(prev_end,contig_to_marker[ID][0]*2-1))
                    outfile.write("{} -> {}\n".format(contig_to_marker[ID][0]*2-1,prev_end))
                '''for i in range(len(contig_to_marker[ID])-1):
                    outfile.write("{} -> {}\n".format(contig_to_marker[ID][i]*2,contig_to_marker[ID][i+1]*2-1))
                    outfile.write("{} -> {}\n".format(contig_to_marker[ID][i+1]*2-1,contig_to_marker[ID][i]*2))'''
                prev_end = contig_to_marker[ID][-1]*2
            else:
                if prev_end != None:
                    outfile.write("{} -> {}\n".format(prev_end,contig_to_marker[ID][-1]*2))
                    outfile.write("{} -> {}\n".format(contig_to_marker[ID][-1]*2,prev_end))
                '''for i in range(len(contig_to_marker[ID])-1,0,-1):
                    outfile.write("{} -> {}\n".format(contig_to_marker[ID][i]*2-1,contig_to_marker[ID][i-1]*2))
                    outfile.write("{} -> {}\n".format(contig_to_marker[ID][i-1]*2,contig_to_marker[ID][i]*2-1))'''
                prev_end = contig_to_marker[ID][0]*2-1
outfile.close()
print("Anser transformation complete!\n------------------")