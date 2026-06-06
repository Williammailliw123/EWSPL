#####
#analysis the result
#####

import sys

adj_result = sys.argv[1]
scaffold_result = sys.argv[2]
transform_answer = sys.argv[3]
orig_answer = sys.argv[4]
filtered_families = sys.argv[5]

def parse_adjacency_file(filename):
    adjacencies = set()
    with open(str(filename), 'r') as f:
        for line in f:
            if '->' in line:
                parts = line.strip().split('->')
                a = parts[0].strip()
                b = parts[1].strip()
                adj = (int(a), int(b))
                rev_adj = (int(b), int(a))
                adjacencies.add(adj if adj < rev_adj else rev_adj)
    return adjacencies

def calculate_scaffold_num(filename):
    scaffold_num = 0
    with open(str(filename), 'r') as f:
        for line in f:
            if '+' in line or '-' in line:
                scaffold_num = scaffold_num + 1
            else:
                break
    return scaffold_num

def calculate_adj_num(filename):
    score = 0
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith('>'):
                score -= 1
            elif not line.strip() == "":
                score += 1
    return score

def calculate_contig_num(filename):
    score = 0
    with open(filename, 'r') as file:
        for line in file:
            if not line.startswith('>') and not line.strip() == "":
                score += 1
    return score

def extract_unique_ids(filename):
    ids = set()
    with open(filename, 'r') as file:
        for line in file:
            if not line.startswith('>'):
                parts = line.rstrip("\n").split(':')
                contigID = parts[1].split(' ')[2].split('(')[0]
                ids.add(contigID)
    return ids

root_adjs = parse_adjacency_file(adj_result)
answer_adjs = parse_adjacency_file(transform_answer)
filtered_scaffold_num = calculate_scaffold_num(scaffold_result)
total_adj_num = calculate_adj_num(orig_answer)
total_contig_num = calculate_contig_num(orig_answer)
filtered_contig_num = len(extract_unique_ids(filtered_families))

true_positives = root_adjs & answer_adjs
precision = float(len(true_positives)) / (filtered_contig_num-filtered_scaffold_num) if (filtered_contig_num-filtered_scaffold_num) > 0 else 0.0
recall = float(len(true_positives)) / total_adj_num if total_adj_num > 0 else 0.0
f1_score = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0.0

print("Precision: {:.3f}".format(precision))
print("Recall: {:.3f}".format(recall))
print("F1-score: {:.3f}".format(f1_score))
print("#Scaffolds: {}".format(filtered_scaffold_num + total_contig_num - filtered_contig_num))
print("-------------")
