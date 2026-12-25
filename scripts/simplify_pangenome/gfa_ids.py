import sys
import gzip
import re

def openfile(filename):
    if filename == "-":
        return sys.stdin
    elif filename.endswith('.gz'):
        return gzip.open(filename, "rt")
    else:
        return open(filename, "r")

def process_w_line(line_info):
    global node_dict
    path_info = line_info[6]
    path_node = re.split('<|>', path_info)[1:]
    path_direct = re.split('\d+', path_info)[:-1]
    path_node_index = [node_dict[node] for node in path_node]
    path_info_new = ''.join([path_direct[i] + path_node_index[i] for i in range(len(path_node_index))])
    line_info[6] = path_info_new
    return "\t".join(line_info) + '\n'

def process_p_line(line_info):
    """Convert a PanSN P path to a W path while applying the node ID map.

    Path names emitted by the c7 workflow have the form
    sample#hap1#contig:start-end#0. The stored interval is 1-based inclusive;
    GFA W coordinates are 0-based half-open.
    """
    global node_dict
    match = re.fullmatch(r"([^#]+)#(?:hap)?([12])#(.+):(\d+)-(\d+)#\d+", line_info[1])
    if match is None:
        raise ValueError(f"Unsupported P path name (expected sample#hap1#contig:start-end#0): {line_info[1]}")

    sample, haplotype, sequence_name, start, end = match.groups()
    steps = []
    for token in line_info[2].split(","):
        step_match = re.fullmatch(r"(.+)([+-])", token)
        if step_match is None:
            raise ValueError(f"Unsupported P path step: {token}")
        node, orientation = step_match.groups()
        node_id = node_dict[node]
        steps.append((">" if orientation == "+" else "<") + node_id)

    walk = "".join(steps)
    return "\t".join([
        "W", sample, haplotype, sequence_name, str(int(start) - 1), end, walk
    ]) + "\n"


subgraph_index = 0
gfa_file = sys.argv[1]
out_gfa_file = sys.argv[2]
node_index = int(sys.argv[3])
fo = open(out_gfa_file, "w")
node_dict = {}

for line in openfile(gfa_file):
    if line[0] == "S":
        node = line.strip().split()[1]
        node_index += 1
        node_dict[node] = str(node_index)

for line in openfile(gfa_file):
    line_info = line.strip().split()
    if line[0] == "S":
        node = line_info[1]
        line_info[1] = node_dict[node]
        fo.write("\t".join(line_info) + '\n')

    elif line[0] == "L":
        node1 = line_info[1]
        line_info[1] = node_dict[node1]
        node2 = line_info[3]
        line_info[3] = node_dict[node2]
        fo.write("\t".join(line_info) + '\n')

    elif line[0] == "W" and line_info[1]!="_MINIGRAPH_":
        result = process_w_line(line_info)
        fo.write(result)

    elif line[0] == "P":
        result = process_p_line(line_info)
        fo.write(result)

fo.close()
