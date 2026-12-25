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
    if line_info[2] == "hap1":
        line_info[2] = "1"
    elif line_info[2] == "hap2":
        line_info[2] = "2"
    path_info = line_info[6]
    path_node = re.split('<|>', path_info)[1:]
    path_direct = re.split('\d+', path_info)[:-1]
    path_node_index = [node_dict[node] for node in path_node]
    path_info_new = ''.join([path_direct[i] + path_node_index[i] for i in range(len(path_node_index))])
    line_info[6] = path_info_new
    return "\t".join(line_info) + '\n'

def process_p_line(line_info, subgraph_id):
    """Convert a c7 PanSN P path to a W path and remap its segment IDs.

    Coordinate-bearing paths use their original interval. Paths without an
    interval (e.g. HPRC contig names containing '#') are retained as local
    subgraph paths, since their global coordinates cannot be inferred here.
    """
    global node_dict, node_length_dict
    name_parts = line_info[1].split("#", 2)
    if len(name_parts) == 2:
        # Reference paths are named sample#contig, without a haplotype field.
        sample, path_tail = name_parts
        haplotype = "0"
    elif len(name_parts) == 3:
        sample, haplotype, path_tail = name_parts
        if haplotype == "hap1":
            haplotype = "1"
        elif haplotype == "hap2":
            haplotype = "2"
    else:
        raise ValueError(f"Unsupported P path name: {line_info[1]}")

    match = re.fullmatch(r"(.+):(\d+)-(\d+)(?:#\d+)?", path_tail)
    if match:
        sequence_name, start, end = match.groups()
        start = str(int(start) - 1)
    else:
        # The trailing #0 is added by the seqwish naming rule. Keep any '#'
        # characters inside the actual HPRC contig name.
        sequence_name = path_tail[:-2] if path_tail.endswith("#0") else path_tail
        sequence_name = f"{sequence_name}.subgraph_{subgraph_id}"
        start = "0"

    steps = []
    path_length = 0
    for token in line_info[2].split(","):
        step_match = re.fullmatch(r"(.+)([+-])", token)
        if step_match is None:
            raise ValueError(f"Unsupported P path step: {token}")
        node, orientation = step_match.groups()
        node_id = node_dict[node]
        path_length += node_length_dict[node]
        steps.append((">" if orientation == "+" else "<") + node_id)

    walk = "".join(steps)
    if match is None:
        end = str(path_length)
    return "\t".join([
        "W", sample, haplotype, sequence_name, start, end, walk
    ]) + "\n"


subgraph_index = 0
gfa_file = sys.argv[1]
out_gfa_file = sys.argv[2]
node_index = int(sys.argv[3])
subgraph_id = sys.argv[4] if len(sys.argv) > 4 else "unknown"
fo = open(out_gfa_file, "w")
node_dict = {}
node_length_dict = {}

for line in openfile(gfa_file):
    if line[0] == "S":
        node = line.strip().split()[1]
        node_index += 1
        node_dict[node] = str(node_index)
        fields = line.strip().split()
        if fields[2] != "*":
            node_length_dict[node] = len(fields[2])
        else:
            node_length_dict[node] = next(
                (int(field[5:]) for field in fields[3:] if field.startswith("LN:i:")), 0
            )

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
        result = process_p_line(line_info, subgraph_id)
        fo.write(result)

fo.close()
