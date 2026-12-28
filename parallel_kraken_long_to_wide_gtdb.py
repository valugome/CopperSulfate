#!/usr/bin/env python3

import sys
import argparse
import numpy as np
import re
from collections import defaultdict
from multiprocessing import Pool, cpu_count

__authors__ = 'Steven Lakin & Enrique Doster'
__maintainer__ = 'Enrique Doster'
__email__ = 'enriquedoster@tamu.edu'
__fuckeruper__ = 'Lee Pinnell'

# GTDB-style rank codes: R1 = Domain (Bacteria/Archaea), no Kingdom
taxa_levels = {
    'R1': 0,
    'P': 1,
    'C': 2,
    'O': 3,
    'F': 4,
    'G': 5,
    'S': 6,
    'U': 7,
}

taxa_level_names = {
    0: 'Domain',
    1: 'Phylum',
    2: 'Class',
    3: 'Order',
    4: 'Family',
    5: 'Genus',
    6: 'Species',
    7: 'Unclassified'
}


def parse_cmdline_params(cmdline_params):
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input_files', nargs='+', required=True,
                        help='Use globstar to pass a list of files, (Ex: *.tsv)')
    parser.add_argument('-o', '--output_file', required=True,
                        help='Output file name for writing the kraken_analytic_matrix.csv file')
    parser.add_argument('--merged', action='store_true',
                        help='If set, combine paired samples ending with merged/unmerged into one *_combined column')
    # MODIFIED: added --threads to control parallel file parsing
    parser.add_argument('-t', '--threads', type=int, default=max(1, cpu_count() - 1),
                        help='Number of parallel workers for file parsing (default: cpu_count - 1)')
    return parser.parse_args(cmdline_params)


# MODIFIED: factored out single-file parsing into its own function so it can
# be called in parallel by multiprocessing.Pool
def parse_one_kreport(file):
    """Parse a single kraken report file. Returns (sample_id, counts_dict, unclassifieds_list)."""
    sample_id = file.split('/')[-1].replace('.kraken.report', '')
    counts = defaultdict(float)
    uncls = [0, 0, 0]
    taxon_list = ['NA'] * 7
    previous_taxon_level = 0

    with open(file, 'r') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            entries = line.split('\t')
            if len(entries) < 6:
                continue

            node_level = (entries[3] or '').strip()
            node_name = entries[5].strip()

            # Handle root row that may have an empty rank-code field
            if not node_level and (node_name.lower() == 'root' or entries[4].strip() == '1'):
                node_level = 'R'

            node_count = int(entries[2])

            if node_level == 'U':
                uncls[0] = node_count
                uncls[1] += node_count
                uncls[2] = float(entries[0])
                continue
            elif node_level == 'R':
                uncls[1] += int(entries[1])
                continue

            # Rank-code parsing: R1 is a real rank in GTDB; other multi-char
            # codes (P1, C1, ...) fall back to first character
            if node_level in taxa_levels:
                parent_node_level = node_level
            elif len(node_level) > 1:
                if node_level[0] in ('U', 'R'):
                    continue
                parent_node_level = node_level[0]
            else:
                parent_node_level = node_level

            this_taxon_level = taxa_levels[parent_node_level]
            if len(node_level) == 1 or node_level == 'R1':
                taxon_list[this_taxon_level] = node_name
            if this_taxon_level < previous_taxon_level:
                taxon_list[this_taxon_level + 1:] = ['NA'] * (6 - this_taxon_level)
            previous_taxon_level = this_taxon_level

            if node_count == 0:
                continue

            taxonomy_string = '|'.join(taxon_list[:this_taxon_level + 1])
            # MODIFIED: defaultdict eliminates the nested try/except
            counts[taxonomy_string] += node_count

    return sample_id, dict(counts), uncls


def kraken2_load_analytic_data(file_name_list, threads=1):
    """Parse all kreports in parallel and merge results."""
    return_values = {}
    unclassifieds = {}

    # MODIFIED: parallel parse with Pool
    if threads > 1 and len(file_name_list) > 1:
        with Pool(processes=threads) as pool:
            results = pool.map(parse_one_kreport, file_name_list)
    else:
        results = [parse_one_kreport(f) for f in file_name_list]

    for sample_id, counts, uncls in results:
        return_values[sample_id] = counts
        unclassifieds[sample_id] = uncls

    return return_values, unclassifieds


# MODIFIED: replaced O(n) list-membership check with a dict (insertion-ordered,
# O(1) lookup). This is the biggest single speedup for large taxon counts.
def dict_to_matrix(D):
    # Collect unique taxa as dict keys (preserves insertion order, O(1) check)
    unique_nodes = {}
    for sample, tdict in D.items():
        for taxon in tdict.keys():
            if taxon not in unique_nodes:
                unique_nodes[taxon] = len(unique_nodes)

    samples = list(D.keys())
    nrow = len(unique_nodes)
    ncol = len(samples)
    return_values = np.zeros((nrow, ncol), dtype=float)

    for j, sample in enumerate(samples):
        tdict = D[sample]
        for taxon, count in tdict.items():
            i = unique_nodes[taxon]
            return_values[i, j] = float(count)

    return return_values, list(unique_nodes.keys()), samples


def _split_base_and_tag(sample_id):
    m = re.search(r'^(?P<base>.*?)(?:[._-]?)(?P<tag>merged|unmerged)$', sample_id)
    if m:
        return m.group('base'), m.group('tag')
    return sample_id, None


def combine_merged_unmerged(counts_dict, unclassifieds_dict):
    groups = defaultdict(dict)
    for sid in counts_dict.keys():
        base, tag = _split_base_and_tag(sid)
        if tag in ('merged', 'unmerged'):
            groups[base][tag] = sid

    out_counts = {}
    out_uncls = {}

    paired = set()
    for base, d in groups.items():
        if 'merged' in d and 'unmerged' in d:
            paired.add(d['merged'])
            paired.add(d['unmerged'])

    for sid, tdict in counts_dict.items():
        if sid not in paired:
            out_counts[sid] = dict(tdict)
            if sid in unclassifieds_dict:
                out_uncls[sid] = list(unclassifieds_dict[sid])

    for base, d in groups.items():
        if 'merged' in d and 'unmerged' in d:
            s_merged = d['merged']
            s_unmerged = d['unmerged']
            combined_sid = f"{base}_combined"

            combo = defaultdict(float)
            for k, v in counts_dict[s_merged].items():
                combo[k] += float(v)
            for k, v in counts_dict[s_unmerged].items():
                combo[k] += float(v)
            out_counts[combined_sid] = dict(combo)

            u1 = unclassifieds_dict.get(s_merged, [0, 0, 0.0])
            u2 = unclassifieds_dict.get(s_unmerged, [0, 0, 0.0])
            u = [0, 0, 0.0]
            u[0] = int(u1[0]) + int(u2[0])
            u[1] = int(u1[1]) + int(u2[1])
            u[2] = (100.0 * u[0] / u[1]) if u[1] else 0.0
            out_uncls[combined_sid] = u

    return out_counts, out_uncls


def output_kraken2_analytic_data(outfile, M, m_names, n_names, unclassifieds):
    with open(outfile, 'w') as out, \
            open(f"unclassifieds_{outfile}", 'w') as u_out:
        out.write(','.join(['taxa'] + n_names) + '\n')
        for i, row in enumerate(M):
            out.write('\"{}\",'.format(m_names[i].replace(',', '')))
            out.write(','.join([str(x) for x in row]) + '\n')
        u_out.write('SampleID,NumberUnclassified,Total,PercentUnclassified\n')
        for sample, numbers in unclassifieds.items():
            u_out.write('{},{}\n'.format(sample, ','.join([str(x) for x in numbers])))


if __name__ == '__main__':
    opts = parse_cmdline_params(sys.argv[1:])
    counts_by_sample, uncls = kraken2_load_analytic_data(opts.input_files, threads=opts.threads)
    if opts.merged:
        counts_by_sample, uncls = combine_merged_unmerged(counts_by_sample, uncls)
    K, m, n = dict_to_matrix(counts_by_sample)
    output_kraken2_analytic_data(opts.output_file, K, m, n, uncls)
