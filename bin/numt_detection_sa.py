#!/usr/bin/env python3

import argparse
import pysam
import pandas as pd

def get_args():
    parser = argparse.ArgumentParser(description="Call NUMT candidates based on split-reads.")
    parser.add_argument("-i", "--input", help="File path of input bam.", required=True)
    parser.add_argument("-o", "--output", help="Optional output prefix", required=True)
    parser.add_argument("-r", "--reference", help="Optional reference for cram files", required=False)
    parser.add_argument("-m", "--minsupport", help="Minimum required read support for a NUMT candidate", required=False, default=2)
    return parser.parse_args()
args = get_args()

def get_alignments(read_group):

    read_group.sort(key=lambda x: x.query_length - x.query_alignment_end if x.is_reverse else x.query_alignment_start)

    alignments = []
    for i in read_group:
        if i.is_reverse:
            q_start = i.query_length - i.query_alignment_end
            q_end = i.query_length - i.query_alignment_start - 1 ## correct exclusive to inclusive
        else:
            q_start = i.query_alignment_start
            q_end = i.query_alignment_end - 1 ## correct exclusive to inclusive

        alignments.append({
            'chrom': i.reference_name,
            'type': 0 if i.reference_name == 'chrM' else 1,
            'q_start': q_start,
            'q_end': q_end,
            'ref_start': i.reference_start + 1, ## correct for pysam 0-based -> 1-based
            'ref_end': i.reference_end, ## leave as is to correct from 0-based to 1-based since this reports 1 past last residue
            'reverse': i.is_reverse
        })
    return alignments

def get_junctions(alignments):

    junctions = []
    for a, b in zip(alignments[:-1], alignments[1:]):

        if a['type'] == b['type']:
            continue

        ## adjust boundaries if there is overlap of used query seq (reduce from chrM alignment)
        overlap = a['q_end'] - b['q_start'] + 1
        if overlap < 0:
            overlap = 0

        # Reference boundary of first and second alignment
        bp_a = a['ref_start'] if a['reverse'] else a['ref_end']
        bp_b = b['ref_end'] if b['reverse'] else b['ref_start']

        if a['type'] == 1:
            nuc_bp = bp_a
            mt_bp = bp_b - overlap if b['reverse'] else bp_b + overlap
        else:
            mt_bp = bp_a + overlap if a['reverse'] else bp_a - overlap
            nuc_bp = bp_b

        junctions.append({
            'nuc_chrom': a['chrom'] if a['type'] == 1 else b['chrom'],
            'nuc_bp': nuc_bp,
            'mt_bp': mt_bp
        })

    nuc_bp_1 = -1
    nuc_bp_2 = -1
    mt_bp_1 = -1
    mt_bp_2 = -1

    # Assign the two junctions
    if len(junctions) >= 1:
        nuc_chrom = junctions[0]['nuc_chrom']
        nuc_bp_1 = junctions[0]['nuc_bp']
        mt_bp_1 = junctions[0]['mt_bp']

    if len(junctions) >= 2:
        nuc_bp_2 = junctions[1]['nuc_bp']
        mt_bp_2 = junctions[1]['mt_bp']

    ## for 2 junctions, order according to nuc breakpoints for consistency between calls
    if len(junctions) == 1:
        row = [nuc_chrom, nuc_bp_1, mt_bp_1, -1, -1]
    elif nuc_bp_1 < nuc_bp_2:
        row = [nuc_chrom, nuc_bp_1, mt_bp_1, nuc_bp_2, mt_bp_2]
    else:
        row = [nuc_chrom, nuc_bp_2, mt_bp_2, nuc_bp_1, mt_bp_1]

    return row


def process_read_group(read_group, fw):

    ### skip reads that have more than 4 alignments (more likely artifacts)
    if len(read_group) <= 4:

        ## get set of unique contigs
        contigs = set()
        for align in read_group:
            contigs.add(align.reference_name)

        ## include if chrM and a nuclear chrom (no more than 1 nuc chrom tho)
        if len(contigs) == 2 and 'chrM' in contigs:
            #### get alignments in order according to placement in query seq
            alignments = get_alignments(read_group)

            #### get junctions
            junctions = get_junctions(alignments)

            for read in read_group:
                fw.write(read)
        
            return junctions
        else:
            return None
    else:
        return None

input_file = args.input
output_prefix = args.output
ref_file = args.reference
minsupport = args.minsupport

df = pd.DataFrame(columns=['nuc_chrom', 'nuc_position1', 'mt_position1', 'nuc_position2', 'mt_position2'])

fr = pysam.AlignmentFile(input_file, 'rc', reference_filename=ref_file)
fw = pysam.AlignmentFile(output_prefix + ".numts.SA.bam", 'wb', template=fr)

read_group = []
current_name = None
first_read = True
for r in fr:
    if r.query_name != current_name and not first_read:

        ## process the group of aligments associated with the read
        junctions = process_read_group(read_group, fw)
        if junctions:
            df.loc[len(df)] = junctions

        # reset for the new read
        current_name = r.query_name
        read_group = [r]
    else:
        read_group.append(r)
        if first_read:
            current_name = r.query_name
            first_read = False

## process the last read pair
junctions = process_read_group(read_group, fw)
if junctions:
    df.loc[len(df)] = junctions


df_collapsed = df.groupby(df.columns.tolist(), dropna=False).size().reset_index(name='read_count')
df_collapsed_filt = df_collapsed[(df_collapsed['read_count'] >= int(minsupport))]

df_collapsed.to_csv(output_prefix + '.numts.SA.raw.tsv', sep='\t', index=False)
df_collapsed_filt.to_csv(output_prefix + '.numts.SA.tsv', sep='\t', index=False)