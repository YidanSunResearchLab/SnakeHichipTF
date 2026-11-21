#!/usr/bin/env python
from __future__ import print_function
import numpy as np
import pandas as pd
import argparse
import sys
import os
import itertools

def get_segment_range(bin_start, bin_end):
    return range(int(bin_start), int(bin_end) + 1)

def get_1D_peak(segment_range, MACS2_peak_ranges_list):
    for segment in segment_range:
        if segment in MACS2_peak_ranges_list:
            return True
    return False

def validate_input_data(input_data):
    params = {}
    if 'OUT_DIR' in input_data:
        params['OUT_DIR'] = input_data['OUT_DIR'][1]
    if 'BINNING_RANGE' in input_data:
        params['BINNING_RANGE'] = input_data['BINNING_RANGE'].astype('int')[1]
    if 'BIN_SIZE' in input_data:
        params['BIN_SIZE'] = input_data['BIN_SIZE'].astype('int')[1]
    if 'DATASET_NAME' in input_data:
        params['DATASET_NAME'] = input_data['DATASET_NAME'][1]
    if 'MACS2_PATH' in input_data:
        params['MACS2_PATH'] = str(input_data['MACS2_PATH'][1])
        params['USE_MACS2'] = os.path.exists(params['MACS2_PATH'])
    else:
        params['USE_MACS2'] = False
    if 'GF_PATH' in input_data:
        params['GF_PATH'] = input_data['GF_PATH'][1]
    if 'LONG_PATH' in input_data:
        params['LONG_PATH'] = input_data['LONG_PATH'][1]
    if 'LONG_FORMAT' in input_data:
        params['LONG_FORMAT'] = input_data['LONG_FORMAT'][1]
    if 'SHORT_PATH' in input_data:
        params['SHORT_PATH'] = input_data['SHORT_PATH'][1]
    if 'SHORT_FORMAT' in input_data:
        params['SHORT_FORMAT'] = input_data['SHORT_FORMAT'][1]
    if 'N_CHROMS' in input_data:
        params['N_CHROMS'] = input_data['N_CHROMS'].astype('int')[1]
    if 'SEX_CHROMS' in input_data:
        params['SEX_CHROMS'] = input_data['SEX_CHROMS'][1]
    else:
        params['SEX_CHROMS'] = ''
    return params

def load_MACS2(MACS2_PATH):
    MACS2_full = pd.read_csv(MACS2_PATH, sep='\t', skip_blank_lines=True, comment='#', header=None, usecols=[0, 1, 2])
    MACS2_full.columns = ['chr', 'start', 'end']
    return MACS2_full

def load_metadata(GF_PATH, BIN_SIZE):
    metadata_full = pd.read_csv(GF_PATH, sep='\t', header=None)
    metadata_full.columns = ['chr', 'start', 'end', 'effective_length', 'gc', 'mappability']
    for col in ['start', 'end', 'effective_length', 'gc', 'mappability']:
        metadata_full[col] = pd.to_numeric(metadata_full[col], errors='coerce')
    metadata_full['bin1_mid'] = metadata_full['start'] // BIN_SIZE
    metadata_full['bin2_mid'] = metadata_full['bin1_mid']
    metadata_full['bin'] = metadata_full['bin1_mid']
    return metadata_full

def parse_fname(chrom, type, params):
    if type == 'short':
        fname = params['SHORT_PATH'] + params['SHORT_FORMAT']
    else:
        fname = params['LONG_PATH'] + params['LONG_FORMAT']
    for p in params:
        pn = '[' + p + ']'
        if pn in fname:
            fname = fname.replace(pn, str(params[p]))
    if '[CHROMOSOME]' in fname:
        fname = fname.replace('[CHROMOSOME]', chrom)
    else:
        if type == 'short':
            print('File format needs to contain [CHROMOSOME] tag:', params['SHORT_FORMAT'])
        else:
            print('File format needs to contain [CHROMOSOME] tag:', params['LONG_FORMAT'])
        exit()
    return fname

def init(p):
    print('loading parameters file')
    input_data = pd.read_csv(p.run_file, sep='=', skip_blank_lines=True, comment='#', index_col=0, header=None)
    input_data = input_data.transpose()
    params = validate_input_data(input_data)

    # Autosomes are taken from the genome feature file (GF_PATH) instead of assuming
    # chr1..chrN, so that subset genomes (e.g. the chr22-only test genome) work.
    # For a complete human/mouse genome this gives the same list as before.
    import re
    gf_chroms = pd.read_csv(params['GF_PATH'], sep='\t', header=None, usecols=[0])[0].astype(str).unique()
    chroms = sorted([c for c in gf_chroms if re.match(r'^chr[0-9]+$', c)], key=lambda c: int(c[3:]))
    if not chroms:
        chroms = ['chr' + str(i) for i in range(1, params['N_CHROMS'] + 1, 1)]
    if params['SEX_CHROMS'] == 'X':
        chroms.append('chrX')
    elif params['SEX_CHROMS'] == 'Y':
        chroms.append('chrY')
    elif params['SEX_CHROMS'] == 'XY':
        chroms.append('chrX')
        chroms.append('chrY')
    print(chroms)
    params['BIN_RANGE'] = float(params['BINNING_RANGE']) / float(params['BIN_SIZE'])

    if params.get('USE_MACS2', False):
        print('loading MACS2 peaks')
        print(params['MACS2_PATH'])
        MACS2_full = load_MACS2(params['MACS2_PATH'])
    else:
        print('No MACS2 peaks provided or file does not exist, proceeding without peak classification')
        print(params['MACS2_PATH'])
        MACS2_full = None

    print('loading metadata file')
    metadata_full = load_metadata(params['GF_PATH'], params['BIN_SIZE'])
    qc_str = ''

    for CHR in chroms:
        print('doing chromosome ', CHR, '\n')
        
        # Check if short.bed exists
        short_fname = parse_fname(CHR, 'short', params)
        if not os.path.exists(short_fname):
            print(f"No short reads file found for chromosome {CHR} ({short_fname}). Skipping chromosome.")
            qc_str += (
                f'AND_set\t0\tnumber of pairs in AND set at chromosome {CHR} (no short reads file)\n'
                f'XOR_set\t0\tnumber of pairs in XOR set at chromosome {CHR} (no short reads file)\n'
                f'NOT_set\t0\tnumber of pairs in NOT set at chromosome {CHR} (no short reads file)\n'
            )
            continue

        print('-- handling short.bed\n')
        ps_short = pd.read_csv(short_fname, header=None, sep='\t')
        if ps_short.shape[0]:
            new_cols = ['chr', 'start', 'end', 'name']
            ps_short.rename(columns=dict(zip(ps_short.columns[0:], new_cols)), inplace=True)
            ps_short['bin'] = ps_short[['start', 'end']].mean(axis=1) // params['BIN_SIZE']
            ps_short['short_count'] = 1
            count_data_short = ps_short[['chr', 'bin', 'short_count']].groupby(['chr', 'bin']).count()
            count_data_short.reset_index(inplace=True)

            print('-- handling long.bedpe\n')
            long_fname = parse_fname(CHR, 'long', params)
            if not os.path.exists(long_fname):
                print(f"No long reads file found for chromosome {CHR} ({long_fname}). Doing next chromosome.")
                qc_str += (
                    f'AND_set\t0\tnumber of pairs in AND set at chromosome {CHR} (no long reads file)\n'
                    f'XOR_set\t0\tnumber of pairs in XOR set at chromosome {CHR} (no long reads file)\n'
                    f'NOT_set\t0\tnumber of pairs in NOT set at chromosome {CHR} (no long reads file)\n'
                )
                continue

            ps_long = pd.read_csv(long_fname, header=None, sep='\t')
            long_cols = ['chr1', 'start1', 'end1', 'chr2', 'start2', 'end2']
            ps_long.rename(columns=dict(zip(ps_long.columns[0:], long_cols)), inplace=True)
            ps_long = ps_long[(ps_long['chr1'] == CHR) & (ps_long['chr2'] == CHR)]
            
            if ps_long.shape[0]:
                ps_long['read1_bin_mid'] = ((ps_long['start1'] + ps_long['end1']) / 2.0) // params['BIN_SIZE']
                ps_long['read2_bin_mid'] = ((ps_long['start2'] + ps_long['end2']) / 2.0) // params['BIN_SIZE']
                ps_long['bin1_mid'] = ps_long[['read1_bin_mid', 'read2_bin_mid']].min(axis=1)
                ps_long['bin2_mid'] = ps_long[['read1_bin_mid', 'read2_bin_mid']].max(axis=1)
                ps_long['count'] = 1
                count_data = ps_long[['bin1_mid', 'bin2_mid', 'count']].groupby(['bin1_mid', 'bin2_mid']).count()
                count_data.reset_index(inplace=True)

                # Apply distance filter upfront
                count_data_filtered = count_data[(np.abs(count_data['bin1_mid'] - count_data['bin2_mid']) <= params['BIN_RANGE']) &
                                                 (np.abs(count_data['bin1_mid'] - count_data['bin2_mid']) >= 1)].copy()
                print(f"chr {CHR} unfiltered total: {count_data['count'].sum()}, filtered total: {count_data_filtered['count'].sum()}")

                if params.get('USE_MACS2', False):
                    print('-- handling MACS2 peaks')
                    MACS2 = MACS2_full[MACS2_full['chr'] == CHR].copy()
                    MACS2['start_bin'] = np.floor(MACS2['start'] / params['BIN_SIZE'])
                    MACS2['end_bin'] = np.ceil(MACS2['end'] / params['BIN_SIZE'])
                    specialCase = False
                    if MACS2.shape[0] > 0 and MACS2.iloc[0]['end_bin'] - MACS2.iloc[0]['start_bin'] == MACS2.shape[1] - 1:
                        MACS2.iloc[0, MACS2.columns.get_loc('start_bin')] = MACS2.iloc[0]['start_bin'] - 1
                        specialCase = True
                    MACS2_peak_ranges = MACS2.apply(lambda row: range(int(row['start_bin']), int(row['end_bin'])), axis=1).values.tolist()
                    MACS2_peak_ranges_list = set(itertools.chain.from_iterable(MACS2_peak_ranges))
                    if specialCase:
                        MACS2_peak_ranges_list.remove(MACS2.iloc[0]['start_bin'])

                    count_data_and = count_data_filtered[(count_data_filtered['bin1_mid'].isin(MACS2_peak_ranges_list)) & 
                                                        (count_data_filtered['bin2_mid'].isin(MACS2_peak_ranges_list))].copy()
                    count_data_and['1D_peak_bin1'] = 1
                    count_data_and['1D_peak_bin2'] = 1

                    count_data_xor = count_data_filtered[(count_data_filtered.bin1_mid.isin(MACS2_peak_ranges_list)) ^ 
                                                        (count_data_filtered.bin2_mid.isin(MACS2_peak_ranges_list))].copy()
                    count_data_xor_bin1 = count_data_xor[(count_data_xor.bin1_mid.isin(MACS2_peak_ranges_list))].copy()
                    count_data_xor_bin1['1D_peak_bin1'] = 1
                    count_data_xor_bin1['1D_peak_bin2'] = 0
                    count_data_xor_bin2 = count_data_xor[(count_data_xor.bin2_mid.isin(MACS2_peak_ranges_list))].copy()
                    count_data_xor_bin2['1D_peak_bin1'] = 0
                    count_data_xor_bin2['1D_peak_bin2'] = 1
                    count_data_xor = pd.concat([count_data_xor_bin1, count_data_xor_bin2], ignore_index=True)

                    count_data_not = count_data_filtered[~((count_data_filtered['bin1_mid'].isin(MACS2_peak_ranges_list)) | 
                                                          (count_data_filtered['bin2_mid'].isin(MACS2_peak_ranges_list)))].copy()

                    AND_sum = count_data_and['count'].sum()
                    XOR_sum = count_data_xor['count'].sum()
                    NOT_sum = count_data_not['count'].sum()
                    qc_str += (
                        f'AND_set\t{AND_sum}\tnumber of pairs in AND set at chromosome {CHR}\n'
                        f'XOR_set\t{XOR_sum}\tnumber of pairs in XOR set at chromosome {CHR}\n'
                        f'NOT_set\t{NOT_sum}\tnumber of pairs in NOT set at chromosome {CHR}\n'
                    )
                    print(f"chr {CHR} AND: {AND_sum}, XOR: {XOR_sum}, NOT: {NOT_sum}, Total: {AND_sum + XOR_sum + NOT_sum}")
                else:
                    count_data_and = count_data_filtered.copy()
                    total_sum = count_data_and['count'].sum()
                    count_data_xor = pd.DataFrame()
                    qc_str += (
                        f'AND_set\t{total_sum}\tnumber of pairs in AND set at chromosome {CHR} (no peak classification)\n'
                        f'XOR_set\t0\tnumber of pairs in XOR set at chromosome {CHR} (no peaks provided)\n'
                        f'NOT_set\t0\tnumber of pairs in NOT set at chromosome {CHR} (no peaks provided)\n'
                    )
                    print(f"chr {CHR} AND: {total_sum}")

                print('-- handling metadata\n')
                metadata = metadata_full[metadata_full['chr'] == CHR].copy()
                metadata = pd.merge(metadata, count_data_short, on=['chr', 'bin'], how='outer')
                metadata['short_count'] = metadata['short_count'].fillna(0)

                print('-- attaching genome features attributes to AND set')
                reg_and = pd.merge(count_data_and, metadata[['bin1_mid', 'effective_length', 'gc', 'mappability', 'short_count']],
                                  on='bin1_mid')
                reg_and.rename(columns={'effective_length': 'effective_length1', 'gc': 'gc1', 'mappability': 'mappability1',
                                       'short_count': 'short_count1'}, inplace=True)
                reg_and = pd.merge(reg_and, metadata[['bin2_mid', 'effective_length', 'gc', 'mappability', 'short_count']],
                                  on='bin2_mid')
                reg_and.rename(columns={'effective_length': 'effective_length2', 'gc': 'gc2', 'mappability': 'mappability2',
                                       'short_count': 'short_count2'}, inplace=True)
                reg_and = reg_and[(reg_and['effective_length1'] > 0) & (reg_and['effective_length2'] > 0)]
                reg_and['dist'] = pd.to_numeric(np.abs(reg_and['bin1_mid'] - reg_and['bin2_mid']))
                reg_and['logl'] = np.log((reg_and['effective_length1'] + 1.0) * (reg_and['effective_length2'] + 1.0) / 
                                        (params['BIN_SIZE'] * params['BIN_SIZE']))
                reg_and['loggc'] = np.log(reg_and['gc1'] * reg_and['gc2'])
                reg_and['logm'] = np.log(reg_and['mappability1'] * reg_and['mappability2'])
                reg_and['logdist'] = np.log((1.0 + reg_and['dist']) / params['BIN_RANGE'])
                max_short_and = (reg_and['short_count1'].max() + 1.0) * (reg_and['short_count2'].max() + 1.0)
                reg_and['logShortCount'] = np.log((reg_and['short_count1'] + 1.0) * (reg_and['short_count2'] + 1.0) / max_short_and)
                reg_and['bin1_mid'] = reg_and['bin1_mid'] * params['BIN_SIZE']
                reg_and['bin2_mid'] = reg_and['bin2_mid'] * params['BIN_SIZE']

                if params.get('USE_MACS2', False) and not count_data_xor.empty:
                    print('-- attaching genome features attributes to XOR set')
                    reg_xor = pd.merge(count_data_xor, metadata[['bin1_mid', 'effective_length', 'gc', 'mappability', 'short_count']],
                                      on='bin1_mid')
                    reg_xor.rename(columns={'effective_length': 'effective_length1', 'gc': 'gc1', 'mappability': 'mappability1',
                                           'short_count': 'short_count1'}, inplace=True)
                    reg_xor = pd.merge(reg_xor, metadata[['bin2_mid', 'effective_length', 'gc', 'mappability', 'short_count']],
                                      on='bin2_mid')
                    reg_xor.rename(columns={'effective_length': 'effective_length2', 'gc': 'gc2', 'mappability': 'mappability2',
                                           'short_count': 'short_count2'}, inplace=True)
                    reg_xor = reg_xor[(reg_xor['effective_length1'] > 0) & (reg_xor['effective_length2'] > 0)]
                    reg_xor['dist'] = pd.to_numeric(np.abs(reg_xor['bin1_mid'] - reg_xor['bin2_mid']))
                    reg_xor['logl'] = np.log((reg_xor['effective_length1'] + 1.0) * (reg_xor['effective_length2'] + 1.0) / 
                                            (params['BIN_SIZE'] * params['BIN_SIZE']))
                    reg_xor['loggc'] = np.log(reg_xor['gc1'] * reg_xor['gc2'])
                    reg_xor['logm'] = np.log(reg_xor['mappability1'] * reg_xor['mappability2'])
                    reg_xor['logdist'] = np.log((1.0 + reg_xor['dist']) / params['BIN_RANGE'])
                    max_short_xor = (reg_xor['short_count1'].max() + 1.0) * (reg_xor['short_count2'].max() + 1.0)
                    reg_xor['logShortCount'] = np.log((reg_xor['short_count1'] + 1.0) * (reg_xor['short_count2'] + 1.0) / max_short_xor)
                    reg_xor['bin1_mid'] = reg_xor['bin1_mid'] * params['BIN_SIZE']
                    reg_xor['bin2_mid'] = reg_xor['bin2_mid'] * params['BIN_SIZE']
                else:
                    reg_xor = pd.DataFrame()

                print('-- saving output\n')
                fout_name = params['OUT_DIR'] + 'reg_raw.' + str(CHR) + '.' + params['DATASET_NAME'] + '.' + str(int(params['BIN_SIZE']/1000)) + 'k.and'
                reg_and.to_csv(fout_name, sep='\t')
                if params.get('USE_MACS2', False) and not count_data_xor.empty:
                    fout_name = params['OUT_DIR'] + 'reg_raw.' + str(CHR) + '.' + params['DATASET_NAME'] + '.' + str(int(params['BIN_SIZE']/1000)) + 'k.xor'
                    reg_xor.to_csv(fout_name, sep='\t')
            else:
                print('no bin pairs in long or short bedpe files for chromosome ', CHR, '. Doing next chromosome')
        else:
            print('no short reads for chromosome ', CHR, '. Doing next chromosome')

    print('-- saving .qc.maps file\n')
    qc_fname = params['OUT_DIR'] + params['DATASET_NAME'] + '.maps.qc'
    print("final filename: " + qc_fname)
    with open(qc_fname, 'w') as qc_file:
        qc_file.write(qc_str)

def main():
    parser = argparse.ArgumentParser()
    parser.prog = 'PROG'
    parser.description = "MAPS"
    parser.epilog = "This is where the command-line utility's epilog goes."
    parser.add_argument('run_file', help='file containing run parameters')
    p = parser.parse_args(sys.argv[1:])
    init(p)

if __name__ == "__main__":
    main()