
import os
import datetime
import multiprocessing as mp
import numpy as np
import h5py
from netneurotools import networks

GROUP_SC = None
DIST = None


def init_worker(group_SC, dist):
    global GROUP_SC, DIST
    GROUP_SC = group_SC
    DIST = dist


def compute_null_spin(_):
    return networks.match_length_degree_distribution(GROUP_SC, DIST)[1]


def save_mat_v73(path, name, arr):
    # save as MATLAB v7.3 (.mat HDF5); datasets are stored with reversed
    # dims (MATLAB is column-major), so transpose on the way in
    with h5py.File(path, 'w', userblock_size=512) as f:
        dset = f.create_dataset(name, data=np.ascontiguousarray(arr.transpose(2, 1, 0)))
        dset.attrs['MATLAB_class'] = 'double'
    created = datetime.datetime.now().strftime('%a %b %d %H:%M:%S %Y')
    header = f'MATLAB 7.3 MAT-file, Platform: GLNXA64, Created on: {created} HDF5 schema 1.00 .'
    with open(path, 'r+b') as f:
        f.write(header.encode('ascii').ljust(116, b' '))
        f.write(b'\x00' * 8)   # subsystem data offset
        f.write(b'\x00\x02')   # version
        f.write(b'IM')         # little-endian indicator


if __name__ == '__main__':
    nspins = 1000
    pool_size = max(1, mp.cpu_count() // 2)
    chunksize = max(1, nspins // (pool_size * 4))

    # same roi_list as in compute_SC.m
    datasets = {
        'HCP': ['Schaefer200_Nettekoven68.2', 'Schaefer800_Nettekoven68.2', 'Schaefer200_Nettekoven128.2'],
        'CHCP': ['Schaefer200_Nettekoven68.2'],
    }
    for prefix, roi_list in datasets.items():
        for roi in roi_list:
            group_SC_file = f'../results/SC/human/group/{roi}/{prefix}_group_SC.mat'
            dist_file = f'../results/dist/human/{roi}/dist.mat'
            if not os.path.exists(group_SC_file):
                print(f'[SKIP] {group_SC_file} not found')
                continue
            if not os.path.exists(dist_file):
                print(f'[SKIP] {dist_file} not found')
                continue

            with h5py.File(group_SC_file, 'r') as f:
                group_SC = np.array(f['group_SC'])

            with h5py.File(dist_file, 'r') as f:
                dist = np.array(f['dist'])

            group_SC_null = np.zeros((nspins, group_SC.shape[0], group_SC.shape[1]))

            with mp.Pool(processes=pool_size, initializer=init_worker, initargs=(group_SC, dist)) as pool:
                for s, mat in enumerate(pool.imap(compute_null_spin, range(nspins), chunksize=chunksize)):
                    group_SC_null[s, :, :] = mat
                    print(f'[{prefix} | {roi}] {s+1}/{nspins}')

            save_mat_v73(f'../results/SC/human/group/{roi}/{prefix}_group_SC_null.mat', 'group_SC_null', group_SC_null)
