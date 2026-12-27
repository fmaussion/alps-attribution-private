"""Merge the chunk files of every member of a round 4 ensemble run.

    python merge_ens.py <dataset dir> <n chunks> [--keep-chunks]

<dataset dir>/chunks/<run_id>/<run_id>_reg11_chunk###.nc
    -> <dataset dir>/<run_id>_reg11.nc

A member is merged only if all its <n chunks> chunk files are there; its
chunk folder is then deleted (unless --keep-chunks). Members with missing
chunks are listed and left alone, so that a later call can finish them.

Finally, lmr_mira_hist_reg11.nc is linked to lmr_mira_hist_ens183_reg11.nc:
round3's preprocess_mira.py wants a main hist run, and ens183 is the member
the gdirs were calibrated with.
"""
import glob
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from merge_chunks import merge as merge_chunks  # noqa: E402

data_dir = os.path.abspath(sys.argv[1])
n_chunks = int(sys.argv[2])
keep = '--keep-chunks' in sys.argv

def merge(cdir):
    run_id = os.path.basename(cdir)
    out = os.path.join(data_dir, f'{run_id}_reg11.nc')
    # In-process: a new python per member re-imports xarray, which is very
    # slow on the compute nodes (NFS)
    merge_chunks(cdir, out, verbose=False)
    if not keep:
        shutil.rmtree(cdir)
    return run_id


# Several members at once, in processes (netCDF writes are not thread-safe)
n_jobs = int(os.environ.get('MERGE_JOBS', 8))
todo, incomplete = [], []
for cdir in sorted(glob.glob(os.path.join(data_dir, 'chunks', '*'))):
    run_id = os.path.basename(cdir)
    files = glob.glob(os.path.join(cdir, f'{run_id}_reg11_chunk*.nc'))
    if len(files) != n_chunks:
        incomplete.append(f'{run_id} ({len(files)}/{n_chunks})')
    else:
        todo.append(cdir)
with ProcessPoolExecutor(n_jobs) as ex:
    done = list(ex.map(merge, todo))

main = os.path.join(data_dir, 'lmr_mira_hist_reg11.nc')
if (os.path.exists(os.path.join(data_dir, 'lmr_mira_hist_ens183_reg11.nc'))
        and not os.path.lexists(main)):
    os.symlink('lmr_mira_hist_ens183_reg11.nc', main)

print(f'Merged {len(done)} members in {data_dir}')
if incomplete:
    print(f'NOT merged, chunks missing: {", ".join(incomplete)}')
    sys.exit(1)
