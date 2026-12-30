"""Restore the three large original inputs, then verify the release manifest.

No simulation or source modification is performed. Existing files are retained
only when their hashes match. Use an extracted, separate release directory.
"""
from pathlib import Path
from zipfile import ZipFile
import argparse, csv, hashlib, shutil, tempfile, os

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

def matches(path,row):
    return path.is_file() and path.stat().st_size==int(row['bytes']) and digest(path)==row['sha256']

def restore(dst,row,source):
    if dst.exists():
        if not matches(dst,row): raise RuntimeError(f'Existing file differs from manifest: {dst}')
        print(f'Already verified: {dst.name}'); return
    dst.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix=dst.name+'.',suffix='.partial',dir=dst.parent);os.close(fd);tmp=Path(tmp)
    try:
        with tmp.open('wb') as f: shutil.copyfileobj(source,f,1024*1024)
        if not matches(tmp,row): raise RuntimeError(f'Original input hash/size mismatch: {dst.name}')
        tmp.replace(dst);print(f'Restored and verified: {dst.name}')
    finally:
        if tmp.exists():tmp.unlink()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--proneural-zip',type=Path,required=True)
    p.add_argument('--s2-22',type=Path,required=True)
    p.add_argument('--s2-29',type=Path,required=True)
    a=p.parse_args(); root=Path(__file__).resolve().parent; parent=root.parent
    with (root/'SOURCE_MANIFEST.csv').open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f))
    bypath={r['path']:r for r in rows}
    ck='Code/dnos_dpc_proneural_numba/outputs/paper_like/checkpoints.npz'
    with ZipFile(a.proneural_zip) as z:
        member='dnos_dpc_proneural_numba/outputs/paper_like/checkpoints.npz'
        with z.open(member) as src:restore(parent/ck,bypath[ck],src)
    for name,source in [('TuringP_05_22.zip',a.s2_22),('TuringP_05_29.zip',a.s2_29)]:
        key='Code/revision_reproducibility/S2_DNOS/inputs/'+name
        with source.open('rb') as src:restore(parent/key,bypath[key],src)
    failures=[r['path'] for r in rows if not matches(parent/r['path'],r)]
    if failures:raise RuntimeError('Missing or changed files:\n'+'\n'.join(failures))
    print(f'PASS: all {len(rows)} manifest files verified; archive assembled.')
    print('Historical spectral/pooled source gaps and metadata review remain; see RECOVERY_REPORT.md.')
if __name__=='__main__': main()
