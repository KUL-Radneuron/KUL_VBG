#!/usr/bin/env python3
"""Dice of a multiparc subject against a reference, per label.

  KUL_jlf_validate.py fs  <subject mri dir> <reference mri dir> <subject> <out.tsv>      every label map
  KUL_jlf_validate.py img <label map> <reference label map> <name> <subject> <out.tsv>   one pair (e.g. manual labels)
  KUL_jlf_validate.py summary <out.tsv>...                                               median per map and group

The test map is resampled (nearest neighbour, headers only) onto the reference grid when the two differ. Rows: subject, map, label,
dice, test mm3, reference mm3. Labels with under 50 mm3 in the reference are skipped."""
import sys, os
import numpy as np, nibabel as nib
MAPS = {'aparc+aseg': 'aparc+aseg.mgz', 'a2009s': 'aparc.a2009s+aseg.mgz', 'wmparc': 'wmparc.mgz', 'HCPMMP1': 'HCPMMP1+aseg.mgz',
        **{f'lausanne{i}': f'lausanne2018.scale{i}+aseg.mgz' for i in range(1, 6)}, 'fornix': '{s}_Fx_aseg.mgz', 'lobes': '{s}_lobes.mgz',
        'thalamus': 'ThalamicNuclei.FSvoxelSpace.mgz', 'brainstem': 'brainstemSsLabels.FSvoxelSpace.mgz',
        'hippoamyg_lh': 'lh.hippoAmygLabels.FSvoxelSpace.mgz', 'hippoamyg_rh': 'rh.hippoAmygLabels.FSvoxelSpace.mgz',
        'hypothalamus': 'hypothalamic_subunits_seg.v1.mgz'}
DEEP = {10, 49, 11, 50, 12, 51, 13, 52, 17, 53, 18, 54, 26, 58, 28, 60}
def get(f): im = nib.load(f); return np.rint(np.asarray(im.dataobj).squeeze()).astype(np.int32), im.affine
def compare(t, r, name, s, out, only=None):
    a, A = get(t); b, B = get(r)
    if a.shape != b.shape or not np.allclose(A, B, atol=1e-2):
        ijk = np.indices(b.shape).reshape(3, -1); M = np.linalg.inv(A) @ B
        k = np.rint(M[:3, :3] @ ijk + M[:3, 3:]).astype(int); ok = ((k >= 0) & (k < np.array(a.shape)[:, None])).all(0)
        x = np.zeros(b.size, np.int32); x[ok] = a[tuple(k[:, ok])]; a = x.reshape(b.shape)
    v = abs(np.linalg.det(B[:3, :3])); n = int(max(a.max(), b.max())) + 1
    ca, cb, co = (np.bincount(x.ravel(), minlength=n) for x in (a, b, b[a == b]))
    with open(out, 'a') as fh:
        for i in np.where(cb * v >= 50)[0]:
            if i and (only is None or i in only): fh.write(f'{s}\t{name}\t{i}\t{2 * co[i] / (ca[i] + cb[i]):.4f}\t{ca[i] * v:.0f}\t{cb[i] * v:.0f}\n')
        if name in ('aparc+aseg', 'manual'):     # the whole corpus callosum and the cortex as a whole
            for l, f in ((-1, lambda x: (x >= 251) & (x <= 255)), (-2, lambda x: (x >= 1000) & (x < 3000))):
                p, q = f(a), f(b)
                if q.any(): fh.write(f'{s}\t{name}\t{l}\t{2 * (p & q).sum() / (p.sum() + q.sum()):.4f}\t{p.sum() * v:.0f}\t{q.sum() * v:.0f}\n')
def group(m, l):
    if m in ('aparc+aseg', 'manual'):
        return 'CC (whole)' if l == -1 else 'cortex (whole)' if l == -2 else 'deep grey' if l in DEEP else 'brainstem' if l == 16 else \
               'cerebellum' if l in (7, 8, 46, 47) else 'ventricles' if l in (4, 43, 14, 15) else 'DK regions' if l > 1000 and l % 1000 else None
    if m == 'a2009s': return 'regions' if l > 1000 and l % 1000 and l % 100 else None       # 11100, 12100: unknown
    if m == 'HCPMMP1': return 'regions' if l > 1000 and l % 1000 else None
    if m == 'wmparc': return 'WM regions' if 3000 <= l < 5000 else None
    if m == 'fornix': return 'fornix' if l == 250 else None
    if m == 'lobes': return 'lobes' if l > 1000 and l % 1000 else None
    return 'regions'
def summary(files):
    d = {}
    for f in files:
        for r in open(f):
            s, m, l, x, *_ = r.split('\t'); g = group(m, int(l))
            if g: d.setdefault((m, g), {}).setdefault(s, []).append(float(x))
    for (m, g), v in d.items():
        p = [np.median(x) for x in v.values()]; a = np.concatenate(list(v.values()))
        print(f'{m}\t{g}\tmedian {np.median(p):.3f}\tsubjects {min(p):.3f}-{max(p):.3f}\tn={len(p)}\tregions below 0.5: {(a < .5).mean():.0%}')
if __name__ == '__main__':
    c, *a = sys.argv[1:] or ['']
    if c == 'fs':
        t, r, s, out = a; open(out, 'w').close(); cand = lambda d, f: next((p for p in (f'{d}/{f.format(s=s)}', f'{d}/{f.format(s=os.path.basename(os.path.dirname(os.path.normpath(d))))}') if os.path.exists(p)), None)
        for m, f in MAPS.items():
            x, y = cand(t, f), cand(r, f)
            if x and y: compare(x, y, m, s, out)
    elif c == 'img': compare(a[0], a[1], a[2], a[3], a[4])
    elif c == 'summary': summary(a)
    else: sys.exit(__doc__)
