#!/usr/bin/env python3
"""vol_label_transfer.py -- volume-only helpers for KUL_FS_multiparc.sh -V (no recon-all, no surfaces).

All images must be on the same voxel grid (the subject's conformed orig.mgz space).

Subcommands
  parents  <atlas_aparc+aseg> <atlas_labels> <out.tsv>
        For every cortical label of a surface-derived atlas volume (made on fsaverage with mri_aparc2aseg), the
        Desikan-Killiany (DK) label it overlaps most in fsaverage's own aparc+aseg -> child<TAB>parent<TAB>frac.
        Lausanne2018 parcels are subdivisions of DK regions, so frac ~ 1.

  transfer <subj_aparc+aseg> <warped_atlas_labels> <out> [--parents parents.tsv] [--maxdist mm]
        Cortex labels of the atlas, put on the subject's cortex. Subject cortex = its DK voxels (1000-1035 lh,
        2000-2035 rh; from SynthSeg --parc). Every other voxel keeps the subject's label (aseg; WM stays 2/41).
          with --parents: hierarchical: a cortex voxel with DK label d gets the label of the nearest warped atlas
                          voxel among the children of d (DK borders come from the subject, never from the warp)
          without:        nearest warped atlas cortex label of the same hemisphere (HCPMMP1, a2009s)
        This mimics mri_aparc2aseg: cortex = atlas labels, the rest = aseg.

  labelwm  <subj_aparc+aseg_like> <out> [--dist 5] [--hypo-as-wm]
        mri_aparc2aseg --labelwm in volume: cerebral WM (2/41; + 77 with --hypo-as-wm) within --dist mm of cortex
        gets the nearest cortex label + 2000 (lh 1xxx -> 3xxx, rh 2xxx -> 4xxx); WM beyond that 5001 (lh) / 5002 (rh).
        Used for wmparc (input aparc+aseg) and for the lobes file (input lobes cortex volume).

  lobes    <subj_aparc+aseg> <dk2lobe.tsv> <out>
        Cortex DK labels replaced by their lobe label. dk2lobe.tsv = `parents <fsaverage lobes volume>
        <fsaverage aparc+aseg>` (arguments swapped: child = DK label, parent = the lobe it lies in).

  aseg     <aparc+aseg> <out>     cortex parcels -> 3 (lh) / 42 (rh), i.e. the aseg that goes with an aparc+aseg

  hemifix  <synthseg aparc+aseg> <out>
        Hemisphere-consistency repair of a SynthSeg --parc map. Every lateralised label (aseg pairs such as
        2/41, 3/42 and DK cortex 1xxx/2xxx) belongs to a hemisphere; the main body of each hemisphere is its
        largest 6-connected component. A detached island of one hemisphere whose 2-voxel shell touches more of
        the OTHER hemisphere's main body than of its own is relabelled to the other hemisphere's counterpart
        (3 -> 42, 1028 -> 2028, ...). Near a glioma (test patient) SynthSeg labelled 8 cm3 of right cortex as left;
        mri_cc finds the midline where left meets right WM/cortex, so its 'CC' became a 104 mm wide slab, and
        the left DK regions included right cortex. Healthy brains: a few dozen voxels move.

  intensity <nu> <aseg> <brainmask_bin> <mri_dir>
        FreeSurfer-like intensity images from the N4-corrected conformed T1: scaled so that the median cerebral WM
        (aseg 2/41) is 110, clipped to 0-255 uchar -> T1.mgz; norm.mgz = brain.mgz = brainmask.mgz = T1 inside the
        SynthStrip mask (recon-all's brainmask.mgz is also an intensity image, not a binary mask).

  tissue   <synthseg_post> <synthseg_labels.txt> <outprefix>
        SynthSeg posteriors -> outprefix_{gm,wm,csf}.nii.gz probability maps (cortex + deep GM / WM + brainstem +
        cerebellar WM / CSF + ventricles).
"""
import sys, argparse
import numpy as np, nibabel as nib
from scipy import ndimage as ndi

def load(f):
    im = nib.load(f); return im, np.asarray(im.dataobj)
def save(ref, a, f, dtype=np.int32):
    hdr = ref.header.copy(); hdr.set_data_dtype(dtype)
    out = (nib.MGHImage if f.endswith('.mgz') else nib.Nifti1Image)(a.astype(dtype), ref.affine, hdr)
    nib.save(out, f)
def is_ctx(a):
    return ((a >= 1000) & (a < 1100)) | ((a >= 2000) & (a < 2100))
def is_ctx_any(a):   # any cortical id range mri_aparc2aseg can emit (DK, a2009s 11xxx/12xxx, other annots 1xxx/2xxx)
    return ((a >= 1000) & (a < 3000)) | ((a >= 11100) & (a < 13000))
def hemi_of(a):      # 1 = lh, 2 = rh, 0 = none (for cortex ids)
    h = np.zeros(a.shape, np.int8)
    h[((a >= 1000) & (a < 2000)) | ((a >= 11100) & (a < 12000))] = 1
    h[((a >= 2000) & (a < 3000)) | ((a >= 12100) & (a < 13000))] = 2
    return h
def vox_mm(im):
    return np.asarray(im.header.get_zooms()[:3], float)

def nearest_fill(src_lab, src_mask, tgt_mask, sampling, bbox_pad=8):
    """labels of the nearest src_mask voxel, for every tgt_mask voxel (EDT with indices, cropped to a bbox)."""
    out = np.zeros(tgt_mask.shape, src_lab.dtype)
    if not tgt_mask.any() or not src_mask.any():
        return out, np.full(tgt_mask.shape, np.inf)
    both = tgt_mask | src_mask
    sl = tuple(slice(max(0, i.min() - bbox_pad), i.max() + bbox_pad + 1) for i in np.nonzero(both))
    sm = src_mask[sl]
    d, idx = ndi.distance_transform_edt(~sm, sampling=sampling, return_indices=True)
    lab = src_lab[sl][tuple(idx)]
    sub = np.zeros(sm.shape, src_lab.dtype); t = tgt_mask[sl]; sub[t] = lab[t]
    out[sl] = sub
    dist = np.full(tgt_mask.shape, np.inf); dd = np.full(sm.shape, np.inf); dd[t] = d[t]; dist[sl] = dd
    return out, dist

def cmd_parents(a):
    _, dk = load(a.atlas_aparc); _, lab = load(a.atlas_labels)
    m = is_ctx_any(lab) & is_ctx(dk)
    pairs, n = np.unique(np.stack([lab[m].astype(np.int64), dk[m].astype(np.int64)]), axis=1, return_counts=True)
    with open(a.out, 'w') as fh:
        fh.write('child\tparent\tfrac\n')
        for c in np.unique(pairs[0]):
            sel = pairs[0] == c; k = np.argmax(n[sel])
            fh.write(f'{int(c)}\t{int(pairs[1][sel][k])}\t{n[sel][k] / n[sel].sum():.3f}\n')

def cmd_transfer(a):
    sim, subj = load(a.subj); _, atl = load(a.atlas)
    sp = vox_mm(sim); out = subj.astype(np.int32).copy()
    sctx = is_ctx(subj); actx = is_ctx_any(atl)
    out[sctx] = 0
    if a.parents:
        par = {}
        for l in open(a.parents).read().splitlines()[1:]:
            c, p, _ = l.split('\t'); par.setdefault(int(p), []).append(int(c))
        for d in np.unique(subj[sctx]):
            tgt = sctx & (subj == d)
            kids = par.get(int(d))
            if not kids:   # DK region without atlas children (e.g. 'unknown'): fall back to same-hemisphere nearest
                src = actx & (hemi_of(atl) == (1 if d < 2000 else 2))
            else:
                src = np.isin(atl, kids)
            lab, _ = nearest_fill(atl, src, tgt, sp)
            out[tgt] = lab[tgt]
    else:
        hs, ha = hemi_of(subj), hemi_of(atl)
        for h in (1, 2):
            tgt = sctx & (hs == h)
            lab, _ = nearest_fill(atl, actx & (ha == h), tgt, sp, bbox_pad=20)
            out[tgt] = lab[tgt]
    left = sctx & (out == 0)
    if left.any():
        # parent region whose atlas children are absent after the warp: nearest atlas cortex label
        # of the same hemisphere. Never keep the DK id: in another atlas's numbering it is a wrong
        # region (remap_lausanne_to_msbp.py would read 1001 as lh parcel 1).
        hs, ha = hemi_of(subj), hemi_of(atl)
        for h in (1, 2):
            tgt = left & (hs == h)
            if tgt.any():
                lab, _ = nearest_fill(atl, actx & (ha == h), tgt, sp)
                out[tgt] = lab[tgt]
        n1 = int(left.sum()); left = sctx & (out == 0)
        print(f'NOTE: {n1} cortex voxels had no atlas child of their DK region; given the nearest atlas '
              f'cortex label of their hemisphere instead', file=sys.stderr)
        if left.any():
            print(f'WARNING: {int(left.sum())} cortex voxels got no atlas label at all (left 0)', file=sys.stderr)
    save(sim, out, a.out)

def cmd_labelwm(a):
    im, lab = load(a.inp); sp = vox_mm(im); out = lab.astype(np.int32).copy()
    ctx = is_ctx_any(lab)
    wm_ids = [2, 41] + ([77] if a.hypo_as_wm else [])
    wm = np.isin(lab, wm_ids)
    near, dist = nearest_fill(lab.astype(np.int32), ctx, wm, sp, bbox_pad=int(a.dist) + 2)
    close = wm & (dist <= a.dist)
    out[close] = near[close] + 2000
    far = wm & ~close
    # unsegmented WM: hemisphere from the nearest cortex label (77 has no side of its own)
    out[far & (hemi_of(near) == 1)] = 5001; out[far & (hemi_of(near) == 2)] = 5002
    out[far & (hemi_of(near) == 0)] = np.where(lab[far & (hemi_of(near) == 0)] == 41, 5002, 5001)
    save(im, out, a.out)

def cmd_lobes(a):
    im, lab = load(a.subj); out = lab.astype(np.int32).copy()
    mp = {}
    for l in open(a.map).read().splitlines()[1:]:
        c, p, _ = l.split('\t'); mp[int(c)] = int(p)   # child = DK label, parent = its lobe
    ctx = is_ctx(lab)
    for d in np.unique(lab[ctx]):
        out[ctx & (lab == d)] = mp.get(int(d), 1000 if d < 2000 else 2000)   # unmapped DK -> 'unknown' of that side
    save(im, out, a.out)

def cmd_tissue(a):
    im, post = load(a.post); post = post.astype(np.float32)
    labels = [int(x) for x in open(a.labels).read().split()]
    if post.shape[-1] != len(labels):
        sys.exit(f'{a.post} has {post.shape[-1]} volumes but {a.labels} lists {len(labels)} labels')
    gm_ids = {3, 42, 8, 47, 10, 49, 11, 50, 12, 51, 13, 52, 17, 53, 18, 54, 26, 58, 28, 60}
    wm_ids = {2, 41, 7, 46, 16}
    csf_ids = {4, 5, 43, 44, 14, 15, 24}
    for name, ids in (('gm', gm_ids), ('wm', wm_ids), ('csf', csf_ids)):
        sel = [i for i, l in enumerate(labels) if l in ids or (name == 'gm' and is_ctx(np.array(l)))]
        p = post[..., sel].sum(-1) if sel else np.zeros(post.shape[:3], np.float32)
        nib.save(nib.Nifti1Image(np.clip(p, 0, 1), im.affine), f'{a.outprefix}_{name}.nii.gz')

def cmd_aseg(a):
    im, lab = load(a.inp); out = lab.astype(np.int32).copy()
    out[(lab >= 1000) & (lab < 2000)] = 3; out[(lab >= 2000) & (lab < 3000)] = 42
    save(im, out, a.out)

def cmd_ccinject(a):
    # mri_cc writes the corpus callosum (251-255) into aseg.auto.mgz; recon-all's aseg and
    # everything built from it then carry those labels in the midline WM. Copy them into
    # each target, over WM voxels only (aseg 2/41; wmparc/lobes 3xxx/4xxx/5001/5002).
    im, src = load(a.src); cc = (src >= 251) & (src <= 255)
    import os
    for f in a.targets:
        if not os.path.exists(f):
            continue
        tim, t = load(f); t = t.astype(np.int32)
        wm = np.isin(t, [2, 41, 5001, 5002]) | ((t >= 3000) & (t < 5000))
        m = cc & wm
        t[m] = src[m]
        save(tim, t, f)
        print(f'{f}: {int(m.sum())} CC voxels')

_LR = [(2, 41), (3, 42), (4, 43), (5, 44), (7, 46), (8, 47), (10, 49), (11, 50), (12, 51), (13, 52),
       (17, 53), (18, 54), (26, 58), (28, 60), (30, 62), (31, 63)]

def cmd_hemifix(a):
    im, lab = load(a.inp); lab = lab.astype(np.int32)
    l2r = dict(_LR); r2l = {r: l for l, r in _LR}
    side = np.zeros(lab.shape, np.int8)
    side[np.isin(lab, list(l2r)) | ((lab >= 1000) & (lab < 2000))] = 1
    side[np.isin(lab, list(r2l)) | ((lab >= 2000) & (lab < 3000))] = 2
    comp = {}
    for h in (1, 2):
        cl, n = ndi.label(side == h); sz = np.bincount(cl.ravel()); sz[0] = 0
        comp[h] = (cl, int(np.argmax(sz)), n)
    out = lab.copy(); moved = []
    for h in (1, 2):
        cl, body, n = comp[h]; o = 3 - h; ocl, obody, _ = comp[o]
        objs = ndi.find_objects(cl)
        for i in range(1, n + 1):
            if i == body or objs[i - 1] is None: continue
            sl = tuple(slice(max(0, s.start - 3), s.stop + 3) for s in objs[i - 1])
            isl = cl[sl] == i
            shell = ndi.binary_dilation(isl, iterations=2) & ~isl
            if (ocl[sl][shell] == obody).sum() <= (cl[sl][shell] == body).sum(): continue
            sub = out[sl]
            for v in np.unique(lab[sl][isl]):
                v = int(v)
                nv = (l2r.get(v, v + 1000 if 1000 <= v < 2000 else v) if o == 2
                      else r2l.get(v, v - 1000 if 2000 <= v < 3000 else v))
                sub[isl & (lab[sl] == v)] = nv
            moved.append(int(isl.sum()))
    save(im, out, a.out)
    print(f'hemifix: {len(moved)} detached islands moved to the surrounding hemisphere, {sum(moved)} voxels'
          + (f' (largest {max(moved)})' if moved else ''))

def cmd_cccheck(a):
    # Is mri_cc's corpus callosum plausible? It finds the midsagittal plane from the left/right
    # WM, and a large asymmetric lesion can throw that off: on a glioma patient the 'CC' became
    # a 104 mm wide, 25 cm3 slab. Healthy: ~3-6 cm3, a 5 mm slab (<= ~12 voxels L-R once the
    # head's tilt is added). Exit 0 = plausible, 1 = not.
    im, lab = load(a.inp); cc = (lab >= 251) & (lab <= 255)
    n = int(cc.sum()); vol = n * float(np.prod(vox_mm(im))) / 1000.0
    if n == 0:
        print('CC check: no CC labels'); sys.exit(3)
    i = np.where(cc); lr_axis = int(np.argmax(np.abs(im.affine[0, :3])))   # voxel axis closest to L-R
    lr = (i[lr_axis].max() - i[lr_axis].min() + 1) * float(vox_mm(im)[lr_axis])
    ok = 1.5 <= vol <= 9.0 and lr <= 20.0
    print(f'CC check: {vol:.1f} cm3, {lr:.0f} mm left-right -> {"plausible" if ok else "IMPLAUSIBLE"}')
    sys.exit(0 if ok else 3)   # 3 = implausible; any other non-zero code is a crash (the caller stops)

def cmd_ccfromatlas(a):
    # fallback: the CC (251-255) of a registered atlas aseg (fsaverage), on the subject's WM only
    im, lab = load(a.subj); _, atl = load(a.atlas); out = lab.astype(np.int32).copy()
    cc = (atl >= 251) & (atl <= 255) & np.isin(lab, [2, 41])
    out[cc] = atl[cc]
    save(im, out, a.out)
    print(f'CC from atlas: {int(cc.sum())} voxels')

def cmd_intensity(a):
    im, nu = load(a.nu); _, aseg = load(a.aseg); _, bm = load(a.bm)
    nu = nu.astype(np.float32); f = 110.0 / np.median(nu[np.isin(aseg, [2, 41])])
    t1 = np.clip(np.rint(nu * f), 0, 255)
    save(im, t1, f'{a.mri}/T1.mgz', np.uint8)
    br = np.where(bm > 0, t1, 0)
    for n in ('norm', 'brain', 'brainmask'):
        save(im, br, f'{a.mri}/{n}.mgz', np.uint8)
    print(f'WM median scaled to 110 (factor {f:.4g})')

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('parents'); p.add_argument('atlas_aparc'); p.add_argument('atlas_labels'); p.add_argument('out')
    p = sp.add_parser('transfer'); p.add_argument('subj'); p.add_argument('atlas'); p.add_argument('out'); p.add_argument('--parents')
    p = sp.add_parser('labelwm'); p.add_argument('inp'); p.add_argument('out'); p.add_argument('--dist', type=float, default=5.0); p.add_argument('--hypo-as-wm', action='store_true')
    p = sp.add_parser('lobes'); p.add_argument('subj'); p.add_argument('map'); p.add_argument('out')
    p = sp.add_parser('aseg'); p.add_argument('inp'); p.add_argument('out')
    p = sp.add_parser('hemifix'); p.add_argument('inp'); p.add_argument('out')
    p = sp.add_parser('intensity'); p.add_argument('nu'); p.add_argument('aseg'); p.add_argument('bm'); p.add_argument('mri')
    p = sp.add_parser('cccheck'); p.add_argument('inp')
    p = sp.add_parser('ccfromatlas'); p.add_argument('subj'); p.add_argument('atlas'); p.add_argument('out')
    p = sp.add_parser('ccinject'); p.add_argument('src'); p.add_argument('targets', nargs='+')
    p = sp.add_parser('tissue'); p.add_argument('post'); p.add_argument('labels'); p.add_argument('outprefix')
    a = ap.parse_args()
    dict(hemifix=cmd_hemifix, cccheck=cmd_cccheck, ccfromatlas=cmd_ccfromatlas, ccinject=cmd_ccinject, aseg=cmd_aseg, intensity=cmd_intensity, parents=cmd_parents, transfer=cmd_transfer, labelwm=cmd_labelwm, lobes=cmd_lobes, tissue=cmd_tissue)[a.cmd](a)
