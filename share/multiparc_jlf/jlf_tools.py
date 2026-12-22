"""Helpers of the -E JLF-volume engine (KUL_multiparc_jlf.sh, KUL_jlf_build_library.sh). numpy, scipy, nibabel.

  build     <fs_dir> <subject> <atlas dir>      one library atlas from a finished FreeSurfer + multiparc subject
  headmask  <out mask> <out wm> <n> <mask1..n> <wm1..n> [wm prob]   majority vote of propagated brain masks / WM
  widen     <mask> <lesion|none> <voxels> <out> a brain mask (HD-BET) widened as the library masks are, lesion added
  wmseg     <image> <mask> <out>                certain white matter from the intensities in <mask> (when no atlas heads)
  outmask   <brain> <bet|none> <lesion|none> <aparc+aseg> <out>  the brain for the outputs: the brain-extraction mask
            (not widened), the lesion and every label but CSF, holes filled; <brain> masked by it
  scale     <image> <wm> <mask|none> <out>      median over <wm> -> 110, 0-255
  rank      <target brain> <target mask> <out.tsv> <warped atlas>...   similarity ranking (best first)
  crop      <image> <mask> <margin> <out>       crop to the box of <mask>
  finish    <work dir> <ids.txt> <mri dir> <subject> <orig.mgz>        all label maps from the fusion
  dice      <a> <b>                             Dice per label (stdout, tsv)
"""
import os, sys
import numpy as np, nibabel as nib
from scipy import ndimage as ndi

LR = {2: 41, 3: 42, 4: 43, 5: 44, 7: 46, 8: 47, 10: 49, 11: 50, 12: 51, 13: 52, 17: 53, 18: 54, 26: 58, 28: 60, 30: 62, 31: 63}
CC = (251, 252, 253, 254, 255)
FORNIX = 250
# library name -> (file in the subject's mri/, how it is voted)
#   cortex  : voters must have the same tissue class as the fused aparc+aseg (cortex L/R, each aseg label)
#   path    : Lausanne: as cortex, and the same DK region; one atlas gives all five scales of a voxel, so that they nest
#   wm      : as cortex, white matter included (lobes)
#   derived : wmparc: not voted, made from the fused aparc+aseg with FreeSurfer's rule (nearest cortical region)
#   free    : every atlas votes (subregions)
MAPS = {
    'a2009s': ('aparc.a2009s+aseg.mgz', 'cortex'), 'HCPMMP1': ('HCPMMP1+aseg.mgz', 'cortex'),
    **{f'lausanne{i}': (f'lausanne2018.scale{i}+aseg.mgz', 'path') for i in range(1, 6)},
    'wmparc': ('wmparc.mgz', 'derived'), 'lobes': ('{s}_lobes.mgz', 'wm'),
    'thalamus': ('ThalamicNuclei.FSvoxelSpace.mgz', 'free'), 'brainstem': ('brainstemSsLabels.FSvoxelSpace.mgz', 'free'),
    'hippoamyg_lh': ('lh.hippoAmygLabels.FSvoxelSpace.mgz', 'free'), 'hippoamyg_rh': ('rh.hippoAmygLabels.FSvoxelSpace.mgz', 'free'),
    'hypothalamus': ('hypothalamic_subunits_seg.v1.mgz', 'free'),
}
WITH_CC = ('a2009s', 'HCPMMP1', 'lobes')      # FreeSurfer's versions of these carry 251-255 too

def load(f):
    im = nib.load(f); return im, np.asarray(im.dataobj).squeeze()
def lab(f):
    im, a = load(f); return im, np.rint(a).astype(np.int32)
def save(a, affine, f, dtype):
    if f.endswith('.mgz'):
        im = nib.MGHImage(a.astype(dtype), affine); im.header.set_data_dtype(dtype)
    else:
        im = nib.Nifti1Image(a.astype(dtype), affine); im.set_qform(affine, 1); im.set_sform(affine, 1)
    t = os.path.join(os.path.dirname(f), '.part.' + os.path.basename(f)); nib.save(im, t); os.replace(t, f)
def box(m, margin):
    i = np.where(m); return tuple(slice(max(0, x.min() - margin), min(n, x.max() + margin + 1)) for x, n in zip(i, m.shape))
def shifted(aff, sl):
    a = aff.copy(); a[:3, 3] = (aff @ np.array([s.start for s in sl] + [1.0]))[:3]; return a
def nearest(a, src, tgt):
    """label of the nearest src voxel for each tgt voxel (in place); searched in a box, so that small targets are fast"""
    if tgt.any() and src.any():
        for local, sl in ((True, box(tgt, 12)), (False, box(tgt | src, 1))):
            s, t = src[sl], tgt[sl]
            if not s.any(): continue
            d, idx = ndi.distance_transform_edt(~s, return_indices=True)
            if local and d[t].max() > 12: continue       # a nearer one may lie outside this box
            sub = a[sl]; sub[t] = sub[tuple(i[t] for i in idx)]; return

# ---------------------------------------------------------------- library
def build(fs, s, out):
    m = f'{fs}/{s}/mri/'; os.makedirs(out, exist_ok=True)
    ref, ap = lab(m + 'aparc+aseg.mgz')
    t1 = next((f for f in ('realT1.norm.mgz', 'norm.mgz') if os.path.exists(m + f)), None)
    if t1 == 'norm.mgz' and os.path.exists(m + 'synthSR.mgz'):
        sys.exit(f'{s}: no realT1.norm.mgz, and the norm.mgz of a recon-all-clinical subject has no T1 contrast')
    _, t = load(m + t1); _, fx = lab(m + s + '_Fx_aseg.mgz'); _, nocc = lab(m + 'aseg.auto_noCCseg.mgz')
    for n, (f, _) in MAPS.items():
        if not os.path.exists(m + f.format(s=s)): sys.exit(f'{s}: {f.format(s=s)} missing')
    aff = ref.affine
    side = np.where(np.isin(nocc, list(LR.values())), 2, 1)
    def fill_cc(a, wm):      # take FreeSurfer's corpus callosum out: what was there before it, else white matter
        old = np.isin(a, CC); a = a.copy()
        a[old] = np.where(np.isin(nocc[old], (4, 43, 5, 44, 14, 31, 63, 10, 49, 28, 60)), nocc[old], np.where(side[old] == 2, wm[1], wm[0]))
        return a
    full = fill_cc(ap, (2, 41)); cc = np.isin(fx, CC); full[cc] = fx[cc]
    if cc.sum() < 500: sys.exit(f'{s}: corpus callosum of {int(cc.sum())} voxels')
    withfx = full.copy(); withfx[fx == FORNIX] = FORNIX
    brain = ndi.binary_fill_holes(ndi.binary_dilation((ap > 0) & (ap != 24), iterations=2))
    bs = brain[np.isin(ap, (16, 7, 8, 46, 47))].mean()
    if bs < .99: sys.exit(f'{s}: brain mask covers only {bs:.2f} of brainstem and cerebellum')
    sl = box(brain, 10); a2 = shifted(aff, sl); w = lambda a, n, d: save(a[sl], a2, f'{out}/{n}.nii.gz', d)
    w(t * brain, 'T1', np.float32); w(brain, 'mask', np.uint8)
    w(full, 'aparc+aseg', np.uint16); w(withfx, 'aparc+aseg+fx', np.uint16)
    w(np.isin(nocc, (2, 41)), 'wm', np.uint8)
    for n, (f, _) in MAPS.items():
        _, a = lab(m + f.format(s=s))
        if n in WITH_CC: a = fill_cc(a, (5001, 5002) if n in ('wmparc', 'lobes') else (2, 41))
        w(a, n, np.uint16)
    # whole head, for brain extraction of new subjects
    h = f'{m}native.mgz' if os.path.exists(m + 'native.mgz') else f'{m}orig.mgz'
    from nibabel.processing import resample_from_to
    him = nib.as_closest_canonical(nib.load(h)); him = nib.Nifti1Image(np.asarray(him.dataobj).squeeze().astype(np.float32), him.affine)
    r = resample_from_to(him, (ap.shape, aff), order=1); x = np.clip(np.asarray(r.dataobj), 0, None)
    x = x * 110 / np.median(x[np.isin(nocc, (2, 41))])
    save(np.clip(x, 0, 400), aff, f'{out}/head.nii.gz', np.float32); save(brain, aff, f'{out}/headmask.nii.gz', np.uint8)
    save(np.isin(nocc, (2, 41)), aff, f'{out}/headwm.nii.gz', np.uint8)
    v = lambda i: np.isin(withfx, i).sum() / 1000
    print(f'{s}\tT1={t1}\tbrain={brain.sum()/1000:.0f}cm3\tCC={v(CC):.2f}\tfornix={v([FORNIX]):.2f}\tthal={v([10]):.2f}/{v([49]):.2f}'
          f'\tventricles={v([4, 43]):.1f}\tDK={len([i for i in np.unique(ap) if 1000 < i < 2100 and i % 1000])}')

# ---------------------------------------------------------------- target
def headmask(mo, wo, n, *f):
    n = int(n); im = nib.load(f[0]); p = np.mean([np.asarray(nib.load(x).dataobj) for x in f[:n]], 0)
    q = np.mean([np.asarray(nib.load(x).dataobj) for x in f[n:2 * n]], 0)
    m = p >= .5; l, k = ndi.label(ndi.binary_opening(m, iterations=2))
    if k == 0: sys.exit('brain extraction found no brain')
    core = l == 1 + np.argmax(np.bincount(l.ravel())[1:])
    m = ndi.binary_fill_holes(m & ndi.binary_dilation(core, iterations=3))
    wm = ndi.binary_erosion((q > .9) & m)
    save(m, im.affine, mo, np.uint8); save(wm, im.affine, wo, np.uint8)
    v = abs(np.linalg.det(im.affine[:3, :3])); print(f'brain {m.sum() * v / 1000:.0f} cm3, certain white matter {wm.sum() * v / 1000:.0f} cm3, atlas agreement {(p[m] > .9).mean():.2f}')
    if not 700 < m.sum() * v / 1000 < 2300 or wm.sum() < 5000: sys.exit('implausible brain mask')

def widen(m, lesion, n, out):
    im, x = load(m); b = x > 0; l, k = ndi.label(b)
    if k == 0: sys.exit('the brain mask is empty')
    b = l == 1 + np.argmax(np.bincount(l.ravel())[1:])
    b = ndi.binary_fill_holes(ndi.binary_dilation(b, iterations=int(n)))
    if os.path.exists(lesion): b |= ndi.binary_dilation(load(lesion)[1] > 0, iterations=int(n))
    save(b, im.affine, out, np.uint8); v = abs(np.linalg.det(im.affine[:3, :3])) * b.sum() / 1000; print(f'brain mask {v:.0f} cm3')
    if not 700 < v < 2300: sys.exit('implausible brain mask')

def outmask(brain, bet, lesion, ap, out):
    im, t = load(brain); a = lab(ap)[1]
    if a.shape != t.shape: sys.exit('outmask: the labels are not on the grid of the brain image')
    m = (a > 0) & (a != 24)
    if os.path.exists(bet):
        b = load(bet)[1] > 0
        if b.shape != t.shape: sys.exit('outmask: the brain-extraction mask is not on the grid of the brain image')
        m |= b
    else: m = ndi.binary_closing(a > 0, iterations=2) | m
    if os.path.exists(lesion): m |= load(lesion)[1] > 0
    l, k = ndi.label(m); m = ndi.binary_fill_holes(l == 1 + np.argmax(np.bincount(l.ravel())[1:])) | (a > 0) & (a != 24)
    save(t * m, im.affine, out, np.float32); print(f'output brain mask {m.sum() * abs(np.linalg.det(im.affine[:3, :3])) / 1000:.0f} cm3')

def wmseg(i, mask, out):
    """three intensity classes in the brain (1-D k-means); white matter = the brightest, eroded once, largest part"""
    im, x = load(i); m = load(mask)[1] > 0; v = x[m].astype(np.float64); c = np.percentile(v, [20, 55, 90])
    for _ in range(50):
        k = np.argmin(np.abs(v[:, None] - c[None]), 1); c2 = np.array([np.median(v[k == j]) if (k == j).any() else c[j] for j in range(3)])
        if np.allclose(c2, c): break
        c = c2
    wm = ndi.binary_erosion(m & (x > (c[1] + c[2]) / 2)); l, n = ndi.label(wm)
    if n: wm = l == 1 + np.argmax(np.bincount(l.ravel())[1:])
    save(wm, im.affine, out, np.uint8); vv = abs(np.linalg.det(im.affine[:3, :3])) * wm.sum() / 1000
    print(f'white matter {vv:.0f} cm3 (class medians {c[0]:.0f} / {c[1]:.0f} / {c[2]:.0f})')
    if vv < 100: sys.exit('implausible white matter')

def ribbon(ap, t, mask, keep):
    """The fused cortex can be off by a voxel at its inner and outer border. Each voxel next to the cortex is re-decided
    between outside/CSF, cortex and white matter: a Gaussian model of the class's intensities times the smoothed fused classes
    (sigma 1 voxel); a voxel can only take a class that the fusion has within one voxel. New cortex takes the nearest cortical
    label, cortex that becomes white matter the nearest white matter label. Voxels outside <keep> do not change."""
    ctx = (ap >= 1000) & (ap < 3000); co = np.where(ctx, 1, np.where(np.isin(ap, (2, 41, 77) + CC), 2, np.where(np.isin(ap, (0, 24)), 0, 3)))
    co[~mask] = 3; lp = []
    for c in range(3):
        v = t[(co == c) & mask]; mu = np.median(v); sd = max(1.4826 * np.median(np.abs(v - mu)), 1e-3)
        l = -.5 * ((t - mu) / sd) ** 2 - np.log(sd)
        if c == 0: l = np.where(t < mu, -np.log(sd), l)              # darker than CSF: as likely as CSF
        if c == 2: l = np.where(t > mu, -np.log(sd), l)              # brighter than white matter: as likely as white matter
        l = l + np.log(ndi.gaussian_filter((co == c).astype(np.float32), 1) + 1e-3)
        lp.append(np.where(ndi.binary_dilation(co == c, np.ones((3, 3, 3))), l, -np.inf))
    c2 = np.argmax(lp, 0); free = (co < 3) & mask & keep & (ap != 77); c2 = np.where(free, c2, co)
    out = ap.copy(); stay = ctx & (c2 == 1); new = (c2 == 1) & ~ctx; gone = ctx & (c2 != 1)
    nearest(out, stay, new); out[gone & (c2 == 0)] = 0
    g2 = gone & (c2 == 2); nearest(out, np.isin(ap, (2, 41)), g2)
    print(f'cortical ribbon: {new.sum()} voxels became cortex, {gone.sum()} left it ({ctx.sum()} -> {(stay | new).sum()})')
    return out

def scale(i, wm, mask, out):
    im, x = load(i); _, w = load(wm); x = np.clip(x.astype(np.float32) * 110 / np.median(x[w > 0]), 0, 255)
    if mask != 'none': x = x * (load(mask)[1] > 0)
    save(x, im.affine, out, np.float32)

def crop(i, mask, margin, out):
    im, x = load(i); _, m = load(mask); sl = box(m > 0, int(margin)); save(x[sl], shifted(im.affine, sl), out, x.dtype if x.dtype.kind == 'f' else np.uint16)

def rank(t, mask, out, *files):
    _, x = load(t); _, m = load(mask); m = m > 0
    # local similarity: correlation of the images after removing the 8 mm smooth part, so that bias and contrast do not count
    def hp(a): g = ndi.gaussian_filter(a.astype(np.float32), 1); return (g - ndi.gaussian_filter(g, 5))[m]
    xh = hp(x); r = sorted(((np.corrcoef(xh, hp(load(f)[1]))[0, 1], f) for f in files), reverse=True)
    with open(out, 'w') as fh:
        for c, f in r: fh.write(f'{os.path.basename(os.path.dirname(f))}\t{c:.4f}\n')

def tissue(a):
    """tissue class of aparc+aseg: cortex 3/42 by hemisphere, white matter 2/41 incl. corpus callosum, fornix, hypointensities"""
    c = a.copy(); c[(a >= 1000) & (a < 2000)] = 3; c[(a >= 2000) & (a < 3000)] = 42
    return c
def wmclass(c):
    c = c.copy(); c[np.isin(c, (2, 41, 77, FORNIX) + CC)] = 2; return c

def vote(weights, labels, ok=None):
    """weighted vote over atlases: weights (K, N), labels (K, N), ok (K, N) voters. Label 0 may win."""
    K, n = labels.shape; w = weights if ok is None else np.where(ok, weights, 0)
    best = np.zeros(n, np.int32); bw = np.zeros(n, np.float32)
    for k in range(K):
        s = np.where(labels == labels[k], w, 0).sum(0); s[w[k] == 0] = 0
        u = s > bw; best[u] = labels[k][u]; bw[u] = s[u]
    return best, bw

def path_vote(weights, maps, ok):
    """one atlas per voxel for several nested maps: the one whose labels have the most support, summed over the maps.
    weights (K, N), maps: list of (K, N), ok (K, N) voters. Returns the labels of each map and where there was a voter."""
    w = np.where(ok, weights, 0); score = np.zeros(w.shape, np.float32)
    for L in maps:
        for k in range(len(w)): score[k] += np.where(L == L[k], w, 0).sum(0)
    score[~ok] = -1; k = score.argmax(0)[None]
    return [np.take_along_axis(L, k, 0)[0] for L in maps], ok.any(0)

def wmparc(ap, vox, dmax=5.5):
    """FreeSurfer's white matter parcellation from aparc+aseg: the nearest cortical region within dmax mm, else 5001/5002"""
    out = ap.copy()
    for wm, h, deep in ((2, 1000, 5001), (41, 2000, 5002)):
        ctx = (ap > h) & (ap < h + 1000); w = ap == wm
        if not ctx.any() or not w.any(): continue
        sl = box(ctx | w, 1); d, idx = ndi.distance_transform_edt(~ctx[sl], sampling=vox, return_indices=True)
        t = w[sl]; sub = out[sl]; sub[t] = np.where(d[t] <= dmax, ap[sl][tuple(i[t] for i in idx)] + 2000, deep)
    return out

def finish(W, idsf, M, s, orig):
    ids = open(idsf).read().split(); o = nib.load(orig); fim, fused = lab(W + '/fused.nii.gz'); sh = fused.shape
    _, mask = load(W + '/mask_c.nii.gz'); mask = mask > 0
    get = lambda n: np.stack([lab(f'{W}/{i}/{n}.nii.gz')[1][mask] for i in ids])
    wt = np.stack([np.clip(load(f'{W}/weight{k:02d}.nii.gz')[1], 0, None)[mask] for k in range(1, len(ids) + 1)]).astype(np.float32)
    wt += 1e-4 * (wt.max() or 1)                       # every atlas keeps a small vote: no voxel without voters
    off = np.rint(np.linalg.inv(o.affine) @ fim.affine[:, 3])[:3].astype(int); sl = tuple(slice(a, a + b) for a, b in zip(off, sh))
    hdr_aff = o.affine
    def put(a, f, dt=np.int32):
        x = np.zeros(o.shape[:3], a.dtype); x[sl] = a; save(x, hdr_aff, f'{M}/{f}', dt); return x
    def vol(v): x = np.zeros(sh, np.int32); x[mask] = v; return x

    # 1. aparc+aseg, with and without the fornix
    F = fused * mask; apl = get('aparc+aseg'); fx = F == FORNIX
    # antsJointFusion numbers the weight images from the last -g to the first. Checked here, as another ANTs version may
    # differ: in the right order the weighted vote resembles the fused labels most.
    q = np.arange(0, mask.sum(), 7); agree = [(vote(x[:, q], apl[:, q])[0] == F[mask][q]).mean() for x in (wt[::-1], wt)]
    if agree[0] >= agree[1]: wt = wt[::-1]
    print(f'atlas weights: {"last" if agree[0] >= agree[1] else "first"} atlas first (agreement with the fusion {max(agree):.3f}, other order {min(agree):.3f})')
    if fx.any(): b, _ = vote(wt[:, fx[mask]], apl[:, fx[mask]]); F_ = F.copy(); F_[fx] = b
    else: F_ = F
    hole = mask & (F_ == 0) & ndi.binary_fill_holes(F_ > 0); nearest(F_, F_ > 0, hole)
    ap = islands(F_)
    if os.environ.get('KUL_JLF_RIBBON', '1') == '1':
        keep = load(W + '/notlesion_c.nii.gz')[1] > 0 if os.path.exists(W + '/notlesion_c.nii.gz') else np.ones(sh, bool)
        ap = ribbon(ap, load(W + '/brain_c.nii.gz')[1].astype(np.float32), mask, keep)
    put(ap, 'aparc+aseg.mgz'); aseg = tissue(ap); put(aseg, 'aseg.mgz')
    cc = np.isin(ap, CC); nocc = aseg.copy(); nearest(nocc, np.isin(aseg, (2, 41)), cc)
    for f in ('aseg.auto_noCCseg.mgz',): put(nocc, f)
    for f in ('aseg.auto.mgz', 'aseg.presurf.mgz'): put(aseg, f)
    fxa = aseg.copy(); fxa[fx] = FORNIX; put(fxa, f'{s}_Fx_aseg.mgz')
    T = tissue(ap)[mask]; apm = ap[mask]; Tk = tissue(apl); inm = apm > 0

    # 2. the other whole-brain maps: the atlases that agree with the fused tissue class (and DK region) vote
    names = [n for n, (f, how) in MAPS.items() if how == 'path']; Ls = [get(n) for n in names]; ctx = (apm >= 1000) & (apm < 3000)
    # in the cortex an atlas without a label at some scale does not vote (its ribbon differs by a voxel there)
    ok = (apl == apm) & ~(ctx & np.any([L == 0 for L in Ls], 0)); V, has = path_vote(wt, Ls, ok); miss = vol(inm & ~has) > 0
    for n, v in zip(names, V):
        x = vol(np.where(has, v, 0))                   # the same voxels are filled at every scale, from the same neighbours
        for i in np.unique(ap[miss]): nearest(x, (ap == i) & ~miss, miss & (ap == i))
        put(x, MAPS[n][0])
    del Ls, V
    put(wmparc(ap, nib.affines.voxel_sizes(fim.affine)), MAPS['wmparc'][0])
    for n, (f, how) in MAPS.items():
        if how in ('path', 'derived'): continue
        L = get(n)
        if how == 'free':
            v, _ = vote(wt, L); x = vol(v)
            put(x, f)
            continue
        if how == 'wm': ok = wmclass(Tk) == wmclass(T); same = ((apm >= 1000) & (apm < 3000)); ok = np.where(same, apl == apm, ok)
        else: ok = Tk == T
        v, bw = vote(wt, L, ok); x = vol(v); ctx = (ap >= 1000) & (ap < 3000)
        # no voter, or a cortex voxel voted 'nothing' (the maps' cortex ribbons differ by a voxel): the nearest labelled voxel
        # of the same DK region / tissue class. Outside the cortex 0 is a valid label: white matter is 0 in Lausanne.
        miss = vol(inm & ((bw == 0) | ((v == 0) & ctx[mask]))) > 0
        if miss.any():
            key = ap if how == 'wm' else tissue(ap)
            for i in np.unique(key[miss]): nearest(x, (key == i) & ~miss, miss & (key == i))
        if n in WITH_CC: x[cc] = ap[cc]
        put(x, f.format(s=s))

    # 3. tissue probabilities (GM / WM / CSF) = the share of the votes
    for n, i in (('gm', (3, 42, 8, 47, 10, 49, 11, 50, 12, 51, 13, 52, 17, 53, 18, 54, 26, 58, 28, 60)), ('wm', (2, 41, 7, 46, 16, 77) + CC),
                 ('csf', (4, 5, 43, 44, 14, 15, 24, 31, 63))):
        p = np.zeros(sh, np.float32); p[mask] = (wt * np.isin(Tk, i)).sum(0) / wt.sum(0)
        x = np.zeros(o.shape[:3], np.float32); x[sl] = p; save(x, hdr_aff, f'{M}/tissue_{n}.nii.gz', np.float32)
    v = lambda i: np.isin(ap, i).sum() / 1000
    print(f'aparc+aseg: thalamus {v([10]):.2f}/{v([49]):.2f}, CC {v(CC):.2f}, fornix {fx.sum() / 1000:.2f}, brainstem {v([16]):.1f} cm3')

def islands(a, frac=.02):
    """Fused labels can leave specks away from their structure: in each label, components under 20 voxels and under 2% of
    the label go to the surrounding labels."""
    a = a.copy(); bad = np.zeros(a.shape, bool); st = np.ones((3, 3, 3))
    objs = ndi.find_objects(a)
    for i, sl in enumerate(objs, 1):
        if sl is None or i in (77, 24, 80, 85, 72, 30, 62): continue
        l, n = ndi.label(a[sl] == i, st)
        if n > 1: c = np.bincount(l.ravel()); c[0] = 0; small = (c < 20) & (c < frac * c.sum()); bad[sl] |= small[l] & (l > 0)
    nearest(a, (a > 0) & ~bad, bad); return a

def dice(a, b):
    _, x = lab(a); _, y = lab(b); n = int(max(x.max(), y.max())) + 1
    cx, cy, co = np.bincount(x.ravel(), minlength=n), np.bincount(y.ravel(), minlength=n), np.bincount(x[x == y].ravel(), minlength=n)
    for i in np.where(cx + cy)[0]: print(f'{i}\t{2 * co[i] / (cx[i] + cy[i]):.4f}\t{cx[i]}\t{cy[i]}')

if __name__ == '__main__':
    if len(sys.argv) < 3: sys.exit(__doc__)
    {f.__name__: f for f in (build, headmask, widen, wmseg, outmask, scale, rank, crop, finish, dice)}[sys.argv[1]](*sys.argv[2:])
