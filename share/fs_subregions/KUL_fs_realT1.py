"""Helpers of KUL_fs_realT1.sh (see there). Run with a python that has numpy, scipy and nibabel.

  check    <native> <aseg> <native resliced on the aseg grid>
           exit 0 = a T1-weighted image with usable resolution, 3 = not (the reason is printed)
  ton4     <T1> <mask> <outdir>                  outdir/t1.nii.gz and bm.nii.gz for N4BiasFieldCorrection
  scale    <N4 image> <aseg> <mask> <out.mgz>     cerebral WM median -> 110, 0-255, masked
  ccfornix <mri_cc output> <ScLimbic segmentation, aseg grid> <aseg without CC> <out>
"""
import sys
import numpy as np, nibabel as nib
from scipy import ndimage as ndi

MAX_VOXEL = 1.6      # mm, largest voxel side of an image that still shows the thalamic nuclei / fornix
WM, GM, VENT = (2, 41), (3, 42), (4, 43)

def load(f):
    im = nib.load(f); return im, np.asarray(im.dataobj).squeeze()

def save(ref, a, f, dtype):
    h = ref.header.copy(); h.set_data_dtype(dtype)
    nib.save(nib.MGHImage(a.astype(dtype), ref.affine, h), f)

def check(native, aseg, resliced):
    vox = np.array(nib.load(native).header.get_zooms()[:3], float)
    if vox.max() > MAX_VOXEL:
        print(f'voxel size {"x".join(f"{v:.2f}" for v in vox)} mm: thicker than {MAX_VOXEL} mm'); return 3
    _, s = load(aseg); _, t = load(resliced); t = t.astype(np.float32)
    if not all(np.isin(s, i).any() for i in (WM, GM, VENT)):
        print('no white matter, cortex or ventricle label'); return 3
    core = ndi.binary_erosion(np.isin(s, WM))
    wm, gm = np.median(t[core]), np.median(t[np.isin(s, GM)])
    v = ndi.binary_erosion(np.isin(s, VENT)); csf = np.median(t[v if v.sum() > 50 else np.isin(s, VENT)])
    if not (wm > 1.1 * gm and gm > 1.1 * csf):
        print(f'not T1-weighted contrast (medians: WM {wm:.0f}, cortex {gm:.0f}, ventricles {csf:.0f})'); return 3
    print(f'T1-weighted, {"x".join(f"{v:.2f}" for v in vox)} mm (WM {wm:.0f} > cortex {gm:.0f} > ventricles {csf:.0f})'); return 0

def ton4(t1, mask, outdir):
    t, b = nib.load(t1), nib.load(mask)     # one affine for both: N4 refuses origins that differ by nanometres
    nib.save(nib.Nifti1Image(np.clip(t.get_fdata().squeeze(), 0, None).astype(np.float32), b.affine), outdir + '/t1.nii.gz')
    nib.save(nib.Nifti1Image((np.asarray(b.dataobj) > 0).astype(np.uint8), b.affine), outdir + '/bm.nii.gz'); return 0

def scale(n4, aseg, mask, out):
    _, x = load(n4); im, s = load(aseg); _, m = load(mask)
    f = 110.0 / np.median(x[np.isin(s, WM)])
    save(im, np.clip(np.rint(x * f), 0, 255) * (m > 0), out, np.uint8); return 0

def ccfornix(ccseg, limbic, nocc, out):
    """Corpus callosum (251-255) of mri_cc without the fornix it runs into, and ScLimbic's fornix (250).
    mri_cc grows a 5 mm slab around the midsagittal plane, so a fornix voxel inside the slab takes its whole
    left-right column with it: the fornix is projected along the left-right axis, over the slab only. mri_cc -f can
    also call part of the callosum fornix (old, thin ones), so its fornix voxels count as callosum candidates."""
    im, c = load(ccseg); _, l = load(limbic); _, a = load(nocc)
    cc, fx = (c >= 251) & (c <= 255), np.isin(l, (821, 822))
    n0 = int(cc.sum())
    if cc.any():
        own = c == 250; i = ndi.distance_transform_edt(~cc, return_distances=False, return_indices=True)
        c = c.copy(); c[own] = c[tuple(k[own] for k in i)]; cc = cc | own
    if not cc.any(): print('no corpus callosum in ' + ccseg); return 3
    if fx.sum() < 100: print(f'only {int(fx.sum())} fornix voxels in ' + limbic); return 3
    lr = int(np.argmax(np.abs(im.affine[0, :3])))
    cc_, fx_ = np.moveaxis(cc, lr, 0), np.moveaxis(fx, lr, 0)
    i = np.where(cc_.any((1, 2)))[0]; i0, i1 = max(i[0] - 1, 0), i[-1] + 2
    shadow = fx_[i0:i1].any(0)
    keep = cc_ & ~shadow[None]
    # what is left of the fornix / septum is thin and hangs off the callosum: open in the sagittal plane, keep
    # the largest piece, then give back the callosum voxels next to it
    core = ndi.binary_opening(keep, np.ones((1, 2, 2), bool))
    lab, n = ndi.label(core)
    if n == 0: print('nothing left of the corpus callosum'); return 3
    core = lab == 1 + np.argmax(np.bincount(lab.ravel())[1:])
    keep = np.moveaxis(keep & ndi.binary_dilation(core), 0, lr)
    res = a.astype(np.int32).copy()
    # fornix only where the aseg has white matter, ventricle, choroid plexus, thalamus, VentralDC, 3rd/5th
    # ventricle, hypointensity, unlabelled or CSF: never over cortex, caudate, putamen, brainstem
    ok = np.isin(a, (0, 2, 41, 4, 43, 5, 44, 10, 49, 14, 24, 28, 60, 31, 63, 72, 77, 17, 53)) | cc
    res[keep] = c[keep]; res[fx & ok] = 250
    save(im, res, out, np.int32)
    vv = float(np.prod(im.header.get_zooms()[:3]))
    nc, nf, n0 = (int(((res >= 251) & (res <= 255)).sum()), int((res == 250).sum()), n0)
    if nc * vv < 2200: print(f'WARNING: corpus callosum of {nc * vv / 1000:.2f} cm3 (adults and children here: 2.7-4.7): part of it is probably missing, check it')
    print(f'corpus callosum {nc * vv / 1000:.2f} cm3 (mri_cc: {n0 * vv / 1000:.2f}), fornix {nf * vv:.0f} mm3'); return 0

if __name__ == '__main__':
    if len(sys.argv) < 3: sys.exit(__doc__)
    sys.exit({'check': check, 'ton4': ton4, 'scale': scale, 'ccfornix': ccfornix}[sys.argv[1]](*sys.argv[2:]))
