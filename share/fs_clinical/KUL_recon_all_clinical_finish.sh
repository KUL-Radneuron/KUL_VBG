# KUL_recon_all_clinical_finish.sh -- sourced by KUL_FS_multiparc.sh (KUL_NIS) and
# KUL_VBG_multiparc.sh (KUL_VBG) after recon-all-clinical.sh. Keep both copies the same.
#
# recon-all-clinical.sh (FreeSurfer >= 7.4) writes no scripts/recon-all.done and does
# not stop when one of its later commands fails: it ends with "All done!" in
# scripts/recon-all-clinical.log either way. So this checks the outputs the
# multiparc atlases and KUL_FWT need, adds the one file it does not write that the
# atlas tools read, and only then writes scripts/recon-all-clinical.done.
#
#   nu.mgz  mri_segment_hypothalamic_subunits --s reads mri/nu.mgz. recon-all-clinical
#           has no nu.mgz; its SynthSR image (synthSR.mgz: a 1 mm MPRAGE-like image,
#           already on the norm.mgz grid) is used for it.
#
#   brainmask.mgz, brain.mgz, norm.mgz
#           recon-all-clinical writes these from SynthSurf, which models the cerebrum
#           only: they cover ~10% of the brainstem and ~7% of the cerebellum, and none
#           of the 4th ventricle. KUL_FWT tracks inside brainmask (CST, ML, DRT, CPCT,
#           cerebellar bundles would be clipped at the midbrain), and segment_subregions
#           brainstem/thalamus read norm.mgz (a test subject's brainstem segmentation
#           came out at 10 cm3, Dice 0.18 with the aseg brainstem).
#           KUL_recon_all_clinical_fullbrain completes them: whole-brain mask = aseg
#           (minus the extra-cerebral CSF, label 24) dilated 2 voxels, holes filled,
#           plus the original mask; inside it, voxels the original left empty take
#           synthSR.norm.mgz (WM = 110, the same scale as norm.mgz). The originals are
#           kept as *.cerebrum.mgz; brainmask.cerebrum.mgz marks a subject as done (KUL_FWT,
#           KUL_VBG and KUL_clinical_fmridti check it), so it is written last, by renaming
#           brainmask.cerebrum.tmp.mgz once everything else succeeded. An interrupted run
#           restarts from the kept originals (the *.cerebrum*.mgz), never from a half-patched
#           image, and every image is written to a temporary name first. When it patches
#           a subject that already has brainstem/thalamus subsegmentations, those were
#           made on the clipped norm.mgz and are removed so the next multiparc run
#           remakes them.
#
# recon-all.done is not written on purpose: it would tell recon-all (and anyone
# reading the folder) that a classic recon-all ran here.

KUL_recon_all_clinical_fullbrain() {
    local _sd="$1" _m="$1/mri" _py
    [[ -f "${_m}/brainmask.cerebrum.mgz" ]] && return 0
    for _f in aseg.mgz synthSR.norm.mgz brainmask.mgz brain.mgz norm.mgz; do
        [[ -s "${_m}/${_f}" ]] || { echo "ERROR: ${_m}/${_f} missing, cannot complete the recon-all-clinical brain mask" >&2; return 1; }
    done
    # fspython has numpy, scipy and nibabel; a conda python3 on PATH may not (KUL_dicom)
    for _py in "$(command -v fspython 2>/dev/null)" "${FREESURFER_HOME:+${FREESURFER_HOME}/bin/fspython}" \
               "${KUL_PYTHON:-}" "$(command -v python3 2>/dev/null)"; do
        [[ -n "${_py}" && -x "${_py}" ]] && "${_py}" -c "import numpy, scipy, nibabel" >/dev/null 2>&1 && break
        _py=""
    done
    [[ -n "${_py}" ]] || { echo "ERROR: no python with numpy, scipy and nibabel (fspython, \$KUL_PYTHON, python3)" >&2; return 1; }
    "${_py}" - "${_m}" <<'PYEOF' || { echo "ERROR: completing the recon-all-clinical brain mask failed (${_m})" >&2; return 1; }
import sys, os, numpy as np, nibabel as nib
from scipy import ndimage as ndi
m = sys.argv[1]
P = lambda f: os.path.join(m, f)
ld = lambda f: nib.load(P(f))
def save(img, f):    # write to a temporary name, then rename: never a half-written image
    t = P(f[:-4] + '.part.mgz'); nib.save(img, t); os.replace(t, P(f))
# the kept original of each image (a previous interrupted run may already have patched the image)
keep = {'brainmask': 'brainmask.cerebrum.tmp.mgz', 'brain': 'brain.cerebrum.mgz', 'norm': 'norm.cerebrum.mgz'}
for name, k in keep.items():
    if not os.path.exists(P(k)):
        img = ld(name + '.mgz'); save(nib.MGHImage(np.asanyarray(img.dataobj), img.affine, img.header), k)
aseg = np.asarray(ld('aseg.mgz').dataobj)
srn = np.asarray(ld('synthSR.norm.mgz').dataobj).astype(np.float32)
bm0 = np.asarray(ld(keep['brainmask']).dataobj) > 0
full = ndi.binary_fill_holes(ndi.binary_dilation((aseg > 0) & (aseg != 24), iterations=2)) | bm0
for name, k in keep.items():
    img = ld(k); a = np.asarray(img.dataobj)
    out = np.where(a > 0, a.astype(np.float32), srn) * full
    if np.issubdtype(a.dtype, np.integer):
        out = np.clip(np.rint(out), np.iinfo(a.dtype).min, np.iinfo(a.dtype).max)
    save(nib.MGHImage(out.astype(a.dtype), img.affine, img.header), name + '.mgz')
bs, cb = aseg == 16, np.isin(aseg, [7, 8, 46, 47])
print(f'brainmask completed: brainstem {bm0[bs].mean():.2f} -> {full[bs].mean():.2f}, '
      f'cerebellum {bm0[cb].mean():.2f} -> {full[cb].mean():.2f} covered')
PYEOF
    # NIfTI copies of the clipped images (KUL_FWT converts brain/brainmask.mgz next to them)
    rm -f "${_m}/brain.nii.gz" "${_m}/brainmask.nii.gz"
    # subsegmentations made on the clipped norm.mgz: remake them
    local _stale=( "${_m}"/brainstemSsLabels* "${_m}"/ThalamicNuclei* )
    if [[ -e "${_stale[0]}" || -e "${_stale[1]}" ]]; then
        rm -f "${_m}"/brainstemSsLabels* "${_m}"/ThalamicNuclei* \
              "${_sd}/scripts/brainstem_subregions.done" "${_sd}/scripts/thalamic_nuclei.done"
        echo "removed the brainstem/thalamus subsegmentations made on the clipped norm.mgz; the next multiparc run remakes them"
    fi
    # last: the done marker
    mv -f "${_m}/brainmask.cerebrum.tmp.mgz" "${_m}/brainmask.cerebrum.mgz" || return 1
    echo "brainmask/brain/norm.mgz completed to the whole brain (KUL_recon_all_clinical_fullbrain; originals: *.cerebrum.mgz)" \
        >> "${_sd}/scripts/recon-all-clinical.log"
}

KUL_recon_all_clinical_finish() {
    local _sd="$1" _f _missing=()
    local _log="${_sd}/scripts/recon-all-clinical.log"

    if ! grep -q "^All done!" "${_log}" 2>/dev/null; then
        echo "ERROR: ${_log} does not end with 'All done!': recon-all-clinical stopped early" >&2
        return 1
    fi

    for _f in mri/aseg.mgz mri/aparc+aseg.mgz mri/aparc.a2009s+aseg.mgz mri/wmparc.mgz \
              mri/ribbon.mgz mri/norm.mgz mri/brainmask.mgz mri/synthSR.mgz \
              surf/lh.white surf/rh.white surf/lh.pial surf/rh.pial \
              surf/lh.sphere.reg surf/rh.sphere.reg \
              label/lh.cortex.label label/rh.cortex.label \
              label/lh.aparc.annot label/rh.aparc.annot; do
        [[ -s "${_sd}/${_f}" ]] || _missing+=("${_f}")
    done
    if [[ ${#_missing[@]} -gt 0 ]]; then
        echo "ERROR: recon-all-clinical said 'All done!' but these outputs are missing or empty in ${_sd}:" >&2
        printf '         %s\n' "${_missing[@]}" >&2
        echo "       (a step failed without stopping the script; see ${_log})" >&2
        return 1
    fi

    if [[ ! -f "${_sd}/mri/nu.mgz" ]]; then
        cp "${_sd}/mri/synthSR.mgz" "${_sd}/mri/nu.mgz" || return 1
        echo "nu.mgz: copy of synthSR.mgz (KUL_recon_all_clinical_finish.sh; recon-all-clinical writes no nu.mgz)" \
            >> "${_sd}/scripts/recon-all-clinical.log"
    fi

    KUL_recon_all_clinical_fullbrain "${_sd}" || return 1

    touch "${_sd}/scripts/recon-all-clinical.done"
    return 0
}
