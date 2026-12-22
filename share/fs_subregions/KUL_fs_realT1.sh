# KUL_fs_realT1.sh -- sourced by KUL_FS_multiparc.sh (KUL_NIS), KUL_VBG_multiparc.sh, KUL_VBG.sh (KUL_VBG) and
# KUL_FWT_make_VOIs.sh (KUL_FWT). Keep the copies of share/fs_subregions/ in the three repositories the same.
#
# Why: recon-all-clinical repaints norm.mgz and brain.mgz for its surface tools: thalamus, ventricles and white
# matter all get the value 110. Tools that read norm.mgz for contrast then see none:
#   - mri_cc finds a corpus callosum of 10-60% of its real size and puts the fornix in the wrong place
#   - segment_subregions (thalamus, brainstem, hippo-amygdala) loses the thalamic nuclei and the midbrain
# These functions give them the subject's own T1 instead (N4, cerebral WM median 110 = norm.mgz's scale), kept as
# mri/realT1.norm.mgz. norm.mgz itself is not changed: the surface tools need it as it is.
#
#   KUL_fs_realT1_norm  <subjects_dir> <subject> [threads]
#       Makes mri/realT1.norm.mgz from mri/native.mgz (recon-all-clinical's copy of the input). Returns 0 = made or
#       present, 3 = not applicable: not a recon-all-clinical subject (its norm.mgz is fine), or the input is not a
#       T1 with usable resolution (contrast check on the aseg, voxels <= 1.6 mm); then the callers use the images
#       they used before. 1 = error.
#   KUL_fs_segment_subregions <thalamus|brainstem|hippo-amygdala> <subjects_dir> <subject> [threads]
#       segment_subregions --cross, on realT1.norm.mgz when it can be made. The image used is recorded in
#       scripts/subregions_<structure>.input.
#   KUL_fs_cc_fornix <subjects_dir> <subject> [threads] [file in mri/ with the corpus callosum, instead of mri_cc]
#       Writes mri/<subject>_Fx_aseg.mgz (aseg + corpus callosum 251-255 + fornix 250). Corpus callosum: mri_cc on
#       synthSR.norm.mgz (as recon-all-clinical itself does; on the real T1 it lost a third of one of 20 callosa),
#       else norm.mgz. Fornix: mri_sclimbic_seg (Greve et al. 2021) on the
#       T1, because mri_cc -f often finds no fornix or only its columns. Without mri_sclimbic_seg, or if it
#       finds nothing, mri_cc -f's fornix is used, with a warning. Marker: scripts/cc_fornix.done.
#
# All outputs are written to a temporary name and renamed.

# only functions here: run directly, it prints the text above
if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then sed -n '1,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 0; fi

_kul_rt1_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

_kul_rt1_python() {
    local p
    for p in "${kul_py:-}" "${KUL_PYTHON:-}" "${FREESURFER_HOME:+${FREESURFER_HOME}/bin/fspython}" "$(command -v python3 2>/dev/null)"; do
        [[ -n "$p" && -x "$p" ]] && "$p" -c "import numpy, scipy, nibabel" >/dev/null 2>&1 && { echo "$p"; return 0; }
    done
    echo "ERROR: no python with numpy, scipy and nibabel (\$KUL_PYTHON, fspython, python3)" >&2; return 1
}

KUL_fs_realT1_norm() {
    local sd="$1" s="$2" nt="${3:-4}" m="$1/$2/mri" py w rc=0
    [[ -s "$m/realT1.norm.mgz" ]] && return 0
    [[ -s "$m/native.mgz" && -s "$m/synthSR.norm.mgz" ]] || return 3
    py=$(_kul_rt1_python) || return 1
    w=$(mktemp -d /tmp/kul_rt1.XXXXXX) || return 1
    # (steps chained with &&: 'set -e' is off in a command whose status is tested)
    mri_vol2vol --mov "$m/native.mgz" --targ "$m/aseg.mgz" --regheader --cubic --o "$w/t1.mgz" || rc=1
    [[ $rc -eq 0 ]] && { "$py" "${_kul_rt1_dir}/KUL_fs_realT1.py" check "$m/native.mgz" "$m/aseg.mgz" "$w/t1.mgz" || rc=$?; }
    if [[ $rc -eq 0 ]]; then
        "$py" "${_kul_rt1_dir}/KUL_fs_realT1.py" ton4 "$w/t1.mgz" "$m/brainmask.mgz" "$w" \
            && ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="$nt" N4BiasFieldCorrection -d 3 -i "$w/t1.nii.gz" -x "$w/bm.nii.gz" \
                   -s 3 -c "[50x50x50x50,1e-7]" -b "[200]" -o "$w/n4.nii.gz" \
            && "$py" "${_kul_rt1_dir}/KUL_fs_realT1.py" scale "$w/n4.nii.gz" "$m/aseg.mgz" "$m/brainmask.mgz" "$m/realT1.norm.part.mgz" \
            && mv -f "$m/realT1.norm.part.mgz" "$m/realT1.norm.mgz" || rc=1
    fi
    rm -rf "${w:?}"
    case $rc in
        0) ;;
        3) echo "NOTE: ${s}: the input cannot replace the repainted norm.mgz (see above); the subregions use norm.mgz, the corpus callosum synthSR.norm.mgz" ;;
        *) echo "ERROR: making realT1.norm.mgz failed for ${s}" >&2; rc=1 ;;
    esac
    return $rc
}

KUL_fs_segment_subregions() {
    local what="$1" sd="$2" s="$3" nt="${4:-4}" m="$2/$3/mri" w f rc=0 list=() rec="$2/$3/scripts/subregions_$1.input"
    KUL_fs_realT1_norm "$sd" "$s" "$nt" || rc=$?
    [[ $rc -eq 0 || $rc -eq 3 ]] || return 1
    if [[ $rc -eq 3 ]]; then
        segment_subregions "$what" --cross "$s" --sd "$sd" --threads "$nt" || return 1
        echo norm.mgz > "$rec"; return 0
    fi
    # segment_subregions always reads mri/norm.mgz: run it on a folder of links in which norm.mgz is the real T1,
    # then move what it wrote into the subject
    w=$(mktemp -d /tmp/kul_seg.XXXXXX) || return 1
    m="$(cd "$m" && pwd -P)"
    mkdir -p "$w/$s/mri"
    for f in "$m"/../*; do [[ "${f##*/}" == mri ]] || ln -s "$(cd "$(dirname "$f")" && pwd -P)/${f##*/}" "$w/$s/"; done
    for f in "$m"/*; do
        case "${f##*/}" in norm.mgz|ThalamicNuclei*|brainstemSs*|?h.hippoAmyg*|?h.amygNuc*|?h.hippoSf*) continue ;; esac
        ln -s "$f" "$w/$s/mri/"
    done
    ln -s "$m/realT1.norm.mgz" "$w/$s/mri/norm.mgz"
    segment_subregions "$what" --cross "$s" --sd "$w" --threads "$nt" || rc=$?
    if [[ $rc -eq 0 ]]; then
        while IFS= read -r f; do list+=("$f"); done < <(find "$w/$s/mri" -maxdepth 1 -type f)
        if [[ ${#list[@]} -eq 0 ]]; then
            echo "ERROR: segment_subregions ${what} wrote nothing" >&2; rc=1
        else
            for f in "${list[@]}"; do cp "$f" "$m/.part.${f##*/}" && mv -f "$m/.part.${f##*/}" "$m/${f##*/}" || rc=1; done
        fi
    fi
    rm -rf "${w:?}"
    [[ $rc -eq 0 ]] && echo realT1.norm.mgz > "$rec"
    return $rc
}

KUL_fs_cc_fornix() {
    local sd="$1" s="$2" nt="${3:-4}" ccfile="${4:-}" m="$1/$2/mri" out="$2_Fx_aseg.mgz" aseg=aseg.auto_noCCseg.mgz norm t1 w f py rc=0
    py=$(_kul_rt1_python) || return 1
    [[ -s "$m/$aseg" ]] || { echo "ERROR: $m/$aseg missing" >&2; return 1; }
    KUL_fs_realT1_norm "$sd" "$s" "$nt" || { [[ $? -eq 3 ]] || return 1; }
    for norm in synthSR.norm.mgz realT1.norm.mgz norm.mgz; do [[ -s "$m/$norm" ]] && break; done
    # T1 for ScLimbic: the real one if usable, else the 1 mm synthetic T1, else recon-all's
    if [[ -s "$m/realT1.norm.mgz" ]]; then t1=native.mgz; elif [[ -s "$m/synthSR.mgz" ]]; then t1=synthSR.mgz
    else for t1 in nu.mgz orig.mgz norm.mgz; do [[ -s "$m/$t1" ]] && break; done; fi
    w=$(mktemp -d /tmp/kul_ccfx.XXXXXX) || return 1
    mkdir -p "$w/$s/mri/transforms"; m="$(cd "$m" && pwd -P)"
    for f in "$aseg" "$norm"; do ln -s "$m/$f" "$w/$s/mri/"; done
    # mri_cc writes fornix.mgz and a transform of its own: it runs in the temporary folder
    if [[ -n "$ccfile" ]]; then
        cp "$m/$ccfile" "$w/$s/mri/cc.mgz" || { rm -rf "${w:?}"; return 1; }
    elif ! mri_cc -aseg "$aseg" -norm "$norm" -o cc.mgz -sdir "$w" -f -force "$s"; then
        echo "ERROR: mri_cc failed for ${s}" >&2; rm -rf "${w:?}"; return 1
    fi
    if command -v mri_sclimbic_seg >/dev/null 2>&1 \
       && mri_sclimbic_seg --i "$m/$t1" --o "$w/limbic.mgz" --conform --threads "$nt" \
       && mri_vol2vol --mov "$w/limbic.mgz" --targ "$m/$aseg" --regheader --nearest --o "$w/limbic_aseg.mgz" \
       && "$py" "${_kul_rt1_dir}/KUL_fs_realT1.py" ccfornix "$w/$s/mri/cc.mgz" "$w/limbic_aseg.mgz" "$m/$aseg" "$w/out.mgz"; then
        f="${ccfile:-mri_cc on ${norm}}, fornix from mri_sclimbic_seg on ${t1}"
    else
        if [[ -n "$ccfile" ]]; then f="${ccfile}, no fornix"; echo "WARNING: ${s}: no fornix from mri_sclimbic_seg; ${out} has no label 250"
        else f="mri_cc -f on ${norm}"; echo "WARNING: ${s}: no fornix from mri_sclimbic_seg; using mri_cc -f's, which is often wrong. Check ${out}"; fi
        cp "$w/$s/mri/cc.mgz" "$w/out.mgz" || rc=1
    fi
    [[ $rc -eq 0 ]] && cp "$w/out.mgz" "$m/.part.${out}" && mv -f "$m/.part.${out}" "$m/${out}" \
        && echo "$f" > "$sd/$s/scripts/cc_fornix.done" || rc=1
    rm -rf "${w:?}"
    [[ $rc -eq 0 ]] && echo "${out}: ${f}"
    return $rc
}
