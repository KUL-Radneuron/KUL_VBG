#!/bin/bash
# KUL_VBG_multiparc.sh
#
# Standalone multi-scale parcellation for any completed FreeSurfer reconstruction
# (recon-all, recon-all-clinical or FastSurfer). With -T it first runs the
# reconstruction itself, with recon-all-clinical by default (-E for the others).
# Runs the same atlas set as KUL_VBG.sh -M:
#   - Lausanne2018 scales 1-5  (mri_surf2surf + mri_aparc2aseg + MSBP ID remap)
#   - Glasser HCP-MMP1         (mri_surf2surf + mri_aparc2aseg)
#   - Thalamic nuclei          (segment_subregions thalamus,       FS 8+)
#   - Brainstem substructures  (segment_subregions brainstem,      FS 8+)
#   - Hippo/amygdala subregions(segment_subregions hippo-amygdala, FS 8+)
#   - Hypothalamic subunits    (mri_segment_hypothalamic_subunits, FS 7.2+)
#   - Corpus callosum + fornix (mri_cc + mri_sclimbic_seg -> <subject>_Fx_aseg.mgz, read by KUL_FWT)
# The subregions, CC and fornix run on the real T1 (share/fs_subregions/KUL_fs_realT1.sh).
#
# Two engines make the same files without surfaces: -E FS-volume (old name: volume; SynthSeg 2 + atlases moved from
# fsaverage with ANTs) and -E JLF-volume (old name: jlf; HD-BET brain extraction, then multi-atlas joint label fusion of
# an atlas library, -L or $KUL_JLF_LIBRARY; a lesion mask given with -l is left out of the registration).
# Engine names ignore case and accept _ for -. User guide: docs/KUL_VBG_multiparc/KUL_VBG_multiparc.md
#
# Requirements:
#   FreeSurfer 8+ on PATH (FREESURFER_HOME set), Python 3 + nibabel
#
# Usage:
#   KUL_VBG_multiparc.sh -S <subject_id> -f <fs_subjects_dir> [-T <T1.nii.gz> [-E clinical|recon-all|fastsurfer|FS-volume|JLF-volume [-A] [-L <library>]]]
#                        [-n <threads>] [-v] [-O -l <lesion_mask>]
#
# Example:
#   KUL_VBG_multiparc.sh -S Patient01 -f /data/FS_output -n 16 -O -l /data/Patient01_lesion.nii.gz

version="0.6 — 2026-12-22 (-E JLF-volume; -E volume is now called FS-volume)"

# ── Defaults ──────────────────────────────────────────────────────────────────
ncpu=8
O_flag=0
verbose=0
subj=""
fs_dir="$(pwd)"
lesion_mask=""
t1_input=""
engine="clinical"
use_atropos=0

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
atlases_dir="${script_dir}/atlasses/New/atlases"
lausanne_dir="${atlases_dir}/lausanne2008"
glasser_dir="${atlases_dir}/glasser"
remap_py="${lausanne_dir}/remap_lausanne_to_msbp.py"

# ── Usage ─────────────────────────────────────────────────────────────────────
usage() {
    cat <<EOF
KUL_VBG_multiparc.sh v${version}

Usage: $(basename "$0") -S <subject_id> [options]

Required:
  -S <subject_id>  FreeSurfer subject ID (exact folder name under -f)

Options:
  -f <fs_dir>     FreeSurfer subjects directory (default: current directory)
  -T <T1.nii.gz>  T1-weighted image — runs the reconstruction if not already done
  -E <engine>     Engine for -T (default clinical). A finished reconstruction or
                  volume parcellation is kept, whatever -E says.
                    clinical    recon-all-clinical: SynthSeg + SynthSR + SynthSurf,
                                any contrast or resolution, about 1 h on CPU
                    recon-all   classic recon-all -all, about 5-6 h
                    fastsurfer  FastSurfer + recon-all -make all (fastest with a GPU)
                    FS-volume   no surfaces: SynthSeg 2 + atlases moved from
                                fsaverage with ANTs, about 1 h (old name: volume).
                                Done flag scripts/volume_multiparc.done
                    JLF-volume  no surfaces: HD-BET brain extraction, then
                                multi-atlas joint label fusion (ANTs) of an atlas
                                library; about 30 min with 16 threads and a GPU;
                                needs -L; uses -l as lesion mask (old name: jlf).
                                Done flag scripts/jlf_multiparc.done
                  Case does not matter and _ works for -: FS_volume = fs-volume.
                  The two volume engines write the same files as the others, but
                  their fine atlases (Lausanne 4-5, HCPMMP1) are less accurate: do
                  not mix them with surface-based subjects in one analysis.
  -L <library>    (JLF-volume) atlas library folder (default: \$KUL_JLF_LIBRARY),
                  made with share/multiparc_jlf/KUL_jlf_build_library.sh
  -A              (FS-volume only) refine the GM/WM/CSF maps with Atropos
  -n <n>          Number of threads (default: ${ncpu})
  -v              Verbose: echo command output to the terminal as well as the log
  -O              Generate lesion overlap reports (requires -l)
  -l <file>       Binary lesion mask NIfTI — required with -O; with -E JLF-volume
                  also left out of the registration (on the T1's grid)
  -h              Show this help

JLF-volume settings (environment variables, all optional):
  KUL_JLF_LIBRARY  the library (same as -L)
  KUL_JLF_K        number of atlases fused, the most similar ones (default 15)
  KUL_JLF_BET      brain extraction: auto (default: HD-BET when found, else the
                   library), hdbet, library (5 atlas heads) or synthstrip
  KUL_HDBET        the hd-bet command (default: hd-bet on PATH); uses the GPU
                   when nvidia-smi finds one, else the CPU (about 1 min)
  KUL_JLF_SEED     random seed of the registrations (default 1)
  KUL_JLF_KEEP     1 = keep the work folder mri/jlf_work (about 2 GB)

User guide: docs/KUL_VBG_multiparc/KUL_VBG_multiparc.md

Outputs (written to <fs_subjects_dir>/sub-<subject_id>/mri/):
  lausanne2018.scale{1-5}+aseg.mgz
  HCPMMP1+aseg.mgz
  ThalamicNuclei.FSvoxelSpace.mgz        (FS 8+ only)
  brainstemSsLabels.FSvoxelSpace.mgz     (FS 8+ only)
  lh/rh.hippoAmygLabels.FSvoxelSpace.mgz (FS 8+ only)
  hypothalamic_subunits.v1.mgz           (FS 7.2+ only)

Done files (in <fs_subjects_dir>/sub-<subject_id>/scripts/):
  multiscale_parc.done       — Lausanne + Glasser complete
  thalamic_nuclei.done       — thalamus complete
  brainstem_subregions.done  — brainstem complete
  hippo_amygdala.done        — hippo-amygdala complete
  hypothalamic_subunits.done — hypothalamus complete
  Delete to force rerun of individual steps.

EOF
    exit 0
}

# ── Argument parsing ───────────────────────────────────────────────────────────
[[ $# -eq 0 ]] && usage
while getopts ":S:f:T:E:L:n:l:vOAh" opt; do
    case $opt in
        S) subj="${OPTARG}" ;;
        f) fs_dir="$OPTARG" ;;
        T) t1_input="$OPTARG" ;;
        E) engine="$OPTARG" ;;
        L) export KUL_JLF_LIBRARY="$OPTARG" ;;
        n) ncpu="$OPTARG" ;;
        l) lesion_mask="$OPTARG" ;;
        v) verbose=1 ;;
        O) O_flag=1 ;;
        A) use_atropos=1 ;;
        h) usage ;;
        :) echo "Option -$OPTARG requires an argument." >&2; exit 1 ;;
       \?) echo "Unknown option: -$OPTARG" >&2; exit 1 ;;
    esac
done

# ── Preflight checks ───────────────────────────────────────────────────────────
[[ -z "$subj" ]] && { echo "ERROR: -S <subject_id> required"; exit 1; }
# engine names: any case, _ or -; FS-volume and JLF-volume are called volume and jlf inside (done flags, work folders)
engine_in="$engine"
engine=$(printf '%s' "$engine" | tr 'A-Z_' 'a-z-')
case "$engine" in
    fs-volume) engine=volume ;;
    jlf-volume) engine=jlf ;;
esac
case "$engine" in
    clinical|recon-all|fastsurfer|volume|jlf) ;;
    *) echo "ERROR: -E must be clinical, recon-all, fastsurfer, FS-volume or JLF-volume (got '${engine_in}')"; exit 1 ;;
esac

subj_dir="${fs_dir}/${subj}"
if [[ ! -d "$subj_dir" ]] && [[ -z "${t1_input}" ]]; then
    echo "ERROR: subject dir not found: ${subj_dir}"
    echo "       Supply -T <T1.nii.gz> to run recon-all and create it."
    exit 1
fi

scripts_dir="${subj_dir}/scripts"

recon_done() {
    [[ -f "${scripts_dir}/recon-all.done" || -f "${scripts_dir}/recon-all-clinical.done" ]]
}

# volume-only subject (-E volume): done, or resumed step by step with -E volume
vol_done() { [[ -f "${scripts_dir}/volume_multiparc.done" || -f "${scripts_dir}/jlf_multiparc.done" ]]; }   # -E volume or -E jlf: no surfaces

if ! recon_done && ! vol_done && [[ -z "${t1_input}" ]]; then
    echo "ERROR: neither recon-all.done nor recon-all-clinical.done found in ${scripts_dir}"
    echo "       Either point -f/-S to a completed FreeSurfer directory, or"
    echo "       supply -T <T1.nii.gz> to run the reconstruction first."
    exit 1
fi

# recon-all-clinical cannot continue an interrupted run: start an unfinished
# subject dir over (before the log file below is placed inside it).
if [[ -n "${t1_input}" && -d "${subj_dir}" ]] && ! recon_done && ! vol_done; then
    if [[ "${engine}" == "volume" || "${engine}" == "jlf" ]]; then
        if [[ ! -d "${subj_dir}/mri/${engine}_work" ]]; then
            echo "Removing unfinished subject dir ${subj_dir} (not a -E ${engine} run) and starting fresh..."
            rm -rf "${subj_dir}"
        fi
    elif [[ -d "${subj_dir}/mri/volume_work" || -d "${subj_dir}/mri/jlf_work" ]]; then
        echo "ERROR: ${subj_dir} holds an unfinished -E FS-volume or -E JLF-volume run; finish it with that engine, or delete it to use -E ${engine_in}"
        exit 1
    elif [[ "${engine}" == "clinical" ]]; then
        echo "Removing unfinished subject dir ${subj_dir} (no recon-all(-clinical).done) and starting fresh..."
        rm -rf "${subj_dir}"
    fi
fi

if [[ -n "${t1_input}" ]] && [[ ! -f "${t1_input}" ]]; then
    echo "ERROR: T1 image not found: ${t1_input}"; exit 1
fi

[[ -z "$FREESURFER_HOME" ]] && {
    echo "ERROR: FREESURFER_HOME not set — source FreeSurfer setup first"; exit 1
}

# Python with the given modules: $KUL_PYTHON, python3 on PATH (whatever conda env is
# active -- KUL_dicom has no nibabel), the conda env ${KUL_PYTHON_ENV:-scilpy}, fspython.
find_py() {
    local c b imp; imp=$(IFS=,; echo "$*")
    for c in "${KUL_PYTHON:-}" "$(command -v python3 2>/dev/null)" \
             $(for b in "$(conda info --base 2>/dev/null)" "${KUL_CONDA_BASE:-}" "$HOME/miniforge3" /opt/kul_software/miniforge3; do
                   [[ -n "$b" ]] && echo "$b/envs/${KUL_PYTHON_ENV:-scilpy}/bin/python"; done) \
             "${FREESURFER_HOME:+${FREESURFER_HOME}/bin/fspython}"; do
        [[ -n "$c" && -x "$c" ]] && "$c" -c "import ${imp}" >/dev/null 2>&1 && { echo "$c"; return 0; }
    done
    return 1
}
_py_mods="nibabel numpy"; [[ "$engine" == "volume" || "$engine" == "jlf" ]] && _py_mods="nibabel numpy scipy"
kul_py=$(find_py $_py_mods) || {
    echo "ERROR: no python with ${_py_mods// /, } found (MSBP remap${engine:+, -E $engine}). Tried \$KUL_PYTHON,"
    echo "       python3 on PATH, the conda env \${KUL_PYTHON_ENV:-scilpy} and fspython. Set KUL_PYTHON=<python>."
    exit 1
}
echo "Using python: ${kul_py}"
[[ ! -f "${remap_py}" ]] && { echo "ERROR: remap script not found: ${remap_py}"; exit 1; }

if [[ ${O_flag} -eq 1 ]]; then
    [[ -z "${lesion_mask}" ]] && { echo "ERROR: -l <lesion_mask> required with -O"; exit 1; }
    [[ ! -f "${lesion_mask}" ]] && { echo "ERROR: lesion mask not found: ${lesion_mask}"; exit 1; }
fi

_log_ts="$(date +%Y%m%d_%H%M%S)"
if [[ -d "${subj_dir}" ]]; then
    mkdir -p "${scripts_dir}"
    log_file="${scripts_dir}/KUL_VBG_multiparc_${_log_ts}.log"
else
    log_file="${fs_dir}/KUL_VBG_multiparc_${subj}_${_log_ts}.log"
fi

log() { echo "$*" | tee -a "${log_file}"; }

# ── Task runner ────────────────────────────────────────────────────────────────
# run: fatal on failure
run() {
    log "  "
    log "  $*"
    log "  Started @ $(date "+%Y-%m-%d_%H-%M-%S")"
    if [[ ${verbose} -eq 1 ]]; then
        eval "$*" 2>&1 | tee -a "${log_file}"
    else
        eval "$*" >> "${log_file}" 2>&1
    fi
    local _rc=${PIPESTATUS[0]}
    if [[ ${_rc} -eq 0 ]]; then
        log "  Success"
    else
        log "  Fail (exit ${_rc})"
        exit 1
    fi
    log "  Finished @ $(date "+%Y-%m-%d_%H-%M-%S")"
    log "  "
}

# run_soft: non-fatal, returns exit code
run_soft() {
    log "  "
    log "  $*"
    log "  Started @ $(date "+%Y-%m-%d_%H-%M-%S")"
    if [[ ${verbose} -eq 1 ]]; then
        eval "$*" 2>&1 | tee -a "${log_file}"
    else
        eval "$*" >> "${log_file}" 2>&1
    fi
    local _rc=${PIPESTATUS[0]}
    if [[ ${_rc} -eq 0 ]]; then
        log "  Success"
    else
        log "  Fail (non-fatal, exit ${_rc})"
    fi
    log "  Finished @ $(date "+%Y-%m-%d_%H-%M-%S")"
    log "  "
    return ${_rc}
}

# ── Overlap report helper ──────────────────────────────────────────────────────
# Converts MGZ → NIfTI (FS conformed space, no resampling) then runs Python overlap.
# Python script handles any remaining shape mismatch via nibabel resampling.
overlap_report() {
    # $1 parc  $2 report.txt  $3 name  $4 lut  $5 (optional) html path
    local _parc="$1" _report="$2" _name="$3" _lut="$4" _html="${5:-}"
    [[ ${O_flag} -eq 0 ]] && return 0
    [[ ! -f "${_parc}" ]] && { log "  [-O] ${_name} not found, skipping overlap"; return 0; }
    [[ ! -f "${_lut}" ]]  && { log "  [-O] LUT not found (${_lut}), skipping overlap"; return 0; }
    local _tmp _converted=0
    if [[ "${_parc}" == *.mgz ]]; then
        _tmp="${scripts_dir}/_ovl_tmp_$$.nii.gz"
        mri_convert "${_parc}" "${_tmp}" >>"${log_file}" 2>&1 \
            || { log "  [-O] mri_convert failed for ${_name}, skipping overlap"; return 0; }
        _converted=1
    else
        _tmp="${_parc}"
    fi
    local _html_arg="" _fallback_arg=""
    [[ -n "${_html}" ]] && _html_arg="--html ${_html} --subject ${subj}"
    [[ -f "${FREESURFER_HOME}/FreeSurferColorLUT.txt" ]] && \
        _fallback_arg="--lut-fallback ${FREESURFER_HOME}/FreeSurferColorLUT.txt"
    "${kul_py}" "${script_dir}/KUL_lesion_overlap.py" \
        --parc "${_tmp}" --lesion "${lesion_mask}" \
        --out "${_report}" --name "${_name}" --lut "${_lut}" \
        ${_fallback_arg} ${_html_arg} \
        2>&1 | tee -a "${log_file}"
    log "  [-O] Overlap report → ${_report}"
    [[ ${_converted} -eq 1 ]] && rm -f "${_tmp}"
}

# ── Header ─────────────────────────────────────────────────────────────────────
log "========================================================"
log " KUL_VBG_multiparc.sh v${version}"
log " Subject:    ${subj}"
log " FS dir:     ${fs_dir}"
log " T1 input:   $( [[ -n "${t1_input}" ]] && echo "${t1_input}" || echo "(not provided — reconstruction must already be done)" )"
log " Engine:     $(if recon_done; then echo "existing reconstruction"; elif vol_done; then echo "existing volume-only parcellation"; elif [[ ${engine} == volume ]]; then echo "FS-volume (SynthSeg + ANTs, no surfaces)"; elif [[ ${engine} == jlf ]]; then echo "JLF-volume (multi-atlas joint label fusion, no surfaces), library ${KUL_JLF_LIBRARY:-}"; else echo "${engine}"; fi)"
log " Threads:    ${ncpu}"
log " Overlap:    $( [[ ${O_flag} -eq 1 ]] && echo "enabled (-O)" || echo disabled )"
log " Started:    $(date)"
log " Log:        ${log_file}"
log "========================================================"

export OMP_NUM_THREADS=${ncpu}
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=${ncpu}

mri_dir="${subj_dir}/mri"

# ── FreeSurfer reconstruction (optional, triggered by -T) ─────────────────────
# FreeSurfer 8.2.0's mris_register can abort on a long SUBJECTS_DIR path (see
# KUL_VBG.sh, KUL_shorten_SUBJECTS_DIR), so the reconstruction runs through a
# short symlink to the real fs_dir.
# ── Without surfaces (-E volume, -E jlf): their own pipelines make every output. The per-step done
#    files below are then written so the surface-based steps skip and the -O overlap
#    reports run on the volume-only atlases. ──────────────────────────────────────
if vol_done || { [[ "${engine}" == "volume" || "${engine}" == "jlf" ]] && ! recon_done; }; then
    KUL_JLF_LESION="${lesion_mask}"
    t1w_in="${t1_input:+$(cd "$(dirname "${t1_input}")" && pwd)/$(basename "${t1_input}")}"
    mkdir -p "${subj_dir}/scripts"
    if [[ -f "${scripts_dir}/jlf_multiparc.done" || ( "$engine" == "jlf" && ! -f "${scripts_dir}/volume_multiparc.done" ) ]]; then
        source "${script_dir}/share/multiparc_jlf/KUL_multiparc_jlf.sh"
        jlf_multiparc
    else
        source "${script_dir}/share/fs_subregions/KUL_fs_realT1.sh"
        source "${script_dir}/share/multiparc_vol/KUL_multiparc_volume.sh"
        volume_multiparc
    fi
    for _d in multiscale_parc thalamic_nuclei brainstem_subregions hippo_amygdala hypothalamic_subunits; do
        touch "${scripts_dir}/${_d}.done"
    done
fi

if ! recon_done && ! vol_done; then
    mkdir -p "${fs_dir}"
    sd_short="/tmp/KUL_VBG_mp_$$"
    ln -sfn "$(cd "${fs_dir}" && pwd)" "${sd_short}"
    trap 'rm -f "${sd_short}"' EXIT
    t1_input="$(cd "$(dirname "${t1_input}")" && pwd)/$(basename "${t1_input}")"
    log ""
    if [[ "${engine}" == "clinical" ]]; then
        command -v recon-all-clinical.sh >/dev/null 2>&1 || {
            log "ERROR: recon-all-clinical.sh not found (FreeSurfer >= 7.4 needed); use -E recon-all or -E fastsurfer"; exit 1; }
        log "No finished reconstruction — running recon-all-clinical (SynthSeg + SynthSR + SynthSurf, about 1 h)..."
        run "recon-all-clinical.sh -i ${t1_input} -subjid ${subj} -sdir ${sd_short} -threads ${ncpu}"
        source "${script_dir}/share/fs_clinical/KUL_recon_all_clinical_finish.sh"
        KUL_recon_all_clinical_finish "${subj_dir}" || {
            log "ERROR: recon-all-clinical did not finish (see ${scripts_dir}/recon-all-clinical.log)"; exit 1; }
    elif [[ "${engine}" == "fastsurfer" ]]; then
        command -v run_fastsurfer.sh >/dev/null 2>&1 || { log "ERROR: run_fastsurfer.sh not on PATH"; exit 1; }
        log "No finished reconstruction — running FastSurfer + recon-all -make all..."
        _fasu_sd="${fs_dir}/../FastSurfer"
        mkdir -p "${_fasu_sd}"
        # FastSurfer's --fsaparc also runs mris_register: a short path, as for recon-all
        _fasu_short="/tmp/KUL_VBG_mp_fasu_$$"
        ln -sfn "$(cd "${_fasu_sd}" && pwd)" "${_fasu_short}"
        trap 'rm -f "${sd_short}" "${_fasu_short}"' EXIT
        _nvram=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits 2>/dev/null | head -1 || echo "0")
        _fasu_cpu=""
        [[ ${_nvram:-0} -lt 5500 ]] && _fasu_cpu="--no_cuda"
        run "run_fastsurfer.sh --t1 ${t1_input} --sid ${subj} --sd ${_fasu_short} --fsaparc --parallel --threads ${ncpu} \
            --fs_license ${FS_LICENSE:-${FREESURFER_HOME}/license.txt} --py python ${_fasu_cpu} --ignore_fs_version"
        run "rsync -a ${_fasu_sd}/${subj}/ ${subj_dir}/"
        run "recon-all -s ${subj} -sd ${sd_short} -openmp ${ncpu} -no-isrunning -make all"
        mkdir -p "${scripts_dir}"
        touch "${scripts_dir}/recon-all.done"
    else
        log "No finished reconstruction — running FreeSurfer recon-all (this may take several hours)..."
        if [[ ! -f "${subj_dir}/mri/orig/001.mgz" ]]; then
            run "recon-all -s ${subj} -sd ${sd_short} -i ${t1_input} -all -openmp ${ncpu}"
        else
            log "  Subject already initialized (orig/001.mgz exists) — continuing without -i"
            run "recon-all -s ${subj} -sd ${sd_short} -all -openmp ${ncpu}"
        fi
        mkdir -p "${scripts_dir}"
        touch "${scripts_dir}/recon-all.done"
    fi
    if [[ "${log_file}" != "${scripts_dir}/"* ]]; then
        mv "${log_file}" "${scripts_dir}/KUL_VBG_multiparc_${_log_ts}.log"
        log_file="${scripts_dir}/KUL_VBG_multiparc_${_log_ts}.log"
    fi
    log "${engine} reconstruction complete."
fi

# recon-all-clinical subjects finished before 2026-12-16 still have the cerebrum-only
# brainmask/brain/norm.mgz: complete them (share/fs_clinical/). Brainstem/thalamus
# subsegmentations made on the clipped norm.mgz are removed with their done files, so
# the steps below remake them.
if [[ -f "${scripts_dir}/recon-all-clinical.done" && ! -f "${mri_dir}/brainmask.cerebrum.mgz" ]]; then
    source "${script_dir}/share/fs_clinical/KUL_recon_all_clinical_finish.sh"
    log "Completing the recon-all-clinical brain mask (cerebrum only) to the whole brain..."
    KUL_recon_all_clinical_fullbrain "${subj_dir}" 2>&1 | tee -a "${log_file}"
    [[ -f "${mri_dir}/brainmask.cerebrum.mgz" ]] || { log "ERROR: could not complete the brain mask"; exit 1; }
fi

# ── Lausanne2018 + Glasser ─────────────────────────────────────────────────────
if [[ -f "${scripts_dir}/multiscale_parc.done" ]]; then
    log "Lausanne/Glasser already done, skipping."
else
    # fsaverage symlink needed by mri_surf2surf
    [[ ! -d "${fs_dir}/fsaverage" ]] && \
        ln -sf "${FREESURFER_HOME}/subjects/fsaverage" "${fs_dir}/fsaverage"

    log ""
    log "Running Lausanne2018 parcellation (scales 1-5)..."

    for _scale in 1 2 3 4 5; do
        log "  Scale ${_scale}..."
        for _hemi in lh rh; do
            run "mri_surf2surf \
                --srcsubject fsaverage \
                --trgsubject ${subj} \
                --hemi ${_hemi} \
                --sval-annot ${lausanne_dir}/${_hemi}.lausanne2018.scale${_scale}.annot \
                --tval ${subj_dir}/label/${_hemi}.lausanne2018.scale${_scale}.annot \
                --sd ${fs_dir}"
        done
        _raw_parc="${mri_dir}/lausanne2018.scale${_scale}+aseg_raw.mgz"
        _lut_file="${lausanne_dir}/label-L2018_desc-scale${_scale}_atlas_FreeSurferColorLUT.txt"
        run "mri_aparc2aseg \
            --s ${subj} \
            --sd ${fs_dir} \
            --annot lausanne2018.scale${_scale} \
            --o ${_raw_parc}"
        if [[ -f "${_lut_file}" ]]; then
            run "${kul_py} ${remap_py} \
                --input    ${_raw_parc} \
                --lh_annot ${lausanne_dir}/lh.lausanne2018.scale${_scale}.annot \
                --rh_annot ${lausanne_dir}/rh.lausanne2018.scale${_scale}.annot \
                --lut      ${_lut_file} \
                --output   ${mri_dir}/lausanne2018.scale${_scale}+aseg.mgz"
            rm -f "${_raw_parc}"
        else
            log "  WARNING: no MSBP LUT for scale ${_scale} — IDs not remapped"
            mv "${_raw_parc}" "${mri_dir}/lausanne2018.scale${_scale}+aseg.mgz" \
                || { log "ERROR: mv of ${_raw_parc} failed — NOT writing multiscale_parc.done"; exit 1; }
        fi
    done

    log ""
    log "Running Glasser HCP-MMP1 parcellation..."
    for _hemi in lh rh; do
        run "mri_surf2surf \
            --srcsubject fsaverage \
            --trgsubject ${subj} \
            --hemi ${_hemi} \
            --sval-annot ${glasser_dir}/${_hemi}.HCPMMP1.annot \
            --tval ${subj_dir}/label/${_hemi}.HCPMMP1.annot \
            --sd ${fs_dir}"
    done
    run "mri_aparc2aseg \
        --s ${subj} \
        --sd ${fs_dir} \
        --annot HCPMMP1 \
        --o ${mri_dir}/HCPMMP1+aseg.mgz"

    touch "${scripts_dir}/multiscale_parc.done"
    log "Lausanne/Glasser parcellation complete."
fi

# ── Overlap reports for Lausanne + Glasser ─────────────────────────────────────
if [[ ${O_flag} -eq 1 ]]; then
    _lesion_html="${scripts_dir}/${subj}_lesion_overlap_report.html"
    [[ -f "${_lesion_html}" ]] && rm -f "${_lesion_html}"
    for _scale in 1 2 3 4 5; do
        overlap_report \
            "${mri_dir}/lausanne2018.scale${_scale}+aseg.mgz" \
            "${scripts_dir}/lausanne_scale${_scale}_lesion_overlap.txt" \
            "Lausanne2018_scale${_scale}" \
            "${script_dir}/share/luts/lausanne_scale${_scale}_lut.txt" \
            "${_lesion_html}"
    done
    overlap_report \
        "${mri_dir}/HCPMMP1+aseg.mgz" \
        "${scripts_dir}/glasser_lesion_overlap.txt" \
        "Glasser_HCP-MMP1" \
        "${script_dir}/share/luts/glasser_lut.txt" \
        "${_lesion_html}"
fi

# Subregions, corpus callosum and fornix run on the real T1, not on recon-all-clinical's repainted norm.mgz
source "${script_dir}/share/fs_subregions/KUL_fs_realT1.sh"

_old=()
if [[ -f "${scripts_dir}/recon-all-clinical.done" ]]; then
    for _w in thalamus brainstem hippo-amygdala; do [[ -f "${scripts_dir}/subregions_${_w}.input" ]] || _old+=("${_w}"); done
    [[ -f "${scripts_dir}/cc_fornix.done" ]] || _old+=("corpus callosum/fornix")
fi
if [[ ${#_old[@]} -gt 0 ]]; then
    log "WARNING: made on recon-all-clinical's repainted norm.mgz (no contrast in the thalamus and ventricles), before"
    log "         this was fixed: ${_old[*]}. Kept as they are, so a running study does not change halfway."
    log "         To remake them on the real T1, delete ${scripts_dir}/{thalamic_nuclei,brainstem_subregions,hippo_amygdala}.done"
    log "         and ${mri_dir}/${subj}_Fx_aseg.mgz, run this again, and redo KUL_FWT's VOIs."
fi

# ── Subcortical subsegmentations (FS 8+) ──────────────────────────────────────
# Each step has its own done file and is non-fatal (run_soft).
if ! command -v segment_subregions &>/dev/null; then
    log ""
    log "WARNING: segment_subregions not in PATH — FreeSurfer 8+ required for"
    log "         thalamic / brainstem / hippo-amygdala subsegmentations; skipping."
else
    # --- Thalamic nuclei ---
    if [[ ! -f "${scripts_dir}/thalamic_nuclei.done" ]]; then
        log ""
        log "Running thalamic nuclei segmentation (segment_subregions, FS 8+)..."
        if run_soft "KUL_fs_segment_subregions thalamus ${fs_dir} ${subj} ${ncpu}"; then
            touch "${scripts_dir}/thalamic_nuclei.done"
        else
            log "WARNING: thalamic segmentation failed — will retry on next run"
        fi
    else
        log "Thalamic nuclei already done, skipping."
    fi

    if [[ ${O_flag} -eq 1 ]]; then
        overlap_report \
            "${mri_dir}/ThalamicNuclei.FSvoxelSpace.mgz" \
            "${scripts_dir}/thalamic_nuclei_lesion_overlap.txt" \
            "ThalamicNuclei" \
            "${script_dir}/share/luts/thalamic_nuclei_lut.txt" \
            "${_lesion_html}"
    fi

    # --- Brainstem substructures ---
    if [[ ! -f "${scripts_dir}/brainstem_subregions.done" ]]; then
        log ""
        log "Running brainstem substructure segmentation (segment_subregions, FS 8+)..."
        if run_soft "KUL_fs_segment_subregions brainstem ${fs_dir} ${subj} ${ncpu}"; then
            touch "${scripts_dir}/brainstem_subregions.done"
        else
            log "WARNING: brainstem segmentation failed — will retry on next run"
        fi
    else
        log "Brainstem substructures already done, skipping."
    fi

    if [[ ${O_flag} -eq 1 ]]; then
        overlap_report \
            "${mri_dir}/brainstemSsLabels.FSvoxelSpace.mgz" \
            "${scripts_dir}/brainstem_lesion_overlap.txt" \
            "BrainstemSubstructures" \
            "${script_dir}/share/luts/brainstem_lut.txt" \
            "${_lesion_html}"
    fi

    # --- Hippocampal/amygdala subregions ---
    if [[ ! -f "${scripts_dir}/hippo_amygdala.done" ]]; then
        log ""
        log "Running hippocampal/amygdala subregion segmentation (segment_subregions, FS 8+)..."
        if run_soft "KUL_fs_segment_subregions hippo-amygdala ${fs_dir} ${subj} ${ncpu}"; then
            touch "${scripts_dir}/hippo_amygdala.done"
        else
            log "WARNING: hippo-amygdala segmentation failed — will retry on next run"
        fi
    else
        log "Hippo-amygdala segmentation already done, skipping."
    fi

    if [[ ${O_flag} -eq 1 ]]; then
        overlap_report \
            "${mri_dir}/lh.hippoAmygLabels.FSvoxelSpace.mgz" \
            "${scripts_dir}/lh_hippo_amyg_lesion_overlap.txt" \
            "HippoAmyg-LH" \
            "${script_dir}/share/luts/hippo_amygdala_lut.txt" \
            "${_lesion_html}"
        overlap_report \
            "${mri_dir}/rh.hippoAmygLabels.FSvoxelSpace.mgz" \
            "${scripts_dir}/rh_hippo_amyg_lesion_overlap.txt" \
            "HippoAmyg-RH" \
            "${script_dir}/share/luts/hippo_amygdala_lut.txt" \
            "${_lesion_html}"
    fi
fi

# ── Corpus callosum + fornix (<subject>_Fx_aseg.mgz, read by KUL_FWT) ─────────
if [[ -f "${mri_dir}/${subj}_Fx_aseg.mgz" ]]; then
    log "Corpus callosum + fornix already done, skipping."
else
    log ""
    log "Running corpus callosum + fornix segmentation..."
    run_soft "KUL_fs_cc_fornix ${fs_dir} ${subj} ${ncpu}" || log "WARNING: corpus callosum/fornix failed — will retry on next run (or in KUL_FWT)"
fi

# ── Hypothalamic subunits (FS 7.2+) ───────────────────────────────────────────
if ! command -v mri_segment_hypothalamic_subunits &>/dev/null; then
    log ""
    log "WARNING: mri_segment_hypothalamic_subunits not in PATH — skipping hypothalamus."
else
    if [[ ! -f "${scripts_dir}/hypothalamic_subunits.done" ]]; then
        log ""
        log "Running hypothalamic subunit segmentation..."
        if run_soft "mri_segment_hypothalamic_subunits --s ${subj} --sd ${fs_dir} --threads ${ncpu}"; then
            touch "${scripts_dir}/hypothalamic_subunits.done"
        else
            log "WARNING: hypothalamic segmentation failed — will retry on next run"
        fi
    else
        log "Hypothalamic subunits already done, skipping."
    fi

    if [[ ${O_flag} -eq 1 ]]; then
        overlap_report \
            "${mri_dir}/hypothalamic_subunits.v1.mgz" \
            "${scripts_dir}/hypothalamic_subunits_lesion_overlap.txt" \
            "HypothalamicSubunits" \
            "${script_dir}/share/luts/hypothalamic_subunits_lut.txt" \
            "${_lesion_html}"
        log "  [-O] HTML report → ${_lesion_html}"
    fi
fi

# ── Done ──────────────────────────────────────────────────────────────────────
log ""
log "========================================================"
log " KUL_VBG_multiparc.sh complete."
log " Outputs in ${mri_dir}/"
log " Finished: $(date)"
log "========================================================"
