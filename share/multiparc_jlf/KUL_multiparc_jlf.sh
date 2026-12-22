# KUL_multiparc_jlf.sh -- multi-atlas joint label fusion engine of KUL_FS_multiparc.sh and KUL_VBG_multiparc.sh,
# -E JLF-volume (old name jlf, still the name inside: done flag, work folder)
# (sourced; not run on its own). Keep the KUL_NIS and KUL_VBG copies of share/multiparc_jlf/ the same.
# No FreeSurfer reconstruction; deep learning only for the brain extraction (HD-BET): ANTs registers a library of healthy brains that were labelled by
# FreeSurfer + multiparc to the subject, and joint label fusion (antsJointFusion, Wang & Yushkevich 2013) combines
# their labels. Needs a library made with KUL_jlf_build_library.sh. See README.txt.
#
# Uses the caller's variables (subj, fs_dir, subj_dir, mri_dir, scripts_dir, t1w_in, ncpu, kul_py) and log/run. Also:
#   KUL_JLF_LIBRARY   the library folder (option -L)
#   KUL_JLF_K         number of atlases used, the most similar ones (default 15; the plan is to tune it)
#   KUL_JLF_LESION    lesion mask on the T1's grid: left out of the registration metric (option -l/-M, see the caller)
#   KUL_JLF_BET       auto (default: hdbet when HD-BET is found, else library), hdbet, library (5 atlas heads, majority
#                     vote) or synthstrip
#   KUL_HDBET         the hd-bet command (default: hd-bet on PATH). HD-BET (Apache-2.0) runs on the GPU when nvidia-smi
#                     finds one, else on the CPU without test-time augmentation (about 1 min)
#   KUL_JLF_SEED      random seed of the registrations (default 1): repeat runs agree closely (HD-BET on a GPU is not
#                     bit-repeatable, so they are not identical)
#   KUL_JLF_EXCLUDE   atlas ids not to use, space separated (validation: leave one out)
#   KUL_JLF_KEEP      1 = keep the warped atlases in mri/jlf_work
# Every step writes to a temporary name and is skipped when its output exists, so an interrupted run continues.

# only functions here: run directly, it prints the text above
if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then sed -n '1,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 0; fi

jlf_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# one antsRegistration job (run by xargs; all settings come from the environment)
#   bet    <atlas>  whole head, affine + coarse SyN; brings the atlas brain mask and white matter
#   affine <atlas>  brain, rigid + affine
#   syn    <atlas>  brain, SyN (cross-correlation) from that affine; brings every label map
_jlf_job() {
    local what=$1 a=$2 A="$JLF_LIB/atlases/$2" o m n x=() t
    export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=$JLF_T
    o="$JLF_W/$a"; mkdir -p "$o"
    [[ -f $o/$what.done ]] && return 0
    # every stage ends at full resolution with 0 iterations: this ANTs crashes when a stage that ends at a
    # reduced resolution is followed by another one
    local LIN="-c [500x250x100x0,1e-6,10] -f 8x4x2x1 -s 3x2x1x0vox"
    case $what in
    bet)
        t="$JLF_W/head.nii.gz"; m="$A/head.nii.gz"
        antsRegistration -d 3 --float 1 -u 1 -w [0.005,0.995] --random-seed "$JLF_SEED" -r ["$t","$m",1] \
            -t Rigid[0.1]  -m MI["$t","$m",1,32,Regular,0.2] $LIN \
            -t Affine[0.1] -m MI["$t","$m",1,32,Regular,0.2] $LIN \
            -t SyN[0.2,3,0] -m CC["$t","$m",1,3] -c [60x30x0,1e-6,8] -f 6x3x1 -s 3x1.5x0vox -o "$o/bet_" || return 1
        for n in headmask headwm; do
            antsApplyTransforms -d 3 -i "$A/$n.nii.gz" -r "$t" -n Linear -t "$o/bet_1Warp.nii.gz" -t "$o/bet_0GenericAffine.mat" -o "$o/$n.nii.gz" || return 1
        done; rm -f "$o"/bet_*Warp.nii.gz ;;
    affine)
        t="$JLF_W/brain_c.nii.gz"; m="$A/T1.nii.gz"; [[ -n $JLF_X ]] && x=(-x ["$JLF_X",NULL])
        antsRegistration -d 3 --float 1 -u 0 --random-seed "$JLF_SEED" -r ["$t","$m",1] "${x[@]}" \
            -t Rigid[0.1]  -m MI["$t","$m",1,32,Regular,0.2] -c [500x250x0,1e-6,10] -f 8x4x1 -s 3x2x0vox \
            -t Affine[0.1] -m MI["$t","$m",1,32,Regular,0.2] -c [500x250x50x0,1e-6,10] -f 8x4x2x1 -s 3x2x1x0vox -o "$o/reg_" || return 1
        antsApplyTransforms -d 3 -i "$m" -r "$t" -n Linear -t "$o/reg_0GenericAffine.mat" -o "$o/T1_affine.nii.gz" || return 1 ;;
    syn)
        t="$JLF_W/brain_c.nii.gz"; m="$A/T1.nii.gz"; [[ -n $JLF_X ]] && x=(-x ["$JLF_X",NULL])
        antsRegistration -d 3 --float 1 -u 0 --random-seed "$JLF_SEED" -r "$o/reg_0GenericAffine.mat" "${x[@]}" \
            -t SyN[0.1,3,0] -m CC["$t","$m",1,$JLF_CC] -c [$JLF_SYN,1e-6,10] -f 8x4x2x1 -s 3x2x1x0vox -o "$o/syn_" || return 1
        x=(-t "$o/syn_1Warp.nii.gz" -t "$o/reg_0GenericAffine.mat")
        antsApplyTransforms -d 3 -i "$m" -r "$t" -n Linear "${x[@]}" -o "$o/T1.nii.gz" || return 1
        for m in "$A"/*.nii.gz; do
            n=$(basename "$m" .nii.gz); case $n in T1|head|headmask|headwm|wm|mask|wmparc) continue ;; esac   # wmparc is made from aparc+aseg
            antsApplyTransforms -d 3 -i "$m" -r "$t" -n GenericLabel "${x[@]}" -o "$o/$n.nii.gz" -u ushort || return 1
        done; rm -f "$o"/syn_*Warp.nii.gz ;;
    esac
    touch "$o/$what.done"
}
export -f _jlf_job

# run jobs of one kind for a list of atlases, as many at a time as fit in -n threads
_jlf_jobs() {
    local what=$1 p a bad=(); shift
    # mutual-information stages (bet, affine) give the same result only on one thread; SyN (CC) nearly so on several
    if [[ $what == syn ]]; then JLF_T=$(( ncpu < 4 ? ncpu : 4 )); else JLF_T=1; fi
    p=$(( ncpu / JLF_T )); [[ $what == syn && ${KUL_JLF_JOBS:-0} -gt 0 ]] && p=$KUL_JLF_JOBS
    export JLF_T
    log "  ${what}: $# atlases, ${p} at a time with ${JLF_T} threads"
    printf '%s\n' "$@" | xargs -P "$p" -I{} bash -c '_jlf_job "$1" "$2" > "$JLF_W/$2.$1.log" 2>&1' _ "$what" {} || true
    for a in "$@"; do [[ -f $JLF_W/$a/$what.done ]] || bad+=("$a"); done
    if [[ ${#bad[@]} -gt 0 ]]; then log "  WARNING: ${what} failed for: ${bad[*]} (see ${JLF_W}/<atlas>.${what}.log)"; fi
    return 0
}

jlf_multiparc() {
    local M=$mri_dir W=$mri_dir/jlf_work L=${KUL_JLF_LIBRARY:-} K=${KUL_JLF_K:-15} bet=${KUL_JLF_BET:-auto} t a n ids=() all=() args=() t0=$SECONDS
    local J="${kul_py:-python3} ${jlf_dir}/jlf_tools.py"
    if [[ -f "${scripts_dir}/jlf_multiparc.done" ]]; then log "jlf_multiparc.done exists — nothing to do (delete ${subj_dir} to redo it)"; return 0; fi
    [[ -n "$L" && -s "$L/library.tsv" && -f "$L/library.done" ]] || { log "ERROR: -E JLF-volume needs an atlas library (-L or \$KUL_JLF_LIBRARY) made with share/multiparc_jlf/KUL_jlf_build_library.sh; got '${L}'"; exit 1; }
    [[ -n "$t1w_in" && -f "$t1w_in" ]] || { log "ERROR: -E JLF-volume needs the T1w image"; exit 1; }
    for t in antsRegistration antsApplyTransforms antsJointFusion N4BiasFieldCorrection ThresholdImage mri_convert mri_vol2vol; do
        command -v $t >/dev/null || { log "ERROR: ${t} not on PATH"; exit 1; }; done
    L=$(cd "$L" && pwd); mkdir -p "$M" "$W" "$scripts_dir" "${subj_dir}"/{stats,label,surf}
    while IFS=$'\t' read -r a _; do
        [[ $a == id || -z $a || $a == \#* ]] && continue
        [[ " ${KUL_JLF_EXCLUDE:-} " == *" $a "* || $a == "$subj" ]] && { log "  atlas ${a} left out"; continue; }
        all+=("$a")
    done < "$L/library.tsv"
    [[ ${#all[@]} -ge 5 ]] || { log "ERROR: only ${#all[@]} usable atlases in ${L}"; exit 1; }
    export JLF_SEED=${KUL_JLF_SEED:-1} JLF_LIB=$L JLF_W=$W JLF_X="" JLF_CC=${KUL_JLF_CC:-2} JLF_SYN=${KUL_JLF_SYN:-100x70x50x10}
    export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=$ncpu
    log ""; log "Joint label fusion: ${#all[@]} atlases in the library, the ${K} most similar are used"

    log "[jlf 1/7] conform"
    [[ -f $M/orig.mgz ]] || run "mri_convert --conform '${t1w_in}' '$M/orig.part.mgz' && mv '$M/orig.part.mgz' '$M/orig.mgz'"
    [[ -f $M/rawavg.mgz ]] || run "cp '$M/orig.mgz' '$M/rawavg.mgz'"
    if [[ ! -f $W/head.nii.gz ]]; then
        run "mri_convert '$M/orig.mgz' '$W/orig.nii.gz' -odt float"
        run "N4BiasFieldCorrection -d 3 -i '$W/orig.nii.gz' -s 4 -c '[50x50x30,1e-6]' -b '[200]' -o '$W/head.part.nii.gz' && mv '$W/head.part.nii.gz' '$W/head.nii.gz'"
    fi
    if [[ -n "${KUL_JLF_LESION:-}" && ! -f $W/lesion.nii.gz ]]; then
        run "mri_vol2vol --mov '${KUL_JLF_LESION}' --targ '$W/orig.nii.gz' --regheader --nearest --o '$W/lesion.nii.gz'"
    fi

    local hdbet=${KUL_HDBET:-hd-bet}
    if [[ $bet == auto ]]; then if command -v "$hdbet" >/dev/null 2>&1; then bet=hdbet; else bet=library; fi; fi
    [[ $bet != hdbet ]] || command -v "$hdbet" >/dev/null 2>&1 || { log "ERROR: KUL_JLF_BET=hdbet, but '${hdbet}' is not found (KUL_HDBET)"; exit 1; }
    log "[jlf 2/7] brain extraction (${bet})"
    if [[ $bet == hdbet && ! -f $W/mask.nii.gz ]]; then
        # HD-BET, widened by 2 voxels as the library masks are (brain tissue + 2 voxels); one GPU job at a time
        local dev="-device cpu --disable_tta"; nvidia-smi -L >/dev/null 2>&1 && dev="-device cuda"
        rm -rf "${W:?}/hdbet"; mkdir -p "$W/hdbet"
        run "flock '${TMPDIR:-/tmp}/kul_jlf_hdbet.lock' '${hdbet}' -i '$W/orig.nii.gz' -o '$W/hdbet/brain.nii.gz' ${dev} --save_bet_mask --no_bet_image \
            || '${hdbet}' -i '$W/orig.nii.gz' -o '$W/hdbet/brain.nii.gz' -device cpu --disable_tta --save_bet_mask --no_bet_image"
        local hm; hm=$(ls "$W"/hdbet/*bet*.nii.gz 2>/dev/null | head -n 1)
        [[ -n $hm ]] || { log "ERROR: HD-BET wrote no mask"; exit 1; }
        run "${J} widen '$hm' '${W}/lesion.nii.gz' 2 '$W/mask.part.nii.gz' && mv '$W/mask.part.nii.gz' '$W/mask.nii.gz'"
    fi
    if [[ ! -f $W/mask.nii.gz ]]; then
        # 5 atlases spread over the library table (sorted by age there); they also give the certain white matter
        n=${#all[@]}; ids=(); for t in 0 1 2 3 4; do ids+=("${all[$(( (2*t+1)*n/10 ))]}"); done
        _jlf_jobs bet "${ids[@]}"
        args=(); for t in headmask headwm; do for a in "${ids[@]}"; do [[ -f $W/$a/bet.done ]] && args+=("'$W/$a/$t.nii.gz'"); done; done
        [[ ${#args[@]} -ge 6 ]] || { log "ERROR: brain extraction: fewer than 3 atlas heads could be registered"; exit 1; }
        run "${J} headmask '$W/mask_lib.nii.gz' '$W/wm.nii.gz' $(( ${#args[@]} / 2 )) ${args[*]}"
        if [[ $bet == synthstrip ]]; then
            run "mri_synthstrip -i '$W/head.nii.gz' -m '$W/mask_ss.nii.gz' -t ${ncpu} && cp '$W/mask_ss.nii.gz' '$W/mask.nii.gz'"
        else run "cp '$W/mask_lib.nii.gz' '$W/mask.nii.gz'"; fi
    fi

    log "[jlf 3/7] N4 in the brain, white matter median 110"
    if [[ ! -f $W/brain_c.nii.gz ]]; then
        run "N4BiasFieldCorrection -d 3 -i '$W/orig.nii.gz' -x '$W/mask.nii.gz' -s 3 -c '[50x50x50x50,1e-7]' -b '[200]' -o '$W/nu.nii.gz'"
        [[ -f $W/wm.nii.gz ]] || run "${J} wmseg '$W/nu.nii.gz' '$W/mask.nii.gz' '$W/wm.nii.gz'"
        run "${J} scale '$W/nu.nii.gz' '$W/wm.nii.gz' none '$W/T1.nii.gz' && ${J} scale '$W/nu.nii.gz' '$W/wm.nii.gz' '$W/mask.nii.gz' '$W/brain.nii.gz'"
        run "${J} crop '$W/mask.nii.gz' '$W/mask.nii.gz' 8 '$W/mask_c.nii.gz'"
        if [[ -f $W/lesion.nii.gz ]]; then
            run "ThresholdImage 3 '$W/lesion.nii.gz' '$W/notlesion.nii.gz' 0 0 1 0 && ${J} crop '$W/notlesion.nii.gz' '$W/mask.nii.gz' 8 '$W/notlesion_c.nii.gz'"
        fi
        run "${J} crop '$W/brain.nii.gz' '$W/mask.nii.gz' 8 '$W/brain_c.nii.gz'"
    fi
    [[ -f $W/notlesion_c.nii.gz ]] && JLF_X="$W/notlesion_c.nii.gz"

    log "[jlf 4/7] affine registration of all atlases, ranking"
    if [[ ! -f $W/ranking.tsv ]]; then
        _jlf_jobs affine "${all[@]}"
        args=(); for a in "${all[@]}"; do [[ -f $W/$a/affine.done ]] && args+=("'$W/$a/T1_affine.nii.gz'"); done
        run "${J} rank '$W/brain_c.nii.gz' '$W/mask_c.nii.gz' '$W/ranking.part.tsv' ${args[*]} && mv '$W/ranking.part.tsv' '$W/ranking.tsv'"
    fi
    mapfile -t ids < <(head -n "$K" "$W/ranking.tsv" | cut -f1)
    log "  atlases used: ${ids[*]}"

    log "[jlf 5/7] SyN registration of ${#ids[@]} atlases"
    _jlf_jobs syn "${ids[@]}"
    all=("${ids[@]}"); ids=(); for a in "${all[@]}"; do [[ -f $W/$a/syn.done ]] && ids+=("$a"); done
    [[ ${#ids[@]} -ge 3 && $(( ${#ids[@]} * 10 )) -ge $(( ${#all[@]} * 7 )) ]] || { log "ERROR: only ${#ids[@]} of ${#all[@]} atlases registered"; exit 1; }
    printf '%s\n' "${ids[@]}" > "$W/ids.txt"

    log "[jlf 6/7] joint label fusion (aparc+aseg + corpus callosum + fornix)"
    if [[ ! -f $W/fused.nii.gz ]]; then
        args=(); for a in "${ids[@]}"; do args+=("-g '$W/$a/T1.nii.gz' -l '$W/$a/aparc+aseg+fx.nii.gz'"); done
        # antsJointFusion cuts the names of the posterior images (not used, but it must write them to write the weights)
        # at 255 characters: they go to a short path
        local post; post=$(mktemp -d /tmp/kul_jlf.XXXXXX)
        run "antsJointFusion -d 3 -t '$W/brain_c.nii.gz' ${args[*]} -x '$W/mask_c.nii.gz' -a 0.1 -b 2 -c 1 -p ${KUL_JLF_PATCH:-2} -s ${KUL_JLF_SEARCH:-2} -m PC \
            -o ['$W/fused.part.nii.gz','$W/fusedT1.nii.gz','$post/p%05d.nii.gz','$W/weight%02d.nii.gz'] -v 0"
        rm -rf "${post:?}"; run "mv '$W/fused.part.nii.gz' '$W/fused.nii.gz'"
    fi

    log "[jlf 7/7] label maps"
    run "${J} finish '$W' '$W/ids.txt' '$M' '$subj' '$M/orig.mgz'"
    # FreeSurfer also writes the subregions on a finer grid under these names; here they are the same 1 mm maps
    run "cp '$M/ThalamicNuclei.FSvoxelSpace.mgz' '$M/ThalamicNuclei.mgz' && cp '$M/brainstemSsLabels.FSvoxelSpace.mgz' '$M/brainstemSsLabels.mgz' \
        && cp '$M/lh.hippoAmygLabels.FSvoxelSpace.mgz' '$M/lh.hippoAmygLabels.mgz' && cp '$M/rh.hippoAmygLabels.FSvoxelSpace.mgz' '$M/rh.hippoAmygLabels.mgz'"
    run "mri_convert '$W/T1.nii.gz' '$M/T1.mgz' -odt uchar --no_scale 1 && mri_convert '$W/T1.nii.gz' '$M/nu.mgz' -odt uchar --no_scale 1"
    # the output brain: the brain-extraction mask itself (the widened one was only for registration), lesion and labels
    local bm; bm=$(ls "$W"/hdbet/*bet*.nii.gz 2>/dev/null | head -n 1)
    run "${J} outmask '$W/brain.nii.gz' '${bm:-none}' '$W/lesion.nii.gz' '$M/aparc+aseg.mgz' '$W/brain_out.nii.gz'"
    for t in norm brain brainmask; do run "mri_convert '$W/brain_out.nii.gz' '$M/${t}.mgz' -odt uchar --no_scale 1"; done
    for t in brain brainmask; do run "mri_convert '$M/${t}.mgz' '$M/${t}.nii.gz'"; done
    { echo "library: $(sha1sum "$L/library.tsv" | cut -c1-12)"; echo "atlases: ${ids[*]}"; echo "minutes: $(( (SECONDS-t0)/60 ))"; } > "$scripts_dir/jlf_multiparc.info"
    if [[ ${KUL_JLF_KEEP:-0} -ne 1 ]]; then for a in "$W"/*/; do rm -rf "${a:?}"; done; rm -f "$W"/weight*.nii.gz; fi
    touch "${scripts_dir}/jlf_multiparc.done"
    log ""; log "========================================================"
    log " multi-atlas label fusion (-E JLF-volume) complete in $(( (SECONDS-t0)/60 )) min. Outputs in ${M}/"
    log " Finished: $(date)"; log "========================================================"
}
