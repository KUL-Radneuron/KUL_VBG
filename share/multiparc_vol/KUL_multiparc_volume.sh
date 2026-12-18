# KUL_multiparc_volume.sh -- volume-only pipeline of KUL_FS_multiparc.sh and KUL_VBG_multiparc.sh -E volume
# (sourced; not run on its own). Keep the KUL_NIS and KUL_VBG copies of share/multiparc_vol/ the same.
# Uses the caller's variables (subj, fs_dir, subj_dir, mri_dir, scripts_dir, t1w_in, ncpu, use_atropos,
# lausanne_dir, glasser_dir, remap_py) and its log/run functions. See the header of KUL_FS_multiparc.sh.
# Every step skips when its output exists, so an interrupted run continues where it stopped.

vp_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
vlt="${kul_py:-python3} ${vp_dir}/vol_label_transfer.py"   # kul_py: the caller's checked python

# fsaverage made volumetric once (all with FreeSurfer's own mri_aparc2aseg / mri_annotation2label on fsaverage)
build_fsaverage_cache() {
    local C=$1 SD=$1/sd fsa=${FREESURFER_HOME}/subjects/fsaverage scale hemi
    [[ -f $C/cache.done ]] && { log "fsaverage atlas cache: ${C}"; return 0; }
    log ""; log "Building the volumetric fsaverage atlas cache (once): ${C}"
    mkdir -p "$SD"; rm -rf "$SD/fsaverage"
    run "cp -rs '${fsa}' '$SD/fsaverage'"     # symlink tree: real (writable) dirs, files are links
    for scale in 1 2 3 4 5; do
        for hemi in lh rh; do run "cp -f '${lausanne_dir}/${hemi}.lausanne2018.scale${scale}.annot' '$SD/fsaverage/label/'"; done
        run "mri_aparc2aseg --s fsaverage --sd '$SD' --annot lausanne2018.scale${scale} --o '$C/lausanne2018.scale${scale}_raw.mgz'"
        run "${vlt} parents '${fsa}/mri/aparc+aseg.mgz' '$C/lausanne2018.scale${scale}_raw.mgz' '$C/lausanne2018.scale${scale}_parents.tsv'"
    done
    for hemi in lh rh; do run "cp -f '${glasser_dir}/${hemi}.HCPMMP1.annot' '$SD/fsaverage/label/'"; done
    run "mri_aparc2aseg --s fsaverage --sd '$SD' --annot HCPMMP1 --o '$C/HCPMMP1+aseg.mgz'"
    run "mri_convert '${fsa}/mri/aparc.a2009s+aseg.mgz' '$C/aparc.a2009s+aseg.mgz'"
    for hemi in lh rh; do run "mri_annotation2label --subject fsaverage --sd '$SD' --hemi ${hemi} --lobesStrict lobes"; done
    run "mri_aparc2aseg --s fsaverage --sd '$SD' --rip-unknown --annot lobes --o '$C/lobes_ctx.mgz'"
    run "${vlt} parents '$C/lobes_ctx.mgz' '${fsa}/mri/aparc+aseg.mgz' '$C/dk2lobe.tsv'"
    # registration images: brain + smoothed cortex ribbon
    run "mri_convert '${fsa}/mri/brain.mgz' '$C/brain.nii.gz'"
    run "mri_binarize --i '${fsa}/mri/aparc+aseg.mgz' --match \$(seq 1000 1035) \$(seq 2000 2035) --o '$C/ctx.nii.gz'"
    run "SmoothImage 3 '$C/ctx.nii.gz' 1 '$C/ctx_s1.nii.gz'"
    touch "$C/cache.done"
}

volume_multiparc() {
    local M=$mri_dir W=$mri_dir/volume_work C=${fs_dir}/.multiparc_vol_fsaverage t scale
    if [[ -f "${scripts_dir}/volume_multiparc.done" ]]; then
        log "volume_multiparc.done exists — nothing to do (delete it to re-run)"
        [[ -f $W/hemifix.done ]] || log "WARNING: this subject was made before the hemisphere repair (hemifix, 16 Dec 2026); its labels may have hemisphere islands next to lesions. To redo it: delete ${subj_dir} and rerun."
        return 0
    fi
    [[ -f "${scripts_dir}/recon-all.done" || -f "${scripts_dir}/recon-all-clinical.done" ]] && { echo "ERROR: ${subj_dir} is a surface-based (recon-all / recon-all-clinical) subject; -E volume would overwrite its files. Use another -f or -s."; exit 1; }
    [[ -z "$t1w_in" || ! -f "$t1w_in" ]] && { echo "ERROR: -V needs -i <T1w.nii.gz>"; exit 1; }
    for t in mri_synthseg mri_synthstrip mri_convert mri_binarize mri_aparc2aseg mri_annotation2label segment_subregions \
             mri_segment_hypothalamic_subunits antsRegistration antsApplyTransforms N4BiasFieldCorrection SmoothImage ExtractRegionFromImageByMask; do
        command -v $t >/dev/null || { echo "ERROR: ${t} not on PATH"; exit 1; }
    done
    [[ $use_atropos -eq 1 ]] && { command -v Atropos >/dev/null || { echo "ERROR: Atropos not on PATH"; exit 1; }; }
    ${kul_py:-python3} -c "import scipy, nibabel, numpy" 2>/dev/null || { echo "ERROR: ${kul_py:-python3} needs scipy, nibabel and numpy for -E volume"; exit 1; }
    mkdir -p "$M/transforms" "$W" "$scripts_dir" "${subj_dir}/stats" "${subj_dir}/label" "${subj_dir}/surf"

    # 1. conformed input (256^3, 1 mm, like recon-all's orig.mgz)
    log ""; log "[-V 1/9] conform"
    [[ -f $M/orig.mgz ]] || run "mri_convert --conform '${t1w_in}' '$M/orig.mgz'"
    [[ -f $M/rawavg.mgz ]] || run "cp '$M/orig.mgz' '$M/rawavg.mgz'"

    # 2. SynthSeg (aseg + DK parcellation, robust) and SynthStrip
    log "[-V 2/9] SynthSeg --parc --robust, SynthStrip"
    if [[ ! -f $M/synthseg.mgz ]]; then
        run "mri_synthseg --i '$M/orig.mgz' --o '$W/synthseg_raw.mgz' --parc --robust --post '$W/synthseg_post.mgz' --vol '${subj_dir}/stats/synthseg.vol.csv' --threads ${ncpu}"
        # SynthSeg answers on a 1 mm grid aligned with its input; resample onto orig.mgz exactly (identity if equal)
        run "mri_vol2vol --mov '$W/synthseg_raw.mgz' --targ '$M/orig.mgz' --regheader --interp nearest --o '$W/synthseg_conf.mgz'"
        # SynthSeg can give a detached patch of one hemisphere the other hemisphere's labels next to a
        # large lesion (a glioma test patient: 8 cm3 of right cortex labelled left). That corrupts the DK regions and
        # mri_cc's midline (CC + fornix). Relabel such islands to the hemisphere that surrounds them.
        run "${vlt} hemifix '$W/synthseg_conf.mgz' '$M/synthseg.mgz'"
        touch "$W/hemifix.done"
    elif [[ ! -f $W/hemifix.done ]]; then
        # synthseg.mgz from a run that predates hemifix: repair it if nothing was built from it yet
        if [[ -f $M/aparc+aseg.mgz ]]; then
            echo "ERROR: ${subj_dir} was started before the hemisphere repair (hemifix) and its labels are already"
            echo "       built from the unrepaired SynthSeg. Delete ${subj_dir} and rerun."
            exit 1
        fi
        run "${vlt} hemifix '$M/synthseg.mgz' '$W/synthseg_hemifix.mgz' && mv -f '$W/synthseg_hemifix.mgz' '$M/synthseg.mgz'"
        touch "$W/hemifix.done"
    fi
    [[ -f $M/brainmask_bin.mgz ]] || run "mri_synthstrip -i '$M/orig.mgz' -m '$M/brainmask_bin.mgz' -t ${ncpu}"

    # 3. aseg family
    log "[-V 3/9] aparc+aseg / aseg"
    [[ -f $M/aparc+aseg.mgz ]] || run "cp '$M/synthseg.mgz' '$M/aparc+aseg.mgz'"
    [[ -f $M/aseg.mgz ]] || run "${vlt} aseg '$M/aparc+aseg.mgz' '$M/aseg.mgz'"
    for t in aseg.auto_noCCseg.mgz aseg.auto.mgz aseg.presurf.mgz; do [[ -f $M/$t ]] || run "cp '$M/aseg.mgz' '$M/$t'"; done

    # 4. intensity images (N4 in the brain mask, WM median -> 110)
    log "[-V 4/9] N4 + intensity scaling -> nu / T1 / norm / brain / brainmask"
    if [[ ! -f $M/norm.mgz ]]; then
        run "mri_convert '$M/orig.mgz' '$W/orig.nii.gz' && mri_convert '$M/brainmask_bin.mgz' '$W/bm.nii.gz'"
        run "N4BiasFieldCorrection -d 3 -i '$W/orig.nii.gz' -x '$W/bm.nii.gz' -s 2 -c [50x50x50x50,1e-7] -b [200] -o '$W/nu.nii.gz'"
        run "mri_convert '$W/nu.nii.gz' '$M/nu.mgz' -odt float"
        run "${vlt} intensity '$M/nu.mgz' '$M/aseg.mgz' '$M/brainmask_bin.mgz' '$M'"
    fi
    for t in brain brainmask; do [[ -f $M/$t.nii.gz ]] || run "mri_convert '$M/$t.mgz' '$M/$t.nii.gz'"; done

    # 4b. corpus callosum (251-255), as recon-all does it: mri_cc on the SynthSeg aseg, then the
    # CC labels into the WM of the aseg family -- before step 7 builds every other atlas from
    # aparc+aseg. KUL_FWT's CC bundles use 251-255 as inclusion regions. (Targets made by an
    # earlier run without this step are patched too.) Not the lausanne2018 files: their MSBP
    # numbering uses 250-252 for brainstem parts, and recon-all's have no CC labels either;
    # step 7 builds them from the aparc+aseg that has the CC, as recon-all does.
    # mri_cc finds the midline where the left and right labels meet. On a glioma test patient
    # SynthSeg's hemisphere mix-up gave a 104 mm wide 'CC'; step 2's hemifix repairs that, and
    # mri_cc then matches recon-all-clinical (4.6 cm3). The result is still checked (cccheck). Last
    # resort if it fails: the CC from fsaverage through the step-6 registration (step 6b), and NO
    # fornix (fsaverage has none): Fx_LT/RT cannot be tracked, 22 recipes lose a fornix exclusion.
    if [[ ! -f $scripts_dir/volume_cc.done && ! -f $W/cc_fallback ]]; then
        run "mri_cc -aseg aseg.auto_noCCseg.mgz -o aseg.auto.mgz -lta '$M/transforms/cc_up.lta' -sdir ${fs_dir} ${subj}"
        local _ccmsg _ccrc=0
        _ccmsg=$(${vlt} cccheck "$M/aseg.auto.mgz" 2>&1) || _ccrc=$?   # '|| ' keeps set -e callers alive
        log "$_ccmsg"
        # cccheck: 0 plausible, 3 implausible (-> fallback); anything else is a crash, not a verdict
        [[ $_ccrc -eq 0 || $_ccrc -eq 3 ]] || { log "ERROR: the CC check itself failed (exit ${_ccrc}, see above)"; exit 1; }
        if [[ $_ccrc -eq 0 ]]; then
            run "${vlt} ccinject '$M/aseg.auto.mgz' '$M/aseg.mgz' '$M/aseg.presurf.mgz' '$M/aparc+aseg.mgz' \\
            '$M/aparc.a2009s+aseg.mgz' '$M/HCPMMP1+aseg.mgz' '$M/wmparc.mgz' '$M/${subj}_lobes.mgz'"
            echo mri_cc > "$scripts_dir/volume_cc.done"
        else
            log "WARNING: mri_cc's corpus callosum is implausible (see above); using fsaverage's CC after the registration (step 6b)."
            log "WARNING: this subject will have NO fornix (label 250): KUL_FWT Fx_LT/Fx_RT cannot be tracked. Check the T1 and $M/synthseg.mgz."
            touch "$W/cc_fallback"
        fi
    fi

    # 5. fsaverage atlases (volumetric, cached per fs_dir)
    log "[-V 5/9] fsaverage atlas cache"
    # one cache per fs_dir, shared by the subjects of a study: a lock so that two subjects started
    # together do not build (rm -rf, rewrite) it at the same time; the second waits, then reuses it
    exec 9>"${fs_dir}/.multiparc_vol_fsaverage.lock"
    flock 9 || { echo "ERROR: cannot lock ${fs_dir}/.multiparc_vol_fsaverage.lock"; exit 1; }
    build_fsaverage_cache "$C"
    flock -u 9; exec 9>&-

    # 6. fsaverage -> subject: rigid + affine (MI), SyN on T1 CC + smoothed cortex ribbon CC
    log "[-V 6/9] ANTs fsaverage -> subject"
    if [[ ! -f $W/fsa2subj_1Warp.nii.gz ]]; then
        run "mri_convert '$M/brain.mgz' '$W/brain.nii.gz'"
        run "mri_binarize --i '$M/aparc+aseg.mgz' --match \$(seq 1000 1035) \$(seq 2000 2035) --o '$W/ctx.nii.gz' && SmoothImage 3 '$W/ctx.nii.gz' 1 '$W/ctx_s1.nii.gz'"
        # fixed images cropped to the brain box + 10 voxels (same voxel grid, ~1/4 of 256^3): ANTs evaluates the
        # metrics on the fixed domain, so this is ~4x faster; outside the box the warp is zero (affine only)
        [[ -f $W/bm.nii.gz ]] || run "mri_convert '$M/brainmask_bin.mgz' '$W/bm.nii.gz'"
        for t in brain ctx_s1; do run "ExtractRegionFromImageByMask 3 '$W/$t.nii.gz' '$W/${t}_crop.nii.gz' '$W/bm.nii.gz' 1 10 >/dev/null"; done
        run "antsRegistration -d 3 --float 1 -o ['$W/fsa2subj_','$W/fsa2subj_Warped.nii.gz'] -n Linear -u 0 -w [0.005,0.995] \
            -r ['$W/brain_crop.nii.gz','$C/brain.nii.gz',1] \
            -t Rigid[0.1] -m MI['$W/brain_crop.nii.gz','$C/brain.nii.gz',1,32,Regular,0.25] -c [1000x500x250x0,1e-6,10] -f 8x4x2x1 -s 3x2x1x0vox \
            -t Affine[0.1] -m MI['$W/brain_crop.nii.gz','$C/brain.nii.gz',1,32,Regular,0.25] -c [1000x500x250x0,1e-6,10] -f 8x4x2x1 -s 3x2x1x0vox \
            -t SyN[0.1,3,0] -m CC['$W/brain_crop.nii.gz','$C/brain.nii.gz',1,4] -m CC['$W/ctx_s1_crop.nii.gz','$C/ctx_s1.nii.gz',1,4] \
            -c [100x70x50x20,1e-6,10] -f 8x4x2x1 -s 3x2x1x0vox"
    fi
    apply_lab() {   # $1 atlas label volume in fsaverage space, $2 output on the subject grid
        antsApplyTransforms -d 3 -i "$1" -r "$W/brain.nii.gz" -o "$2" -n GenericLabel -t "$W/fsa2subj_1Warp.nii.gz" -t "$W/fsa2subj_0GenericAffine.mat"
    }

    # 6b. CC fallback (see 4b): fsaverage's CC (251-255) through the same warp, on the subject's WM
    if [[ -f $W/cc_fallback && ! -f $scripts_dir/volume_cc.done ]]; then
        log "[-V 6b] corpus callosum from fsaverage (mri_cc failed its check)"
        run "mri_convert '${FREESURFER_HOME}/subjects/fsaverage/mri/aseg.mgz' '$W/fsa_aseg.nii.gz' && apply_lab '$W/fsa_aseg.nii.gz' '$W/fsa_aseg_w.nii.gz'"
        run "${vlt} ccfromatlas '$M/aseg.auto_noCCseg.mgz' '$W/fsa_aseg_w.nii.gz' '$M/aseg.auto.mgz'"
        _ccrc=0; _ccmsg=$(${vlt} cccheck "$M/aseg.auto.mgz" 2>&1) || _ccrc=$?
        log "$_ccmsg"
        [[ $_ccrc -eq 0 || $_ccrc -eq 3 ]] || { log "ERROR: the CC check itself failed (exit ${_ccrc}, see above)"; exit 1; }
        [[ $_ccrc -eq 3 ]] && log "WARNING: the fsaverage CC fails the check too; look at $M/aseg.auto.mgz"
        run "${vlt} ccinject '$M/aseg.auto.mgz' '$M/aseg.mgz' '$M/aseg.presurf.mgz' '$M/aparc+aseg.mgz' \\
            '$M/aparc.a2009s+aseg.mgz' '$M/HCPMMP1+aseg.mgz' '$M/wmparc.mgz' '$M/${subj}_lobes.mgz'"
        echo fsaverage > "$scripts_dir/volume_cc.done"
    fi

    # 7. cortical atlases on the SynthSeg cortex
    log "[-V 7/9] Lausanne2018 1-5 (hierarchical within DK), HCPMMP1, a2009s, lobes, wmparc"
    for scale in 1 2 3 4 5; do
        local raw=$W/lausanne2018.scale${scale}_raw.mgz out=$M/lausanne2018.scale${scale}+aseg.mgz lut=${lausanne_dir}/label-L2018_desc-scale${scale}_atlas_FreeSurferColorLUT.txt
        [[ -f $out ]] && continue
        run "mri_convert '$C/lausanne2018.scale${scale}_raw.mgz' '$W/l${scale}.nii.gz' && apply_lab '$W/l${scale}.nii.gz' '$W/l${scale}_w.nii.gz'"
        run "${vlt} transfer '$M/aparc+aseg.mgz' '$W/l${scale}_w.nii.gz' '$raw' --parents '$C/lausanne2018.scale${scale}_parents.tsv'"
        if [[ -f "$lut" ]]; then
            run "${kul_py:-python3} ${remap_py} --input '$raw' --lh_annot ${lausanne_dir}/lh.lausanne2018.scale${scale}.annot --rh_annot ${lausanne_dir}/rh.lausanne2018.scale${scale}.annot --lut '$lut' --output '$out'"
        else
            run "cp '$raw' '$out'"
        fi
    done
    if [[ ! -f $M/HCPMMP1+aseg.mgz ]]; then
        run "mri_convert '$C/HCPMMP1+aseg.mgz' '$W/hcp.nii.gz' && apply_lab '$W/hcp.nii.gz' '$W/hcp_w.nii.gz'"
        run "${vlt} transfer '$M/aparc+aseg.mgz' '$W/hcp_w.nii.gz' '$M/HCPMMP1+aseg.mgz'"
    fi
    if [[ ! -f $M/aparc.a2009s+aseg.mgz ]]; then
        run "mri_convert '$C/aparc.a2009s+aseg.mgz' '$W/a2009s.nii.gz' && apply_lab '$W/a2009s.nii.gz' '$W/a2009s_w.nii.gz'"
        run "${vlt} transfer '$M/aparc+aseg.mgz' '$W/a2009s_w.nii.gz' '$M/aparc.a2009s+aseg.mgz'"
    fi
    if [[ ! -f $M/${subj}_lobes.mgz ]]; then   # = mri_aparc2aseg --annot lobes --labelwm --hypo-as-wm (KUL_FWT VOI scripts)
        run "${vlt} lobes '$M/aparc+aseg.mgz' '$C/dk2lobe.tsv' '$W/lobes_ctx.mgz'"
        run "${vlt} labelwm '$W/lobes_ctx.mgz' '$M/${subj}_lobes.mgz' --hypo-as-wm"
    fi
    [[ -f $M/wmparc.mgz ]] || run "${vlt} labelwm '$M/aparc+aseg.mgz' '$M/wmparc.mgz'"

    # 8. subregions + hypothalamus + fornix (FreeSurfer volume tools on this subject dir)
    log "[-V 8/9] thalamic nuclei, brainstem, hippocampus/amygdala, hypothalamus, CC/fornix"
    ls "$M"/ThalamicNuclei*FSvoxelSpace.mgz >/dev/null 2>&1 || run "segment_subregions thalamus --cross ${subj} --sd ${fs_dir} --threads ${ncpu}"
    ls "$M"/brainstemSsLabels*.mgz >/dev/null 2>&1 || run "segment_subregions brainstem --cross ${subj} --sd ${fs_dir} --threads ${ncpu}"
    ls "$M"/lh.hippoAmygLabels*FSvoxelSpace.mgz >/dev/null 2>&1 || run "segment_subregions hippo-amygdala --cross ${subj} --sd ${fs_dir} --threads ${ncpu}"
    ls "$M"/hypothalamic_subunits_seg*.mgz >/dev/null 2>&1 || run "mri_segment_hypothalamic_subunits --s ${subj} --sd ${fs_dir} --threads ${ncpu}"
    if [[ ! -f $M/${subj}_Fx_aseg.mgz ]]; then
        if [[ -f $W/cc_fallback ]]; then
            # mri_cc -f would place the fornix with the same failed midline: write the aseg with the
            # fallback CC and no fornix (label 250), so fornix VOIs are empty (KUL_FWT warns) not wrong
            log "WARNING: no fornix segmentation (mri_cc failed on this brain); ${subj}_Fx_aseg.mgz has no label 250"
            run "cp '$M/aseg.auto.mgz' '$M/${subj}_Fx_aseg.mgz'"
        else
            run "mri_cc -aseg aseg.auto_noCCseg.mgz -o ${subj}_Fx_aseg.mgz -sdir ${fs_dir} -f -force ${subj}"
        fi
    fi

    # 9. tissue probability maps
    log "[-V 9/9] GM/WM/CSF maps from the SynthSeg posteriors$([ $use_atropos -eq 1 ] && echo ' + Atropos')"
    if [[ ! -f $M/tissue_gm.nii.gz ]]; then
        run "mri_vol2vol --mov '$W/synthseg_post.mgz' --targ '$M/orig.mgz' --regheader --interp trilin --o '$W/post.nii.gz'"
        run "${vlt} tissue '$W/post.nii.gz' '${vp_dir}/synthseg_post_labels.txt' '$W/tissue'"
        if [[ $use_atropos -eq 1 ]]; then
            run "cp '$W/tissue_csf.nii.gz' '$W/tissue_1.nii.gz' && cp '$W/tissue_gm.nii.gz' '$W/tissue_2.nii.gz' && cp '$W/tissue_wm.nii.gz' '$W/tissue_3.nii.gz'"
            run "Atropos -d 3 -a '$W/nu.nii.gz' -x '$W/bm.nii.gz' -i PriorProbabilityImages[3,'$W/tissue_%d.nii.gz',0.25] -c [5,0] -m [0.1,1x1x1] -o ['$W/atropos_seg.nii.gz','$W/atropos_post%d.nii.gz'] -k Gaussian -p Socrates[1]"
            run "cp '$W/atropos_post1.nii.gz' '$M/tissue_csf.nii.gz' && cp '$W/atropos_post2.nii.gz' '$M/tissue_gm.nii.gz' && cp '$W/atropos_post3.nii.gz' '$M/tissue_wm.nii.gz'"
        else
            for t in gm wm csf; do run "cp '$W/tissue_${t}.nii.gz' '$M/tissue_${t}.nii.gz'"; done
        fi
    fi

    touch "${scripts_dir}/volume_multiparc.done"
    log ""; log "========================================================"
    log " volume-only multiparc (-E volume) complete. Outputs in ${M}/  (work files: ${W})"
    log " Finished: $(date)"; log "========================================================"
}
