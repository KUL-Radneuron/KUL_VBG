FS-volume engine (volume-only, FreeSurfer's SynthSeg + ANTs) of KUL_FS_multiparc.sh (KUL_NIS) and KUL_VBG_multiparc.sh
(KUL_VBG): -E FS-volume (old name: -E volume, still the name inside: done flag, work folder; KUL_FS_multiparc.sh -V is
the same). Keep the two copies of this folder the same. Files:
  KUL_multiparc_volume.sh      the pipeline (sourced by both multiparc scripts)
  vol_label_transfer.py        label helpers (hierarchical atlas transfer, --labelwm in volume, lobes, aseg, intensity, tissue,
                               hemisphere repair: hemifix; corpus callosum: cccheck, ccfromatlas, ccinject)
  synthseg_post_labels.txt     label of each SynthSeg 2.0 posterior volume, in file order. Valid for --robust (and --fast),
                               where SynthSeg sorts the labels (np.unique of models/synthseg_segmentation_labels_2.0.npy);
                               the default (non-robust) model orders them differently. -V always uses --robust.

Test (7 Dec 2026, a 1 mm population T1 template, -n 4 on a fully loaded 32-core box): all outputs made, 250 min total.
  SynthSeg+SynthStrip ~10 min; fsaverage->subject ANTs ~170 min (since then the fixed images are cropped to the brain
  box, ~1/4 of the voxels); Lausanne/HCPMMP1/a2009s/lobes/wmparc transfer ~30 min; thalamus/brainstem/hippo-amygdala/
  hypothalamus/mri_cc ~35 min. Lausanne label sets equal recon-all mode (MSBP thalamic sub-nuclei and hypothalamus
  are not made by either); deep GM -> GM in the tissue maps (thalamus GM 0.97).

Validation (7 Dec 2026): -V vs recon-all + multiparc on the same hybrid population T1 template (same conformed grid).
  -V run: 77 min at -n 8 (ANTs 28 min after cropping). recon-all: 15 defect holes, 1.2 h.
  Dice median: subcortical 0.90; DK cortical 0.77; wmparc 0.76; Lausanne s1 0.79, s3 0.71, s5 0.55; a2009s 0.67; HCPMMP1 0.63.
  Cortex ribbon Dice 0.84 (SynthSeg cortex ~7% larger). On voxels both call cortex, the same label: DK 92%, Lausanne s1 91%,
  s3 81%, s5 62%, a2009s 81%, HCPMMP1 74%. So: good for coarse atlases; fine atlases (Lausanne s4-5, HCPMMP1) differ from
  the surface-based (sphere.reg) placement and should not be mixed with recon-all-derived parcellations in one analysis.

Corpus callosum and fornix (16 Dec 2026). Until then -V made no CC labels (251-255), which KUL_FWT's CC bundles use
  as inclusion regions. Step 4b runs mri_cc as recon-all does and writes the CC into the WM of aseg, aparc+aseg and
  (step 7) every atlas built from it (vol_label_transfer.py ccinject); step 8 makes the fornix file (mri_cc -f).
  The lausanne2018 files get no CC labels (none in recon-all's either; MSBP uses 250-252 for brainstem parts).
  Hemisphere repair (step 2, hemifix). mri_cc finds the midline where left and right labels meet. On a glioma
  test patient SynthSeg labelled an 8 cm3 detached patch of right cortex next to the tumour as LEFT cortex (and
  left DK regions); mri_cc then labelled a 104 mm wide, 25 cm3 'CC' and a 7 cm3 'fornix', and the left DK regions
  contained right cortex. hemifix relabels every detached island of one hemisphere that is surrounded by the
  other hemisphere. Glioma patient: 88 islands, 10314 voxels; left DK labels on recon-all-clinical's right cortex 4702 -> 440
  voxels; mri_cc then gives a 4.6 cm3, 9 mm wide CC (recon-all-clinical: 4.6 cm3; Dice 0.88) and a fornix.
  Healthy control: 5 islands, 65 voxels, atlas Dice vs recon-all unchanged (+-0.004, run-to-run); CC 4.1 cm3, Dice
  0.86. The fornix of mri_cc -f is a rough helper even in recon-all (15-345 voxels across one control cohort): in -V it
  covers fornix body and columns under the CC (the control: 686 voxels; recon-all 169, labelling the body as CC).
  The CC is still checked (cccheck: 1.5-9 cm3, <= 20 mm L-R). Last resort if it fails: step 6b takes fsaverage's CC
  through the step-6 warp onto the subject's WM (ccfromatlas) and the fornix file has NO label 250 (fsaverage has
  no fornix), so KUL_FWT cannot track Fx_LT/RT; the log warns. scripts/volume_cc.done says which (mri_cc | fsaverage).
  Checked against every (atlas, label) KUL_FWT's track_recipes_v2 use: both test subjects have all of them except the
  six recon-all also lacks.

Failure handling (16 Dec 2026).
  - Python: the multiparc scripts pick a python that has nibabel, numpy and scipy ($KUL_PYTHON, python3 on PATH, the
    conda env ${KUL_PYTHON_ENV:-scilpy}, fspython) and pass it in as kul_py; none found -> they stop at the start.
  - cccheck exits 0 (plausible), 3 (implausible -> fsaverage fallback, with warnings) or anything else (a crash: the
    run stops; it is not taken for an implausible CC).
  - hemifix writes volume_work/hemifix.done. A subject whose synthseg.mgz predates hemifix gets it on resume if nothing
    was built from it yet; otherwise the run stops and asks to redo the subject. Finished subjects made before it get a
    warning in the log.
  - Cortex voxels whose DK region has no atlas child after the warp get the nearest atlas cortex label of their
    hemisphere (never their DK id, which another atlas's numbering would misread).
  - The fsaverage cache (<fs_dir>/.multiparc_vol_fsaverage) is built under a lock (<fs_dir>/.multiparc_vol_fsaverage.lock),
    so subjects started together do not build it at the same time.
