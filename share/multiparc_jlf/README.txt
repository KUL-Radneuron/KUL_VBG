JLF-volume engine (multi-atlas joint label fusion) of KUL_FS_multiparc.sh (KUL_NIS) and KUL_VBG_multiparc.sh (KUL_VBG):
-E JLF-volume (old name: -E jlf; inside the code, done flags and work folder it is still called jlf).
User guides: docs/KUL_FS_multiparc/KUL_FS_multiparc.md (KUL_NIS) and docs/KUL_VBG_multiparc/KUL_VBG_multiparc.md (KUL_VBG).
Keep the two copies of this folder the same. Files:
  KUL_multiparc_jlf.sh        the pipeline (sourced by both multiparc scripts)
  KUL_jlf_build_library.sh    makes the atlas library from finished FreeSurfer + multiparc subjects
  jlf_tools.py                helpers: library atlas, brain masks, white matter, ranking, cropping, label maps from the fusion
  KUL_jlf_validate.py         Dice against a reference, per label, with a summary
Related: KUL_multiparc_check_outputs.sh (KUL_NIS) checks that a subject has every file and label the later steps read.

What it does. No FreeSurfer reconstruction and no surfaces; the only deep learning is the brain extraction (HD-BET). Output
names, label numbers and the 1 mm 256^3 grid are those of the other engines.
  1. conform (mri_convert), N4 of the head
  2. brain extraction: HD-BET (Apache-2.0; GPU when nvidia-smi finds one, else CPU without test-time augmentation, about
     1 min). Its mask, widened by 2 voxels as the library brains are, plus the lesion, drives steps 3-6.
     KUL_JLF_BET=library: the heads of 5 atlases registered to the subject, majority vote (no deep learning, about 5 min,
     less precise); synthstrip: SynthStrip. auto (default) = hdbet when HD-BET is found, else library.
  3. N4 inside the brain; white matter from a 3-class intensity model (k-means), its median scaled to 110
  4. affine registration of every atlas (one thread each, fixed seed); the KUL_JLF_K (15) most similar ones go on
  5. SyN (cross-correlation) of those, fixed seed; a lesion mask is left out of the metric. Labels are warped with
     GenericLabel, images with Linear.
  6. antsJointFusion of aparc+aseg with the corpus callosum (251-255) and the fornix (250)
  7. the other maps: each voxel is a vote of the atlases with the fusion's own weights, among the atlases whose tissue class
     agrees with the fused aparc+aseg there (Lausanne: all five scales from the same atlas, so the scales nest; a2009s and
     HCPMMP1: tissue class). One fusion serves every map, so all maps agree with each other, and memory does not grow with
     the 1000 labels of Lausanne scale 5. Thalamus, brainstem, hippocampus/amygdala and hypothalamus subregions are voted
     by all atlases. wmparc is derived: each white matter voxel takes the nearest cortical region within 5.5 mm.
  8. cortex refinement (KUL_JLF_RIBBON=0 turns it off): voxels on the border of the cortex move to cortex, white matter or
     outside, from intensity models of these tissues and the smoothed fused labels. New cortex takes the nearest cortical
     region; every map follows. Lesion voxels are not touched. About 20 s.
  9. output brain mask (brainmask, brain, norm): the HD-BET mask itself (not widened), the lesion and every non-CSF label.
Files FreeSurfer writes on a finer grid (ThalamicNuclei.mgz, brainstemSsLabels.mgz, ?h.hippoAmygLabels.mgz) are 1 mm copies
here. Not made: surfaces, annotations, stats, the subregion volume tables, hippocampal CA/HBT/FS60 variants.

Settings (environment): KUL_JLF_LIBRARY (-L), KUL_JLF_K (15), KUL_JLF_BET (auto), KUL_HDBET (hd-bet), KUL_JLF_SEED (1),
KUL_JLF_KEEP (1 = keep mri/jlf_work, about 2 GB), KUL_JLF_EXCLUDE (atlas ids to leave out), KUL_JLF_RIBBON (1).
Every step writes to a temporary name and is skipped when its output exists, so an interrupted run continues.

The library. KUL_jlf_build_library.sh -f <subjects_dir> -t <table.tsv> -o <library>; then -L <library> or KUL_JLF_LIBRARY.
  It holds scans of people. Keep it local, under the terms of the datasets it was made from: not in git, not in a container
  image. Never put a subject in the library that you also want to compare with it (KUL_JLF_EXCLUDE leaves atlases out).
  Atlas image: the subject's own T1, bias corrected, white matter 110, brain only (realT1.norm.mgz). recon-all-clinical's
  norm.mgz is not usable: its thalamus and ventricles are painted white. The corpus callosum and fornix come from
  share/fs_subregions/KUL_fs_realT1.sh, not from mri_cc alone. Look at every atlas before you use it: a bad one spoils the
  fusion. The library tested below: 40 healthy brains labelled by recon-all-clinical + multiparc, 16 from OASIS-1 (ages
  22-89), 12 from HCP Young Adult and 12 controls aged 7-18.

Intensities. antsJointFusion compares patches with Pearson correlation (-m PC), so gain and offset do not matter; bias fields
and contrast differences do, hence N4 and the same scaling on both sides.

Repeatability. Fixed seeds and single-threaded affine steps make the registrations repeatable. HD-BET on the GPU is not
bit-repeatable (one voxel in a test), and that small difference carries through: a repeat run of one subject agreed at a
median Dice of 0.994 for the DK regions and 0.998 for deep grey matter (before the seeds: 0.94 and 0.99).

This build of antsRegistration (2.4.4.post20) crashes when a stage that ends at a reduced resolution is followed by another
stage. Every stage here ends at full resolution with 0 iterations. antsJointFusion cuts the names of its posterior images at
255 characters: they go to a short folder under /tmp. It numbers the weight images from the last atlas to the first;
jlf_tools.py finish checks this on every run.

Validation (December 2026; 28 subjects not in the library, 16 threads + GPU, 24-36 min and about 2.5 GB per subject; every
subject passed KUL_multiparc_check_outputs.sh). Median Dice over subjects, each subject the median over its regions.
  8 healthy controls (7-18 y) against full recon-all + multiparc; recon-all-clinical against full recon-all in 12 other
  controls of the same study in brackets:
    deep grey 0.91 (0.89), cortex as a whole 0.92, DK regions 0.82 (0.81), brainstem 0.93, lobes 0.87,
    brainstem parts 0.94, thalamic nuclei 0.75 (0.76), hippocampus/amygdala parts 0.66 (0.68), wmparc 0.82 (0.84),
    a2009s 0.74 (0.76), HCPMMP1 0.67 (0.75), Lausanne 1-5 0.83 / 0.79 / 0.73 / 0.65 / 0.55 (0.82 / 0.81 / 0.78 / 0.75 / 0.70).
    Lausanne nesting: 100 / 99.5 / 99.1 / 98.9 % of cortical voxels lie in the right parcel of the next coarser scale.
  20 adults of OASIS-TRT-20 (Mindboggle, manual DKT labels): deep grey 0.82, cortex as a whole 0.90, cortical regions 0.75
    (DKT borders differ from DK in places, which lowers this).
  One patient with a lesion (-M): no failure.
  So: good for deep grey matter, brainstem, DK, lobes, Lausanne 1-2 and wmparc; HCPMMP1 and Lausanne 4-5 are weak (in
  HCPMMP1 19 % and in Lausanne 5 39 % of the regions score below 0.5).
Not tested: other lesion types (mass effect, oedema, resection cavities), older adults and children outside the library's
range, other scanners, other K than 15, HD-BET without a GPU in the full pipeline, tractography with these labels. The
licence of HD-BET's trained weights has not been checked (its code is Apache-2.0).
