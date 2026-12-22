# KUL_VBG_multiparc.sh

Labels a T1-weighted brain scan with a full set of atlases and subregions, all on
the same 1 mm grid with FreeSurfer's file names and label numbers:

- aseg and the Desikan-Killiany (DK) cortical regions (`aparc+aseg.mgz`)
- Destrieux (`aparc.a2009s+aseg.mgz`), Glasser HCP-MMP1 (`HCPMMP1+aseg.mgz`) and
  Lausanne 2018 scales 1–5 (`lausanne2018.scale{1-5}+aseg.mgz`)
- white matter regions (`wmparc.mgz`) and lobes (`<subject>_lobes.mgz`)
- thalamic nuclei, brainstem parts, hippocampus and amygdala subregions, and
  hypothalamic subunits
- corpus callosum and fornix (`<subject>_Fx_aseg.mgz`, read by KUL_FWT)

It works on a finished FreeSurfer subject (recon-all, recon-all-clinical or
FastSurfer, for example one made by `KUL_VBG.sh` on the lesion-filled T1), or,
with `-T`, makes the base segmentation itself. With `-O -l <lesion>` it also
writes lesion overlap reports. KUL_FWT reads its outputs. KUL_NIS has the same
tool as `KUL_FS_multiparc.sh`, with the same engines.

## Quick start

```bash
# atlases for an existing FreeSurfer subject, with lesion overlap reports
KUL_VBG_multiparc.sh -S sub-P01 -f <fs_subjects_dir> -n 16 -O -l <lesion_mask.nii.gz>

# no reconstruction yet: default engine recon-all-clinical
KUL_VBG_multiparc.sh -S sub-P01 -f <fs_subjects_dir> -T <T1w.nii.gz> -n 16

# no surfaces, multi-atlas label fusion; the lesion mask (on the T1's grid) is
# left out of the registration and used for the overlap reports
KUL_VBG_multiparc.sh -S sub-P01 -f <fs_subjects_dir> -T <T1w.nii.gz> -n 16 \
    -E JLF-volume -L <atlas_library> -O -l <lesion_mask.nii.gz>
```

`KUL_VBG_multiparc.sh -h` lists every option. KUL_NIS's
`KUL_multiparc_check_outputs.sh -f <subjects_dir> -s <subject>` checks that a
subject has every file and label the later steps read.

## Choosing an engine (`-E`, with `-T`)

The engine makes the base segmentation; the atlases and subregions are then
added in the same way for all engines.

| Engine | What it does | Time | Surfaces |
|---|---|---|---|
| `clinical` (default) | recon-all-clinical: SynthSeg + SynthSR + SynthSurf. Any contrast or resolution, robust to motion and pathology | about 1 h, CPU | yes |
| `recon-all` | classic `recon-all -all`. Best for clean, high-resolution 3D T1 | 5–6 h | yes |
| `fastsurfer` | FastSurfer + `recon-all -make all` | fastest with a GPU | yes |
| `FS-volume` | FreeSurfer's SynthSeg 2 for aseg and DK; the other atlases are moved from fsaverage with ANTs | about 1 h | no |
| `JLF-volume` | HD-BET brain extraction, then ANTs registers the 15 most similar brains of an atlas library and antsJointFusion combines their labels | about 30 min with 16 threads and a GPU | no |

- Engine names ignore case and accept `_` for `-` (`FS_volume`, `fs-volume`).
  The old names `volume` and `jlf` still work.
- A subject that already has a finished reconstruction or volume parcellation
  keeps it, whatever `-E` says; only the atlases and subregions are run. Delete the
  subject folder to redo it with another engine.
- **Do not mix engines in one analysis.** The two volume engines write the same
  files, but they place the fine atlases (Lausanne 4–5, HCPMMP1) differently
  from the surface-based engines.

### When to use a volume engine

- `JLF-volume`: when surfaces are not needed or fail (lesions, motion, low
  resolution), when a run must be fast, or when you want labels that follow
  manually checked atlases rather than one network's prediction. It needs an
  atlas library (below). A lesion mask given with `-l` is left out of the
  registration and kept inside the brain mask.
- `FS-volume`: for templates, and for scans where surfaces fail and no atlas
  library is available.

## JLF-volume in more detail

Steps: conform and bias-correct the T1; extract the brain with HD-BET; scale
white matter to 110; register all library atlases (affine) and keep the 15 most
similar; register those non-linearly (SyN); fuse aparc+aseg, corpus callosum and
fornix with antsJointFusion; derive every other map from the same fusion
weights; refine the cortex borders against the image. Labels are moved with
`GenericLabel` interpolation. Technical notes:
[share/multiparc_jlf/README.txt](/share/multiparc_jlf/README.txt).

### The atlas library

The library is a set of healthy brains that were labelled by FreeSurfer and
multiparc. It holds people's scans, so it is **not** in this repository or in a
container image: build it locally, under the terms of the datasets you use.

```bash
share/multiparc_jlf/KUL_jlf_build_library.sh -f <subjects_dir> -t <table.tsv> -o <library>
```

`<table.tsv>` lists the subject folders (first column) and their ages (second
column). Look at every atlas before you use it: a bad one spoils the fusion.
Pass the library with `-L <library>` or `export KUL_JLF_LIBRARY=<library>`.

### Settings

All optional, as environment variables:

| Variable | Default | Meaning |
|---|---|---|
| `KUL_JLF_LIBRARY` | – | the library (same as `-L`) |
| `KUL_JLF_K` | 15 | number of atlases fused |
| `KUL_JLF_BET` | `auto` | brain extraction: `hdbet` (`auto` picks it when found), `library` (5 atlas heads, no deep learning, less precise) or `synthstrip` |
| `KUL_HDBET` | `hd-bet` | the HD-BET command; it uses the GPU when `nvidia-smi` finds one, else the CPU (about 1 min) |
| `KUL_JLF_SEED` | 1 | random seed of the registrations |
| `KUL_JLF_KEEP` | 0 | 1 keeps the work folder `mri/jlf_work` (about 2 GB) |

### How accurate it is

Tested in December 2026 on 28 subjects that were not in the library, with a
library of 40 brains (OASIS-1 adults aged 22–89, HCP Young Adult, and children
and adolescents aged 7–18). Every run finished and passed the output check.
Numbers are median Dice (0 = no overlap, 1 = identical).

| Structure | JLF-volume vs full recon-all (8 controls, 7–18 y) | recon-all-clinical vs full recon-all (12 other controls) |
|---|---|---|
| Deep grey matter | 0.91 | 0.89 |
| DK regions | 0.82 | 0.81 |
| Brainstem parts | 0.94 | – |
| Thalamic nuclei | 0.75 | 0.76 |
| Hippocampus/amygdala parts | 0.66 | 0.68 |
| White matter regions | 0.82 | 0.84 |
| a2009s | 0.74 | 0.76 |
| HCPMMP1 | 0.67 | 0.75 |
| Lausanne 1 / 3 / 5 | 0.83 / 0.73 / 0.55 | 0.82 / 0.78 / 0.70 |

- Against manual labels in 20 adults (OASIS-TRT-20): deep grey matter 0.82,
  cortex as a whole 0.90, cortical regions 0.75.
- One patient with a lesion was processed without failure.
- Repeat runs of the same scan agree at Dice 0.994 (DK) but are not
  bit-identical, because HD-BET on a GPU is not.
- **Use with care:** HCPMMP1 and Lausanne 4–5. In HCPMMP1, 19 % of the regions
  score below 0.5, and in Lausanne 5, 39 %.
- **Not tested yet:** other lesion types (mass effect, oedema, resection
  cavities), ages outside the library, other scanners, tractography with these
  labels.

## Outputs

In `<fs_subjects_dir>/<subject>/mri/`, for every engine:

| File | Content |
|---|---|
| `aparc+aseg.mgz` | aseg + DK cortical regions |
| `aparc.a2009s+aseg.mgz`, `HCPMMP1+aseg.mgz` | Destrieux, Glasser HCP-MMP1 |
| `lausanne2018.scale{1-5}+aseg.mgz` | Lausanne 2018 |
| `wmparc.mgz`, `<subject>_lobes.mgz` | white matter regions, lobes |
| `ThalamicNuclei.FSvoxelSpace.mgz`, `brainstemSsLabels.FSvoxelSpace.mgz`, `?h.hippoAmygLabels.FSvoxelSpace.mgz`, `hypothalamic_subunits_seg.v1.mgz` | subregions |
| `<subject>_Fx_aseg.mgz` | aseg with corpus callosum and fornix |
| `brainmask.mgz`, `norm.mgz`, `T1.mgz` | brain and intensity images |
| `tissue_{gm,wm,csf}.nii.gz` | GM/WM/CSF maps (volume engines only) |

The volume engines make no surfaces, annotations or stats tables. Done flags in
`scripts/`: `recon-all.done` or `recon-all-clinical.done`, `volume_multiparc.done`
(FS-volume), `jlf_multiparc.done` (JLF-volume), plus one per atlas step.

Colour tables for freeview: `atlasses/New/atlases/lausanne2008/*_FreeSurferColorLUT.txt`
and `atlasses/New/atlases/glasser/HCPMMP1+aseg_FreeSurferColorLUT.txt` (the same
table as `share/luts/glasser_freeview_lut.txt`), for example:

```bash
freeview -v mri/HCPMMP1+aseg.mgz:colormap=lut:lut=<KUL_VBG>/share/luts/glasser_freeview_lut.txt
```

`share/luts/*_lut.txt` (number and name) are read by the lesion overlap reports.

## Requirements

- FreeSurfer 8 (`FREESURFER_HOME` set) and a Python with numpy, scipy and
  nibabel (`KUL_PYTHON`, else python3 on PATH, the conda env `scilpy` or fspython)
- volume engines: ANTs; JLF-volume also an atlas library and, recommended,
  HD-BET with a GPU
