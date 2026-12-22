# To do

Ideas, unfinished work and tests for KUL_VBG. Remove an entry when it is done and
describe the change in `CHANGELOG.md`. No participant names, IDs or local paths here.

## To finish

- **FreeSurfer 8.2.0 `mri_aparc2aseg`** can stop at random with
  `MatrixMultiply: m1 is null` (threads share a cache without a lock).
  `KUL_VBG.sh` limits it to 8 threads in one step; `KUL_VBG_multiparc.sh` does not.
  A tested patch exists: report it to FreeSurfer, and add it to the container image.

## Tests to run

- **JLF-volume** (`KUL_VBG_multiparc.sh -E JLF-volume`): other lesion types (mass
  effect, oedema, resection cavities), older adults, tractography with its labels.
  Check the licence of HD-BET's trained weights before it goes into a container image.
- **Parcellation:** KUL_NIS's `KUL_multiparc_check_outputs.sh` on one JLF-volume and
  one recon-all-clinical subject.

## Ideas

- **Help text:** `KUL_VBG_cook_template.sh` should print a guide without options and
  with `-h`.
