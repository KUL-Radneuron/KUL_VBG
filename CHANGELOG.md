# Changelog

## KUL_VBG_v2 (replaces `KUL_VBG_2.0`)

v2 development history consolidated into a single commit on top of dev; the
entries below are the detailed change log.

- **Base:** `dev` @ `f3782ec`, the commit the v2 work started from (also the
  current `dev` tip).
- **Compare:**
  - everything v2 changes: `git diff f3782ec..KUL_VBG_v2`
  - against `dev`: `git diff dev...KUL_VBG_v2`
  - commits: `git log --oneline dev..KUL_VBG_v2`
- **Move an existing clone:** `git fetch origin && git switch -c KUL_VBG_v2 origin/KUL_VBG_v2`,
  then delete the old local branch (`git branch -D KUL_VBG_2.0`).
  Never merge or pull the old branch into the new one.
- **Container:** `Docker/Dockerfile` pins `VBG_BRANCH=KUL_VBG_v2` and the commit
  of this branch. The image tag stays `kul_vbg:2.0` and the SIF
  `KUL_VBG_2.0.sif`. Replace any image, `.docker.tar` or SIF built from the old
  branch with a rebuild from this one (`cd Docker && ./build.sh --sif`).
- **Installer:** now `Rad-dude/KUL_software_setup` (successor of `KUL_Linux_setup`);
  `Docker/README.md` and the Dockerfile comment point there.


## Unreleased (2026-12-22 — JLF-volume engine, FS-volume name, subregions on the real T1, multiparc user guide)

- **New engine `-E JLF-volume`** (multi-atlas joint label fusion, no surfaces, no FreeSurfer reconstruction):
  HD-BET brain extraction, ANTs registration of the 15 most similar brains of a local atlas library
  (`-L` or `KUL_JLF_LIBRARY`), one antsJointFusion of aparc+aseg + corpus callosum + fornix, and every other map
  voted with the same fusion weights; cortex borders refined against the image; fixed registration seeds. Same
  output names and label numbers as the other engines; about 30 min with 16 threads and a GPU. A lesion mask
  is left out of the registration and kept inside the brain mask. Code in `share/multiparc_jlf/` (the same in
  KUL_NIS and KUL_VBG); the library is made locally with `share/multiparc_jlf/KUL_jlf_build_library.sh` and is
  never committed or put in a container. Validation (28 subjects outside the library, one lesion patient) and
  limits: the user guide and `share/multiparc_jlf/README.txt`. HCPMMP1 and Lausanne 4–5 are weak.
- **`-E volume` is now called `-E FS-volume`** (it runs FreeSurfer's SynthSeg). Engine names ignore case and
  accept `_` for `-`; the old names `volume` and `jlf` still work, and done flags and work folders keep their
  names (`volume_multiparc.done`, `jlf_multiparc.done`), so existing subjects are recognised.
- **Subregions, corpus callosum and fornix on the real T1** (`share/fs_subregions/KUL_fs_realT1.sh`).
  recon-all-clinical repaints `norm.mgz` (thalamus, ventricles and white matter all 110), so `segment_subregions`
  lost the thalamic nuclei and midbrain, and `mri_cc` found 10–60 % of the corpus callosum and misplaced the
  fornix. Now: subregions on `mri/realT1.norm.mgz` (the subject's own T1, N4, white matter 110), corpus callosum
  from `mri_cc` on `synthSR.norm.mgz`, fornix from `mri_sclimbic_seg`. In 6 controls, against full recon-all:
  thalamic nuclei Dice 0.50 → 0.81, brainstem parts 0.69 → 0.90, hippocampus/amygdala parts 0.48 → 0.68.
  Subjects made earlier with recon-all-clinical keep their old subregions, corpus callosum and fornix until those
  steps are redone. Subjects of recon-all or FastSurfer are unchanged.
- `KUL_VBG_multiparc.sh`: new option `-L <library>`; with `-E JLF-volume`, `-l` is also the lesion left out
  of the registration. Help text rewritten (engines, settings).
- `KUL_VBG.sh -M`: subregions on the real T1 as above, and it now also makes `<subject>_Fx_aseg.mgz`
  (corpus callosum + fornix, read by KUL_FWT).
- New user guide `docs/KUL_VBG_multiparc/KUL_VBG_multiparc.md`, linked from the README.
- `KUL_VBG_multiparc.sh` without options prints its guide, and the helper scripts in `share/` print what they are for
  when run directly.
- New `TODO.md`: ideas, unfinished work and tests.
- FS-volume: the fornix now comes from `mri_sclimbic_seg`, so a subject whose `mri_cc` failed still gets one.

## Unreleased (2026-12-22 — freeview colour table for the HCPMMP1 (Glasser) parcellation)

- New `atlasses/New/atlases/glasser/HCPMMP1+aseg_FreeSurferColorLUT.txt`: a FreeSurfer-format colour table for
  `HCPMMP1+aseg.mgz`, as the Lausanne folder has for each scale. Load it with
  `freeview -v <subj>/mri/HCPMMP1+aseg.mgz:colormap=lut:lut=atlasses/New/atlases/glasser/HCPMMP1+aseg_FreeSurferColorLUT.txt`.
  It lists all 406 labels the volume can hold: the subcortical and corpus callosum labels with FreeSurfer's
  names and colours, `ctx-lh-unknown`/`ctx-rh-unknown` (1000/2000), and the 360 parcels (left 1001–1180,
  right 2001–2180: 1000 or 2000 plus the annot index, as `mri_aparc2aseg` numbers them) with the names and
  colours of the annots.
- New `atlasses/New/atlases/glasser/make_glasser_lut.py` regenerates it from the annots in the folder and
  FreeSurfer's colour table (its argument: `$FREESURFER_HOME/FreeSurferColorLUT.txt`).
- Checked: every label of a recon-all and of a `-E JLF-volume` `HCPMMP1+aseg.mgz` is in the table.
- `share/luts/glasser_freeview_lut.txt` now holds the same full table. It listed only the 360
  parcels, so freeview left the subcortical labels and 1000/2000 uncoloured. `share/luts/glasser_lut.txt`
  (number and name, read by the VBG reports) is unchanged.

## Unreleased (2026-12-16 — KUL_VBG_multiparc.sh: recon-all-clinical by default)

- `-T <T1>` now runs recon-all-clinical by default; new `-E clinical|recon-all|fastsurfer`
  chooses the engine (FastSurfer was not available here before).
- A finished reconstruction is recognised by `scripts/recon-all.done` or
  `scripts/recon-all-clinical.done`; the preflight accepts either.
- `share/fs_clinical/KUL_recon_all_clinical_finish.sh` (same file as in KUL_NIS) checks
  the recon-all-clinical outputs, adds `nu.mgz` (copy of `synthSR.mgz`, for the
  hypothalamus segmentation) and writes `scripts/recon-all-clinical.done`.
- The reconstruction runs through a short `/tmp` symlink to the subjects dir
  (FreeSurfer 8.2.0 `mris_register` long-path crash, as in `KUL_VBG.sh`).
- `KUL_VBG.sh -P`: see `-P 5` in the next entry.

## Unreleased (2026-12-16 — KUL_VBG.sh -P 5 recon-all-clinical; -E volume)

### `KUL_VBG.sh -P 5`: recon-all-clinical (the recommended parcellation)

- Runs `recon-all-clinical.sh` (SynthSeg + SynthSR + SynthSurf, FreeSurfer >= 7.4, about
  1 h) on the VBG-filled T1, in the same SUBJECTS_DIR as `-P 1` (through the short `/tmp`
  symlink). `share/fs_clinical/KUL_recon_all_clinical_finish.sh` checks the outputs, adds
  `nu.mgz` and writes `scripts/recon-all-clinical.done`; then `real_T1.mgz` and
  `Lmask_T1_bin.mgz` as for `-P 1`.
- It has surfaces, aparc, a2009s and wmparc, so the lobe overlap report, `-M` and `-O`
  run as with `-P 1`; they (and `KUL_VBG_QC.py`) accept either done marker. An unfinished
  subject dir is removed before a new recon-all-clinical run.
- `-P 1-4` are unchanged. KUL_NIS (`run_vbg.txt`) now uses `-P 5` by default. The
  Docker/Apptainer examples stay at `-P 1` until the image is rebuilt and checked with
  recon-all-clinical.

### `KUL_VBG_multiparc.sh -E volume`

- Volume-only engine (no surfaces), the same `share/multiparc_vol/` as KUL_NIS
  `KUL_FS_multiparc.sh -E volume`; `-A` refines the tissue maps with Atropos. After it,
  the per-step done files are written so the surface-based steps skip and `-O` reports
  run on the volume-only atlases.

### recon-all-clinical brain mask completed to the whole brain

- recon-all-clinical writes `brainmask.mgz` / `brain.mgz` / `norm.mgz` for the cerebrum
  only (brainstem ~10%, cerebellum ~7% covered), which breaks tractography that uses them
  and the brainstem subfield segmentation (it reads `norm.mgz`).
  `KUL_recon_all_clinical_fullbrain` (in `share/fs_clinical/`, same file as KUL_NIS)
  fills them out with aseg (no CSF) and `synthSR.norm.mgz`, keeping the originals as
  `*.cerebrum.mgz`. It runs at the end of every new reconstruction. `KUL_VBG.sh -P 5`
  and `KUL_VBG_multiparc.sh` also patch an existing recon-all-clinical subject, and
  remake the brainstem and thalamus subsegmentations if they were made before the patch.
- Corpus callosum (251-255) and fornix (250) via `mri_cc` as in recon-all, after a
  hemisphere repair of the SynthSeg labels (`hemifix`: next to a large lesion SynthSeg can
  give a patch of one hemisphere the other hemisphere's labels, which also bent the
  `mri_cc` midline). A plausibility check stays, with an fsaverage CC (no fornix) as the
  last resort; see the KUL_NIS changelog. Same `share/multiparc_vol/` code as KUL_NIS.

### Audit fixes (2026-12-16)

- `KUL_VBG_multiparc.sh` picks a python with nibabel, numpy (and scipy for `-E volume`):
  `$KUL_PYTHON`, `python3`, the conda env `${KUL_PYTHON_ENV:-scilpy}`, `fspython`; it
  stops at the start if none has them. The MSBP remap and the overlap report use it.
- recon-all-clinical patch: its done marker (`brainmask.cerebrum.mgz`) is written last, so
  a crash halfway no longer leaves a half-patched subject that counts as done (details in
  the KUL_NIS changelog; same `share/fs_clinical/` file).
- Volume mode: a CC-check crash stops the run, older subjects get hemifix, leftover cortex
  voxels no longer keep their DK id, the fsaverage cache is built under a lock (KUL_NIS
  changelog).
- FastSurfer (`-E fastsurfer`) runs through a short symlink, like recon-all.
- `KUL_VBG_QC.py`: removed a nibabel resample of the masks that always failed silently
  (`resample_from_to` was never imported, and it gave the mask the volume's affine); the
  QC already used, and still uses, the nearest-neighbour zoom.
- Usage header of `KUL_VBG_multiparc.sh` lists `-E volume` and `-A`.

## Unreleased (2026-10-10 — the archive route published the build tarball's path)

### Docker/build.sh — absolute `docker-archive://` source leaked into the SIF
With the false "truncated" rejection fixed, conversions take the archive route
again, and `apptainer inspect` on the result showed
`org.label-schema.usage.singularity.deffile.from` set to the tarball's absolute path on the build host:
the same builder-path leak the 2026-09-28d entry fixed for the flatten route,
which was the only route in use then. The archive route now runs
`apptainer build` from the tarball's directory with a relative
`docker-archive://` source (the SIF path is made absolute first); the label is
now `KUL_VBG_2.0.docker.tar`.

## Unreleased (2026-10-09 — every BIDS session was written out as ses-01)

### KUL_VBG.sh — `-b -s <ses>` named all outputs `_ses-01`
In BIDS mode with `-s`, `ses_long` was hard-coded to `_ses-0${num_sessions}` with
`num_sessions=1` (a leftover from 2020 testing), so the session suffix was always
`_ses-01` whatever `-s` said. Inputs were read from the right `ses-<ses>/anat`, but
`output_VBG/`, `proc_VBG/` and the FreeSurfer/FastSurfer/SynthSeg subject were all
named `<sub>_ses-01`: a second session of the same subject overwrote the first
unless each run was given its own `-o`/`-m`.

Fixed: `ses_long=_ses-${ses}`. Single-session runs with `-s 01` are unchanged;
`-s 2` now writes `<sub>_ses-2`. Found while looping VBG over multi-session data
(MSLesSeg time points).

### KUL_VBG.sh — with `-o`/`-m`, sessions still shared one folder
`output_d` and `preproc` are built from `-o`/`-m` near the top of the script, before
the session block sets `ses_long`, and the session block only rebuilds them when
`-o`/`-m` are *not* given. So with `-o`/`-m`, every session of a subject used
`output_VBG/<sub>` and `proc_VBG/<sub>`, and the second session failed outright:
recon-all refused to re-run the existing temporary subject `<sub>_temp`. Both paths
are now rebuilt right after the session block. Verified on two DLBS waves of one
subject with a shared `-o`/`-m`: before, both runs used `sub-dlbs1007` and wave 2
exited with "You are trying to re-run an existing subject"; after, they wrote
`sub-dlbs1007_ses-wave1` and `sub-dlbs1007_ses-wave2`.

### KUL_VBG.sh — `-P 4` (SynthSeg) never finished
The SynthSeg block re-inserts the lesion (label 99) using
`<prefix>_brain_mask_cleaned_minL_conn.nii.gz` and `<prefix>_L_mask_reori_scaled99.nii.gz`,
but both were only made in the recon-all post-processing block, which `-P 4` skips
("SynthSeg has no surfaces"). Every `-P 4` run therefore aborted in its last step
(`fslmaths … -mas`: "No image files match", exit 134) after ~1 h 45 min of
processing. The block now makes the two inputs when missing, and the re-insertion
is no longer nested inside the "SynthSeg already done" check, so re-running a
failed subject completes it in seconds. `mri_synthseg` also gets `--keepgeom`:
without it SynthSeg resamples to 1 mm, and the T1-space masks would not fit for
any T1 that is not 1 mm isotropic. Verified on two DLBS waves: both finish, label
99 has exactly the mask's voxel count, parcellation on the T1 grid.

### KUL_VBG.sh — the QC report found none of a `-s` run's files
`KUL_VBG_QC.py` was called with `-s ${subj}` and `-o ${str_op}`. With `-s` the files
are prefixed `<sub>_ses-<ses>`, so every lookup missed ("no lesion mask found —
cannot compute metrics"); and `${str_op}` is a file prefix, not the output
directory, so the final fill was missed in every run. Now `-s ${subj}${ses_long}`
and `-o ${output_d}`: 12 of 13 inputs found (was 0).

### Docker/build.sh — a complete `docker save` archive was rejected as truncated
The completeness check required one blob per layer, but identical layers (here the
empty layer `sha256:5f70bf18…`, three times) are stored once. A complete archive
(20 layers, 18 distinct, 21 blobs) was rejected three times and the build fell back
to the flatten route, which prints ~140 harmless `tar` ownership errors. The check
now counts distinct layer digests; the archive route then verified every layer.

### Docker/Dockerfile — a `VBG_COMMIT` bump rebuilt FreeSurfer and FastSurfer
`ARG VBG_REPO/VBG_BRANCH/VBG_COMMIT` were declared at the top of the final stage,
and a changed ARG invalidates the cache of every later `RUN` in that stage. They are
now declared just above the KUL_VBG clone, so a bump only redoes the clone onwards.

### Docker/entrypoint.sh — the host environment leaked into Apptainer runs
Apptainer merges the host environment into the container by default. On a
neuroimaging host that broke VBG twice, without `--cleanenv`:

- a host `TMPDIR` that does not exist in the container made `mktemp` fail and
  recon-all die in `rca-config2csh`;
- a host `FSL_DIR` survived, and sourcing `SetUpFreeSurfer.sh` (which copies
  `FSL_DIR` into `FSLDIR` unless `FS_OVERRIDE=1`) undid the entrypoint's
  `FSLDIR=/opt/fsl`; ~30 min into VBG, `fslswapdim` called the host's `fslval`
  and exited 127 — both sessions of the test subject failed there.

An audit (`printenv` inside the SIF with and without `--cleanenv`) found the same
pattern for `FSL_BIN`, `MINC_*`, `MNI_*`, `PERL5LIB`, `FUNCTIONALS_DIR` (host
FreeSurfer MNI tools, also put on `PATH`) and `PYTHONPATH` (host MRtrix3 modules,
imported by every python in the image); `LD_LIBRARY_PATH`/`LD_PRELOAD` from module
systems would be worse still. The entrypoint now:

- drops host variables in those families (FSL, FreeSurfer, MINC/MNI, Perl,
  python, conda, linker, ANTs/ITK, MRtrix, `LOCPATH`, caches) before setting the
  image's own, including `FSLTCLSH`, `FSLWISH`, `FSLMULTIFILEQUIT`, `VBG_PYENV`,
  which were not pinned before; `KUL_VBG_KEEP_HOST_ENV=1` disables this;
- sources `SetUpFreeSurfer.sh` with `FS_OVERRIDE=1`, re-asserts `FSLDIR` and the
  licence found earlier, then sets `FS_OVERRIDE=0` so later login shells keep it;
- sets `PYTHONNOUSERSITE=1` (no packages from the bound `~/.local`), a writable
  `MPLCONFIGDIR`, and falls back to `/tmp` for an unusable `TMPDIR`;
- starts `bash`/`sh` without reading the host's `~/.profile`/`~/.bashrc` (they
  re-added `~/.local/bin`, conda and site tool trees to `PATH`).

Verified: with the full host environment the tool variables inside the SIF now
match a `--cleanenv` run exactly, `fslswapdim` succeeds, licences bound at either
`/licence/license.txt` or `/license/license.txt` are kept, and Docker is unchanged.

## Unreleased (2026-09-28d — the SIF published the builder's own filesystem layout)

### Docker/build.sh — an absolute `From:` leaks a username and drive layout into the image
`apptainer inspect` on the shipped SIF showed

```
org.label-schema.usage.singularity.deffile.from: <build-host path>/.vbg_sifbuild/sandbox
```

apptainer stores the def file inside the SIF and derives that label from it, so an
absolute `From:` publishes the build host's paths — a username and drive layout —
to anyone who inspects the image. Irrelevant to users and not ours to share,
especially for an image intended for a public or access-controlled repository.

Fixed by writing `From: sandbox` (relative) and running the pack step with the
scratch directory as its working directory. The output path is resolved to an
absolute one first, so a relative `--sif-path` does not land inside the scratch
tree and get deleted with it. Verified with apptainer 1.5.3 on a throwaway
sandbox: the label reduces to `sandbox`.

Audited the rest of the image at the same time, for a deposit that will be shared:

- **No patient data.** Nothing in the filesystem matches the test subjects' names.
- **No FreeSurfer licence key.** `/licence/license.txt` is a 0-byte placeholder
  and the FreeSurfer path is a symlink to it, as intended.
- **No credentials.** No `.netrc`, `.git-credentials` or shell history; `/root/.ssh`
  exists but is empty.
- **`/etc/passwd` is clean** — checked against squashfs ground truth via
  `unsquashfs`, which shows the stock `ubuntu:x:1000:1000:Ubuntu` entry. A
  passwd entry for the user running it *appears* under `apptainer exec`, even with
  `--containall`, but that is apptainer's runtime passwd injection, not something
  baked into the image. Worth knowing before anyone else reports it as a leak.
- The maintainer e-mail in the labels and def file is deliberate authorship
  metadata, already public in the repository headers, and is kept.

## Unreleased (2026-09-28c — container validated end to end on a clinical subject)

First full run of the rebuilt SIF on a clinical dataset:
`-z T1 -n 24 -B 1 -P 1 -M -H -t -O`, inputs bound read-only, outputs to a
scratch dir. **5.4 hours, zero `Fail (exit …)`, zero `[error]`, QC verdict PASS**
(the single warning is the `dark_voxel_fraction` check, informational by design).

All six stage markers were written — `recon-all`, `multiscale_parc`,
`thalamic_nuclei`, `brainstem_subregions`, `hippo_amygdala`,
`hypothalamic_subunits` — which also exercises the FreeSurfer 8.2.0 patch, since
those subregion segmentations are exactly what silently produced nothing in the
unpatched image.

**Thread cap confirmed:** all seven `mri_aparc2aseg` calls ran `--threads 8`
while the pipeline used 24 threads, and none crashed.

**Overlap fix confirmed, and the old reports are wrong.** On the same dataset,
the old report placed most of the lesion in unlabelled space, the signature of a
mask sitting about 1.5 cm off in native space; the new report lists anatomically
coherent structures.

**Any `-O` overlap report produced before 2026-09-20 should be regenerated.**

Note for future readers: `WARNING: shape mismatch — parc (256,256,256) vs lesion
(208,288,288), resampling lesion to parc space` is expected on every run. The
parcellation is in FreeSurfer's conformed 256^3 space and the lesion is native;
`resample_from_to` maps between them by world coordinates. The old bug was a mask
with the wrong *affine*, which world-coordinate resampling reproduced faithfully.

## Unreleased (2026-09-28b — flatten-route cleanup failed on subuid-owned files, failing a successful build)

### Docker/build.sh — `rm -rf` on the sandbox cannot remove what `--map-auto` created
The 2026-09-28 rebuild built the image, passed the smoke test and wrote a
complete 15 GB SIF ("Build complete"), then exited 1 — never printing
`SIF built via the flatten route` and never running the SIF verification or the
licence-gate check.

Cause: the flatten route extracts the rootfs under
`unshare --map-auto --map-root-user`, so files land owned by mapped subuids
(`100999`... from the build host's subuid range). The plain `rm -rf` that
followed cleared most of the tree and then failed on ~80 paths under
`var/cache/man`, `run/systemd` and `home/ubuntu`, which an unprivileged user
cannot unlink from outside that namespace. Under `set -e` that turned a finished
build into exit 1, with the verification steps skipped.

It passed on 2026-09-20 because the `unshare --map-auto` probe failed there and
the extraction fell back to plain `tar --no-same-owner`, leaving everything owned
by the invoking user. The host kernel moved 7.0.0-31 → 7.0.0-34 between the two
runs, so the fallback silently stopped being taken — the cleanup was always
wrong, and only the fallback had been hiding it.

Fixed with a `_rm_work` helper used at all five cleanup sites: plain `rm -rf`
first (correct when the extraction fell back to plain tar), then the same
`unshare --map-auto --map-root-user`, then a warning rather than an error. It
never aborts the build, because a leftover scratch directory must not fail a
finished SIF.

Verified by hand on the 2026-09-28 SIF, since `build.sh` never reached its own
checks: all tools present, QC deps, torch, FastSurfer checkpoints, Glasser annot,
`segment_subregions` runs, the licence gate still refuses, and
`mri_aparc2aseg --threads ${_a2a_threads}` is present at all three call sites.

## Unreleased (2026-09-28 — `docker save` writes a silently incomplete archive; SIF route is now selectable and builds are logged)

### Docker/build.sh — the "corrupt layer" was a truncated export, not a bad blob
The SIF conversion failed three times running on the 2026-09-20 rebuild, each
time reporting the same blob hashing to the same wrong digest, and pointed at
non-ECC RAM. That diagnosis was wrong, and the check that produced it was too
narrow.

`docker save` (docker 29.1.3, containerd image store, overlayfs snapshotter) is
writing an archive that stops part-way and reports success:

| | expected | actual |
|---|---|---|
| layer blobs | 20 (per image config) | 13 |
| `index.json`, `oci-layout`, `manifest.json` | present | **all absent** |
| total bytes | ~16.2 GB content | 4.94 GB |
| exit status / stderr | — | 0 / empty |

Reproduced four times with an identical byte count, so it is deterministic — not
a bit-flip, which would land somewhere different each time. `dmesg` showed no I/O
or MCE errors and the host exposes no EDAC controllers. The blob that "hashed
wrong" is simply the last member written before the stream stops: full declared
length, wrong contents. An OCI layout without `index.json` is unusable by
apptainer regardless of what the blobs say.

The image itself was never damaged. Containers run from the extracted overlayfs
snapshot, which is a separate copy from the compressed blob, which is why the
smoke test passed throughout. Only `docker save`, `docker push` and SIF
conversion read the damaged path.

Root cause inside docker is unconfirmed (the content store needs root to read).
The suspicion is that locally built layers live as snapshots and some compressed
blobs are absent from the content store, with `docker save` giving up silently
rather than erroring. This also re-frames the "intermittent corrupt layer" noted
for 2026-08-14 as the same defect.

Changes:
- **Completeness is verified before digests.** `index.json` must be present and
  the blob count must be at least layers + 2. Truncation is now reported as
  truncation, and the misleading memtest86+ advice is gone.
- **`--sif-route auto|archive|flatten`.** `flatten` skips `docker save` entirely
  (`docker export` → sandbox → SIF, never reading a layer blob); `archive` forces
  the fast path and fails hard; `auto` (default) tries archive, then falls back to
  flatten instead of dying. On this host both known obstacles sit in the archive
  route — the truncated export, and apptainer 1.5.3 being unable to unpack the
  ~11 GB FreeSurfer layer — so `flatten` is the working route here.
- **`--log FILE`, on by default** (`build_<stamp>.log`, `none` to disable). One
  `exec` redirect, so docker's and apptainer's own output is captured too, not
  just the script's messages; stderr is folded in; ANSI colours are stripped on
  the way to disk while the terminal keeps them; `sed -u` keeps it line-buffered
  for `tail -f`. A build runs for hours and its failures scroll away.

Verified: the flatten route produced a working 15 GB SIF on 2026-09-20 (tools,
torch, checkpoints, atlases and the licence gate all pass), and the transcript
was confirmed to capture docker's stderr and the final error on a deliberately
failing run.

## Unreleased (2026-09-21 — `mri_aparc2aseg` thread cap: FreeSurfer 8.2.0 races itself at 48 threads)

### `mri_aparc2aseg` intermittently segfaults, taking VBG and everything downstream with it

A collaborator's type-1 run died mid-VBG with

```
MatrixMultiply(): m1 is null
 break .../rd521-8.2.0/utils/matrix.cpp:725
Segmentation fault (core dumped)
```

on `lausanne2018.scale2`, after `scale1` and recon-all had both completed. The
damage is not local: `KUL_VBG.sh` exits non-zero, so `KUL_clinical_fmridti.sh`
correctly refuses to copy possibly-incomplete FreeSurfer output into
`BIDS/derivatives/freesurfer/`, and every later step that needs `aparc+aseg.mgz`
— FWT VOI generation first — fails with "Incorrect path to the FS aparc+aseg".
One racy binary therefore presents as a path error four steps away.

The fault is upstream, in FreeSurfer, not in this pipeline:

- **Reproduced 3 times in 20 runs at 48 threads** on the same subject and the
  same inputs (one of them a SIGSEGV with core dump, matching the original
  failure exactly); **0 in 12 at 8 threads**.
- Not the data: the identical command on the identical files succeeds at lower
  thread counts, and completes at 48 more often than not.
- Not the install: `/usr/local/freesurfer/8.2.0/bin/mri_aparc2aseg` is
  md5-identical across users, and the Lausanne `.annot` atlas files are
  byte-identical too.
- Not memory, despite the `malloc` frames in the core dump — `VmHWM` was
  1.16 GB with zero swap and 75 VMAs on a 251 GB host. Those threads were
  bystanders allocating normally when another thread killed the process.

Output is also **thread-count dependent**: against the serial result, 48 threads
differs by 55 voxels, 16 by 13, 8 by 9, 2 by 8, of 1.56 M labelled. Each count is
internally reproducible, so results silently shift if `-n` changes between sites
or runs.

Fix: a single `_a2a_threads=$(( ncpu < 8 ? ncpu : 8 ))` next to the
`OMP_NUM_THREADS` export, passed as `--threads` at all seven `mri_aparc2aseg`
call sites (lobesStrict, Lausanne scales 1-5, Glasser). `--threads` overrides the
exported `OMP_NUM_THREADS`, verified by the "128 avail.processors, using 8" line
in the run log. Cost is about +70 s per call, ~+8 min per VBG run against a
recon-all that takes ~49 min.

Validated end to end on a full type-1 run: all seven calls reported `using 8` and
completed, `multiscale_parc.done` was written, and the FreeSurfer output reached
`BIDS/derivatives/freesurfer/` — the copy that never happened on the failing run.

Note for FreeSurfer 8.2.0 specifically: `recon-all` builds `aparc+aseg` with
`mri_surf2volseg`, not `mri_aparc2aseg`, so these seven are the only
`mri_aparc2aseg` invocations in the pipeline and the cap covers all of them.
Whether `mri_surf2volseg` shares the defect is untested.

## Unreleased (2026-09-20 — retroactive entries for the `-O` overlap mask and the container pin)

Two changes that are already committed but were never logged here.

### KUL_VBG.sh — `-O` overlap reports used a lesion mask in the wrong space (`c0051df`)
The per-atlas overlap reports were passing `Lmask_in_T1_bin`. In the intra-axial
path that is the *smoothed* mask carrying the template affine, so in native
patient space it sits roughly 1.5 cm off the actual lesion. Every atlas overlap
table was therefore attributing lesion volume to the wrong labels — plausible
numbers, wrong structures, and wrong in the combined HTML report too.

Nothing failed loudly, which is why it survived: `KUL_lesion_overlap.py` compares
array shapes, resamples the lesion onto the parcellation grid by world
coordinates, and only warns on stderr. Given a mask whose affine is confidently
wrong, world-coordinate resampling faithfully reproduces the offset.

Fix: a new `Lmask_nat_bin` (`${str_pp}_Lmask_nat_bin.nii.gz`), binarised from the
original input mask `Lmask_o` on first use, and all 12 call sites switched to it
— SynthSeg, FS lobes, FS parcellation, and the MGZ-based atlases. The wrapper's
header comment now states the requirement and names the mask not to pass, since
the two variable names differ by one word and the failure is silent.

This landed inside commit `c0051df`, whose message covers only the `task_exec`
logging work below. The code change was already in the working tree when that
commit was staged by filename and went in unmentioned; recorded here rather than
rewriting a pushed commit.

### Docker/Dockerfile — `VBG_COMMIT` bumped to `c0051df` (`3603777`)
Points the container build at the two fixes above. Required, not cosmetic: the
Dockerfile clones VBG at the pinned commit and deletes `.git`, so the code is
frozen at build time and a rebuild without the bump reinstalls the old bugs.
Verified against the shipping `kul_vbg:2.0`, built from `56dc02a`: its baked
`KUL_VBG.sh` has zero occurrences of `Lmask_nat_bin` and still carries the
`-odt float`/`echo` line at 2854. The FreeSurfer 8.2.0 patch and the `uv` cache
trim from `5ba2ac7` *are* present in that image (`segment_subregions` runs, the
`cpython-38` gems binding is in place, `/root/.cache/uv` is gone) — the
2026-08-14 note below claiming otherwise predates the 2026-09-05 rebuild.

## Unreleased (working tree, 2026-09-19 — no image-math command runs outside `task_exec`)

Found while testing v2.0 on a clinical unilateral case: the prep log showed
`Error: no output filename specified!`, followed by an `fslmaths` core dump
("Image Exception #63 :: No image files match ..._donor_bzone_unsharp"), and yet
the step reported `Success` and the pipeline ran to completion with a correct
output. Three separate problems met in one construct.

Task 2.7 (sharpen the eroded donor core) built its `task_in` as

```
task_in="fslmaths <sharp> -mas <core> \
-add $(fslmaths <scaled> -mas <bzone> -odt float 2>>${prep_log}; \
echo ..._donor_bzone_unsharp.nii.gz) ..._donor_T1_native_S.nii.gz 2>>${prep_log} || \
(fslmaths <scaled> -mas <bzone> ..._donor_bzone_unsharp.nii.gz && fslmaths ...)"
```

- The inner `fslmaths` had **no output filename** — `-odt float` was the last
  argument. That is the `no output filename specified!` line. The `echo` supplied
  the filename to the outer command regardless of whether the file was written,
  so nothing noticed.
- A `$( … )` inside the `task_in` string runs at **assignment** time, i.e. before
  `task_exec` echoes the command and before it times the step. Its errors landed
  in the log above the command that appeared to cause them, which is why the
  message read as coming from the wrong step.
- The `|| ( … )` fallback then rebuilt the file correctly and returned 0, so
  `task_exec` logged `Success`. A genuine failure of the primary command would
  have been reported the same way. Output was right; the log was not trustworthy.

Fixed by splitting each such construct into ordinary consecutive `task_exec`
steps, and dropping the `||` fallbacks — they duplicated the primary command and
only existed to paper over the missing filename. Every image-math command is now
echoed, timed and status-checked individually.

### KUL_VBG.sh
- Task 2.7 (sharpened donor), Task 2.7b (`-H` hybrid donor) and Task 2.5
  (feathered splice): boundary-zone / outside-lesion masking is now its own
  `task_exec` step instead of a `$( … )` inside the next command. Only Task 2.7
  was actually broken; the other two worked but ran unlogged.
- Template stitch and bilateral initial fill: the patient mean (outside lesion,
  `mrstats`) and template mean (`fslstats`) were computed in backticks inside the
  `task_in` string — unlogged, unchecked, and on failure silently passed an empty
  string to `fslmaths -div`, which would have produced a nonsense scale factor.
  Now hoisted into `pat_mean_minL` / `temp_mean`, echoed to the log, and the run
  aborts if either is empty or the divisor is zero. Computed separately in the
  unilateral and bilateral branches, since they are different code paths.
- Logged four more computed values that fed `fslmaths`/`mrcalc` divisors without
  ever appearing in the log: `med_nat`/`med_tmp` (template scaling medians),
  `MNI2_inT1_sc_mean`, and `T1b_inMNI1p_mean` (both branches).
- `CSF_nmean`: nested backticks inside `$( … )` replaced with nested `$( … )`.

### KUL_synth_pats_4VBG.sh
Intensity-matching step: the two `mrstats` means are hoisted into `pt_mean` /
`hv_mean` and echoed before the `mrcalc` step, instead of running in backticks
while the command string was built.

### KUL_VBG_cook_template.sh
Template stitch: the right-hemisphere `mrcalc` that was run in backticks (using
MRtrix's `-` pipe, so the substitution yielded a temporary filename) is now an
explicit `task_exec` step writing `ARZ_T1_brain_Rhemi.nii.gz`, which is then
added to the left hemisphere. The arithmetic is unchanged.

Left as-is deliberately: `$(basename ${FS_lic})` in the two FastSurfer
`docker run` commands, `$((ts+1))` arithmetic, `basename`/`dirname` in usage
text — none of these run image-processing tools. The parallel tissue-prior warp
block still runs `antsApplyTransforms` outside `task_exec` by design; it already
logs each call and checks every PID (2026-07-10 pass).

## Unreleased (committed 2026-09-05 — container reproducibility and build correctness)

Retroactive entries: these four commits shipped without a CHANGELOG entry.

### Docker/Dockerfile — pin the ubuntu base by digest, not just tag (`cc59f1d`)
`ubuntu:24.04` is a moving tag that Canonical republishes for security updates,
and BuildKit re-resolves it against the registry on every build rather than
trusting the local store. Confirmed live: the 2026-09-05 rebuild resolved
`sha256:33ceb719` where the image it replaced had been built from
`sha256:561618e2`, and that one difference invalidated every downstream layer —
FSL, ANTs, MRtrix3 and FreeSurfer all rebuilt from source despite a 105 GB warm
cache. The bigger problem was reproducibility: the file's own header claims the
image is reproducible from the Dockerfile alone, which a floating base made
untrue. All four stages now resolve `ubuntu:${UBUNTU_TAG}@${UBUNTU_DIGEST}`; the
tag is kept beside the digest as documentation for a human reading `FROM`.
Verified that the pinned digest's base layer is byte-identical to the one in the
shipping `kul_vbg:2.0`. Bumping it is deliberate and invalidates the cache by
design.

### Docker/Dockerfile — the FreeSurfer patch step silently skipped (`5ba2ac7`)
`fs820_updates.sh` prompts per file with `read -p … -n 1 -r` and has no batch or
force flag. With no stdin (a plain `docker build`) every read gets EOF, all 11
files are skipped, and the script still exits 0 — the patch appears to run and
does nothing. Piping plain `yes` is worse: `read -n 1` takes the `y`, the next
read consumes the leftover newline and fails the `^[Yy]$` test, so files
alternate applied/skipped. Observed live at 5 of 11 applied, with the samseg gems
binding among the skipped ones — which is what left `segment_subregions` unable
to run and the `-M` block silently producing no hippocampal, amygdala, thalamic
or brainstem segmentations (the failure diagnosed in the 2026-08-14 entry below).
`yes | tr -d '\n'` gives an unbroken `yyyy…` stream: 11 of 11 applied. Without
this, a fresh clone cannot build a working image at all. The verification step
now also *runs* `segment_subregions --help`, so a regression fails the build.

Same commit:
- Dropped ~5.8 GB of `uv` cache (mostly torch and the `nvidia-*` CUDA runtime
  packages) in the same `RUN` that creates it — a later `rm` would leave the
  bytes in the layer and in the SIF. FastSurfer's own `.git` is deliberately kept
  (94 MB): `version.py` probes it to report the checkout version and has no
  VERSION file fallback.
- `entrypoint.sh`: reading help, checking a version or opening a shell no longer
  demands a FreeSurfer licence — requiring one to run `-h` made the image
  impossible to explore before registering. `-v` is deliberately *not* treated as
  help: in `KUL_VBG.sh` it means verbose, so matching it would skip the licence
  check on real runs. `FS_LICENSE` is exported only when a licence was found,
  since an empty value makes FreeSurfer look for a file named `""` instead of
  falling back to its own search.
- `.gitignore`: `build_*.log` widened to `*.log` so `rebuild_*.log` is covered.

### Docker/Dockerfile — `VBG_COMMIT` bumped to `56dc02a` (`76a70b1`)
Points the container build at the then-current `KUL_VBG_2.0` tip.

### README.md — reformatted for readability (`70eb1ce`)
Tables, code fences and section structure. Pure formatting: all 16 documented
flags and every version/tool string verified still present, no technical content
changed.

## Unreleased (working tree, 2026-08-14 — containerisation rebuilt for v2.0: Docker + Apptainer)

The v1.x `Docker/KUL_VBG_Dockerfile` could not produce a working VBG 2.0 image —
it installed FreeSurfer 6.0.0 (VBG 2.0 needs >= 7.3 for `mri_synthstrip`,
`mri_synthseg`, `segment_subregions` and `mri_segment_hypothalamic_subunits`),
still installed HD-BET (removed from VBG in Task 2.2), and built FastSurfer from
`env/fastsurfer.yml`, which is an empty placeholder upstream now. Rebuilt from
scratch, and extended to Apptainer for rootless multi-user servers.

### New — `Docker/`
- `Dockerfile` — multi-stage build on `ubuntu:24.04`: FreeSurfer 8.2.0, FSL
  6.0.7.23, ANTs 2.4.4.post20, MRtrix3 (CLI only), FastSurfer, KUL_VBG 2.0.
  Version pins mirror `KUL_Linux_setup/setup_environment.sh`, i.e. the versions
  the pipeline is validated against on bare metal. ANTs is built with gcc-12
  (its vendored ITKv5 snapshot does not compile under Ubuntu 24.04's default
  gcc-13 — ITK #4607), MRtrix3 with `-DMRTRIX_BUILD_GUI=OFF` (VBG calls no GUI
  tool), and FastSurfer's checkpoints are baked in at build time so nothing
  needs network or a writable image at run time.
- `KUL_VBG.def` + `build.sh --sif` — Apptainer SIF, produced *from* the Docker
  image so the two recipes cannot drift apart.
- `entrypoint.sh` — rewritten to never write inside the image (an Apptainer SIF
  is read-only; the old entrypoint `cp`-ed the licence into `$FREESURFER_HOME`
  and `/opt/FastSurfer`, which fails outright there). The FreeSurfer licence is
  now a bind mount at `/licence/license.txt`, reached through a symlink baked at
  `$FREESURFER_HOME/license.txt`. Also pins the tool environment explicitly,
  because Apptainer merges the host environment by default and a user's own
  `FSLDIR`/`FREESURFER_HOME` would otherwise shadow the container's.
- `fsl-packages-full.txt` — package manifest for `build.sh --fsl full`.
  Default is a measured subset (~1.5 GB vs ~11 GB): the complete set of FSL
  calls in this repo is `fslmaths`, `fslstats`, `fslreorient2std`, `fslswapdim`,
  `fslorient` and `imcp`, plus `MNI152_T1_1mm_brain.nii.gz` for QC. Installed as
  conda packages, so the shared-library closure is resolved rather than
  hand-copied.
- Removed `KUL_VBG_Dockerfile` and `Readme.txt` (superseded; in git history).

### Docker/Dockerfile — apply the official FreeSurfer 8.2.0 patches
Found by running `-M` in the container: every subregion segmentation
(hippocampal subfields, amygdala nuclei, thalamic nuclei, brainstem
substructures) silently failed, while Lausanne/Glasser/hypothalamic succeeded.

Cause is an upstream FreeSurfer packaging gap, not VBG: the 8.2.0 `.deb` ships
samseg's compiled gems bindings built only for Python 3.12
(`gemsbindings.cpython-312-*.so`), but FreeSurfer's bundled interpreter is
Python 3.8.13. `segment_subregions` therefore dies on import with
`ModuleNotFoundError: No module named 'samseg.gems.gemsbindings'`. Confirmed
with `dpkg -L freesurfer`, which lists only the cpython-312 build.

Upstream fixes this via `fs820_updates.sh`; the patch note for that file reads
"add gemsbindings.cpython python 3.8 library". The ubuntu24 patch set also
replaces `recon-all`, `mri_glmfit`, `rca-surfreg`, `segmentHA_T2.sh` and
others, so an unpatched install is an incomplete FreeSurfer, not a one-file
gap. The Dockerfile now applies it, pinned to `patch_data_20260625.tgz` for
reproducibility (`--build-arg FREESURFER_PATCH=` to bump).

Both the Dockerfile assertion and `build.sh`'s smoke/SIF checks now *run*
`segment_subregions --help` rather than only `command -v`-ing it — the binary
exists in a broken install, so the presence check passed and the image shipped
looking healthy. VBG itself behaved correctly throughout: it logged a non-fatal
WARNING and deliberately did not write `thalamic_nuclei.done`, so the work
retries on the next run.

### KUL_VBG_QC.py — crash in `render_metrics_summary` on a skipped stage
Found on the first full container run (a test patient, 2026-08-14). `render_metrics_summary`
filtered stages with `metrics["per_stage"][k]["p95_in_lesion"] > 0`, but
`compute_per_stage_metrics()` returns **every** field as `None` when a stage's
volume could not be loaded (its `vol is None` branch). Comparing `None > 0`
raises `TypeError` on Python 3, so the whole QC script died — after all six PNG
panels had been written, but *before* the text and HTML reports, leaving a QC
directory that looked almost complete but had no report in it.

On that run `Filled_MNI` was the skipped stage; the other 8 all produced values.

The console print, the HTML report and the plain-text report already guarded
this case (`if vol is not None` / `if m.get("p95_in_lesion") is None`);
`render_metrics_summary` was the only consumer that did not. Now guards for
`None` before the comparison, and defaults a `None` gradient to `0.0` for the
bar chart. Verified by re-running the function against the exact metrics JSON
that crashed, then re-running the whole script end to end: exit 0, verdict
`PASS (with warnings)`, both reports written.

Note this is not container-specific — it fires identically on a bare-metal run
whenever any stage volume is missing.

### KUL_VBG.sh — GPU detection fix in the `-P 3` hybrid block
Found while validating CPU-only container runs. The `-P 3` block ran
`nvidia-smi` unguarded, so on a machine without it `nvram` became an empty
string. The `[[ ! -z ${nvram} ]]` test correctly fell through to
`batch_fasu=4`, but the later `[ $nvram -lt 5500 ]` then evaluated as
`[ -lt 5500 ]` — which bash reports as "unary operator expected" and treats as
**false**, selecting the CUDA branch (`FaSu_cpu=""`) on a machine with no GPU.
Silent, and surfacing only as a confusing FastSurfer failure further on.

The `-P 2` block ~250 lines below already had the correct guard; `-P 3` had been
missed. Now uses the identical `command -v nvidia-smi || nvram=0` form, which
makes both the batch-size and the `--no_cuda` decisions correct. Verified by
hand: with `nvram=""` the old code selects CUDA, with `nvram=0` it selects
`--no_cuda`.

This is reachable outside containers too — any CPU-only machine running `-P 3` —
but running without `--nv`/`--gpus all` is a supported container mode, which is
what made it easy to hit.

### README.md
Dependency list corrected for v2.0 (FreeSurfer >= 7.3 required; HD-BET no longer
a dependency; Python packages listed), and the stale Docker section replaced
with Docker + Apptainer usage.

## Unreleased (working tree, 2026-07-11 — extend status-reporting pass to multiparc scripts)

Follow-up to the 2026-07-10 pass below, applying the same `.done`-marker audit to
`KUL_VBG_multiparc.sh` and the multiparc-related section of `KUL_VBG.sh` that were
flagged (but not checked) in that pass's final sweep.

Most of both files were already correct: `run`/`task_exec` (recon-all) is fatal
with `exit 1` on failure, so those `.done` touches were already unreachable after
a real failure, and the thalamic/brainstem/hippo-amygdala/hypothalamic subregion
steps already use `if run_soft/task_exec_soft; then touch ...; else WARNING; fi`
correctly. The one real gap in both files: the Lausanne2018 "no reference LUT for
this scale" fallback path does a raw `mv` (not routed through `run`/`task_exec`)
with nothing checking whether it succeeded before `multiscale_parc.done` gets
touched. Now checked explicitly in both `KUL_VBG_multiparc.sh` and `KUL_VBG.sh`.

## Unreleased (working tree, 2026-07-10 — status-reporting correctness + QC strictness fix)

Companion pass to the same-day logging/status-reporting fixes in KUL_FWT and KUL_NIS.
`KUL_VBG.sh`'s own `task_exec`/`task_exec_soft` and `prep_log` were already correct
(confirmed by re-reading the live code: `prep_log` is freshly timestamped per invocation
via `$d`, and both functions already use `PIPESTATUS` and `exit 1`/`return 1` properly) —
the real gaps were in specific spots that bypassed those functions, plus VBG's QC verdict
logic being overly strict on one metric.

### KUL_VBG.sh
- Parallel tissue-prior warp block (4 backgrounded `antsApplyTransforms` calls): `wait ${_pid}`
  discarded the return value entirely, so a crashed warp job was invisible and downstream
  `mrcalc` steps would silently process missing/corrupt output. Now checks each job's exit
  status and aborts with a clear error if any failed.
- QC step invocation: `2>&1 | tee -a ${prep_log} || true` masked a genuine QC-script crash
  (not just a QC verdict of FAIL). Replaced with a `PIPESTATUS`-based check that logs a clear
  WARNING if `KUL_VBG_QC.py` itself crashed, while still treating QC as non-fatal to the
  overall run (a QC crash shouldn't abort a run that otherwise produced valid output).
- Donor-sharpening/hybrid-donor fallback logic (Task 2.5/2.7/2.7b): the primary attempt's
  `fslmaths` command substitutions were run with `2>/dev/null`, silencing the actual error
  before the `||` fallback kicked in — so if *both* the primary attempt and the fallback
  failed, there was no diagnostic trail at all. Changed to `2>>${prep_log}` so the error is
  preserved without changing the fallback control flow.

### KUL_VBG_QC.py
Real test-run feedback: a well-filled, visually good inpainting result was reported as
overall FAIL because `dark_voxel_fraction` (0.1246) exceeded its 0.05 threshold, even though
every other metric passed.

- Consolidated 3 duplicated/inconsistent threshold dicts (`render_metrics_summary`'s local
  4-metric dict missing `stitch_score`, the module-level `_THRESHOLDS` 5-metric dict, and the
  plain-text report's local 5-metric dict) plus 2 sets of hardcoded magic-number literals
  (console prints, plain-text "Overall pass/fail" section — which only checked 3 of 5 metrics,
  silently never failing on `fill_grad_vs_native_ratio` or `stitch_score`) into one
  module-level `_ARTIFACT_THRESHOLDS` source of truth.
- Added a `warn_only` flag to that shared threshold definition, set for
  `dark_voxel_fraction` specifically: it's computed as the fraction of lesion-mask voxels
  below native tissue's P10 across *all* tissue types (not WM-only, despite the old
  docstring) — since P10 by definition puts ~10% of native tissue below it already, any
  lesion mask that includes CSF-like/sulcal/ventricular margins (common for large lesions)
  will show a nontrivial "dark" fraction even on a well-filled result.
- Both the HTML and plain-text report generators now split `all_fails` from a separate
  `warns` list: a `warn_only` metric exceeding its threshold is still displayed/flagged
  clearly (new `.artifact-warn`/orange styling, "informational — not scored as failure") but
  no longer flips the overall verdict to FAIL on its own. Overall verdict is now one of PASS,
  PASS (with warnings), or FAIL (new `.overall-warn` CSS class for the middle case).
- Verified by hand: `dark_voxel_fraction=0.1246` with all 4 other metrics passing now yields
  `PASS (with warnings)` instead of `FAIL`, matching the real test-run case that prompted
  this fix.

## Unreleased (working tree, 2026-07-09)

- `KUL_VBG_QC.py`: added a `hex6()` helper that expands shorthand 3/4-digit
  hex colors (e.g. `#444`) to their 6-digit form before passing them to
  matplotlib's `spine.set_edgecolor()`. Fixes a compatibility issue with
  older matplotlib versions that can't parse shorthand hex codes.
- `KUL_lesion_overlap.py`: marked executable (`chmod +x`), no content change.
