#!/bin/bash
# KUL_jlf_build_library.sh -- make (or extend) the atlas library of the -E JLF-volume parcellation engine
#
# Takes finished FreeSurfer subjects (recon-all or recon-all-clinical + KUL_FS_multiparc.sh), checks them and writes one
# folder per atlas: the T1 (bias corrected, white matter 110, brain only), the head, the masks and every label map, all
# cropped to the brain. The library holds people's scans: keep it on your own storage, under the terms of the
# datasets it was made from; do not commit it or put it in a container image.
#
# Usage: KUL_jlf_build_library.sh -f <subjects_dir> -t <table.tsv> -o <library> [-n <atlases at the same time>]
#   -t  tab separated, with a header; first column id (the subject folder), second column age; further columns (source,
#       sex, ...) are copied. Lines starting with # are skipped. An atlas that was already built is kept.
#   -o  the library folder: atlases/<id>/*.nii.gz, library.tsv, qc.tsv, library.done
#
# Needs FREESURFER_HOME and a python with numpy, scipy and nibabel ($KUL_PYTHON or fspython).
set -u
usage() { sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }
fs=""; tab=""; out=""; np=4
while getopts ":f:t:o:n:h" o; do case $o in f) fs=$OPTARG ;; t) tab=$OPTARG ;; o) out=$OPTARG ;; n) np=$OPTARG ;; h) usage ;; *) usage 1 >&2 ;; esac; done
[[ -d $fs && -s $tab && -n $out ]] || usage 1 >&2
[[ -n ${FREESURFER_HOME:-} ]] || { echo "ERROR: FREESURFER_HOME not set" >&2; exit 1; }
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; source "$here/../fs_subregions/KUL_fs_realT1.sh"
PY=$(_kul_rt1_python) || exit 1; fs=$(cd "$fs" && pwd); mkdir -p "$out/atlases" "$out/logs"; out=$(cd "$out" && pwd); export PY here out
export sd=/tmp/kul_jlfb_$$; ln -sfn "$fs" "$sd"; trap 'rm -f "$sd"' EXIT      # FreeSurfer 8.2 tools crash on long paths

one() {
    local s=$1 m="$sd/$1/mri" h; source "$here/../fs_subregions/KUL_fs_realT1.sh"
    [[ -s $out/atlases/$s/qc.txt ]] && return 0
    [[ -f $sd/$s/scripts/multiscale_parc.done ]] || { echo "$s: no finished multiparc"; return 1; }
    KUL_fs_realT1_norm "$sd" "$s" 4; [[ $? -eq 0 || $? -eq 3 ]] || return 1
    [[ -s $m/${s}_Fx_aseg.mgz && -f $sd/$s/scripts/cc_fornix.done ]] || KUL_fs_cc_fornix "$sd" "$s" 4 || return 1
    if [[ ! -s $m/${s}_lobes.mgz ]]; then      # as KUL_FWT_make_VOIs.sh makes it
        for h in lh rh; do mri_annotation2label --subject "$s" --sd "$sd" --hemi $h --lobesStrict lobes || return 1; done
        mri_aparc2aseg --s "$s" --sd "$sd" --rip-unknown --volmask --o "$m/.part.lobes.mgz" --annot lobes --labelwm --hypo-as-wm \
            && mv "$m/.part.lobes.mgz" "$m/${s}_lobes.mgz" || return 1
    fi
    rm -rf "${out:?}/atlases/$s.part"
    "$PY" "$here/jlf_tools.py" build "$sd" "$s" "$out/atlases/$s.part" > "$out/atlases/$s.qc" || return 1
    rm -rf "${out:?}/atlases/${s:?}"; mv "$out/atlases/$s.part" "$out/atlases/$s" && mv "$out/atlases/$s.qc" "$out/atlases/$s/qc.txt"
}
export -f one
mapfile -t ids < <(grep -v '^#' "$tab" | tail -n +2 | cut -f1 | grep .)
echo "${#ids[@]} atlases, ${np} at a time"
printf '%s\n' "${ids[@]}" | xargs -P "$np" -I{} bash -c 'one "$1" > "$out/logs/$1.log" 2>&1 && echo "$1 ok" || echo "$1 FAILED: $(tail -n 1 "$out/logs/$1.log")"' _ {}

# the table, sorted by age, with only the atlases that passed
{ grep -v '^#' "$tab" | head -n 1
  grep -v '^#' "$tab" | tail -n +2 | sort -t$'\t' -k2,2n | while IFS= read -r l; do [[ -s $out/atlases/${l%%$'\t'*}/qc.txt ]] && printf '%s\n' "$l"; done
} > "$out/library.part.tsv"
mv "$out/library.part.tsv" "$out/library.tsv"
cat "$out"/atlases/*/qc.txt > "$out/qc.tsv"
n=$(( $(wc -l < "$out/library.tsv") - 1 ))
echo "library: $n of ${#ids[@]} atlases in $out"
touch "$out/library.done"
[[ $n -eq ${#ids[@]} ]]
