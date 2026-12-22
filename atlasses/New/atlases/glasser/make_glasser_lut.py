#!/usr/bin/env python3
"""
make_glasser_lut.py <FreeSurferColorLUT.txt>      (e.g. $FREESURFER_HOME/FreeSurferColorLUT.txt)

Write HCPMMP1+aseg_FreeSurferColorLUT.txt, a colour table for freeview (-l / :colormap=lut:lut=...)
that covers every label of HCPMMP1+aseg.mgz, the volume that mri_aparc2aseg makes from the
HCPMMP1 annots.

Numbering as mri_aparc2aseg writes it: left parcels 1000 + annot index, right parcels 2000 + annot
index (1000 / 2000 is '???', the medial wall). Names and colours of the parcels come from the annots
in this folder; the subcortical labels and their colours from FreeSurfer's FreeSurferColorLUT.txt.
"""
import os
import sys
import nibabel as nib

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'HCPMMP1+aseg_FreeSurferColorLUT.txt')
# labels mri_aparc2aseg can leave outside the cortex (aseg, corpus callosum)
ASEG = [0, 2, 4, 5, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 24, 26, 28, 30, 31, 41, 43, 44, 46, 47, 49, 50,
        51, 52, 53, 54, 58, 60, 62, 63, 72, 77, 80, 85, 251, 252, 253, 254, 255]


def main():
    if len(sys.argv) != 2 or sys.argv[1] in ('-h', '--help'):
        sys.exit(__doc__)
    fslut = sys.argv[1]
    if not os.path.isfile(fslut):
        sys.exit(f'not found: {fslut}')
    fs = {}
    for line in open(fslut):
        p = line.split()
        if len(p) >= 6 and p[0].isdigit():
            fs[int(p[0])] = (p[1], *map(int, p[2:6]))
    rows = [(i, *fs[i]) for i in ASEG]
    for hemi, base in (('lh', 1000), ('rh', 2000)):
        _, ctab, names = nib.freesurfer.read_annot(os.path.join(HERE, f'{hemi}.HCPMMP1.annot'))
        for k, (n, c) in enumerate(zip(names, ctab)):
            n = n.decode() if isinstance(n, bytes) else n
            if n == '???':
                n = f'ctx-{hemi}-unknown'
                c = fs.get(base, ('', 25, 5, 25, 0))[1:]
            rows.append((base + k, n, int(c[0]), int(c[1]), int(c[2]), 0))
    with open(OUT, 'w') as f:
        f.write('# HCP-MMP1 (Glasser 2016) + aseg colour table for HCPMMP1+aseg.mgz, made by make_glasser_lut.py\n')
        f.write('# left parcels 1001-1180, right parcels 2001-2180 (1000 + annot index); subcortical labels as in FreeSurferColorLUT.txt\n')
        f.write('#No. Label Name:                                R   G   B   A\n')
        for r in rows:
            f.write(f'{r[0]:<6d}{r[1]:<44s}{r[2]:4d}{r[3]:4d}{r[4]:4d}{r[5]:4d}\n')
    print(f'{OUT}: {len(rows)} labels')


if __name__ == '__main__':
    main()
