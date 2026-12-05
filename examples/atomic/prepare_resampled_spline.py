#!/usr/bin/env python3
"""Prepare matching FLPQ spline anchors for resampled atomic example PAOs."""
import argparse
import re
import runpy
from pathlib import Path

import numpy as np


def main():
    """Reuse M8-L fitting and serialization without refitting resampled samples."""
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--resampler-root",type=Path,required=True)
    p.add_argument("--original",type=Path,required=True)
    p.add_argument("--resampled",type=Path,required=True)
    p.add_argument("--basis",required=True)
    p.add_argument("--species",type=int,default=0)
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--margin",type=float,default=0.10)
    p.add_argument("--intervals",type=int,default=120)
    p.add_argument("--smooth",type=float,default=1e-14)
    a=p.parse_args()
    pairs=re.findall(r"([spdf])(\d+)",a.basis)
    if (not re.fullmatch(r"(?:[spdf][0-9]+)+",a.basis)
            or "".join(k for k,_ in pairs)!="spdf"[:len(pairs)]
            or not pairs or min(int(n) for _,n in pairs)<=0 or a.species<0):
        p.error("Use contiguous positive primitive s..f basis counts and nonnegative species")
    if not np.isfinite([a.margin,a.smooth]).all() or a.margin<=0 or a.smooth<=0 or a.intervals<12:
        p.error("Require positive margin and smooth and at least 12 intervals")
    if a.original.resolve()==a.resampled.resolve():
        p.error("Original and resampled PAO must be different")
    m=runpy.run_path(str(a.resampler_root/"tools/flpq-pao-m8l.py"))
    f=m["F"]
    counts=[int(n) for _,n in pairs]
    rc,old=f["read_pao"](a.original,counts)
    rc2,new=f["read_pao"](a.resampled,counts)
    if abs(rc-rc2)>1e-10:
        raise ValueError("Resampled cutoff differs")
    blocks=[]
    for l,((r,y),(rn,yn)) in enumerate(zip(old,new)):
        e,c,_=m["fit"](r,y,l,rc,a.margin,a.intervals,a.smooth)
        z=np.zeros_like(yn)
        mask=rn<rc
        z[mask]=f["quintic_eval"](e,c,rn[mask],0)
        if np.max(np.abs(z-yn))>1e-8:
            raise ValueError("M8-L polynomial and SCF PAO samples differ; check reconstruction settings")
        blocks.append((e,c))
    a.output_dir.mkdir(parents=True,exist_ok=True)
    target=a.output_dir/("species_%d.spline"%a.species)
    if target.exists():
        raise FileExistsError(str(target))
    m["M"]["write_table"](target,rc,new,blocks,1.)
    print("Wrote",target)


if __name__=="__main__":
    main()
