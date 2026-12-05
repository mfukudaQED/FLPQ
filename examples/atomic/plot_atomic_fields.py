#!/usr/bin/env python3
"""Plot atomic kinetic-energy and largest-stress fields from HDF5 or FLPQ DAT."""
import argparse
from pathlib import Path

import cairo
import numpy as np


def color(z):
    """Map normalized signed values to blue, near-white and red."""
    neg = np.array([0.10, 0.29, 0.59])
    pos = np.array([0.73, 0.11, 0.14])
    neutral = np.array([0.98, 0.98, 0.97])
    z = np.asarray(z)[..., None]
    return neutral + np.abs(z) * (np.where(z < 0, neg, pos) - neutral)


def text(ctx, x, y, value, size=20, align="left", bold=False):
    """Draw an aligned label with a consistent scientific sans-serif style."""
    ctx.select_font_face("DejaVu Sans", cairo.FONT_SLANT_NORMAL,
                         cairo.FONT_WEIGHT_BOLD if bold else cairo.FONT_WEIGHT_NORMAL)
    ctx.set_font_size(size)
    ext = ctx.text_extents(value)
    width = ext[2]
    if align == "center":
        x -= width / 2
    elif align == "right":
        x -= width
    ctx.move_to(x, y)
    ctx.set_source_rgb(0.12, 0.13, 0.15)
    ctx.show_text(value)


def panel(ctx, x, y, n, axis, field, title, plane):
    """Render a full-resolution signed field and its explicitly labeled color scale."""
    if field.shape != (len(axis), len(axis)) or not np.isfinite(field).all():
        raise ValueError("Expected finite square field matching axis_bohr")
    vmax = float(np.max(np.abs(field)))
    if not vmax > 0:
        raise ValueError("Field has zero amplitude")
    scale = vmax * 1e-4
    limit = np.arcsinh(vmax / scale)
    z = np.arcsinh(field / scale) / limit
    rgb = np.round(255 * color(z.T[::-1])).astype(np.uint32)
    pixels = np.ascontiguousarray((rgb[..., 0] << 16) | (rgb[..., 1] << 8) | rgb[..., 2])
    surface = cairo.ImageSurface.create_for_data(pixels, cairo.FORMAT_RGB24,
                                                 len(axis), len(axis), pixels.strides[0])
    ctx.save()
    ctx.translate(x, y)
    ctx.scale(n / len(axis), n / len(axis))
    ctx.set_source_surface(surface, 0, 0)
    ctx.get_source().set_filter(cairo.FILTER_NEAREST)
    ctx.paint()
    ctx.restore()
    ctx.set_source_rgb(0.14, 0.15, 0.16)
    ctx.set_line_width(1.5)
    ctx.rectangle(x, y, n, n)
    ctx.stroke()
    text(ctx, x, y - 17, title, 24, bold=True)
    dx = float(axis[1] - axis[0])
    lo, hi = float(axis[0] - dx / 2), float(axis[-1] + dx / 2)
    ticks = np.linspace(float(axis[0]), float(axis[-1] + dx), 5)
    for v in ticks:
        px = x + n * (v - lo) / (hi - lo)
        py = y + n * (hi - v) / (hi - lo)
        px, py = np.clip(px, x, x+n), np.clip(py, y, y+n)
        ctx.move_to(px, y+n); ctx.line_to(px, y+n+7)
        ctx.move_to(x-7, py); ctx.line_to(x, py)
        ctx.stroke()
        text(ctx, px, y+n+29, "{:g}".format(v), 16, "center")
        text(ctx, x-12, py+5, "{:g}".format(v), 16, "right")
    text(ctx, x+n/2, y+n+62, plane[0]+" (bohr)", 19, "center")
    ctx.save()
    ctx.translate(x-58, y+n/2)
    ctx.rotate(-np.pi/2)
    text(ctx, 0, 0, plane[1]+" (bohr)", 19, "center")
    ctx.restore()

    bx, bw = x+n+25, 19
    for j in range(256):
        a = 1 - 2*(j+0.5)/256
        ctx.set_source_rgb(*color(a).ravel())
        ctx.rectangle(bx, y+j*n/256, bw, n/256+0.5)
        ctx.fill()
    ctx.set_source_rgb(0.14, 0.15, 0.16)
    ctx.rectangle(bx,y,bw,n); ctx.stroke()
    for a in [-1,-0.5,0,0.5,1]:
        py=y+(1-a)*n/2
        value=scale*np.sinh(a*limit)
        ctx.move_to(bx+bw,py); ctx.line_to(bx+bw+6,py); ctx.stroke()
        text(ctx,bx+bw+10,py+5,"0" if a==0 else "{:.2e}".format(value),15)
    text(ctx,bx,y+n+27,"Ha/bohr³",14)
    text(ctx,x,y+n+92,"Signed asinh scale; s = {:.2e} Ha/bohr³".format(scale),15)
    text(ctx,x,y+n+115,"Range: [{:.3e}, {:.3e}]".format(float(field.min()),float(field.max())),15)


def render(axis, kinetic, stress_eigenvalues, element, plane, subtitle, output):
    """Create a two-panel PNG/SVG using the original signed field values."""
    output=Path(output)
    if output.exists():
        raise FileExistsError(str(output))
    if len(axis)<2 or not np.allclose(np.diff(axis),axis[1]-axis[0]) or axis[1]<=axis[0]:
        raise ValueError("Expected ascending uniform axis")
    if stress_eigenvalues.shape != kinetic.shape+(3,):
        raise ValueError("Expected three stress eigenvalues per point")
    width,height=1510,795
    if output.suffix.lower()==".svg":
        surface=cairo.SVGSurface(str(output),width,height)
    elif output.suffix.lower()==".png":
        surface=cairo.ImageSurface(cairo.FORMAT_ARGB32,width,height)
    else:
        raise ValueError("Output extension must be .png or .svg")
    ctx=cairo.Context(surface)
    ctx.set_source_rgb(1,1,1); ctx.paint()
    text(ctx,75,40,element+" atom: local electronic fields",30,bold=True)
    text(ctx,75,70,subtitle,19)
    panel(ctx,86,122,512,axis,kinetic,"(a) Kinetic energy density",plane)
    panel(ctx,822,122,512,axis,np.max(stress_eigenvalues,axis=-1),"(b) Largest stress eigenvalue",plane)
    text(ctx,75,775,"Blue: negative; red: positive. Independent color scales; no numerical clipping.",16)
    if output.suffix.lower()==".png":
        surface.write_to_png(str(output))
    surface.finish()


def read_flpq_plane(path, plane):
    """Read one centered, square, axis-aligned atomic FLPQ DAT plane."""
    with (path / "header.cube").open() as stream:
        next(stream)
        next(stream)
        row = next(stream).split()
        if int(row[0]) != 1:
            raise ValueError("Expected a single atom in header.cube")
        origin = np.array(row[1:4], dtype=float)
        rows = [next(stream).split() for _ in range(3)]
        shape = tuple(int(row[0]) for row in rows)
        steps = np.array([row[1:4] for row in rows], dtype=float)
        center = np.array(next(stream).split()[2:5], dtype=float)
    i, j = ("xyz".index(c) for c in plane)
    if shape[0] != shape[1] or shape[0] < 2 or shape[2] != 1:
        raise ValueError("Expected a square direct plane grid")
    u, v = steps[:2]
    if (u[i] <= 0 or v[j] <= 0 or
            not np.allclose(u, np.eye(3)[i]*u[i], atol=1e-6) or
            not np.allclose(v, np.eye(3)[j]*v[j], atol=1e-6)):
        raise ValueError("Plane axes must match the requested positive Cartesian directions")
    axis = origin[i] - center[i] + np.arange(shape[0])*u[i]
    other = origin[j] - center[j] + np.arange(shape[1])*v[j]
    if not np.allclose(axis, other, atol=1e-5):
        raise ValueError("Expected equal coordinate ranges about the nucleus")
    t = np.loadtxt(str(path / "LPQ.kinetic_energy_density.dat"))
    s = np.loadtxt(str(path / "LPQ.stress_diag.dat"))
    n = shape[0]*shape[1]
    if t.shape != (n, 4) or s.shape != (n, 15) or not np.array_equal(t[:, :3], s[:, :3]):
        raise ValueError("Mismatched FLPQ DAT grid or columns")
    return axis, t[:, 3].reshape(shape[:2]), s[:, 3:6].reshape(shape[:2]+(3,))


def main():
    """Read atomic fields and render the requested plane."""
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path,help="Atomic database HDF5 file or FLPQ LPQ output directory")
    p.add_argument("--format", choices=("atomic-hdf5", "flpq-dat"), default="atomic-hdf5")
    p.add_argument("--element",required=True)
    p.add_argument("--plane",choices=("xy","yz","zx"),default="xy")
    p.add_argument("--subtitle",default=None,help="Figure subtitle; default describes the input format")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.format == "flpq-dat":
        axis, kinetic, eig = read_flpq_plane(a.input, a.plane)
        subtitle = a.subtitle or "FLPQ direct plane data"
    else:
        import h5py
        with h5py.File(str(a.input),"r") as f:
            axis=f["axis_bohr"][:]
            kinetic=f[a.plane+"/kinetic_energy_density"][:]
            eig=f[a.plane+"/stress_eigenvalues"][:]
        subtitle = a.subtitle or "Archived atomic field data"
    render(axis,kinetic,eig,a.element,a.plane,subtitle,a.output)


if __name__=="__main__":
    main()
