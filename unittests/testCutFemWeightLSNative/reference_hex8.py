"""Generate degree-five HEX8 moments by graph integration on the unit cube."""

import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial import polynomial
from scipy.special import roots_legendre

NODES = [(0,0,0), (2,0,0), (2,2,0), (0,2,0), (0,0,2), (2,0,2), (2,2,2), (0,2,2), (1,0,0), (2,1,0), (1,2,0), (0,1,0), (1,0,2), (2,1,2), (1,2,2), (0,1,2), (0,0,1), (2,0,1), (2,2,1), (0,2,1), (1,0,1), (2,1,1), (1,2,1), (0,1,1), (1,1,0), (1,1,2), (1,1,1)]
POWERS = np.array([(i,j,d-i-j) for d in range(6) for i in range(d,-1,-1) for j in range(d-i,-1,-1)])


def coefficients(values, size):
    grid = np.empty((size, size, size), dtype=np.longdouble)
    for node, value in zip(NODES, values):
        grid[tuple(i // (4-size) for i in node)] = value
    matrix = np.array([[1,0],[-1,1]] if size == 2 else [[1,0,0],[-3,4,-1],[2,-4,2]], dtype=np.longdouble)
    for axis in range(3):
        grid = np.moveaxis(np.tensordot(matrix, grid, axes=(1, axis)), 0, axis)
    return grid


def interpolate(a, b, t):
    return (1-t)*a + t*b


def roots(a, b, c):
    if a == 0:
        return [] if b == 0 else [-c/b]
    discriminant = b*b-4*a*c
    if discriminant < 0:
        return []
    q = -(b+np.copysign(np.sqrt(discriminant),b))/2
    return [q/a,c/q] if q else [0]


def chart(grid, axes):
    faces = grid.transpose(axes)
    values, slopes = faces[0], faces[1]-faces[0]
    events = [0, 1]
    for value, slope in zip(values.flat, slopes.flat):
        if slope:
            events.append(-value/slope)
    a,b = values[:,0]
    c,d = values[:,1]
    da,db = slopes[:,0]
    dc,dd = slopes[:,1]
    whole_fibers = 0
    for t in roots(da*dd-db*dc, a*dd+d*da-b*dc-c*db, a*d-b*c):
        if 0 < t < 1:
            events.append(t)
            line = interpolate(faces[0,:,0], faces[1,:,0], t)
            whole_fibers += int(line[0]*line[1] < 0)
    vertical = faces[:,:,1]-faces[:,:,0]
    margin = max(0, vertical.min(), -vertical.max())
    return whole_fibers, -margin, axes, sorted(set(t for t in events if 0 <= t <= 1))


def clustered_gauss(order):
    nodes, weights = roots_legendre(order)
    t = (nodes.astype(np.longdouble)+1)/2
    w = weights.astype(np.longdouble)/2
    return np.concatenate((t*t/2, 1-t[::-1]*t[::-1]/2)), np.concatenate((w*t, (w*t)[::-1]))


def integrate(table, order, orientation):
    grid = table[[0,4,3,7,1,5,2,6],0].reshape((2,2,2))
    _, _, axes, events = sorted(chart(grid, a) for a in itertools.permutations(range(3)))[orientation]
    local = grid.transpose(axes)
    g = coefficients(table[:8,0], 2)
    gradient = [polynomial.polyder(g, axis=k) for k in range(3)]
    maps = [coefficients(table[:,c]-table[0,c], 3) for c in (1,2,3)]
    jacobian = [[polynomial.polyder(component, axis=k) for component in maps] for k in range(3)]
    t, w = clustered_gauss(order)
    result = np.zeros((len(POWERS), 5), dtype=np.longdouble)
    for left, right in zip(events, events[1:]):
        x = interpolate(left, right, t)
        edge = interpolate(local[0], local[1], x[:,None,None])
        a, b = edge[:,0,:], edge[:,1,:]
        with np.errstate(divide="ignore", invalid="ignore"):
            crossings = np.clip(np.nan_to_num(a/(a-b), nan=0), 0, 1)
        cuts = np.sort(np.column_stack((np.zeros(len(x)), crossings, np.ones(len(x)))), axis=1)
        for start, end in zip(cuts.T, cuts.T[1:]):
            use = end > start
            if not use.any():
                continue
            xx = x[use,None]
            yy = interpolate(start[use,None], end[use,None], t)
            weight = (right-left)*w[use,None]*(end-start)[use,None]*w
            lo = interpolate(a[use,0,None], b[use,0,None], yy)
            hi = interpolate(a[use,1,None], b[use,1,None], yy)
            full = (lo >= 0) & (hi >= 0)
            cut = ((lo > 0) & (hi < 0)) | ((hi > 0) & (lo < 0))
            if not (full | cut).any():
                continue
            slope = hi-lo
            z = np.divide(-lo, slope, out=np.zeros_like(slope), where=cut)
            remaining = np.divide(hi, slope, out=np.zeros_like(slope), where=cut)
            xyz = [None]*3
            xyz[axes[0]], xyz[axes[1]], xyz[axes[2]] = np.broadcast_to(xx,yy.shape), yy, z
            density = np.zeros((4,*z.shape), dtype=np.longdouble)
            if cut.any():
                points = [v[cut] for v in xyz]
                grad = [polynomial.polyval3d(*points, v) for v in gradient]
                jac = [np.stack([polynomial.polyval3d(*points, v) for v in column], axis=-1) for column in jacobian]
                normal = sum(np.cross(jac[(k+1)%3],jac[(k+2)%3])*grad[k][:,None] for k in range(3))
                norm = np.sqrt(np.sum(normal*normal, axis=1))
                delta = weight[cut]/abs(slope[cut])
                density[0,cut] = 8*delta/norm
                for k in range(3):
                    density[k+1,cut] = delta*normal[:,k]/norm
            zp = z[None,:,:]**np.arange(6)[:,None,None]
            for row, exponents in enumerate(POWERS):
                i,j,k = exponents[list(axes)]
                base = xx**i * yy**j
                tail = remaining*sum(zp[m] for m in range(k+1))
                volume = (full+np.where(cut,np.where(lo < 0,tail,zp[k]*z),0))/(k+1)
                result[row,0] += np.sum(base*weight*volume)
                result[row,1:] += (density*(base*zp[k])).sum(axis=(1,2))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--element", type=int)
    parser.add_argument("--order", type=int, default=96)
    parser.add_argument("--orientation", type=int, choices=range(6), default=0)
    options = parser.parse_args()
    if options.order < 1:
        parser.error("--order must be positive")
    with options.fixture.open() as lines:
        for line in lines:
            tag, number = line.split()
            if tag != "HEX27":
                raise ValueError("Expected HEX27 header")
            table = np.loadtxt(list(itertools.islice(lines,27))).astype(np.longdouble)
            if next(lines).strip() != "MOMENTS" or len(list(itertools.islice(lines,56))) != 56:
                raise ValueError("Incomplete fixture")
            if options.element is None or int(number) == options.element:
                print("HEX8",number)
                np.savetxt(sys.stdout,integrate(table,options.order,options.orientation),fmt="%.17g")


if __name__ == "__main__":
    main()
