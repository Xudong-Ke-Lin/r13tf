#!/usr/bin/env python3
"""Read single-level AMReX plotfiles (as written by r13tf) with NumPy only.

Usage as a module:
    from amrex_plotfile import read_plotfile
    pf = read_plotfile("plt00020")
    rho = pf["rho_i"]            # array of shape (nx,) in 1D or (ny, nx) in 2D
    pf.time, pf.x, pf.y, pf.names

Usage from the shell (prints a summary of every variable):
    python3 amrex_plotfile.py plt00020
"""

import os
import re
import sys

import numpy as np


class Plotfile:
    def __init__(self, path):
        self.path = path
        with open(os.path.join(path, "Header")) as f:
            lines = [ln.rstrip("\n") for ln in f]
        k = 0
        self.version = lines[k]; k += 1
        nvar = int(lines[k]); k += 1
        self.names = lines[k:k + nvar]; k += nvar
        self.dim = int(lines[k]); k += 1
        self.time = float(lines[k]); k += 1
        finest = int(lines[k]); k += 1
        if finest != 0:
            raise ValueError("only single-level plotfiles are supported")
        self.prob_lo = np.array([float(v) for v in lines[k].split()]); k += 1
        self.prob_hi = np.array([float(v) for v in lines[k].split()]); k += 1
        k += 1  # refinement ratios (empty for one level)
        box = lines[k]; k += 1
        nums = [int(v) for v in re.findall(r"-?\d+", box)]
        lo, hi = nums[:self.dim], nums[self.dim:2 * self.dim]
        self.ncell = [hi[d] - lo[d] + 1 for d in range(self.dim)]
        self.lo_index = lo
        self.step = int(lines[k].split()[0]); k += 1
        self.dx = np.array([float(v) for v in lines[k].split()]); k += 1
        self._read_data()
        self.x = self.prob_lo[0] + (np.arange(self.ncell[0]) + 0.5) * self.dx[0]
        self.y = None
        if self.dim > 1:
            self.y = self.prob_lo[1] + (np.arange(self.ncell[1]) + 0.5) * self.dx[1]

    def _read_data(self):
        level = os.path.join(self.path, "Level_0")
        with open(os.path.join(level, "Cell_H")) as f:
            text = f.read()
        fods = re.findall(r"FabOnDisk:\s+(\S+)\s+(\d+)", text)
        shape = list(reversed(self.ncell))           # (ny, nx) or (nx,)
        nvar = len(self.names)
        data = np.zeros([nvar] + shape)
        for fname, offset in fods:
            with open(os.path.join(level, fname), "rb") as f:
                f.seek(int(offset))
                header = b""
                while not header.endswith(b"\n"):
                    header += f.read(1)
                header = header.decode()
                m = re.search(r"\)\)\((.*)\)\s+(\d+)\s*$", header.strip())
                order = re.search(r",\(8, \(([0-9 ]+)\)\)\)", header)
                dtype = "<f8"
                if order and order.group(1).split()[0] == "1":
                    dtype = ">f8"
                nums = [int(v) for v in re.findall(r"-?\d+", m.group(1))]
                blo = nums[:self.dim]
                bhi = nums[self.dim:2 * self.dim]
                ncomp = int(m.group(2))
                n = [bhi[d] - blo[d] + 1 for d in range(self.dim)]
                count = int(np.prod(n)) * ncomp
                arr = np.fromfile(f, dtype=dtype, count=count)
                arr = arr.reshape([ncomp] + list(reversed(n)))
                sl = tuple(slice(blo[d] - self.lo_index[d], bhi[d] - self.lo_index[d] + 1)
                           for d in reversed(range(self.dim)))
                data[(slice(0, ncomp),) + sl] = arr
        self.data = data

    def __getitem__(self, name):
        return self.data[self.names.index(name)]


def read_plotfile(path):
    return Plotfile(path)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        pf = read_plotfile(p)
        print(f"{p}: t = {pf.time}, step {pf.step}, cells {pf.ncell}, {len(pf.names)} variables")
        for i, n in enumerate(pf.names):
            v = pf.data[i]
            print(f"  {n:12s} min {v.min(): .6e}  max {v.max(): .6e}")
