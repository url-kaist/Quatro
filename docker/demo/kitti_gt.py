#!/usr/bin/env python3
"""Ground-truth LiDAR transform source->target for a KITTI odometry pair.

usage: kitti_gt.py <poses/SS.txt> <src_idx> <tgt_idx>
Prints the 4x4 matrix (row-major, one line) mapping points of the source scan
into the target scan's Velodyne frame: T = Tr^-1 * Pt^-1 * Ps * Tr.
Tr is the velo->cam0 calibration of KITTI sequences 04-12 (seq 05 here).
"""
import sys
import numpy as np

Tr = np.eye(4)
Tr[:3, :] = np.array([
    -1.857739385241e-03, -9.999659513510e-01, -8.039975204516e-03, -4.784029760483e-03,
    -6.481465826011e-03, 8.051860151134e-03, -9.999466081774e-01, -7.337429464231e-02,
    9.999773098287e-01, -1.805528627661e-03, -6.496203536139e-03, -3.339968064433e-01,
]).reshape(3, 4)

P = np.loadtxt(sys.argv[1])
s, t = int(sys.argv[2]), int(sys.argv[3])


def pose(i):
    M = np.eye(4)
    M[:3, :] = P[i].reshape(3, 4)
    return M


G = np.linalg.inv(Tr) @ np.linalg.inv(pose(t)) @ pose(s) @ Tr
print(" ".join("%.6f" % v for v in G.flatten()))
