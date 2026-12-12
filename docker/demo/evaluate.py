#!/usr/bin/env python3
"""Score one Quatro estimate against the KITTI ground truth.

usage: evaluate.py <gt_file> m00 m01 ... m33
Prints RRE (deg), RTE (m), yaw, and whether the estimate satisfies
 (a) the usual KITTI registration success criterion RRE < 5 deg, RTE < 2 m, and
 (b) the upstream docker/regress.sh bounds. Exit 0 iff both hold.
"""
import sys
import numpy as np

G = np.array([float(v) for v in open(sys.argv[1]).read().split()]).reshape(4, 4)
E = np.array([float(v) for v in sys.argv[2:18]]).reshape(4, 4)

dR = G[:3, :3].T @ E[:3, :3]
rre = np.degrees(np.arccos(np.clip((np.trace(dR) - 1) / 2, -1, 1)))
rte = np.linalg.norm(G[:3, 3] - E[:3, 3])
yaw_e = np.degrees(np.arctan2(E[1, 0], E[0, 0]))
yaw_g = np.degrees(np.arctan2(G[1, 0], G[0, 0]))

ok_kitti = rre < 5.0 and rte < 2.0
ok_up = (0.85 <= E[0, 0] <= 0.92 and -10 <= E[0, 3] <= -7 and -3 <= E[1, 3] <= 3
         and -3 <= E[2, 3] <= 3 and np.allclose(E[2, :3], [0, 0, 1]) and np.allclose(E[3], [0, 0, 0, 1])
         and abs(np.linalg.det(E[:2, :2]) - 1) < 0.01)
print("yaw_est=%.2f deg yaw_gt=%.2f deg t_est=(%.3f, %.3f, %.3f) t_gt=(%.3f, %.3f, %.3f) "
      "yaw_err=%.3f deg RRE=%.3f deg RTE=%.3f m kitti_criterion=%s upstream_bounds=%s"
      % (yaw_e, yaw_g, *E[:3, 3], *G[:3, 3], abs((yaw_e - yaw_g + 180) % 360 - 180), rre, rte, ok_kitti, ok_up))
sys.exit(0 if (ok_kitti and ok_up) else 1)
