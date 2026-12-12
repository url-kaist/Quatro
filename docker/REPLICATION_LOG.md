---
venue: ICRA
year: 2022
repo: url-kaist__quatro
url: https://github.com/url-kaist/quatro
commit: 2277be3
paper: "A Single Correspondence Is Enough: Robust Global Registration to Avoid Degeneracy in Urban Environments"
languages: C++
ros: ROS 1 Noetic
upstream_docker: Dockerfile works (docker/Dockerfile dev image + docker/run.sh + docker/regress.sh -> REGRESSION OK)
replication_files: docker/Dockerfile.demo, docker/demo/run_demo.bash, docker/demo/evaluate.py, docker/demo/kitti_gt.py
base_image: ros:noetic-perception
gpu_required: "no"
data: downloaded (toy KITTI seq 05 scans 000540/001319, 2 x 2 MB, by CMake; KITTI odometry poses zip 1.3 MB for ground truth)
demo: 10 headless runs of the Quatro example (Patchwork + voxel FPFH + Quatro) on KITTI 05 pair 540->1319, each scored vs KITTI ground truth
run_command: docker build -f docker/Dockerfile.demo -t osrr/url-kaist__quatro:demo . && docker run --rm -e NVIDIA_VISIBLE_DEVICES=void osrr/url-kaist__quatro:demo
result: partial
result_detail: "toy KITTI pair: 62/65 runs register correctly (yaw err median ~0.35 deg, RTE median ~0.3 m, RRE ~3.4 deg floor from yaw-only model), ~0.075 s per registration; upstream regress.sh OK"
fixes: none needed for upstream Docker; demo adds KITTI ground-truth scoring and multi-trial pass rate (method is randomized, ~5% of runs give a wrong/borderline yaw)
image_size: 4.0 GB
build_minutes: 2
work_minutes: 30
date: "2026-12-12"
---

## Summary

Quatro (4-DoF, yaw-only quasi-SO(3) global registration; Patchwork ground segmentation + voxelized
FPFH front-end) builds and runs out of the box in ROS Noetic. The upstream repo already ships a
Docker dev image and a tolerance-based regression script, which passed unchanged. I added a
self-contained `docker/Dockerfile.demo` whose default command runs the example 10 times on the
bundled toy KITTI pair and scores each estimate against the official KITTI odometry ground truth.
Registration is correct in 62 of 65 runs I made (yaw within ~1 deg, translation within ~1 m of GT for
an 8.9 m / 27.9 deg offset), in ~0.075 s per pair on CPU.

## Repository

- Catkin package `quatro`; single executable `run_example` (`examples/run_global_registration.cpp`)
  loading `materials/000540.bin` and `001319.bin` (downloaded by CMake configure from
  urserver.kaist.ac.kr) and printing `[QUATRO_OUTPUT] <4x4 row-major>`.
- Core: `include/quatro.hpp` (`pcl::Registration` subclass: TIMs, PMC max clique, GNC-TLS yaw,
  COTE translation), `include/patchwork.hpp`, `include/imageProjection.hpp`, `include/fpfh_manager.hpp`,
  vendored TEASER++ helpers; pmc fetched as an ExternalProject (pinned SHA256).
- Upstream Docker: `docker/Dockerfile` (ros:noetic-perception + catkin tools), `docker/run.sh`
  (bind mount + named volumes; `test` builds and runs `quatro_headless.launch` with a timeout),
  `docker/regress.sh` (bounds: cos yaw 0.85-0.92, tx -10..-7, ...).
- The README notes this is a re-implementation, not the exact paper code; the method is now in TEASER++.

## Steps

1. Read README, CMakeLists, launch files and the upstream docker scripts. Checked the data URL
   (`urserver.kaist.ac.kr/publicdata/quatro/000540.bin`, HTTP 200, 1.96 MB).
2. Built the upstream image (`docker build docker/`, < 1 min) and ran upstream `docker/regress.sh` on a
   `git archive` copy of the repo (so build outputs and downloaded scans did not land in the repo),
   with private volume names and the GPU hidden:
   `[QUATRO_OUTPUT] 0.8899 0.4562 0 -8.807 -0.4562 0.8899 0 -0.6333 0 0 1 0.3965 0 0 0 1` ->
   `REGRESSION OK`.
3. Ground truth: the README/regress comments only give "yaw ~28 deg, tx ~ -8.7 m". Searching all KITTI
   odometry pose files for frames 540/1319, sequence 05 matches (yaw 27.89 deg, 8.88 m; seq 00 gives
   175 deg / 59 m). `docker/demo/kitti_gt.py` converts the camera poses to the Velodyne frame with the
   seq 04-12 Tr calibration: GT tx=-8.779, ty=-0.886, tz=-0.091, yaw=-27.85 deg (in the example's
   atan2(m10,m00) convention), plus ~3.4 deg of roll/pitch that a yaw-only model cannot represent.
4. Wrote `docker/Dockerfile.demo` (same base as upstream, package baked in, catkin build at image build,
   GT computed at build from the 1.3 MB KITTI poses zip) and `docker/demo/run_demo.bash`
   (launches `quatro_headless.launch`, waits for the `[QUATRO_OUTPUT]` line, SIGINTs the node, which
   otherwise keeps publishing forever) plus `evaluate.py` (RRE, RTE, yaw error, upstream bounds).
5. First demo run hung: I had used `roslaunch --wait`, which waits for an external master. Removed it.
6. With OMP_NUM_THREADS=4 and 5 trials: 4/5 ok, one run converged to yaw +19.8 deg (wrong). The method
   is randomized (FLANN kd-tree, heuristic max clique) and the README itself warns of imprecise runs.
   Ran 20 trials each at OMP=1 and OMP=4: 40/40 ok (RTE 0.04-1.23 m, median 0.30 m; RRE 3.35-3.85 deg).
   Made the demo default OMP_NUM_THREADS=1 (as upstream run.sh test), 10 trials, PASS if >= 80% succeed.
7. Fixed a harmless race (`grep` on the per-trial log before the background roslaunch created it).
   Final runs: 9/10 (one wrong yaw -18.5 deg) and 9/10 (one borderline RRE 5.1 deg) -> PASS.

## Result

```
[demo] Quatro global registration, KITTI seq 05 scan 000540 -> 001319, 10 trial(s), OMP_NUM_THREADS=1
# of raw cloud         |   122303 |   127032
# of ground            |    54064 |    50656
# of segments (Input)  |     8961 |     8971
FPFH takes: 0.03235 sec. (Extraction: 0.009246 sec. + Matching: 0.0231 sec.)
# after voxelization   |     2420 |     2326
# after matching       |       54 |       54
Num. of maximum cliques: 6
Total takes: 0.07453 sec. (Setting matching pairs: 0.07424 sec. + Quatro: 0.0002857 sec.)
[demo] trial 1: ok yaw_err=1.612 deg RRE=3.840 deg RTE=0.710 m
[demo] trial 2: FAIL yaw_err=3.837 deg RRE=5.109 deg RTE=1.358 m
[demo] trial 3: ok yaw_err=0.270 deg RRE=3.472 deg RTE=0.032 m
...
[demo] trial 9: ok yaw_err=0.129 deg RRE=3.418 deg RTE=0.307 m
[demo] trial 10: ok yaw_err=1.013 deg RRE=3.545 deg RTE=0.552 m
[demo] 9/10 trials succeeded (RRE<5deg, RTE<2m and upstream regress bounds); PASS needs >= 0.8 of trials
[demo] RESULT: PASS
```

All runs: 62/65 successful (5 + 20 + 20 + 10 + 10 trials). Registration back-end (Quatro proper) takes
~0.3-4 ms; the whole pipeline after loading ~75 ms.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/url-kaist__quatro.git
cd url-kaist__quatro
docker build --progress=plain -f docker/Dockerfile.demo -t osrr/url-kaist__quatro:demo .
docker run --rm osrr/url-kaist__quatro:demo
# more trials / multithreaded:
docker run --rm -e TRIALS=20 -e OMP_NUM_THREADS=4 osrr/url-kaist__quatro:demo
# upstream workflow: ./docker/run.sh build-image && ./docker/regress.sh
```

(On hosts whose default Docker runtime is nvidia, add `-e NVIDIA_VISIBLE_DEVICES=void`; no GPU is used.)
The build needs network access to urserver.kaist.ac.kr (toy scans), github.com (pmc) and the KITTI S3
bucket (poses).

## Limitations / notes

- Only the bundled toy pair is evaluated, not the paper's KITTI / NAVER LABS success-rate benchmarks
  (those need the full KITTI odometry Velodyne set, ~80 GB, and a pair list not shipped in the repo).
- The repo is a re-implementation ("not exactly the same as the original version").
- RRE has a ~3.4 deg floor because the GT includes roll/pitch while Quatro outputs yaw-only rotation;
  yaw error itself is mostly < 1 deg. The RRE < 5 deg / RTE < 2 m criterion is the common KITTI
  registration success threshold, not necessarily the paper's exact one.
- Results vary run to run even with OMP_NUM_THREADS=1 (contrary to the comment in upstream run.sh);
  ~5% of runs produced a wrong or borderline yaw, hence the 80% pass rate over 10 trials.
- The toy scans are hosted on a KAIST server; if it goes away the build fails at CMake configure.
- RViz launch (`quatro.launch`) not tested (headless host).

**Result note (reviewer):** recorded as *partial*, not *success*: the registration works on the bundled toy KITTI pair (62/65 runs), but the paper's KITTI / NAVER LABS success-rate benchmarks were not reproduced, and the README describes this code as a re-implementation rather than the paper's exact code.
