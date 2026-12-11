---
venue: ICRA
year: 2025
repo: bytedance__Ts_Online_Optimization
url: https://github.com/bytedance/Ts_Online_Optimization
commit: e4439b8
paper: Universal Online Temporal Calibration for Optimization-Based Visual-Inertial Navigation Systems
languages: C++
ros: ROS 1 Kinetic
upstream_docker: "Dockerfile works (docker/Dockerfile, a copy of VINS-Mono's: ros:kinetic-perception + Ceres 1.12.0; built unmodified with --cpuset-cpus 0-2, tag osrr/bytedance__ts_online_optimization:upstream)"
replication_files: docker/Dockerfile.demo, docker/demo/run_demo.sh, docker/demo/imu_shift_bag.py, docker/demo/eval_td.py, docker/demo/vins_headless.launch, docker/demo/fetch_euroc.sh, docker/demo/remote_zip.py, docker/demo/asl_to_bag.py
base_image: ros:kinetic-perception (upstream image osrr/bytedance__ts_online_optimization:upstream)
gpu_required: "no"
data: downloaded EuRoC V1_01_easy + MH_05_difficult (rosbags + GT reused from the msckf_vio / VINS-Mono replications on this host); IMU-only shifted bags generated (~3 MB each)
demo: "EuRoC V1_01_easy and MH_05_difficult with 0/30/60/90 ms added to IMU stamps (paper Tables I/II protocol); monocular VIO with the proposed td2 factor (\"ours\"), VINS-Mono's td factor (\"vm\") and no calibration (\"off\"): estimated td, convergence, ATE"
run_command: DOCKER_BUILDKIT=0 docker build --cpuset-cpus 0-2 -t osrr/bytedance__ts_online_optimization:upstream -f docker/Dockerfile . && docker build --progress=plain -t osrr/bytedance__ts_online_optimization:demo -f docker/Dockerfile.demo . && docker run --rm --cpus=3 --name osrr_tsonline -e ROS_DOMAIN_ID=274 -e ROS_MASTER_URI=http://localhost:11574 -v <data>:/data:ro -v <out>:/out -e OUT=/out osrr/bytedance__ts_online_optimization:demo
result: success
result_detail: "proposed method estimates td 29.63/58.61/89.08 ms (V1_01) and 29.99/59.91/89.93 ms (MH_05) for 30/60/90 ms (paper Table I 29.63/58.55/89.27 and 29.98/59.91/89.92); VINS-Mono baseline 30.19/60.13/90.07 and 30.07/60.07/90.05 (paper 30.19/60.13/90.07 and 30.04/60.07/90.00); ATE ours 0.088-0.107 m V1_01, 0.306-0.325 m MH_05 (paper 0.081-0.103, 0.303-0.313) vs no calibration at 90 ms 0.616 / 60.8 m (diverged); RESULT: PASS (20 runs)"
fixes: none to upstream; IMU offset injected via separate IMU-only bag on /imu0_shift (also verified with the repo's td_perturbation channel); config rewritten by sed (estimate_td/estimate_td2, output path, loop_closure 0)
image_size: 2.91 GB
build_minutes: 3 (Ceres layer cached from the identical VINS-Mono Dockerfile; catkin build ~2.5 min on 3 CPUs; demo layer < 1 min)
work_minutes: 45
date: "2026-12-06"
---

## Summary

The paper keeps the camera-IMU time offset `td` as a state of the VINS-Mono sliding window, as in VINS-Mono's own online temporal calibration (IROS 2018). It replaces how `td` enters the visual residual. Instead of moving each feature along its image-plane velocity, the new factor `ProjectionTd2Factor` moves the keyframe body pose to the image time using `td`, the estimated body velocity and the bias-corrected IMU angular velocity. The repo is VINS-Mono plus this factor. Both methods are in the same binary and are selected by `estimate_td2: 1` (proposed) or `estimate_td: 1` (VINS-Mono), so the comparison runs on identical code and data.

The upstream `docker/Dockerfile` (a copy of VINS-Mono's) builds unmodified. A small demo layer reproduces the paper's EuRoC experiment (Sect. IV-A, Tables I/II):
- An artificial 30/60/90 ms offset is applied (plus 0 ms as a control), with td initialised at 0.
- The monocular VIO runs with the proposed calibration, with VINS-Mono's calibration, and without calibration.

On V1_01_easy and MH_05_difficult, both methods recover the offset to within 1 ms. The estimated values match the paper's Table I to about 0.1 ms; several match exactly (e.g. Ours V11 30 ms 29.63, VM V11 30.19/60.13/90.07). The ATE is in the paper's Table II range. Without calibration, the 90 ms offset breaks the VIO: 0.62 m ATE on V1_01, and divergence with a failure/reboot on MH_05. Result: `[demo] RESULT: PASS`.

## Repository

- Catkin workspace identical to VINS-Mono 90dabb5 (`camera_model`, `feature_tracker`, `vins_estimator`, `pose_graph`, `ar_demo`, `benchmark_publisher`). Differences, from a diff against the VINS-Mono checkout used in the IROS 2018 replication:
  - `vins_estimator/src/factor/projection_td2_factor.{h,cpp}` (new factor with analytic Jacobians, including d/dtd).
  - `estimator.cpp`: the td2 factor in the problem and in marginalization; it uses `pre_integrations[i]->un_gyr` / `front_un_gyr` and the `para_SpeedBias` velocities.
  - `integration_base.h`: stores the angular velocities.
  - `estimator_node.cpp`: `td_perturbation` is added to the image stamp when it is aligned with the IMU buffer.
  - `parameters.cpp` / `visualization.cpp`: new options, `td` log and `td_no_loop.csv`.
- Config `config/euroc/euroc_config.yaml`: `estimate_td: 0`, `estimate_td2: 1`, `td: 0.0`, `td_perturbation: 0.000`.
- Paper (arXiv 2501.01788): Tables I/II cover EuRoC MH01-05 and V11-V22 with offsets of 30/60/90 ms (Ours vs VM). Tables III/IV and Figs. 3/4 are simulations with noisy features (MH01/room1/udel_gore). Neither the simulator nor its data is released.
- No tests or evaluation scripts upstream.

## Steps

1. I read the README, the code diff against VINS-Mono, and the paper (pdftotext of arXiv 2501.01788) for the protocol and Tables I-IV.
2. Upstream Dockerfile. `DOCKER_BUILDKIT=0 docker build --cpuset-cpus 0-2 -f docker/Dockerfile .`:
   - Its `make -j$(USE_PROC)` is a command substitution that expands to `make -j` (unlimited), hence the CPU cap.
   - The Ceres layer was a cache hit from the identical VINS-Mono Dockerfile.
   - catkin build of the repo succeeded in about 2.5 min. Tag `:upstream`, 2.91 GB. No fixes were needed.
3. Demo layer (`docker/Dockerfile.demo`). I reused the VINS-Mono IROS 2018 replication tooling (`imu_shift_bag.py`, `eval_td.py`, headless launch, EuRoC fetch/convert). `run_demo.sh` is new, with three modes per (sequence, offset):
   - `ours`: `estimate_td2 1`
   - `vm`: `estimate_td 1`
   - `off`: no calibration, only at 0 and the maximum offset

   For each run, sed rewrites the config: `imu_topic /imu0_shift`, `output_path`, `loop_closure 0`, `td 0`. Then feature_tracker + vins_estimator run headless with real-time `rosbag play`. Each run has its own roscore on port 11574+k, and 2 runs go in parallel inside one `--cpus=3` container; the container used about 1.3-1.4 cores (docker stats).
   - Offset injection: the IMU stamps get +D ms in a side bag with the same record times, so the expected td is +D. `INJECT=perturb` uses the repo's own channel instead: `td_perturbation = -D`, played on the unshifted bag.
4. Smoke test (V1_01_easy, 30 ms, ours): td 29.63 ms, ATE 0.085 m. PASS.
5. Full run: 20 runs in 1465 s, host loadavg 5-8 (21 at the start of the smoke test). PASS on the first attempt. The only estimator failure message was "failure detection! / system reboot!" in the MH_05 90 ms run without calibration. This is expected.
6. Cross-check of the injection channel (MH_05, 30 ms, ours + vm, `INJECT=perturb`, loadavg 6-8): identical to the shifted-IMU runs (29.99 / 30.07 ms, ATE 0.3064 / 0.3244 m). PASS.

## Result

Full run (`demo_run1.log` in the scratch dir; CPU only, `--cpus=3`, 2 runs in parallel, host loadavg 5-8):

```
sequence          inj mode | td_final td_mean2 td_std2 td_at5s  t_conv |     ATE
V1_01_easy          0 ours |     0.09     0.07    0.01   -0.49     0.0 |  0.0890
V1_01_easy          0 vm   |     0.17     0.17    0.01   -0.17     1.7 |  0.0892
V1_01_easy          0 off  |                                           |  0.0888
V1_01_easy         30 ours |    29.63    29.48    0.09   16.29    30.0 |  0.0877
V1_01_easy         30 vm   |    30.19    30.19    0.02   30.46     2.2 |  0.0884
V1_01_easy         60 ours |    58.61    58.14    0.32   15.13    74.9 |  0.1066
V1_01_easy         60 vm   |    60.13    60.12    0.01   58.74     6.6 |  0.0882
V1_01_easy         90 ours |    89.08    88.76    0.21   42.51    62.0 |  0.1013
V1_01_easy         90 vm   |    90.07    90.04    0.01   86.20    14.8 |  0.0892
V1_01_easy         90 off  |                                           |  0.6156
MH_05_difficult     0 ours |     0.02    -0.00    0.02    0.14     0.0 |  0.3248
MH_05_difficult     0 vm   |     0.07     0.04    0.03    0.09     0.2 |  0.3247
MH_05_difficult     0 off  |                                           |  0.3249
MH_05_difficult    30 ours |    29.99    29.95    0.02   29.96     0.9 |  0.3064
MH_05_difficult    30 vm   |    30.07    30.04    0.03   30.11     0.0 |  0.3244
MH_05_difficult    60 ours |    59.91    59.84    0.35   59.41    76.7 |  0.3253
MH_05_difficult    60 vm   |    60.07    60.04    0.03   60.11     0.0 |  0.3235
MH_05_difficult    90 ours |    89.93    89.88    0.03   89.51     2.9 |  0.3234
MH_05_difficult    90 vm   |    90.05    90.01    0.03   89.94     0.5 |  0.3197
MH_05_difficult    90 off  |                                           | 60.7999
[demo] check OK  : V1_01_easy ours: estimated td within 3 ms of injected 90 ms
...  (24 checks OK)
[demo] check OK  : MH_05_difficult: at 90 ms, ATE without calibration > ATE with the proposed calibration
[demo] RESULT: PASS
```
Columns:
- td in ms.
- `td_mean2` / `td_std2`: mean and standard deviation over the second half of the run.
- `td_at5s`: td 5 s after the first estimate.
- `t_conv`: wall seconds after the first estimate until td stays within 1 ms of its final value.
- ATE: SE3-aligned RMSE of `vins_result_no_loop.csv` vs GT, in m.

Comparison with the paper (Table I: estimated td in ms; Table II: RMSE in cm):

| seq | offset | paper Ours td | our Ours td | paper VM td | our VM td | paper Ours RMSE | our Ours ATE | paper VM RMSE | our VM ATE |
|---|---|---|---|---|---|---|---|---|---|
| V11 | 30 | 29.63 | 29.63 | 30.19 | 30.19 | 8.1 | 8.8 | 8.1 | 8.8 |
| V11 | 60 | 58.55 | 58.61 | 60.13 | 60.13 | 10.3 | 10.7 | 8.1 | 8.8 |
| V11 | 90 | 89.27 | 89.08 | 90.07 | 90.07 | 8.8 | 10.1 | 8.2 | 8.9 |
| MH05 | 30 | 29.98 | 29.99 | 30.04 | 30.07 | 30.3 | 30.6 | 28.2 | 32.4 |
| MH05 | 60 | 59.91 | 59.91 | 60.07 | 60.07 | 31.3 | 32.5 | 28.2 | 32.4 |
| MH05 | 90 | 89.92 | 89.93 | 90.00 | 90.05 | 31.1 | 32.3 | 32.3 | 32.0 |

The td estimates reproduce Table I almost exactly. The ATE is within about 1-2 cm of Table II, except for VM on MH05, which is 4 cm higher than the paper's 28.2 cm. The VM ATE here equals the IROS 2018 replication of plain VINS-Mono on this machine (0.325 m).

The paper's EuRoC statements are confirmed:
- Both methods estimate td accurately and give accurate trajectories at 30-90 ms.
- Without calibration the VIO fails.
- On EuRoC, VINS-Mono's own calibration is slightly more precise and converges faster than the proposed one. Here VM settles within 0-15 s, while Ours on V1_01 takes 30-75 s and sits 0.4-0.9 ms low at 60/90 ms. The paper attributes this to the velocity in the new factor converging only gradually.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/bytedance__Ts_Online_Optimization.git
cd bytedance__Ts_Online_Optimization
DOCKER_BUILDKIT=0 docker build --cpuset-cpus 0-2 -t osrr/bytedance__ts_online_optimization:upstream -f docker/Dockerfile .
docker build --progress=plain -t osrr/bytedance__ts_online_optimization:demo -f docker/Dockerfile.demo .
docker/demo/fetch_euroc.sh /path/to/data V1_01_easy MH_05_difficult   # ASL + GT; bags created on first run if /data writable
docker run --rm --cpus=3 --name osrr_tsonline -e ROS_DOMAIN_ID=274 -e ROS_MASTER_URI=http://localhost:11574 \
  -v /path/to/data:/data:ro -v /path/to/out:/out -e OUT=/out osrr/bytedance__ts_online_optimization:demo
# options: -e OFFSETS="0 30 60 90" -e MODES="ours vm off" -e OFF_OFFSETS="0 90" -e PAR=2 -e RATE=1.0
#          -e INJECT=imu|perturb -e EVAL_ONLY=1 ; args: sequences
```
Outputs (per-run config, estimator log, `vins_result_no_loop.csv`, `td_no_loop.csv`, `td_trace.csv`) are written to `/out`. The default 20 runs take about 25 min (real-time playback).

## Limitations / notes

- Only 2 of the paper's 10 EuRoC sequences were run (V1_01 and MH_05, available locally). `fetch_euroc.sh` can range-download the others (MH_04 and V1_02 bags are also on this host).
- The simulation experiments (Tables III/IV, Figs. 3/4) were not reproduced. These are the paper's main argument for the new method: robustness to feature-tracking noise and faster convergence. Their simulator and data (MH01/room1/udel_gore trajectories with 1-pixel noise and forward-difference feature velocities) are not in the repo. On real EuRoC data the proposed method converges more slowly than VINS-Mono, which matches the paper's own Table I discussion.
- Loop closure was off (VIO trajectory evaluated). The paper says "default settings of VINS-Mono", which may include loop closure. The close agreement of the ATE suggests the paper also evaluated the VIO output, but this is not certain.
- ATE uses a rigid SE3 (Horn) alignment. The paper does not state its alignment.
- The `off` baseline with 90 ms on MH_05 diverged (60.8 m ATE, one failure/reboot). It is reported as is.
- CPU only (the GPU is not needed). Two runs in parallel in a `--cpus=3` container kept up with real time: each run took bag duration + about 10 s. Host loadavg was 5-8 during the main run.
