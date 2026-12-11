#!/usr/bin/env python
# Evaluate one VINS-Mono VIO run: ATE RMSE of vins_result_no_loop.csv (stamp_ns,x,y,z,...; stamped with the
# camera/image clock, which is the GT clock since only IMU stamps were shifted) against EuRoC GT
# (state_groundtruth_estimate0/data.csv) with a rigid SE3 (Horn) alignment, as the TUM/RPG ATE; and the
# time-offset trace printed by vins_estimator ("[ INFO] [<walltime>]: td <s>", one line per optimized frame).
# Usage: eval_td.py <run_dir> <gt.csv> <injected_ms>
# Prints "RUN|ate=..|cov=..|n=..|td_final=..|td_mean_last=..|t_conv=..|ntd=.."
from __future__ import print_function
import os, re, sys
import numpy as np
run, gtp, inj = sys.argv[1], sys.argv[2], float(sys.argv[3])
out = ['RUN']
res = os.path.join(run, 'vins_result_no_loop.csv')
rows = []
if os.path.exists(res):
    for line in open(res):
        f = [x for x in line.strip().split(',') if x != '']
        if len(f) >= 4:
            rows.append([float(x) for x in f[:4]])
gt = np.loadtxt(gtp, delimiter=',', comments='#')
gt_t, gt_p = gt[:, 0] * 1e-9, gt[:, 1:4]
if len(rows) >= 10:
    a = np.array(rows)
    t, p = a[:, 0] * 1e-9, a[:, 1:4]
    sel = (t >= gt_t[0]) & (t <= gt_t[-1])
    t, p = t[sel], p[sel]
    idx = np.clip(np.searchsorted(gt_t, t), 1, len(gt_t) - 1)
    idx = np.where(np.abs(gt_t[idx - 1] - t) < np.abs(gt_t[idx] - t), idx - 1, idx)
    ok = np.abs(gt_t[idx] - t) < 0.01
    A, B = p[ok], gt_p[idx[ok]]
    ma, mb = A.mean(0), B.mean(0)
    U, D, Vt = np.linalg.svd((B - mb).T.dot(A - ma) / len(A))
    S = np.eye(3)
    if np.linalg.det(U) * np.linalg.det(Vt) < 0:
        S[2, 2] = -1
    R = U.dot(S).dot(Vt)
    E = B - (R.dot(A.T).T + (mb - R.dot(ma)))
    ate = np.sqrt((E ** 2).sum(1).mean())
    cov = (t[-1] - t[0]) / (gt_t[-1] - gt_t[0])
    out += ['ate=%.4f' % ate, 'cov=%.3f' % cov, 'n=%d' % ok.sum()]
else:
    out += ['ate=nan', 'cov=0', 'n=%d' % len(rows)]
# td trace
tw, td = [], []
log = os.path.join(run, 'estimator.log')
if os.path.exists(log):
    for line in open(log):
        # feature_tracker and vins_estimator share the launch stdout, so lines can be interleaved: accept only
        # complete "[ INFO] [<sec>.<9 digits>]: td <x>.<6 digits>" records followed by the colour reset / EOL
        for m in re.finditer(r'\[ INFO\] \[(\d{10}\.\d{9})\]: td (-?\d+\.\d{6})(?=\x1b|\s*$)', line):
            tw.append(float(m.group(1))); td.append(float(m.group(2)) * 1e3)
if td:
    tw = np.array(tw) - tw[0]; td = np.array(td)
    last = td[len(td) // 2:]
    # convergence: first wall time after which |td - final| stays < 1 ms
    fin = td[-1]
    bad = np.where(np.abs(td - fin) >= 1.0)[0]
    tc = 0.0 if len(bad) == 0 else (tw[bad[-1] + 1] if bad[-1] + 1 < len(tw) else tw[-1])
    out += ['td_final=%.2f' % fin, 'td_mean_last=%.2f' % last.mean(), 'td_std_last=%.2f' % last.std(),
            'td_at5s=%.2f' % td[min(np.searchsorted(tw, 5.0), len(td) - 1)], 't_conv=%.1f' % tc, 'ntd=%d' % len(td)]
    np.savetxt(os.path.join(run, 'td_trace.csv'), np.c_[tw, td], delimiter=',', fmt='%.4f',
               header='wall_s_since_first_estimate,td_ms', comments='')
print('|'.join(out))
