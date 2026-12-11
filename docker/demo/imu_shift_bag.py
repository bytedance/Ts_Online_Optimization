#!/usr/bin/env python
# Write a small bag with only the IMU topic of a EuRoC bag, every IMU header.stamp shifted by +OFFSET ms
# (the paper's protocol, Sect. IV-C1: "we add a fixed millisecond value to IMU timestamps"). The bag record
# time of each message is kept, so playing it together with the camera topic of the original bag reproduces
# the original arrival order; only the IMU clock is offset. With t_IMU = t_cam + td (paper Eq. 1) the
# expected estimate is td = +OFFSET. The IMU is written under <out_topic> (default /imu0_shift) so that the
# original bag can be played alongside with only its camera topic selected.
# Usage: imu_shift_bag.py <in.bag> <out.bag> <offset_ms> [in_topic] [out_topic]
import sys
import rosbag, rospy
src, dst, off = sys.argv[1], sys.argv[2], float(sys.argv[3])
topic = sys.argv[4] if len(sys.argv) > 4 else '/imu0'
otopic = sys.argv[5] if len(sys.argv) > 5 else '/imu0_shift'
d = rospy.Duration.from_sec(off * 1e-3)
n = 0
with rosbag.Bag(dst + '.tmp', 'w') as out:
    for _, msg, t in rosbag.Bag(src).read_messages(topics=[topic]):
        msg.header.stamp = msg.header.stamp + d
        out.write(otopic, msg, t)
        n += 1
import os
os.rename(dst + '.tmp', dst)
print('[shift] %s: %d IMU messages, stamps shifted by %+.1f ms -> %s' % (src, n, off, dst))
