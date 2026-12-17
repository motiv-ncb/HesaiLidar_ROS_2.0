/************************************************************************************************
  Per-column point times of the PandarXT-32 (motiv patch). The SDK gives every point of a packet
  (8 columns of 32 channels, single return) the packet's one time, the centre of its columns; column k
  (a new column where the ring number does not grow) fired at that time + (k - 3.5) 50 us. As
  lidar_calib's dataset converter did (mk3_slam_variant.py --points col): a unit's IMU time offset is
  measured with these times. Feed one frame's points in order, a new object per frame.
************************************************************************************************/
#ifndef HESAI_ROS_XT32_COLUMN_TIMES_HPP_
#define HESAI_ROS_XT32_COLUMN_TIMES_HPP_

#include <cstdint>
#include <limits>

class Xt32ColumnTimes
{
public:
  // The point's time (s) from its packet's time and its ring
  double Next(double packet_time, uint16_t ring)
  {
    if (!(packet_time == packet_)) {
      packet_ = packet_time;
      column_ = 0;
    } else if (ring <= ring_) {
      ++column_;
    }
    ring_ = ring;
    return packet_ + (column_ - 3.5) * 50e-6;
  }

private:
  double packet_ = std::numeric_limits<double>::quiet_NaN();
  int column_ = 0;
  uint16_t ring_ = 0;
};

#endif  // HESAI_ROS_XT32_COLUMN_TIMES_HPP_
