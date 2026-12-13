// Copyright 2025 Simon Sagmeister

#include "tum_road_geometry_coupling_cpp/road_plane_transformer.hpp"
namespace tam::road_geometry_coupling {
namespace {
CartesianPose2D compose(const CartesianPose2D &a, const CartesianPose2D &b) {
  const double c = std::cos(a.yaw_rad), s = std::sin(a.yaw_rad);
  return {a.x_m + c * b.x_m - s * b.y_m, a.y_m + s * b.x_m + c * b.y_m,
          a.yaw_rad + b.yaw_rad};
}
CartesianPose2D inverse(const CartesianPose2D &pose) {
  return compose({0., 0., -pose.yaw_rad}, {-pose.x_m, -pose.y_m, 0.});
}
} // namespace

CartesianPose2D RoadPlaneGeometryTransformer::developed_pose(std::int64_t index) const {
  const auto size = static_cast<std::int64_t>(track_max_idx_);
  auto lap = index / size;
  auto point = index % size;
  if (point < 0) {
    point += size;
    --lap;
  }
  auto lap_transform = developed_lap_.back();
  if (lap < 0) lap_transform = inverse(lap_transform);
  CartesianPose2D origin{};
  for (auto count = std::abs(lap); count > 0; count /= 2) {
    if (count % 2) origin = compose(origin, lap_transform);
    lap_transform = compose(lap_transform, lap_transform);
  }
  return compose(origin, developed_lap_[point]);
}

void RoadPlaneGeometryTransformer::set_segment(std::int64_t root_index) {
  const auto size = static_cast<std::int64_t>(track_max_idx_);
  const auto wrapped = static_cast<std::size_t>((root_index % size + size) % size);
  current_segment_ = calculate_road_plane_segment(
      compose(chart_origin_, developed_pose(root_index)), wrapped);
  unwrapped_root_index_ = root_index;
}

RoadPlaneGeometryTransformer::RoadPlaneSegment
RoadPlaneGeometryTransformer::calculate_road_plane_segment(
    CartesianPose2D const &road_plane_starting_pose,
    std::size_t const &root_idx, std::size_t const &segment_length) const {
  // Init return value
  RoadPlaneSegment segment;
  segment.root_idx = root_idx;
  segment.num_points = segment_length;

  // Localize cosy segment starting pos on the track
  auto const &s_track = track_->s_coord();
  auto const &omega_z_track = track_->omega_z();

  // Build the reference curve in the vehicle frame
  Eigen::VectorXd rpl_x(segment_length), rpl_y(segment_length),
      rpl_z(segment_length), rpl_theta(segment_length),
      rpl_sigma(segment_length);
  Eigen::VectorXd rpl_tx(segment_length), rpl_ty(segment_length),
      rpl_tz(segment_length);

  // Init starting point in the vectors
  rpl_x(0) = road_plane_starting_pose.x_m;
  rpl_y(0) = road_plane_starting_pose.y_m;
  rpl_z(0) = 0.0; // equal to 0
  rpl_theta(0) = road_plane_starting_pose.yaw_rad;
  rpl_tx(0) = std::cos(rpl_theta(0));
  rpl_ty(0) = std::sin(rpl_theta(0));
  rpl_tz(0) = 0.0;    // equal to 0 due to projection to 2D plane
  rpl_sigma(0) = 0.0; // sigma is not used
  for (size_t i = 1; i < segment_length; i++) {
    size_t idx{(root_idx + i) % (s_track.size() - 1)};
    size_t prev_idx = (idx == 0) ? 0 : idx - 1; // Safe access of index
    double s_dist{0.0};
    if (idx == 0) {
      prev_idx = s_track.size() - 2;
      s_dist = s_track.back() - s_track[prev_idx];
    } else {
      s_dist = s_track[idx] - s_track[prev_idx];
    }
    // Euler integration of the reference curve pose
    double delta_lat{0.0}, delta_lon{s_dist};
    double omega_z_median = (omega_z_track[prev_idx] + omega_z_track[idx]) *
                            0.5; // Use the median curvature
    // Do a circular arc integration if the curvature is not zero
    // This avoid the problems of forward euler without
    // requiring microsteps
    if (std::abs(omega_z_median) > 1e-6) {
      delta_lat = (1 - std::cos(omega_z_median * s_dist)) / omega_z_median;
      delta_lon = std::sin(omega_z_median * s_dist) / omega_z_median;
    }
    rpl_x(i) = rpl_x(i - 1) + delta_lon * std::cos(rpl_theta(i - 1)) -
               delta_lat * std::sin(rpl_theta(i - 1));
    rpl_y(i) = rpl_y(i - 1) + delta_lon * std::sin(rpl_theta(i - 1)) +
               delta_lat * std::cos(rpl_theta(i - 1));
    rpl_theta(i) = tam::helpers::geometry::normalize_angle(
        rpl_theta(i - 1) + s_dist * omega_z_median);
    rpl_z(i) = 0.0; // equal to 0
    // compute tangent vector based on reference curve heading
    rpl_tx(i) = cos(rpl_theta(i));
    rpl_ty(i) = sin(rpl_theta(i));
    rpl_tz(i) = 0.0; // equal to 0 due to projection to 2D plane
    rpl_sigma(i) = rpl_sigma(i - 1) + s_dist;
  }
  segment.ref_line =
      tam::helpers::cosy::CurvilinearCosy::create(rpl_x, rpl_y, rpl_z)
          ->set_tangent(rpl_tx, rpl_ty, rpl_tz)
          ->set_s(rpl_sigma)
          ->build();
  segment.sigma_m = rpl_sigma;

  return segment;
}
void RoadPlaneGeometryTransformer::extend_road_plane_segment(
    CartesianPose2D const &current_pose_road_plane) {
  // Projection beyond either endpoint can yield an extrapolated fractional index.
  // Choose an existing sample as the root of the next local road plane segment.
  const auto match = current_segment_.ref_line->convert_to_sn_and_get_idx_global(
      current_pose_road_plane.x_m, current_pose_road_plane.y_m, 0.,
      current_pose_road_plane.yaw_rad);
  const float last = static_cast<float>(current_segment_.sigma_m.size() - 1);
  const float index = std::get<1>(match);
  if (!std::isfinite(index)) return;
  auto local_idx = static_cast<std::size_t>(std::clamp(index, 0.f, last));
  local_idx =
      local_idx > lookbehind_points_ ? local_idx - lookbehind_points_ : 0;
  set_segment(unwrapped_root_index_ + static_cast<std::int64_t>(local_idx));
}
void RoadPlaneGeometryTransformer::calculate_curvilinear_pose(
    CartesianPose2D const &pose, CurvilinearPoseWithDiagnostics &result) {
  result = project_point(pose);
  if (result.diagnostics.current_local_index >
      REBUILD_RATIO * DEFAULT_SEGMENT_LENGTH) {
    extend_road_plane_segment(pose);
    result = project_point(pose);
  } else if (result.diagnostics.current_local_index < 0. &&
             lookbehind_points_ > 0) {
    set_segment(unwrapped_root_index_ -
                static_cast<std::int64_t>(DEFAULT_SEGMENT_LENGTH / 2));
    result = project_point(pose);
  }
}
RoadPlaneGeometryTransformer::CurvilinearPoseWithDiagnostics
RoadPlaneGeometryTransformer::project_point(CartesianPose2D const &pose) const {
  CurvilinearPoseWithDiagnostics result;
  const CurvilinearPose local(
      current_segment_.ref_line->convert_to_sn_and_get_idx_global(
          pose.x_m, pose.y_m, 0., pose.yaw_rad));
  result.pose.n_m = local.n_m;
  result.pose.chi_rad = local.chi_rad;
  result.pose.idx =
      wrap_index(local.idx + current_segment_.root_idx, track_max_idx_);
  // Preserve the double-precision local station. The helper's fractional
  // index is float and would quantize a 10,000-point track by about 0.25 mm.
  const double length = track_->s_coord().back();
  result.pose.s_m = std::fmod(
      track_->s_coord()[current_segment_.root_idx] + local.s_m, length);
  if (result.pose.s_m < 0.)
    result.pose.s_m += length;
  result.diagnostics.current_local_index = local.idx;
  result.diagnostics.current_sigma = local.s_m;
  result.diagnostics.current_n = local.n_m;
  result.diagnostics.segment_root_idx = current_segment_.root_idx;
  const auto xy =
      current_segment_.ref_line->convert_to_cartesian(local.s_m, 0., 0.);
  result.diagnostics.ref_line_pose = {xy[0], xy[1], xy[2]};
  return result;
}
RoadPlaneGeometryTransformer::RoadPlaneGeometryTransformer(
    Track const *track, CurvilinearPose const &curvilinear_pose_on_track,
    CartesianPose2D const &current_pose_road_plane,
    std::size_t lookbehind_points)
    : track_{track},
      track_max_idx_{static_cast<std::size_t>(track_->s_coord().size() - 1)},
      lookbehind_points_{
          std::min(lookbehind_points, DEFAULT_SEGMENT_LENGTH / 4)} {
  // Calculate the starting point of the roadplane segment so that it gives
  // the same curvilinear pose as on the track
  std::size_t root_index =
      static_cast<std::size_t>(curvilinear_pose_on_track.idx) % track_max_idx_;

  CartesianPose2D root_pose_road_plane;

  // Find the offset between the current s and the last point in the raceline
  // file (Start the segment directly on a point of the ref line to align the
  // indices)
  const double fraction =
      curvilinear_pose_on_track.idx - std::floor(curvilinear_pose_on_track.idx);
  const double next_s = root_index + 1 < track_max_idx_
                            ? track_->s_coord()[root_index + 1]
                            : track_->s_coord().back();
  double delta_s = fraction * (next_s - track_->s_coord()[root_index]);

  // Calculate the root pose of the road plane segment
  root_pose_road_plane.yaw_rad =
      current_pose_road_plane.yaw_rad - curvilinear_pose_on_track.chi_rad;
  root_pose_road_plane.x_m =
      current_pose_road_plane.x_m -
      delta_s * std::cos(root_pose_road_plane.yaw_rad) +
      curvilinear_pose_on_track.n_m * std::sin(root_pose_road_plane.yaw_rad);
  root_pose_road_plane.y_m =
      current_pose_road_plane.y_m -
      delta_s * std::sin(root_pose_road_plane.yaw_rad) -
      curvilinear_pose_on_track.n_m * std::cos(root_pose_road_plane.yaw_rad);

  // Develop one lap from the immutable reference. The road plane of a 3D
  // ribbon need not close; repeat its rigid lap transform, independently of
  // the segment rebuild locations or the sequence of vehicle samples.
  const auto &stations = track_->s_coord();
  const auto &curvatures = track_->omega_z();
  developed_lap_.resize(track_max_idx_ + 1);
  for (std::size_t i = 1; i <= track_max_idx_; ++i) {
    const double ds = stations[i] - stations[i - 1];
    const double k = (curvatures[i - 1] + curvatures[i % track_max_idx_]) * .5;
    const double angle = ds * k;
    const CartesianPose2D arc = std::abs(k) > 1e-6
        ? CartesianPose2D{std::sin(angle) / k, (1. - std::cos(angle)) / k, angle}
        : CartesianPose2D{ds, 0., angle};
    developed_lap_[i] = compose(developed_lap_[i - 1], arc);
  }
  chart_origin_ = compose(root_pose_road_plane, inverse(developed_pose(root_index)));
  set_segment(static_cast<std::int64_t>(root_index) -
              static_cast<std::int64_t>(lookbehind_points_));
}
RoadPlaneGeometryTransformer::CurvilinearPoseWithDiagnostics
RoadPlaneGeometryTransformer::transform_to_global_curvilinear_pose(
    CartesianPose2D const &road_plane_pose) {
  CurvilinearPoseWithDiagnostics result;

  // Calculate the curvilinear pose in the segment
  calculate_curvilinear_pose(road_plane_pose, result);

  return result;
}
} // namespace tam::road_geometry_coupling
