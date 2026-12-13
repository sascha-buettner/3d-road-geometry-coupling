#include "tum_road_geometry_coupling_cpp/road_geometry_coupler.hpp"

#include <cmath>
#include <stdexcept>

using namespace tam::road_geometry_coupling;

int main()
{
  constexpr double radius = 30.;
  constexpr double plane_radius = 30.3;
  constexpr int points = 800;
  constexpr double length = 2. * M_PI * radius;
  TrackData data;
  for (int i = 0; i <= points; ++i) {
    const double s = i * length / points;
    const double yaw = s / radius;
    data.s_m.push_back(s);
    data.ref_line_x_m.push_back(radius * std::sin(yaw));
    data.ref_line_y_m.push_back(radius * (1. - std::cos(yaw)));
    data.ref_line_z_m.push_back(0.);
    data.theta_rad.push_back(std::atan2(std::sin(yaw), std::cos(yaw)));
    data.mu_rad.push_back(0.);
    data.phi_rad.push_back(0.);
    data.omega_x_radpm.push_back(0.);
    data.omega_y_radpm.push_back(0.);
    data.omega_z_radpm.push_back(1. / plane_radius);
    data.track_width_left_m.push_back(5.);
    data.track_width_right_m.push_back(-5.);
  }
  // The world track is closed, but its developed heading changes by less
  // than 2π per lap. Both cadences must reach the same global road point.
  Track track(data);
  RoadPlaneGeometryTransformer sparse(&track, {0., 0., 0., 0.}, {0., 0., 0.}, 10);
  RoadGeometryCoupler dense(data);
  dense.get_param_manager()->set_value("road_plane.lookbehind_points", std::int64_t{10});
  for (int i = 0; i < 10 * points; ++i) {
    const double s = i * length / points;
    const double yaw = s / plane_radius;
    const CartesianPose2D planar{
      plane_radius * std::sin(yaw), plane_radius * (1. - std::cos(yaw)), yaw};
    tam::types::control::Odometry odometry{};
    odometry.position_m = {planar.x_m, planar.y_m, 0.};
    odometry.orientation_rad.z = yaw;
    if (!dense.prepare_projection(odometry))
      throw std::runtime_error("Road projection did not initialize");
    if (i % 7 != 0) continue;
    const auto projection = sparse.transform_to_global_curvilinear_pose(planar);
    const auto contact = dense.project_road_coordinates(planar);
    if (!contact || std::abs(std::remainder(contact->s_m - s, length)) > 1e-6 ||
        std::abs(contact->n_m) > 1e-6)
      throw std::runtime_error("Contact station or lateral offset drifted across a lap");
    const auto world = dense.project_road_point(planar).position;
    const auto expected = track.to_cartesian(s, 0.);
    if ((world - expected).norm() > 1e-6 ||
        (world - track.to_cartesian(projection.pose.s_m, projection.pose.n_m)).norm() > 1e-6)
      throw std::runtime_error("Road chart drifted across a completed lap");
  }
}
