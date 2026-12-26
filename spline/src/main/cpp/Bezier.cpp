#include "Bezier.h"
#include <cmath>
#include <iostream>

Bezier::Bezier()
: Curve()
{

}

Bezier::~Bezier()
{
}

void Bezier::_on_way_point_added()
{
	if(_way_points.size() < 4 || _steps < 0)
	{
		return;
	}

	const int new_control_point_index = static_cast<int>(_way_points.size()) - 1;

	Vector p0, p1, p2, p3;
	if(new_control_point_index == 3)
	{
		p0 = _way_points[0];
		p1 = _way_points[1];
		p2 = _way_points[2];
		p3 = _way_points[3];
	}
	else
	{
		if(new_control_point_index % 2 == 0)
		{
			return;
		}

		const int pt = new_control_point_index - 2;
		p0 = _way_points[pt];
		p1.x = 2.0 * _way_points[pt].x - _way_points[pt - 1].x;
		p1.y = 2.0 * _way_points[pt].y - _way_points[pt - 1].y;
		p1.z = 2.0 * _way_points[pt].z - _way_points[pt - 1].z;
		p2 = _way_points[pt + 1];
		p3 = _way_points[pt + 2];
	}

	const double a3x = -p0.x + 3.0 * p1.x - 3.0 * p2.x + p3.x;
	const double a2x = 3.0 * p0.x - 6.0 * p1.x + 3.0 * p2.x;
	const double a1x = -3.0 * p0.x + 3.0 * p1.x;
	const double a0x = p0.x;

	const double a3y = -p0.y + 3.0 * p1.y - 3.0 * p2.y + p3.y;
	const double a2y = 3.0 * p0.y - 6.0 * p1.y + 3.0 * p2.y;
	const double a1y = -3.0 * p0.y + 3.0 * p1.y;
	const double a0y = p0.y;

	const double a3z = -p0.z + 3.0 * p1.z - 3.0 * p2.z + p3.z;
	const double a2z = 3.0 * p0.z - 6.0 * p1.z + 3.0 * p2.z;
	const double a1z = -3.0 * p0.z + 3.0 * p1.z;
	const double a0z = p0.z;

	const size_t add_count = static_cast<size_t>(_steps) + 1;
	const size_t base_idx = _nodes.size();
	const size_t needed = base_idx + add_count;
	if(needed > _nodes.capacity())
	{
		const size_t doubled = _nodes.capacity() * 2;
		_nodes.reserve(doubled > needed ? doubled : needed);
	}
	if(needed > _distances.capacity())
	{
		const size_t doubled = _distances.capacity() * 2;
		_distances.reserve(doubled > needed ? doubled : needed);
	}
	_nodes.resize(needed);
	_distances.resize(needed);

	Vector* nodes_out = _nodes.data() + base_idx;
	double* dists_out = _distances.data() + base_idx;

	double prev_x = base_idx > 0 ? _nodes[base_idx - 1].x : 0.0;
	double prev_y = base_idx > 0 ? _nodes[base_idx - 1].y : 0.0;
	double prev_z = base_idx > 0 ? _nodes[base_idx - 1].z : 0.0;
	double acc_dist = base_idx > 0 ? _distances[base_idx - 1] : 0.0;

	const double denom = static_cast<double>(_steps);
	const double inv_steps = _steps > 0 ? (1.0 / denom) : 0.0;

	for(int i = 0; i <= _steps; i++)
	{
		const double u = _steps > 0 ? (static_cast<double>(i) * inv_steps) : (static_cast<double>(i) / denom);
		const double u2 = u * u;

		const double x = (a0x + u * a1x) + u2 * (a2x + u * a3x);
		const double y = (a0y + u * a1y) + u2 * (a2y + u * a3y);
		const double z = (a0z + u * a1z) + u2 * (a2z + u * a3z);

		nodes_out[i].x = x;
		nodes_out[i].y = y;
		nodes_out[i].z = z;

		if(base_idx == 0 && i == 0)
		{
			dists_out[0] = 0.0;
		}
		else
		{
			const double dx = x - prev_x;
			const double dy = y - prev_y;
			const double dz = z - prev_z;
			acc_dist += std::sqrt(dx * dx + dy * dy + dz * dz);
			dists_out[i] = acc_dist;
		}

		prev_x = x;
		prev_y = y;
		prev_z = z;
	}
}

Vector Bezier::interpolate(double u, const Vector& P0, const Vector& P1, const Vector& P2, const Vector& P3)
{
	const double u2 = u * u;

	const double a3x = -P0.x + 3.0 * P1.x - 3.0 * P2.x + P3.x;
	const double a2x = 3.0 * P0.x - 6.0 * P1.x + 3.0 * P2.x;
	const double a1x = -3.0 * P0.x + 3.0 * P1.x;

	const double a3y = -P0.y + 3.0 * P1.y - 3.0 * P2.y + P3.y;
	const double a2y = 3.0 * P0.y - 6.0 * P1.y + 3.0 * P2.y;
	const double a1y = -3.0 * P0.y + 3.0 * P1.y;

	const double a3z = -P0.z + 3.0 * P1.z - 3.0 * P2.z + P3.z;
	const double a2z = 3.0 * P0.z - 6.0 * P1.z + 3.0 * P2.z;
	const double a1z = -3.0 * P0.z + 3.0 * P1.z;

	return Vector(
		(P0.x + u * a1x) + u2 * (a2x + u * a3x),
		(P0.y + u * a1y) + u2 * (a2y + u * a3y),
		(P0.z + u * a1z) + u2 * (a2z + u * a3z)
	);
}

