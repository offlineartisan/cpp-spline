#include "Curve.h"
#include <cmath>

Curve::Curve()
: _steps(100)
{

}

Curve::~Curve()
{
}

void Curve::clear()
{
	_nodes.clear();
	_way_points.clear();
	_distances.clear();
}

void Curve::add_way_point(const Vector& point)
{
	_way_points.push_back(point);
	_on_way_point_added();
}



void Curve::add_node(const Vector& node)
{
	_nodes.push_back(node);

	if(_nodes.size()==1)
	{
		_distances.push_back(0);
	}
	else
	{
		const size_t prev_index = _nodes.size() - 2;
		const Vector& prev = _nodes[prev_index];
		const double dx = node.x - prev.x;
		const double dy = node.y - prev.y;
		const double dz = node.z - prev.z;
		const double segment_distance = std::sqrt(dx * dx + dy * dy + dz * dz);
		_distances.push_back(segment_distance + _distances[prev_index]);
	}
}
