/*! \file TerminalPaths.cpp
*   \brief Discretize port-local paths and build conductor loops.
*/

#include "femem/project/TerminalPaths.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

namespace femem::project
{

namespace
{

/*****************************************************************************/

[[noreturn]] void Invalid(const std::string &message)
{
	throw std::runtime_error(message);
}

/*****************************************************************************/

using Vertex2 = std::array<double, 2>;

struct Chain
{
	std::vector<Vertex2> points;
	bool closed = false;
};

/*****************************************************************************/

double Length(const Vertex2 &value)
{
	return std::sqrt(value[0] * value[0] + value[1] * value[1]);
}

/*****************************************************************************/

Vertex2 Difference(const Vertex2 &end, const Vertex2 &start)
{
	return {end[0] - start[0], end[1] - start[1]};
}

/*****************************************************************************/

double Dot(const Vertex2 &left, const Vertex2 &right)
{
	return left[0] * right[0] + left[1] * right[1];
}

/*****************************************************************************/

double Distance(const Vertex2 &left, const Vertex2 &right)
{
	return Length(Difference(right, left));
}

/*****************************************************************************/

Vertex2 Unit(const Vertex2 &value, const std::string &what)
{
	const double length = Length(value);
	if (!(length > 0.0))
	{
		Invalid(what + " has zero length");
	}
	return {value[0] / length, value[1] / length};
}

/*****************************************************************************/

long long KeyOf(double value)
{
	return std::llround(value / 1.0e-12);
}

/*****************************************************************************/

using EdgeKey = std::pair<std::pair<long long, long long>, std::pair<long long, long long>>;

EdgeKey EdgeId(const Vertex2 &start, const Vertex2 &end)
{
	auto a = std::make_pair(KeyOf(start[0]), KeyOf(start[1]));
	auto b = std::make_pair(KeyOf(end[0]), KeyOf(end[1]));
	if (b < a)
	{
		std::swap(a, b);
	}
	return {a, b};
}

/*****************************************************************************/

Vertex2 LocalOf(const PortFrame &frame, const double *coordinates)
{
	const double relative[3] = {
		coordinates[0] - frame.origin[0],
		coordinates[1] - frame.origin[1],
		coordinates[2] - frame.origin[2]
	};
	return {
		relative[0] * frame.axis_u[0] + relative[1] * frame.axis_u[1] +
			relative[2] * frame.axis_u[2],
		relative[0] * frame.axis_v[0] + relative[1] * frame.axis_v[1] +
			relative[2] * frame.axis_v[2]
	};
}

/*****************************************************************************/

bool InsidePort
(
	const mfem::ParMesh &port,
	const PortFrame &frame,
	const Vertex2 &point
)
{
	const auto global = frame.ToGlobal(point[0], point[1]);
	auto samples = mfem::DenseMatrix(port.SpaceDimension(), 1);
	for (int axis = 0; axis < port.SpaceDimension() && axis < 3; ++axis)
	{
		samples(axis, 0) = global[static_cast<std::size_t>(axis)];
	}
	mfem::Array<int> elements;
	mfem::Array<mfem::IntegrationPoint> integrations;
	const_cast<mfem::ParMesh &>(port).FindPoints(samples, elements, integrations, false);
	return elements.Size() > 0 && elements[0] >= 0;
}

/*****************************************************************************/

std::vector<Chain> TracesOf
(
	const mfem::ParMesh &port,
	const PortFrame &frame,
	const std::vector<int> &attributes
)
{
	struct Edge
	{
		Vertex2 start;
		Vertex2 end;
	};
	std::vector<Edge> edges;
	std::map<EdgeKey, int> seen;
	for (int boundary = 0; boundary < port.GetNBE(); ++boundary)
	{
		const int attribute = port.GetBdrAttribute(boundary);
		if (std::find(attributes.begin(), attributes.end(), attribute) ==
			attributes.end())
		{
			continue;
		}
		mfem::Array<int> vertices;
		port.GetBdrElementVertices(boundary, vertices);
		if (vertices.Size() < 2)
		{
			continue;
		}
		const auto start = LocalOf(frame, port.GetVertex(vertices[0]));
		const auto end = LocalOf(frame, port.GetVertex(vertices[1]));
		const auto key = EdgeId(start, end);
		if (!seen.emplace(key, 1).second)
		{
			continue;
		}
		edges.push_back({start, end});
	}
	if (edges.empty())
	{
		Invalid("a conductor has no trace on the port face");
	}

	std::vector<char> used(edges.size(), 0);
	std::vector<Chain> chains;
	for (std::size_t start = 0; start < edges.size(); ++start)
	{
		if (used[start])
		{
			continue;
		}
		used[start] = 1;
		Chain chain;
		chain.points.push_back(edges[start].start);
		chain.points.push_back(edges[start].end);
		bool grew = true;
		while (grew)
		{
			grew = false;
			for (std::size_t index = 0; index < edges.size(); ++index)
			{
				if (used[index])
				{
					continue;
				}
				const auto &edge = edges[index];
				if (Distance(chain.points.back(), edge.start) < 1.0e-9)
				{
					chain.points.push_back(edge.end);
				}
				else if (Distance(chain.points.back(), edge.end) < 1.0e-9)
				{
					chain.points.push_back(edge.start);
				}
				else if (Distance(chain.points.front(), edge.end) < 1.0e-9)
				{
					chain.points.insert(chain.points.begin(), edge.start);
				}
				else if (Distance(chain.points.front(), edge.start) < 1.0e-9)
				{
					chain.points.insert(chain.points.begin(), edge.end);
				}
				else
				{
					continue;
				}
				used[index] = 1;
				grew = true;
			}
		}
		chain.closed = Distance(chain.points.front(), chain.points.back()) < 1.0e-9;
		if (chain.closed && chain.points.size() > 1)
		{
			chain.points.pop_back();
		}
		chains.push_back(std::move(chain));
	}
	return chains;
}

/*****************************************************************************/

const model::Conductor &ConductorNamed
(
	const model::Model &markup,
	const std::string &name
)
{
	for (const auto &conductor : markup.Conductors())
	{
		if (conductor.name == name)
		{
			return conductor;
		}
	}
	Invalid("unknown conductor '" + name + "'");
}

/*****************************************************************************/

double GapToOthers
(
	const mfem::ParMesh &port,
	const PortFrame &frame,
	const model::Model &markup,
	const std::string &name,
	const std::vector<Chain> &own
)
{
	double gap = 1.0e300;
	for (const auto &conductor : markup.Conductors())
	{
		if (conductor.name == name)
		{
			continue;
		}
		std::vector<Chain> other;
		try
		{
			other = TracesOf(port, frame, conductor.boundary_attributes);
		}
		catch (const std::runtime_error &)
		{
			continue;
		}
		for (const auto &left : own)
		{
			for (const auto &point : left.points)
			{
				for (const auto &right : other)
				{
					for (const auto &sample : right.points)
					{
						gap = std::min(gap, Distance(point, sample));
					}
				}
			}
		}
	}
	if (!(gap < 1.0e299))
	{
		Invalid("conductor '" + name + "' has no neighbouring conductor for a default offset");
	}
	return gap;
}

/*****************************************************************************/

bool DielectricSide
(
	const mfem::ParMesh &port,
	const PortFrame &frame,
	const Vertex2 &mid,
	const Vertex2 &normal,
	double step
)
{
	return InsidePort(
		port, frame,
		{mid[0] + step * normal[0], mid[1] + step * normal[1]});
}

/*****************************************************************************/

model::Polyline Embed(const PortFrame &frame, const std::vector<Vertex2> &points, bool close)
{
	model::Polyline line;
	for (const auto &point : points)
	{
		line.points.push_back(frame.ToGlobal(point[0], point[1]));
	}
	if (close && !points.empty())
	{
		line.points.push_back(line.points.front());
	}
	if (line.points.size() < 2)
	{
		Invalid("a realized path has fewer than two points");
	}
	return line;
}

/*****************************************************************************/

model::Polyline RectangleLoop(const PortFrame &frame, const Vertex2 &min, const Vertex2 &max)
{
	if (!(max[0] > min[0] && max[1] > min[1]))
	{
		Invalid("a rectangle loop needs max greater than min");
	}
	return Embed(frame, {
		{min[0], min[1]},
		{max[0], min[1]},
		{max[0], max[1]},
		{min[0], max[1]}
	}, true);
}

/*****************************************************************************/

model::Polyline CircleLoop
(
	const PortFrame &frame,
	const Vertex2 &center,
	double radius,
	int segments
)
{
	if (!(radius > 0.0))
	{
		Invalid("a circle loop needs a positive radius");
	}
	const int count = std::max(segments, 16);
	std::vector<Vertex2> points;
	points.reserve(static_cast<std::size_t>(count));
	constexpr double pi = 3.14159265358979323846;
	for (int index = 0; index < count; ++index)
	{
		const double angle = 2.0 * pi * static_cast<double>(index) / count;
		points.push_back({
			center[0] + radius * std::cos(angle),
			center[1] + radius * std::sin(angle)
		});
	}
	return Embed(frame, points, true);
}

/*****************************************************************************/

model::Polyline OffsetClosed
(
	const PortFrame &frame,
	const mfem::ParMesh &port,
	const Chain &chain,
	double offset
)
{
	const int count = static_cast<int>(chain.points.size());
	std::vector<Vertex2> points;
	points.reserve(chain.points.size());
	for (int index = 0; index < count; ++index)
	{
		const auto &previous = chain.points[static_cast<std::size_t>((index + count - 1) % count)];
		const auto &current = chain.points[static_cast<std::size_t>(index)];
		const auto &next = chain.points[static_cast<std::size_t>((index + 1) % count)];
		const auto inward = Unit(Difference(current, previous), "conductor edge");
		const auto outward = Unit(Difference(next, current), "conductor edge");
		Vertex2 normal = {
			-(inward[1] + outward[1]),
			inward[0] + outward[0]
		};
		normal = Unit(normal, "conductor normal");
		const auto mid = Vertex2{
			0.5 * (previous[0] + current[0]),
			0.5 * (previous[1] + current[1])
		};
		const double probe = std::max(1.0e-6, 0.05 * offset);
		if (!DielectricSide(port, frame, mid, normal, probe))
		{
			normal = {-normal[0], -normal[1]};
		}
		points.push_back({
			current[0] + offset * normal[0],
			current[1] + offset * normal[1]
		});
	}
	return Embed(frame, points, true);
}

/*****************************************************************************/

model::Polyline SurroundOpen
(
	const PortFrame &frame,
	const Chain &chain,
	double offset
)
{
	const auto start = chain.points.front();
	const auto end = chain.points.back();
	const auto direction = Unit(Difference(end, start), "conductor trace");
	const Vertex2 normal{-direction[1], direction[0]};
	const Vertex2 extended_start{
		start[0] - offset * direction[0],
		start[1] - offset * direction[1]
	};
	const Vertex2 extended_end{
		end[0] + offset * direction[0],
		end[1] + offset * direction[1]
	};
	auto shift = [&](const Vertex2 &point, double sign)
	{
		return Vertex2{
			point[0] + sign * offset * normal[0],
			point[1] + sign * offset * normal[1]
		};
	};
	return Embed(frame, {
		shift(extended_start, 1.0),
		shift(extended_end, 1.0),
		shift(extended_end, -1.0),
		shift(extended_start, -1.0)
	}, true);
}

/*****************************************************************************/

bool BothSidesDielectric
(
	const mfem::ParMesh &port,
	const PortFrame &frame,
	const Chain &chain
)
{
	if (chain.points.size() < 2)
	{
		return false;
	}
	const auto &start = chain.points.front();
	const auto &next = chain.points[1];
	const auto direction = Unit(Difference(next, start), "conductor trace");
	const Vertex2 normal{-direction[1], direction[0]};
	const Vertex2 mid{
		0.5 * (start[0] + next[0]),
		0.5 * (start[1] + next[1])
	};
	const double span = Distance(start, chain.points.back());
	const double probe = std::max(1.0e-6, 1.0e-3 * std::max(span, 1.0e-6));
	return DielectricSide(port, frame, mid, normal, probe) &&
		DielectricSide(port, frame, mid, {-normal[0], -normal[1]}, probe);
}

/*****************************************************************************/

model::Polyline AroundConductor
(
	const PathSpec &spec,
	const PortFrame &frame,
	const mfem::ParMesh &port,
	const model::Model &markup
)
{
	const auto &conductor = ConductorNamed(markup, spec.from_conductor);
	auto chains = TracesOf(port, frame, conductor.boundary_attributes);
	// Prefer the longest chain. Coincident slit copies are dropped by the edge key.
	std::sort(chains.begin(), chains.end(), [](const Chain &left, const Chain &right)
	{
		return left.points.size() > right.points.size();
	});
	const double gap = GapToOthers(port, frame, markup, spec.from_conductor, chains);
	const double offset = spec.offset >= 0.0 ? spec.offset : 0.35 * gap;
	if (!(offset > 0.0) || offset >= gap)
	{
		Invalid(
			"offset around '" + spec.from_conductor +
			"' must be positive and shorter than the gap to the next conductor");
	}
	const bool thin = !chains.front().closed || BothSidesDielectric(port, frame, chains.front());
	if (thin && !chains.front().closed)
	{
		return SurroundOpen(frame, chains.front(), offset);
	}
	if (thin && chains.front().closed)
	{
		// A closed slit still has dielectric on both sides only for a degenerate
		// loop. Fall through to the one-sided offset.
	}
	return OffsetClosed(frame, port, chains.front(), offset);
}

/*****************************************************************************/

void ClosestOnSegments
(
	const Vertex2 &a0,
	const Vertex2 &a1,
	const Vertex2 &b0,
	const Vertex2 &b1,
	Vertex2 &left,
	Vertex2 &right,
	double &distance
)
{
	const auto u = Difference(a1, a0);
	const auto v = Difference(b1, b0);
	const auto w = Difference(a0, b0);
	const double uu = Dot(u, u);
	const double vv = Dot(v, v);
	const double uv = Dot(u, v);
	const double uw = Dot(u, w);
	const double vw = Dot(v, w);
	const double denominator = uu * vv - uv * uv;
	double s = 0.0;
	double t = 0.0;
	if (denominator > 1.0e-30 * std::max(uu * vv, 1.0e-30))
	{
		s = std::clamp((uv * vw - vv * uw) / denominator, 0.0, 1.0);
		t = std::clamp((uu * vw - uv * uw) / denominator, 0.0, 1.0);
	}
	left = {a0[0] + s * u[0], a0[1] + s * u[1]};
	right = {b0[0] + t * v[0], b0[1] + t * v[1]};
	distance = Distance(left, right);
}

/*****************************************************************************/

model::Polyline BetweenConductors
(
	const PathSpec &spec,
	const PortFrame &frame,
	const mfem::ParMesh &port,
	const model::Model &markup
)
{
	const auto &from = ConductorNamed(markup, spec.from_conductor);
	const auto &to = ConductorNamed(markup, spec.to_conductor);
	const auto from_chains = TracesOf(port, frame, from.boundary_attributes);
	const auto to_chains = TracesOf(port, frame, to.boundary_attributes);
	double best = 1.0e300;
	std::vector<std::pair<Vertex2, Vertex2>> candidates;
	auto consider = [&](const Chain &left_chain, const Chain &right_chain)
	{
		const int left_count = static_cast<int>(left_chain.points.size());
		const int right_count = static_cast<int>(right_chain.points.size());
		const int left_edges = left_chain.closed ? left_count : left_count - 1;
		const int right_edges = right_chain.closed ? right_count : right_count - 1;
		for (int left_index = 0; left_index < left_edges; ++left_index)
		{
			for (int right_index = 0; right_index < right_edges; ++right_index)
			{
				Vertex2 left;
				Vertex2 right;
				double distance = 0.0;
				ClosestOnSegments(
					left_chain.points[static_cast<std::size_t>(left_index)],
					left_chain.points[static_cast<std::size_t>((left_index + 1) % left_count)],
					right_chain.points[static_cast<std::size_t>(right_index)],
					right_chain.points[static_cast<std::size_t>((right_index + 1) % right_count)],
					left, right, distance);
				if (distance < best - 1.0e-9)
				{
					best = distance;
					candidates.clear();
					candidates.push_back({left, right});
				}
				else if (distance <= best + 1.0e-9)
				{
					candidates.push_back({left, right});
				}
			}
		}
	};
	for (const auto &left : from_chains)
	{
		for (const auto &right : to_chains)
		{
			consider(left, right);
		}
	}
	if (candidates.empty())
	{
		Invalid("voltage path could not find the two conductors");
	}
	// Concentric circles are all equally close. The canonical pair is the
	// one whose midpoint has the greatest x, then the greatest y.
	const auto chosen = *std::max_element(
		candidates.begin(), candidates.end(),
		[](const auto &left, const auto &right)
		{
			const Vertex2 left_mid{
				0.5 * (left.first[0] + left.second[0]),
				0.5 * (left.first[1] + left.second[1])
			};
			const Vertex2 right_mid{
				0.5 * (right.first[0] + right.second[0]),
				0.5 * (right.first[1] + right.second[1])
			};
			if (std::abs(left_mid[0] - right_mid[0]) > 1.0e-12)
			{
				return left_mid[0] < right_mid[0];
			}
			return left_mid[1] < right_mid[1];
		});

	for (const auto &conductor : markup.Conductors())
	{
		if (conductor.name == spec.from_conductor || conductor.name == spec.to_conductor)
		{
			continue;
		}
		std::vector<Chain> blocking;
		try
		{
			blocking = TracesOf(port, frame, conductor.boundary_attributes);
		}
		catch (const std::runtime_error &)
		{
			continue;
		}
		for (int sample = 1; sample < 20; ++sample)
		{
			const double weight = static_cast<double>(sample) / 20.0;
			const Vertex2 point{
				chosen.first[0] + weight * (chosen.second[0] - chosen.first[0]),
				chosen.first[1] + weight * (chosen.second[1] - chosen.first[1])
			};
			for (const auto &chain : blocking)
			{
				for (const auto &vertex : chain.points)
				{
					if (Distance(point, vertex) < 0.02 * std::max(best, 1.0e-9))
					{
						Invalid(
							"voltage path from '" + spec.from_conductor +
							"' to '" + spec.to_conductor +
							"' crosses conductor '" + conductor.name + "'");
					}
				}
			}
		}
	}
	return Embed(frame, {chosen.first, chosen.second}, false);
}

/*****************************************************************************/

model::Polyline RealizeOne
(
	const PathSpec &spec,
	const PortFrame &frame,
	const mfem::ParMesh &port,
	const model::Model &markup,
	const std::string &what
)
{
	switch (spec.kind)
	{
		case PathKind::none:
			return {};
		case PathKind::segment:
			return Embed(frame, {spec.from, spec.to}, false);
		case PathKind::rectangle:
			return RectangleLoop(frame, spec.from, spec.to);
		case PathKind::circle:
			return CircleLoop(frame, spec.center, spec.radius, spec.segments);
		case PathKind::polyline:
			if (spec.polyline.size() < 2)
			{
				Invalid(what + " polyline needs two points");
			}
			return Embed(frame, spec.polyline, false);
		case PathKind::around:
			return AroundConductor(spec, frame, port, markup);
		case PathKind::between:
			return BetweenConductors(spec, frame, port, markup);
	}
	Invalid("unknown path kind for " + what);
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

std::array<double, 3> PortFrame::ToGlobal(double u, double v) const
{
	return {
		origin[0] + u * axis_u[0] + v * axis_v[0],
		origin[1] + u * axis_u[1] + v * axis_v[1],
		origin[2] + u * axis_u[2] + v * axis_v[2]
	};
}

/*****************************************************************************/

PortFrame FrameOf(const mfem::ParMesh &port, const PortFrame *override_frame)
{
	if (override_frame != nullptr)
	{
		return *override_frame;
	}
	double min[3] = {1.0e300, 1.0e300, 1.0e300};
	double max[3] = {-1.0e300, -1.0e300, -1.0e300};
	for (int vertex = 0; vertex < port.GetNV(); ++vertex)
	{
		const double *coordinates = port.GetVertex(vertex);
		for (int axis = 0; axis < 3 && axis < port.SpaceDimension(); ++axis)
		{
			min[axis] = std::min(min[axis], coordinates[axis]);
			max[axis] = std::max(max[axis], coordinates[axis]);
		}
	}
	int normal = 2;
	double extent = max[2] - min[2];
	for (int axis = 0; axis < 2; ++axis)
	{
		if (max[axis] - min[axis] < extent)
		{
			extent = max[axis] - min[axis];
			normal = axis;
		}
	}
	const int u_axis = (normal + 1) % 3;
	const int v_axis = (normal + 2) % 3;
	PortFrame frame;
	frame.origin = {};
	frame.origin[static_cast<std::size_t>(normal)] = 0.5 * (min[normal] + max[normal]);
	frame.axis_u = {};
	frame.axis_v = {};
	frame.axis_u[static_cast<std::size_t>(u_axis)] = 1.0;
	frame.axis_v[static_cast<std::size_t>(v_axis)] = 1.0;
	return frame;
}

/*****************************************************************************/

void RealizeTerminals
(
	const std::vector<TerminalSpec> &terminals,
	const std::vector<NamedPathSpec> &paths,
	const model::Model &markup,
	const mfem::ParMesh &port,
	const PortFrame &frame,
	std::vector<model::Terminal> &resolved_terminals,
	std::vector<model::IntegrationPath> &resolved_paths
)
{
	for (const auto &spec : terminals)
	{
		model::Terminal terminal;
		terminal.name = spec.name;
		terminal.conductor = spec.conductor;
		if (spec.voltage.kind != PathKind::none)
		{
			terminal.voltage_path = RealizeOne(
				spec.voltage, frame, port, markup, spec.name + " voltage");
		}
		if (spec.current.kind != PathKind::none)
		{
			terminal.current_loop = RealizeOne(
				spec.current, frame, port, markup, spec.name + " current");
		}
		resolved_terminals.push_back(std::move(terminal));
	}
	for (const auto &spec : paths)
	{
		model::IntegrationPath path;
		path.name = spec.name;
		path.path = RealizeOne(spec.path, frame, port, markup, spec.name);
		resolved_paths.push_back(std::move(path));
	}
}

/*****************************************************************************/

} // namespace femem::project
