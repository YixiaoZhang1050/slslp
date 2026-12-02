"""Version 0.2 §3.5.1: fixed OD demand, penalty routes, PSL and visible exposure.

This module does not change the legacy flow_model used by older GH experiments.
All coordinates and distances are in metres, in one horizontal XY plane.
"""

import itertools
import math
from collections import Counter

import networkx as nx
import numpy as np
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

EPS = 1e-7


def segments(geometry):
  if geometry.is_empty:
    return []
  if geometry.geom_type in ("LineString", "LinearRing"):
    coords = list(geometry.coords)
    return [LineString([a[:2], b[:2]]) for a, b in zip(coords, coords[1:]) if Point(a).distance(Point(b)) > EPS]
  return [s for part in geometry.geoms for s in segments(part)]


class Visibility:
  """Find the nearest visible position on a segment, not just its nearest node.

  Visibility changes only at rays through obstacle vertices (or intersections
  with obstacle boundaries). Test the intervals between these critical points.
  Boundary contact is allowed; crossing an opaque polygon's interior is not.
  """

  def __init__(self, obstacles):
    self.obstacles = unary_union(obstacles) if obstacles else Polygon()
    # Boundary points on sloping facades can differ by floating-point roundoff.
    # Ignore a 0.1 micrometre boundary skin, not real obstruction thickness.
    self.interior = self.obstacles.buffer(-EPS)
    polygons = ([self.obstacles] if self.obstacles.geom_type == "Polygon" else self.obstacles.geoms)
    self.vertices = [p[:2] for poly in polygons for ring in [poly.exterior, *poly.interiors]
                     for p in list(ring.coords)[:-1]]

  def visible(self, p, q):
    if Point(p).distance(Point(q)) <= EPS:
      return not self.interior.contains(Point(p))
    # First DE-9IM entry is interior(line) intersect interior(polygon).
    return LineString([p, q]).relate(self.interior)[0] == "F"

  def nearest(self, p, edge, radius=math.inf):
    p = np.asarray(p[:2], dtype=float)
    a, b = np.asarray(edge.coords[0][:2]), np.asarray(edge.coords[-1][:2])
    v = b - a
    vv = float(v @ v)
    t0 = float(np.clip((p - a) @ v / vv, 0, 1))
    q = a + t0 * v
    if float(np.linalg.norm(q - p)) > radius + EPS:
      return math.inf, None
    if self.visible(p, q):
      return float(np.linalg.norm(q - p)), tuple(q)
    cuts = [0.0, 1.0]
    cross = lambda x, y: float(x[0] * y[1] - x[1] * y[0])
    for vertex in self.vertices:
      ray = np.asarray(vertex) - p
      denominator = cross(v, ray)
      if abs(denominator) <= EPS:
        continue
      t = cross(p - a, ray) / denominator
      if -EPS <= t <= 1 + EPS:
        point = a + t * v
        if float((point - p) @ ray) >= -EPS:
          cuts.append(float(np.clip(t, 0, 1)))
    # Network edges are outside obstacles; these cuts also support general callers.
    intersection = edge.intersection(self.obstacles.boundary)
    def intersection_points(g):
      if g.is_empty:
        return []
      if g.geom_type == "Point":
        return [g]
      if g.geom_type in ("LineString", "LinearRing"):
        return [Point(g.coords[0]), Point(g.coords[-1])]
      return [p for part in g.geoms for p in intersection_points(part)]
    cuts.extend(edge.project(pt, normalized=True) for pt in intersection_points(intersection))
    cuts = sorted(set(cuts))
    candidates = list(cuts)
    for low, high in zip(cuts, cuts[1:]):
      if self.visible(p, a + (low + high) * 0.5 * v):
        candidates.append(float(np.clip(t0, low, high)))
    for t in sorted(candidates, key=lambda t: float(np.linalg.norm(a + t * v - p))):
      q = a + t * v
      distance = float(np.linalg.norm(q - p))
      if distance <= radius + EPS and self.visible(p, q):
        return distance, tuple(q)
    return math.inf, None


def build_network(lines, activity_points, visibility, max_connection=30.0):
  """Node crossings/T-junctions, then connect each OD to a visible edge position."""
  noded = segments(unary_union(lines))
  if not noded:
    raise ValueError("PedestrianNetwork is empty")
  for edge in noded:
    if not visibility.visible(edge.coords[0], edge.coords[-1]):
      raise ValueError("PedestrianNetwork crosses a building interior")
  cuts = [[0.0, 1.0] for _ in noded]
  connectors = []
  for i, p in enumerate(activity_points):
    choices = [(dist, j, q) for j, edge in enumerate(noded)
               for dist, q in [visibility.nearest(p, edge, max_connection)] if q is not None]
    if not choices:
      raise ValueError(f"Activity node {i + 1} has no unobstructed network connection within {max_connection:g} m")
    _, j, q = min(choices, key=lambda v: (v[0], v[1]))
    cuts[j].append(noded[j].project(Point(q), normalized=True))
    connectors.append((p, q))
  graph = nx.Graph()
  def key(p):
    return tuple(round(float(x), 7) for x in p[:2])
  def add(a, b):
    a, b = key(a), key(b)
    if a != b:
      graph.add_edge(a, b, weight=math.dist(a, b), flow=0.0)
  for edge, ts in zip(noded, cuts):
    points = [edge.interpolate(t, normalized=True).coords[0] for t in sorted(set(ts))]
    for a, b in zip(points, points[1:]):
      add(a, b)
  for p, q in connectors:
    add(p, q)
  nodes = [key(p) for p in activity_points]
  if len(set(nodes)) != len(nodes):
    raise ValueError("ActivityNodes must have distinct positions")
  return graph, nodes


def penalty_routes(graph, origin, destination, k, factor):
  costs = {}
  routes = []
  def weight(u, v, data):
    return data["weight"] * costs.get(frozenset((u, v)), 1.0)
  # Repeated routes are penalised too, so a shared bottleneck cannot stall search.
  for _ in range(max(12, k * 12)):
    try:
      path = nx.shortest_path(graph, origin, destination, weight=weight)
    except nx.NetworkXNoPath:
      break
    if path not in routes:
      routes.append(path)
    if len(routes) == k:
      break
    for u, v in zip(path, path[1:]):
      edge = frozenset((u, v))
      costs[edge] = costs.get(edge, 1.0) * factor
  return routes


def path_size_probabilities(graph, paths, theta, beta):
  edges = [[frozenset((a, b)) for a, b in zip(path, path[1:])] for path in paths]
  count = Counter(e for route in edges for e in set(route))
  lengths = {frozenset((a, b)): d["weight"] for a, b, d in graph.edges(data=True)}
  costs = np.array([sum(lengths[e] for e in route) for route in edges])
  path_sizes = np.array([sum(lengths[e] / costs[i] / count[e] for e in route) for i, route in enumerate(edges)])
  utility = -theta * costs + beta * np.log(path_sizes)
  exp = np.exp(utility - utility.max())
  return exp / exp.sum(), path_sizes


def calculate_exposure(graph, activity_nodes, weights, references, visibility, config):
  edges = list(graph.edges)
  edge_index = {frozenset(e): i for i, e in enumerate(edges)}
  radius = config["radius"]
  # Geometry work is independent of OD routes: evaluate once per cell/edge.
  distances = np.array([[visibility.nearest(p, LineString(e), radius)[0] for e in edges] for p in references])
  values = np.zeros(len(references))
  route_count = od_count = disconnected = 0
  demand = assigned = 0.0
  routes_out = []
  for i, j in itertools.combinations(range(len(activity_nodes)), 2):
    # Both directed OD demands are combined on this undirected network.
    volume = 2 * config["lambda"] * weights[i] * weights[j]
    if volume <= 0:
      continue
    paths = penalty_routes(graph, activity_nodes[i], activity_nodes[j], config["k"], config["penalty"])
    if not paths:
      disconnected += 2
      continue
    probabilities, sizes = path_size_probabilities(graph, paths, config["theta"], config["ps_beta"])
    demand += volume
    od_count += 2
    for path, probability, size in zip(paths, probabilities, sizes):
      flow = volume * float(probability)
      ids = [edge_index[frozenset((a, b))] for a, b in zip(path, path[1:])]
      nearest = distances[:, ids].min(axis=1)
      # Explicit implementation choice: linear decay to zero at d_max.
      values += flow * np.maximum(0.0, 1.0 - nearest / radius)
      for a, b in zip(path, path[1:]):
        graph[a][b]["flow"] += flow
      route_count += 2
      assigned += flow
      routes_out.append(dict(origin=i, destination=j, path=path, flow=flow, path_size=float(size)))
  maximum = float(values.max()) if len(values) else 0.0
  normalized = values / maximum if maximum > 0 else values.copy()
  return normalized, dict(od_pairs=od_count, routes=route_count, disconnected_od_pairs=disconnected,
                         demand=demand, assigned=assigned, raw_max=maximum), routes_out
