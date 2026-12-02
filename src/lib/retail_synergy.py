"""Same-strip neighbour preferences, equivalent to the unordered candidate-pair objective.

Use type pairs at real cell seams, with a correction for two shops covering a ring.
Nothing in this module changes candidate feasibility or the pedestrian model.
"""

import json
import math
from collections import defaultdict

import gurobipy as gp

import compas_conversions as cc


def parse_synergy(text, types):
  data = json.loads(text) if text and text.strip() else {}
  if not isinstance(data, dict) or set(data) - {"weight", "types", "matrix"}:
    raise ValueError("SynergySettings accepts only weight, types and matrix")
  weight = data.get("weight", 0)
  if isinstance(weight, bool) or not isinstance(weight, (int, float)) or not math.isfinite(weight) or weight < 0:
    raise ValueError("Synergy weight must be a finite nonnegative number")
  names = [t.unit_name for t in types]
  order = data.get("types", names)
  if not isinstance(order, list) or any(not isinstance(n, str) for n in order) or sorted(order) != sorted(names):
    raise ValueError("Synergy types must list each TenantConfigs name exactly once")
  matrix = data.get("matrix")
  if matrix is None:
    if weight or "types" in data:
      raise ValueError("Supply a complete synergy matrix, or use {} to disable synergy")
    matrix = [[0.0 for _ in names] for _ in names]
  if not isinstance(matrix, list) or len(matrix) != len(order):
    raise ValueError("Synergy matrix must be T by T")
  for row in matrix:
    if not isinstance(row, list) or len(row) != len(order):
      raise ValueError("Synergy matrix must be T by T")
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in row):
      raise ValueError("Synergy scores must be finite numbers")
  for i in range(len(order)):
    for j in range(i):
      if abs(matrix[i][j] - matrix[j][i]) > 1e-9:
        raise ValueError("Synergy matrix must be symmetric for unordered shop pairs")
      # Treat tolerance-level asymmetry identically in both orientations.
      matrix[i][j] = matrix[j][i] = (matrix[i][j] + matrix[j][i]) / 2
  scores = {(a, b): matrix[i][j] for i, a in enumerate(order) for j, b in enumerate(order)}
  return dict(weight=float(weight), types=names,
              matrix=[[scores[a, b] for b in names] for a in names], scores=scores)


def strip_seams(cells):
  """Positive-length common edges only; never join different input branches."""
  result = []
  for strip in cells:
    polygons = [cc.compas_polygon_to_shapely_round(c.boundary) for c in strip]
    seams = []
    for i, cell in enumerate(strip):
      j = (i + 1) % len(strip)
      if i == j or cell.is_terminal or strip[j].is_start:
        continue
      if polygons[i].boundary.intersection(polygons[j].boundary).length > 1e-6:
        seams.append(i)  # seam immediately AFTER cell i
    result.append(seams)
  return result


def endpoint_index(cells, candidates, seams):
  starts, ends = defaultdict(lambda: defaultdict(list)), defaultdict(lambda: defaultdict(list))
  complements, offset = [], 0
  for s, (strip, group, cuts) in enumerate(zip(cells, candidates, seams)):
    n = len(strip)
    indices = {cell: i for i, cell in enumerate(strip)}
    cuts = set(cuts)
    is_ring = n > 1 and len(cuts) == n
    intervals = defaultdict(list)
    for local, candidate in enumerate(group):
      k = offset + local
      ids = [indices[c] for c in candidate.cell_list]
      if not ids or len(set(ids)) != len(ids):
        raise ValueError("R1 candidate has empty or repeated cells")
      if any(b != (a + 1) % n or a not in cuts for a, b in zip(ids, ids[1:])):
        raise ValueError("R1 candidate crosses a missing seam or is not in strip order")
      if is_ring and len(ids) == n:
        continue  # A whole-ring shop has no neighbour, even at its artificial start.
      name = candidate.region_type.unit_name
      before, after = (ids[0] - 1) % n, ids[-1]
      if before in cuts:
        starts[s, before][name].append(k)
      if after in cuts:
        ends[s, after][name].append(k)
      if is_ring:
        intervals[ids[0], len(ids)].append(k)
    if is_ring:
      for (start, length), left in intervals.items():
        right = intervals.get(((start + length) % n, n - length), ())
        complements.extend((a, b) for a in left for b in right if a < b)
    offset += len(group)
  return starts, ends, complements


def add_synergy(model, x, cells, candidates, config, seams):
  """Return the UNWEIGHTED linear expression and model-size diagnostics."""
  flat = [c for strip in candidates for c in strip]
  starts, ends, complements = endpoint_index(cells, candidates, seams)
  score = config["scores"]
  expression = gp.LinExpr()
  auxiliary = corrections = 0
  for s, cuts in enumerate(seams):
    for e in cuts:
      left, right = ends[s, e], starts[s, e]
      if not left or not right:
        continue
      # Explicit aggregates keep long candidate sums out of all T^2 constraints.
      L, R = {}, {}
      for side, groups, target in (("L", left, L), ("R", right, R)):
        for t, ids in groups.items():
          target[t] = model.addVar(lb=0, ub=1, name=f"{side}_{s}_{e}_{t}")
          model.addConstr(target[t] == gp.quicksum(x[k] for k in ids))
      z = {}
      for a in L:
        for b in R:
          z[a, b] = v = model.addVar(lb=0, ub=1, name=f"syn_{s}_{e}_{a}_{b}")
          model.addConstr(v <= L[a])
          model.addConstr(v <= R[b])
          model.addConstr(v >= L[a] + R[b] - 1)
          expression += score[a, b] * v
          auxiliary += 1
      # Valid marginal equalities strengthen the LP relaxation without changing
      # any integer layout; include zero-score combinations in these sums.
      for a in L:
        model.addConstr(gp.quicksum(z[a, b] for b in R) == L[a])
      for b in R:
        model.addConstr(gp.quicksum(z[a, b] for a in L) == R[b])
  for a, b in complements:
    value = score[flat[a].region_type.unit_name, flat[b].region_type.unit_name]
    if not value:
      continue
    y = model.addVar(lb=0, ub=1, name=f"ring_pair_{a}_{b}")
    model.addConstr(y <= x[a])
    model.addConstr(y <= x[b])
    model.addConstr(y >= x[a] + x[b] - 1)
    expression -= value * y  # Two seams become one unordered shop pair.
    corrections += 1
  return expression, dict(synergy_auxiliary=auxiliary, ring_corrections=corrections)


def score_layout(cells, selected, config, seams):
  """Independent post-solve count by shop IDs, not by optimisation auxiliaries."""
  pairs, same, score, pair_types = 0, 0, 0.0, defaultdict(int)
  for strip, shops, cuts in zip(cells, selected, seams):
    owner = {cell: k for k, shop in enumerate(shops) for cell in shop.cell_list}
    seen = set()
    for i in cuts:
      a, b = owner[strip[i]], owner[strip[(i + 1) % len(strip)]]
      key = tuple(sorted((a, b)))
      if a == b or key in seen:
        continue
      seen.add(key)
      t, u = shops[a].region_type.unit_name, shops[b].region_type.unit_name
      pairs += 1
      same += t == u
      score += config["scores"][t, u]
      pair_types[" / ".join(sorted((t, u)))] += 1
  return dict(synergy_score=score, adjacent_pairs=pairs, same_type_pairs=same,
              adjacency_types=dict(pair_types))
