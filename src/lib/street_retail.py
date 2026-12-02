from .run_records import tracked, record, optimize
"""R1: exact cover, hard area shares, pedestrian value and neighbour preferences.

New endpoint deliberately leaves D1-D4, A1 and the legacy retail demo unchanged.
"""

import json
import math
import re
from collections import defaultdict
from time import perf_counter

import compas.geometry as cg
import ghhops_server as ghs
import gurobipy as gp
import rhino3dm as rhino
from gurobipy import GRB
from loguru import logger
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union, linemerge

import compas_conversions as cc
from .data_models import ConstraintDefinition, GeometricSpecification, RegionType
from .geometry_utils import assemble_cells_into_multistory_regions, compute_adjacency_rule, _room_corner_angles
from .pedestrian_exposure import Visibility, build_network, calculate_exposure
from .retail_synergy import parse_synergy, strip_seams, add_synergy, score_layout
from .strip_solver import StripSolver
from .configuration import normalize_shares, add_count_share

DEFAULT_SETTINGS = dict(k=4, penalty=1.5, theta=0.015, ps_beta=1.0, radius=25.0,
                        max_connection=30.0, time_limit=45.0, mip_gap=0.02, **{"lambda": 1.0})


def settings_from_json(text):
  supplied = json.loads(text) if text.strip() else {}
  if not isinstance(supplied, dict) or set(supplied) - set(DEFAULT_SETTINGS):
    raise ValueError(f"FlowSettings must be a JSON object with keys {list(DEFAULT_SETTINGS)}")
  config = DEFAULT_SETTINGS | supplied
  if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in config.values()):
    raise ValueError("FlowSettings values must be finite numbers")
  if config["k"] != int(config["k"]) or not 1 <= config["k"] <= 20:
    raise ValueError("k must be an integer between 1 and 20")
  config["k"] = int(config["k"])
  if not (config["penalty"] > 1 and config["lambda"] > 0 and config["theta"] >= 0 and config["ps_beta"] >= 0
          and config["radius"] > 0 and config["max_connection"] > 0 and 0 < config["time_limit"] <= 600
          and 0 <= config["mip_gap"] < 1):
    raise ValueError("Invalid flow or solver setting range")
  return config


def parse_tenants(lines):
  pattern = re.compile(
    r"([^:]+):\s*Area\s*\[([\d.]+),\s*([\d.]+)\],\s*Proportion:\s*\[([\d.]+),\s*([\d.]+)\],"
    r"\s*Beta:\s*([\d.]+),\s*Frontage:\s*([\d.]+)\s*", re.I)
  types = []
  for line in "\n".join(lines).splitlines():
    if not line.strip() or line.lstrip().startswith("#"):
      continue
    line, count_proportion = normalize_shares(line.strip())
    parts = re.split(r",\s*(?=(?:Shape|InnerFrontage|Convex|MaxAngle)\s*:)", line.strip(), flags=re.I)
    m = pattern.fullmatch(parts[0])
    if not m:
      raise ValueError(f"TenantConfigs: invalid line {line!r}; use Name: Area [60,160], Proportion: [0.2,0.4], Beta: 1.3, Frontage: 4")
    name, *numbers = m.groups()
    low, high, pmin, pmax, beta, frontage = map(float, numbers)
    if not (all(math.isfinite(v) for v in (low, high, pmin, pmax, beta, frontage))
            and 0 < low <= high and 0 <= pmin <= pmax <= 1 and beta >= 0 and frontage > 0):
      raise ValueError(f"Invalid area, share, beta or frontage for {name}")
    options = dict(count_proportion_range=count_proportion)
    seen = set()
    for part in parts[1:]:
      key, value = map(str.strip, part.split(":", 1))
      key = key.lower()
      if key in seen:
        raise ValueError(f"Duplicate tenant option: {key}")
      seen.add(key)
      if key == "maxangle":
        angle = float(value)
        if not 0 < angle < 360:
          raise ValueError("MaxAngle must be between 0 and 360 degrees")
        options["max_angle_degrees"] = angle
      elif key == "convex":
        if value.lower() not in ("true", "false"):
          raise ValueError("Convex must be True or False")
        options["convex"] = value.lower() == "true"
      elif key == "innerfrontage":
        length = float(value)
        if not math.isfinite(length) or length < 0:
          raise ValueError("InnerFrontage must be a finite nonnegative length")
        options["min_inner_frontage"] = length
      elif value.lower() in ("none", "rectangle"):
        options["shape"] = value.lower()
      elif re.fullmatch(r"MinAngle\s+\d+(?:\.\d+)?", value, re.I):
        angle = float(value.split()[1])
        if not 0 < angle < 180:
          raise ValueError("MinAngle must be between 0 and 180 degrees")
        options.update(shape="min_angle", min_angle_degrees=angle)
      else:
        raise ValueError(f"Invalid Shape: {value}")
    types.append(RegionType(name.strip(), (low, high), (pmin, pmax), 0,
                            flow_sensitivity=beta, min_frontage=frontage, **options))
  if not types or len({t.unit_name for t in types}) != len(types):
    raise ValueError("Tenant names must be nonempty and unique")
  if sum(t.proportion_range[0] for t in types) > 1 + 1e-9 or sum(t.proportion_range[1] for t in types) < 1 - 1e-9:
    raise ValueError("Area-share intervals cannot sum to 100%")
  return types


def inner_frontage_length(polygon, inner_edges):
  """Longest connected courtyard contact; never count candidate partition edges.

  A small buffer accommodates the discretizer's seven-decimal coordinates.
  """
  contact = inner_edges.intersection(polygon.buffer(2e-7))
  if contact.geom_type == "LineString":
    return contact.length
  lines = [g for g in getattr(contact, "geoms", ()) if g.geom_type == "LineString"]
  if not lines:
    return 0.0
  merged = linemerge(lines)
  return merged.length if merged.geom_type == "LineString" else max(g.length for g in merged.geoms)


def filter_retail_geometry(candidates, footprints, inner_edges):
  """R1-only strict angle and courtyard access checks, before exact cover."""
  cache = {}
  result = []
  for strip in candidates:
    kept = []
    for candidate in strip:
      typ = candidate.region_type
      if typ.shape != "min_angle" and typ.min_inner_frontage == 0:
        kept.append(candidate)
        continue
      key = frozenset(candidate.cell_list)
      if key not in cache:
        poly = unary_union([footprints[c] for c in candidate.cell_list])
        cache[key] = (_room_corner_angles(poly), inner_frontage_length(poly, inner_edges))
      angles, length = cache[key]
      if not angles or length + 1e-6 < typ.min_inner_frontage:
        continue
      if typ.shape == "min_angle" and min(angles) <= typ.min_angle_degrees + 1e-6:
        continue
      kept.append(candidate)
    result.append(kept)
  return result


def curve_points(curve):
  points = curve.TryGetPolyline()
  if points is None or len(points) < 2:
    raise ValueError("Use straight polylines in the XY plane")
  if any(abs(p.Z) > 1e-6 for p in points):
    raise ValueError("R1 inputs must lie in the XY plane (Z=0)")
  return [(p.X, p.Y) for p in points]


def closed_polygon(curve):
  points = curve_points(curve)
  if points[0] != points[-1]:
    raise ValueError("A building or strip boundary must be closed")
  polygon = Polygon(points)
  if not polygon.is_valid or polygon.area <= 1e-7:
    raise ValueError("Invalid or empty boundary polygon")
  return polygon


def to_curve(poly):
  return rhino.PolylineCurve([rhino.Point3d(x, y, 0) for x, y, *_ in poly.exterior.coords])


def exact_cover(cells, candidates, types, config, synergy=None):
  coverage = {cell: [] for strip in cells for cell in strip}
  flat = [c for strip in candidates for c in strip]
  for i, candidate in enumerate(flat):
    for cell in candidate.cell_list:
      coverage[cell].append(i)
  missing = [c.name for c, ids in coverage.items() if not ids]
  if missing:
    raise ValueError(f"R1 infeasible: {len(missing)} cells have no candidate; first={missing[0]}. Check Area/Frontage/Shape/InnerFrontage or TargetCellArea.")
  total = sum(c.area for c in coverage)
  seams = strip_seams(cells) if synergy is not None else None
  with gp.Env(empty=True) as env:
    env.setParam("OutputFlag", 0)
    env.start()
    with gp.Model("R1_pedestrian_exact_cover", env=env) as model:
      model.Params.TimeLimit = config["time_limit"]
      model.Params.MIPGap = config["mip_gap"]
      model.Params.Threads = 1
      model.Params.Seed = 0
      model_started=perf_counter()
      variables = model.addVars(len(flat), vtype=GRB.BINARY)
      by_type = defaultdict(list)
      for i, candidate in enumerate(flat):
        candidate.flow_score = sum(c.area * c.flow for c in candidate.cell_list) / candidate.area
        by_type[candidate.region_type.unit_name].append(i)
      for i, ids in enumerate(coverage.values()):
        model.addConstr(gp.quicksum(variables[j] for j in ids) == 1, name=f"cover_{i}")
      total_selected = gp.quicksum(variables[i] for i in range(len(flat)))
      for t in types:
        add_count_share(model, gp.quicksum(variables[i] for i in by_type[t.unit_name]),
                        total_selected, t.count_proportion_range, t.unit_name)
        expression = gp.quicksum(flat[i].area * variables[i] for i in by_type[t.unit_name])
        model.addConstr(expression >= total * t.proportion_range[0], name=f"share_min_{t.unit_name}")
        model.addConstr(expression <= total * t.proportion_range[1], name=f"share_max_{t.unit_name}")
      flow_objective = gp.quicksum(c.area * c.region_type.flow_sensitivity * c.flow_score * variables[i]
                                   for i, c in enumerate(flat))
      syn_objective = gp.LinExpr()
      diagnostics = dict(synergy_auxiliary=0, ring_corrections=0)
      weight = synergy["weight"] if synergy else 0
      if weight and any(synergy["scores"].values()):
        syn_objective, diagnostics = add_synergy(model, variables, cells, candidates, synergy, seams)
      model.setObjective(flow_objective + weight * syn_objective, GRB.MAXIMIZE)
      start = perf_counter()
      record(model_build_s=perf_counter()-model_started)
      optimize(model)
      elapsed = perf_counter() - start
      if model.SolCount == 0:
        status = "infeasible" if model.Status == GRB.INFEASIBLE else f"no_incumbent_status_{model.Status}"
        raise ValueError(f"R1 {status}: no valid layout; area shares remain hard constraints")
      chosen = {id(c) for i, c in enumerate(flat) if variables[i].X > 0.5}
      selected = [[c for c in strip if id(c) in chosen] for strip in candidates]
      scoring = score_layout(cells, selected, synergy, seams) if synergy is not None else dict(synergy_score=0)
      flow_value = sum(c.area * c.region_type.flow_sensitivity * c.flow_score for strip in selected for c in strip)
      expected = flow_value + weight * scoring["synergy_score"]
      if not math.isclose(expected, model.ObjVal, rel_tol=1e-7, abs_tol=1e-5):
        raise ValueError("R1 synergy objective disagrees with independent unordered-neighbour scoring")
      return selected, dict(status="optimal" if model.Status == GRB.OPTIMAL else "feasible",
                            objective=model.ObjVal, gap=model.MIPGap, solve_s=elapsed,
                            candidates=len(flat), selected=len(chosen), flow_objective=flow_value,
                            synergy_weight=weight, synergy_contribution=weight * scoring["synergy_score"],
                            **scoring, **diagnostics)


def solve_street_retail(boundaries, vectors, target_area, algorithm, buildings, roads, nodes, weights, tenants, settings,
                        synergy_settings="{}"):
  started = perf_counter()
  config = settings_from_json(settings)
  types = parse_tenants(tenants)
  synergy = parse_synergy(synergy_settings, types)
  if not boundaries or set(boundaries) != set(vectors):
    raise ValueError("SiteBoundary and GenerationVector must have matching branches")
  if len(nodes) < 2 or len(nodes) != len(weights) or any(not math.isfinite(w) or w < 0 for w in weights):
    raise ValueError("ActivityNodes and ActivityWeights must match, with at least two points and nonnegative weights")
  if sum(w > 0 for w in weights) < 2:
    raise ValueError("At least two activity weights must be positive")
  if any(abs(p.Z) > 1e-6 for p in nodes):
    raise ValueError("ActivityNodes must lie at Z=0")
  obstacles = [closed_polygon(c) for c in buildings]
  if not obstacles:
    raise ValueError("BuildingFootprints is required for obstruction checking")
  visibility = Visibility(obstacles)
  specs, front_edges, inner_edges, input_polys = [], [], [], []
  paths = sorted(boundaries, key=lambda p: tuple(map(int, re.findall(r"-?\d+", p))))
  for i, key in enumerate(paths):
    if not boundaries[key] or len(boundaries[key]) != len(vectors[key]):
      raise ValueError(f"Boundary/vector count mismatch in branch {key}")
    polygons = [closed_polygon(c) for c in boundaries[key]]
    if any(len(p.exterior.coords) != 5 for p in polygons):
      raise ValueError("Each strip input must be a quadrilateral")
    for poly in polygons:
      front = LineString(list(poly.exterior.coords)[:2])
      if front.difference(visibility.obstacles.boundary.buffer(1e-6)).length > 1e-5:
        raise ValueError("The first edge of each strip must follow a public-facing building boundary")
      front_edges.append(front)
      inner_edges.append(LineString(list(poly.exterior.coords)[2:4]))
    input_polys.extend(polygons)
    compas = [cg.Polygon([(x, y, 0) for x, y in list(p.exterior.coords)[:-1]]) for p in polygons]
    guides = [cg.Vector(v.X, v.Y, v.Z) for v in vectors[key]]
    if any(v.length <= 1e-7 for v in guides):
      raise ValueError("GenerationVector cannot be zero")
    specs.append(GeometricSpecification(compas, guides, compute_adjacency_rule(compas), i, 0))
  target = unary_union(input_polys)
  if sum(p.area for p in input_polys) - target.area > 1e-4:
    raise ValueError("Retail strip inputs overlap")
  logger.info("hops case=R1 strips={} quads={} area={:.2f} buildings={} roads={} OD={} weights={} tca={} types={} flow={} synergy={}",
              len(specs), len(input_polys), target.area, len(buildings), len(roads), len(nodes),
              list(weights), target_area, " | ".join("\n".join(tenants).splitlines()), config,
              {k: v for k, v in synergy.items() if k != "scores"})
  solver = StripSolver(specs, target_area, algorithm)
  phase=perf_counter()
  cells = solver.normalize_and_discretize_geometry()
  record(discretize_s=perf_counter()-phase)
  flat = [c for strip in cells for c in strip]
  footprints = {c: cc.compas_polygon_to_shapely_round(c.boundary) for c in flat}
  facade = unary_union(front_edges)
  access, references = {}, []
  for cell in flat:
    # Clip the original facade to the rounded cell footprint, never to side walls.
    frontage = facade.intersection(footprints[cell].buffer(2e-7))
    if frontage.is_empty:
      raise ValueError(f"No public frontage for {cell.name}")
    if frontage.geom_type == "MultiLineString":
      frontage = linemerge(frontage)
    if frontage.geom_type != "LineString":
      raise ValueError(f"Ambiguous disconnected frontage for {cell.name}")
    access[cell] = frontage.length
    references.append(frontage.interpolate(0.5, normalized=True).coords[0][:2])
  graph, activity = build_network([LineString(curve_points(r)) for r in roads],
                                  [(p.X, p.Y) for p in nodes], visibility, config["max_connection"])
  flow_start = perf_counter()
  normalized, flow_report, routes = calculate_exposure(graph, activity, weights, references, visibility, config)
  for cell, value in zip(flat, normalized):
    cell.flow = float(value)
  if not flow_report["raw_max"]:
    raise ValueError("All pedestrian exposure values are zero; check OD/network, footprints and influence radius")
  flow_s = perf_counter() - flow_start
  generation_start = perf_counter()
  candidates = assemble_cells_into_multistory_regions(cells, ConstraintDefinition(types), access)
  candidates = filter_retail_geometry(candidates, footprints, unary_union(inner_edges))
  generation_s = perf_counter() - generation_start
  record(cells=len(flat), candidates=sum(map(len,candidates)), generation_s=generation_s, extension_s=flow_s)
  selected, result = exact_cover(cells, candidates, types, config, synergy)
  record(selected=result["selected"])
  output_started=perf_counter()
  selected_polys = []
  output = [{}, {}, {}, {}, {}]
  type_areas = defaultdict(float)
  for i, strip in enumerate(cells):
    key = f"{{0;{i}}}"
    output[0][key] = [to_curve(footprints[c]) for c in strip]
    output[4][key] = [c.flow for c in strip]
    shapes = []
    for c in selected[i]:
      poly = unary_union([footprints[cell] for cell in c.cell_list])
      if poly.geom_type != "Polygon" or poly.interiors or not poly.is_valid:
        raise ValueError("Selected candidate is not a single valid polygon")
      selected_polys.append(poly)
      shapes.append(to_curve(poly))
      type_areas[c.region_type.unit_name] += c.area
    output[1][key] = shapes
    output[2][key] = [c.area for c in selected[i]]
    output[3][key] = [c.region_type.unit_name for c in selected[i]]
  union = unary_union(selected_polys)
  if target.symmetric_difference(union).area > 1e-3 or sum(p.area for p in selected_polys) - union.area > 1e-3:
    raise ValueError("Output geometry failed exact coverage/overlap verification")
  result.update(flow_report, cells=len(flat), strips=len(cells), area=target.area, generation_s=generation_s,
                flow_s=flow_s, total_s=perf_counter() - started,
                area_shares={t.unit_name: type_areas[t.unit_name] / target.area for t in types},
                flow_settings=config, normalization="F / max(F)", attenuation="max(0, 1-d/radius)")
  logger.info("layout case=R1 status={} cells={} candidates={} selected={} objective={:.3f} flow={:.3f} syn={:.3f} weight={} same={}/{} gap={:.4f} "
              "OD={} routes={} flow_ms={:.1f} gen_ms={:.1f} solve_ms={:.1f} total_ms={:.1f}",
              result["status"],len(flat),result["candidates"],result["selected"],result["objective"],
              result["flow_objective"],result["synergy_score"],result["synergy_weight"],
              result["same_type_pairs"],result["adjacent_pairs"],result["gap"],
              result["od_pairs"], result["routes"],1000*flow_s,1000*generation_s,1000*result["solve_s"],1000*result["total_s"])
  edges = [rhino.PolylineCurve([rhino.Point3d(*a, 0), rhino.Point3d(*b, 0)]) for a, b in graph.edges]
  edge_flows = [d["flow"] for _, _, d in graph.edges(data=True)]
  report_text = (
    f"R1 | status={result['status']} | shops={result['selected']} | cells={len(flat)} | "
    f"candidates={result['candidates']} | area={target.area:.2f} m2 | "
    f"objective={result['objective']:.3f} | gap={100*result['gap']:.2f}% | "
    f"flow={result['flow_objective']:.3f} | synergy={result['synergy_score']:.3f} x {result['synergy_weight']:g} | "
    f"same_type_neighbours={result['same_type_pairs']}/{result['adjacent_pairs']} | "
    f"solve={result['solve_s']:.2f}s | total={result['total_s']:.2f}s | "
    f"OD={result['od_pairs']} | routes={result['routes']} | disconnected_OD={result['disconnected_od_pairs']} | "
    + " | ".join(f"{name}={100*share:.2f}%" for name, share in result['area_shares'].items())
  )
  record(output_s=perf_counter()-output_started)
  return (*output, edges, edge_flows, report_text)


def register_street_retail(hops):
  tree, seq = ghs.HopsParamAccess.TREE, ghs.HopsParamAccess.LIST
  inputs = [
    ghs.HopsCurve("SiteBoundary", "B", "Ordered connected strip quadrilaterals; first edge faces public space", tree),
    ghs.HopsVector("GenerationVector", "V", "Along-strip directions matching boundary branches", tree),
    ghs.HopsNumber("TargetCellArea", "TCA", "Target discretization area in square metres"),
    ghs.HopsNumber("PartitionAlgorithm", "PA", "0=Trapezoidal; 1=Ratio preserving; 2=Opposite side"),
    ghs.HopsCurve("BuildingFootprints", "BF", "Closed opaque footprint polygons, including fixed anchors", seq),
    ghs.HopsCurve("PedestrianNetwork", "PN", "Walkway centreline polylines, intersections are noded", seq),
    ghs.HopsPoint("ActivityNodes", "OD", "Distinct entry and attraction points on public-facing boundaries", seq),
    ghs.HopsNumber("ActivityWeights", "W", "Relative weights in the same order as ActivityNodes", seq),
    ghs.HopsString("TenantConfigs", "TC", "Name: Area [60,160], Proportion: [0.2,0.4], Beta: 1.3, Frontage: 4", seq),
    ghs.HopsString("FlowSettings", "FS", "JSON parameters for OD, penalty routes, PSL, visibility and solve limits"),
    ghs.HopsString("SynergySettings", "SS", "JSON: weight, types and symmetric matrix; {} disables neighbour preferences", default="{}"),
  ]
  outputs = [
    ghs.HopsCurve("GeoCells", "C", "Discretized cells", tree),
    ghs.HopsCurve("OptimizedRegions", "R", "Selected shop outlines", tree),
    ghs.HopsNumber("RegionAreas", "A", "Shop areas in square metres", tree),
    ghs.HopsString("RegionTypes", "T", "Shop types aligned with outlines", tree),
    ghs.HopsNumber("CellExposure", "F", "Relative exposure normalized by the maximum", tree),
    ghs.HopsCurve("NetworkEdges", "E", "Noded pedestrian network including OD connections", seq),
    ghs.HopsNumber("EdgeFlows", "EF", "Route flows summed per network edge", seq),
    ghs.HopsString("Report", "Log", "Solve status, gap, shares and reproducible flow settings"),
  ]
  hops.component("/street_retail_solver", name="R1 Street Retail v0.2",
                 description="Pedestrian-sensitive exact cover: manuscript v0.2 extension and retail application",
                 inputs=inputs, outputs=outputs)(tracked("R1", has_report=True)(solve_street_retail))
