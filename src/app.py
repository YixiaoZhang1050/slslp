"""Hops endpoints for the seven manuscript applications."""
from time import perf_counter
import logging
import compas.geometry as cg
import ghhops_server as ghs
from ghhops_server import params as hops_params
import rhino3dm as rhino
from flask import Flask
from loguru import logger
import shapely.geometry as sg
from shapely.ops import unary_union
import compas_conversions as cc
from lib.run_records import tracked, record
from lib import StripSolver, RegionType, ConstraintDefinition
from lib import GeometricSpecification as GeoSpec
from lib import compute_adjacency_rule, parse_constraints_from_strings
from lib.street_retail import register_street_retail

app = Flask(__name__)
hops = ghs.Hops(app)
logging.getLogger("Hops").setLevel(logging.WARNING)
logging.getLogger("werkzeug").setLevel(logging.WARNING)
hops_params.pprint = lambda value: logger.trace("Hops input: {}", value)
register_street_retail(hops)

@hops.component(
  "/strip_solver",
  name="Strip Solver",
  description="Strip Solver",
  inputs=[
    ghs.HopsCurve("SiteBoundary", "SB", "Site boundary", ghs.HopsParamAccess.TREE),
    ghs.HopsVector("GenerationVector", "GV", "Generation vector", ghs.HopsParamAccess.TREE),
    ghs.HopsNumber("TargetCellArea", "TCA", "Target cell area", ghs.HopsParamAccess.ITEM),
    ghs.HopsNumber("PartitionAlgorithm", "PA", "Partition Algorithm", ghs.HopsParamAccess.ITEM),
    ghs.HopsNumber("Context", "C", "Context", ghs.HopsParamAccess.ITEM),
    ghs.HopsString("ConstraintDefinition", "CD", "Constraint Definition", ghs.HopsParamAccess.LIST),
  ],
  outputs=[
    ghs.HopsCurve("Cells", "C", "Cells", ghs.HopsParamAccess.TREE),
    ghs.HopsCurve("OptimizedRegions", "OR", "Optimized Regions", ghs.HopsParamAccess.TREE),
    ghs.HopsNumber("RegionAreas", "RA", "Region Areas", ghs.HopsParamAccess.TREE),
    ghs.HopsString("RegionTypes", "RT", "Room types aligned with OptimizedRegions", ghs.HopsParamAccess.TREE),
    ghs.HopsString("Report", "Log", "Experiment run statistics and record ID"),
  ],
)
@tracked("D")
def strip_solver(
  site_boundary: dict[list[rhino.PolylineCurve]],
  generation_vector: dict[list[rhino.Vector3d]],
  target_cell_area: float,
  partition_algorithm: int,
  context: int,
  constraint_definition: list[str],
):
  return _solve_strip_layout(
    site_boundary, generation_vector, target_cell_area, partition_algorithm, context, constraint_definition
  )


@hops.component(
  "/adaptive_reuse_solver",
  name="Adaptive Reuse Solver",
  description="Partition an existing floor into housing while keeping its facade windows intact.",
  inputs=[
    ghs.HopsCurve("SiteBoundary", "SB", "Closed quadrilaterals grouped into strips", ghs.HopsParamAccess.TREE),
    ghs.HopsVector("GenerationVector", "GV", "One direction per quadrilateral", ghs.HopsParamAccess.TREE),
    ghs.HopsNumber("TargetCellArea", "TCA", "Target cell area"),
    ghs.HopsNumber("PartitionAlgorithm", "PA", "Partition algorithm"),
    ghs.HopsNumber("Context", "C", "Context"),
    ghs.HopsString("ConstraintDefinition", "CD", "Room requirements", ghs.HopsParamAccess.LIST),
    ghs.HopsCurve("ExistingWindows", "W", "Individual intact window segments", ghs.HopsParamAccess.LIST),
    ghs.HopsCurve("AccessBoundaries", "AB", "Room edges facing the retained corridor", ghs.HopsParamAccess.LIST),
  ],
  outputs=[
    ghs.HopsCurve("Cells", "C", "Cells", ghs.HopsParamAccess.TREE),
    ghs.HopsCurve("OptimizedRegions", "OR", "Optimized Regions", ghs.HopsParamAccess.TREE),
    ghs.HopsNumber("RegionAreas", "RA", "Region Areas", ghs.HopsParamAccess.TREE),
    ghs.HopsString("RegionTypes", "RT", "Room types aligned with OptimizedRegions", ghs.HopsParamAccess.TREE),
    ghs.HopsString("Report", "Log", "Experiment run statistics and record ID"),
  ],
)
@tracked("A1")
def adaptive_reuse_solver(
  site_boundary, generation_vector, target_cell_area, partition_algorithm, context, constraint_definition,
  existing_windows, access_boundaries,
):
  def line_strings(curves):
    lines = [cc.to_compas_line(curve) for curve in curves]
    return tuple(sg.LineString([(round(p.x, 7), round(p.y, 7)) for p in (line.start, line.end)]) for line in lines)

  return _solve_strip_layout(
    site_boundary, generation_vector, target_cell_area, partition_algorithm, context, constraint_definition,
    existing_windows=line_strings(existing_windows), access_boundaries=line_strings(access_boundaries),
    endpoint="/adaptive_reuse_solver",
  )


def _solve_strip_layout(
  site_boundary, generation_vector, target_cell_area, partition_algorithm, context, constraint_definition,
  *, existing_windows=(), access_boundaries=(), endpoint="/strip_solver",
):
  requirement_lines = [line.strip() for item in constraint_definition for line in item.splitlines()]
  case_name = next((line[1:].strip() for line in requirement_lines if line.startswith("#")), "strip")
  record(case=case_name.split()[0])
  logger.info(
    "hops_input endpoint={} case={!r} SB={} GV={} TCA={} PA={} Context={} windows={} access_edges={} CD={}",
    endpoint,
    case_name,
    {path: len(branch) for path, branch in site_boundary.items()},
    {path: len(branch) for path, branch in generation_vector.items()},
    target_cell_area,
    partition_algorithm,
    context,
    len(existing_windows),
    len(access_boundaries),
    " | ".join(line for line in requirement_lines if line and not line.startswith("#")) or "(empty)",
  )
  if not site_boundary or site_boundary.keys() != generation_vector.keys():
    raise ValueError("SiteBoundary and GenerationVector must have the same non-empty tree paths")

  raw_geo_spec_list = []
  for i, (path, boundary_branch) in enumerate(site_boundary.items()):
    vector_branch = generation_vector[path]
    if not boundary_branch or len(boundary_branch) != len(vector_branch):
      raise ValueError(f"Expected one direction per quadrilateral in branch {path}")
    polygons = [cg.Polygon(cc.to_compas_polyline(curve)) for curve in boundary_branch]
    if any(len(poly.points) != 4 for poly in polygons):
      raise ValueError(f"Branch {path} must contain closed quadrilateral polylines")
    vectors = [cg.Vector(v.X, v.Y, v.Z) for v in vector_branch]
    raw_geo_spec_list.append(GeoSpec(polygons, vectors, compute_adjacency_rule(polygons), i, 0))

  region_types = [
    RegionType(
      d["unit_name"], d["area_range"], d["proportion_range"], d["rent"],
      min_access=d["min_access"], min_frontage=d["min_frontage"], quantity_range=d["quantity_range"],
      shape=d["shape"], min_angle_degrees=d["min_angle_degrees"], convex=d.get("convex", False), max_angle_degrees=d.get("max_angle_degrees"), max_aspect_ratio=d.get("max_aspect_ratio"), min_per_eligible_strip=d.get("min_per_eligible_strip", 0),
      min_window_length=d["min_window_length"],
      min_exterior_length=d["min_exterior_length"],
      count_proportion_range=d["count_proportion_range"],
    )
    for d in parse_constraints_from_strings(requirement_lines)
  ]
  solver = StripSolver(raw_geo_spec_list, target_cell_area, partition_algorithm)
  result = solver.room_rent_optimization(
    ConstraintDefinition(region_types), case_name=case_name, export_csv=False,
    existing_windows=existing_windows, access_boundaries=access_boundaries,
  )

  output_started=perf_counter()
  for strip in result["selected_regions_list"]:
    for candidate in strip:
      footprint = unary_union([cc.compas_polygon_to_shapely_round(c.boundary) for c in candidate.cell_list])
      if not isinstance(footprint, sg.Polygon) or footprint.interiors:
        raise ValueError(f"Selected candidate has an unsupported boundary: {candidate.cell_list[0].name}")
      candidate.boundary = cc.shapely_polygon_to_compas(footprint)

  output_geo_cell_tree = {}
  for i in range(len(result["geo_cell_list"])):  # Iterate over the selected-region lists for each strip.
    output_geo_cell_each = []
    for cell in result["geo_cell_list"][i]:  # Iterate over the selected regions in the current strip.
      output_geo_cell_each.append(
        cc.to_rhino_polyline_curve(
          cg.Polyline([cell.boundary.points[j] for j in range(len(cell.boundary.points))] + [cell.boundary.points[0]])
        )
      )
    output_geo_cell_tree[f"0;{i}"] = output_geo_cell_each  # Add the strip output as a tree branch.

  output_selected_regions_boundary_tree = {}
  for i in range(len(result["selected_regions_list"])):  # Iterate over the selected-region lists for each strip.
    output_selected_regions_boundary_each = []
    for selected_region in result["selected_regions_list"][i]:  # Iterate over the selected regions in the current strip.
      output_selected_regions_boundary_each.append(
        cc.to_rhino_polyline_curve(
          cg.Polyline(
            [selected_region.boundary.points[j] for j in range(len(selected_region.boundary.points))]
            + [selected_region.boundary.points[0]]
          )
        )
      )
    output_selected_regions_boundary_tree[f"0;{i}"] = (
      output_selected_regions_boundary_each  # Add the strip output as a tree branch.
    )

  output_selected_regions_area_tree = {}
  for i in range(len(result["selected_regions_list"])):  # Iterate over the selected-region lists for each strip.
    output_selected_regions_area_each = []
    for selected_region in result["selected_regions_list"][i]:  # Iterate over the selected regions in the current strip.
      output_selected_regions_area_each.append(selected_region.area)
    output_selected_regions_area_tree[f"0;{i}"] = output_selected_regions_area_each  # Add the strip output as a tree branch.
  output_selected_regions_type_tree = {
    f"0;{i}": [region.region_type.unit_name for region in strip]
    for i, strip in enumerate(result["selected_regions_list"])
  }
  record(output_s=perf_counter()-output_started)
  return (
    output_geo_cell_tree,
    output_selected_regions_boundary_tree,
    output_selected_regions_area_tree,
    output_selected_regions_type_tree,
  )


@hops.component(
  "/adaptive_reuse_multifloor",
  name="Adaptive Reuse Solver",
  description="Partition an existing floor into housing while keeping its facade windows intact.",
  inputs=[
    ghs.HopsCurve("SiteBoundary", "SB", "Closed quadrilaterals grouped into strips", ghs.HopsParamAccess.TREE),
    ghs.HopsVector("GenerationVector", "GV", "One direction per quadrilateral", ghs.HopsParamAccess.TREE),
    ghs.HopsNumber("TargetCellArea", "TCA", "Target cell area"),
    ghs.HopsNumber("PartitionAlgorithm", "PA", "Partition algorithm"),
    ghs.HopsNumber("Context", "C", "Context"),
    ghs.HopsString("ConstraintDefinition", "CD", "Room requirements", ghs.HopsParamAccess.LIST),
    ghs.HopsCurve("ExistingWindows", "W", "Individual intact window segments", ghs.HopsParamAccess.LIST),
    ghs.HopsCurve("AccessBoundaries", "AB", "Room edges facing the retained corridor", ghs.HopsParamAccess.LIST),
  ],
  outputs=[
    ghs.HopsCurve("Cells", "C", "Cells", ghs.HopsParamAccess.TREE),
    ghs.HopsCurve("OptimizedRegions", "OR", "Optimized Regions", ghs.HopsParamAccess.TREE),
    ghs.HopsNumber("RegionAreas", "RA", "Region Areas", ghs.HopsParamAccess.TREE),
    ghs.HopsString("RegionTypes", "RT", "Room types aligned with OptimizedRegions", ghs.HopsParamAccess.TREE),
    ghs.HopsString("Report", "Log", "Experiment run statistics and record ID"),
  ],
)
@tracked("A2")
def adaptive_reuse_multifloor(site_boundary, generation_vector, target_cell_area, partition_algorithm, context, constraint_definition, existing_windows, access_boundaries):
  from lib.a2_solver import solve_a2
  return solve_a2(site_boundary, generation_vector, target_cell_area, partition_algorithm, context, constraint_definition, existing_windows, access_boundaries)


if __name__ == "__main__":
    print("Hops service: http://127.0.0.1:5000", flush=True)
    app.run(host="127.0.0.1", port=5000, debug=False, use_reloader=False)
