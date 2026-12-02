from .run_records import record, optimize
from time import perf_counter
import compas.geometry as cg
import gurobipy as gp
from gurobipy import GRB
import numpy as np
import compas_conversions as cc
from loguru import logger
import math
from itertools import count
from scipy.optimize import brentq
import shapely.geometry as sg
import pandas as pd
from collections import defaultdict
from shapely.ops import unary_union


# Internal modules and constants.
from .data_models import GeometricSpecification as GeoSpec
from .data_models import GeometricCell as GeoCell
from .data_models import RegionCandidate, ConstraintDefinition
from .log_utils import export_regioncandidate_list

# Shared numerical and solver constants.
from .constants import (
  TOL_GEOMETRY,
  TOL_MATH_EPSILON,
  TOL_AREA,
  SYNERGY_WEIGHT_DEFAULT,
  SOLVER_MIP_GAP,
  SOLVER_TIME_LIMIT,
  SYNERGY_PRUNE_THRESHOLD,
  SYNERGY_MATRIX,
  ATTRACTOR_TYPE_MAP,
  MIN_CELL_COUNT,
)

# ==============================================================================
# B1. Normalize geometric specifications.
# ==============================================================================


def compute_adjacency_rule(
  site_boundary: list[cg.Polygon],
) -> list[list[int, int]]:
  """Infer adjacency from shared vertices between consecutive site-boundary polygons."""
  logger.trace("compute_adjacency_rule start...")

  # Initialize adjacency flags to [0, 0] for every polygon.
  adjacency_rule = [[0, 0] for _ in range(len(site_boundary))]

  # Handle multiple site-boundary polygons.
  # Mark polygons as adjacent when they share two vertices.
  if len(site_boundary) > 1:
    for i in range(len(site_boundary)):
      for j in range(len(site_boundary[i].vertices)):
        for k in range(len(site_boundary[(i + 1) % len(site_boundary)].vertices)):
          if check_overlap(
            cg.Line(site_boundary[i].vertices[j], site_boundary[i].vertices[(j + 1) % len(site_boundary[i].vertices)]),
            cg.Line(
              site_boundary[(i + 1) % len(site_boundary)].vertices[k],
              site_boundary[(i + 1) % len(site_boundary)].vertices[(k - 1) % len(site_boundary[(i + 1) % len(site_boundary)].vertices)],
            ),
          ):
            adjacency_rule[i][1] += 0.5
            adjacency_rule[(i + 1) % len(site_boundary)][0] += 0.5
            break

  for i in range(len(adjacency_rule)):
    for j in range(2):
      if adjacency_rule[i][j] >= 0.5:
        adjacency_rule[i][j] = 1
      else:
        adjacency_rule[i][j] = 0

  # Special case for exactly two site-boundary polygons.
  if len(site_boundary) == 2:
    adjacency_rule[0][0] = 0
    adjacency_rule[1][1] = 0

  logger.trace(f"compute_adjacency_rule return: {adjacency_rule}")
  return adjacency_rule


def normalize_geometric_specification(raw_geo_spec: GeoSpec) -> GeoSpec:
  """Normalize a GeometricSpecification by ordering polygon vertices along generation vectors and ordering polygons and vectors according to adjacency."""
  normalized_geo_spec = raw_geo_spec
  if len(raw_geo_spec.partition_area_boundary) == 1:
    # Single-segment strip.
    logger.trace("START normalizing a single-segment strip")
    raw_geo_spec.partition_guiding_vector[0].unitize()
    if (
      max(
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[1], raw_geo_spec.partition_guiding_vector[0]
        ),
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[0], raw_geo_spec.partition_guiding_vector[0]
        ),
      )
      < min(
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[3], raw_geo_spec.partition_guiding_vector[0]
        ),
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[3], raw_geo_spec.partition_guiding_vector[0]
        ),
      )
    ) or (
      min(
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[1], raw_geo_spec.partition_guiding_vector[0]
        ),
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[0], raw_geo_spec.partition_guiding_vector[0]
        ),
      )
      > max(
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[3], raw_geo_spec.partition_guiding_vector[0]
        ),
        calculate_vertex_projection(
          raw_geo_spec.partition_area_boundary[0].vertices[3], raw_geo_spec.partition_guiding_vector[0]
        ),
      )
    ):
      normalized_geo_spec.partition_area_boundary[0] = cg.Polygon(
        raw_geo_spec.partition_area_boundary[0][-1:] + raw_geo_spec.partition_area_boundary[0][:-1]
      )
      logger.trace("Reordered strip boundary points")
      if calculate_vertex_projection(
        normalized_geo_spec.partition_area_boundary[0].points[0], raw_geo_spec.partition_guiding_vector[0]
      ) > calculate_vertex_projection(
        normalized_geo_spec.partition_area_boundary[0].points[1], raw_geo_spec.partition_guiding_vector[0]
      ):
        normalized_geo_spec.partition_guiding_vector[0] = raw_geo_spec.partition_guiding_vector[0].flipped()
        logger.trace("Reversed generation vector")
      else:
        logger.trace("Generation vector unchanged")
    else:
      logger.trace("Strip boundary points unchanged")
    logger.trace("END normalizing a single-segment strip")
  else:
    # Polyline or cyclic strip.
    logger.trace("START normalizing a polyline or cyclic strip")
    for i in range(len(raw_geo_spec.partition_area_boundary) - 1):
      for j in range(len(raw_geo_spec.partition_area_boundary[i].vertices)):
        for k in range(
          len(raw_geo_spec.partition_area_boundary[(i + 1) % len(raw_geo_spec.partition_area_boundary)].vertices)
        ):
          if check_overlap(
            cg.Line(
              raw_geo_spec.partition_area_boundary[i].vertices[j],
              raw_geo_spec.partition_area_boundary[i].vertices[(j + 1) % len(raw_geo_spec.partition_area_boundary[i])],
            ),
            cg.Line(
              raw_geo_spec.partition_area_boundary[(i + 1) % len(raw_geo_spec.partition_area_boundary)].vertices[k],
              raw_geo_spec.partition_area_boundary[(i + 1) % len(raw_geo_spec.partition_area_boundary)].vertices[
                (k - 1) % len(raw_geo_spec.partition_area_boundary[i + 1])
              ],
            ),
          ):
            new_polygon = cg.Polygon(
              [
                raw_geo_spec.partition_area_boundary[i].vertices[
                  (j - 1) % len(raw_geo_spec.partition_area_boundary[i])
                ],
                raw_geo_spec.partition_area_boundary[i].vertices[(j) % len(raw_geo_spec.partition_area_boundary[i])],
                raw_geo_spec.partition_area_boundary[i].vertices[
                  (j + 1) % len(raw_geo_spec.partition_area_boundary[i])
                ],
                raw_geo_spec.partition_area_boundary[i].vertices[
                  (j + 2) % len(raw_geo_spec.partition_area_boundary[i])
                ],
              ]
            )
            normalized_geo_spec.partition_area_boundary[i] = new_polygon
            logger.trace(f"Reordered polygon {i} in polyline or cyclic strip; j={j}")
            logger.trace(f"Polygon {i} vertices: {normalized_geo_spec.partition_area_boundary[i].vertices}")

            if i == len(raw_geo_spec.partition_area_boundary) - 2:
              logger.trace("Special case: terminal polygon")
              new_polygon_end = cg.Polygon(
                [
                  raw_geo_spec.partition_area_boundary[i + 1].vertices[
                    (k) % len(raw_geo_spec.partition_area_boundary[i + 1])
                  ],
                  raw_geo_spec.partition_area_boundary[i + 1].vertices[
                    (k + 1) % len(raw_geo_spec.partition_area_boundary[i + 1])
                  ],
                  raw_geo_spec.partition_area_boundary[i + 1].vertices[
                    (k + 2) % len(raw_geo_spec.partition_area_boundary[i + 1])
                  ],
                  raw_geo_spec.partition_area_boundary[i + 1].vertices[
                    (k + 3) % len(raw_geo_spec.partition_area_boundary[i + 1])
                  ],
                ]
              )
              normalized_geo_spec.partition_area_boundary[i + 1] = new_polygon_end
              logger.trace(f"Reordered polygon {i + 1} in polyline or cyclic strip")
              logger.trace(f"Polygon {i + 1} vertices: {normalized_geo_spec.partition_area_boundary[i + 1].vertices}")
            break

    for i in range(len(raw_geo_spec.partition_area_boundary)):
      if calculate_vertex_projection(
        normalized_geo_spec.partition_area_boundary[i][0], raw_geo_spec.partition_guiding_vector[i]
      ) > calculate_vertex_projection(
        normalized_geo_spec.partition_area_boundary[i][1], raw_geo_spec.partition_guiding_vector[i]
      ):
        normalized_geo_spec.partition_guiding_vector[i] = raw_geo_spec.partition_guiding_vector[i].flipped()
        logger.trace(f"Reversed generation vector {i}")
      else:
        logger.trace(f"Generation vector {i} unchanged")
      logger.trace(f"Generation vector {i}: {normalized_geo_spec.partition_guiding_vector[i]}")
    logger.trace("END normalizing a polyline or cyclic strip")
  return normalized_geo_spec


# B2. Discretize geometry.
def discretize_geometry(
  normalized_geo_spec: GeoSpec, partition_algorithm: int, target_cell_area: float, floor_level: int = 0
) -> list[GeoCell]:
  """Discretize normalized geometry into GeometricCell lists using the selected partition algorithm."""
  if not math.isfinite(target_cell_area) or target_cell_area <= 0:
    raise ValueError("TargetCellArea must be positive and finite")
  if partition_algorithm not in (0, 1, 2):
    raise ValueError("PartitionAlgorithm must be 0, 1, or 2")

  cells = []
  for i, polygon in enumerate(normalized_geo_spec.partition_area_boundary):
    adjacency = normalized_geo_spec.adjacency_rule[i]
    direction = normalized_geo_spec.partition_guiding_vector[i]
    n = max(1, int(polygon.area / target_cell_area))
    key = (normalized_geo_spec.geo_index, i)
    if partition_algorithm == 0 or n == 1:
      subdivision = trapezoidal_partition_solver(polygon, direction, adjacency, n, key, target_cell_area=target_cell_area)
    elif partition_algorithm == 1:
      subdivision = quadrilateral_ratio_preserving_equipartitioning_solver(polygon, adjacency, n, key)
    else:
      subdivision = opposite_side_equal_division_solver(polygon, adjacency, n, key)

    if not subdivision or not math.isclose(sum(c.area for c in subdivision), polygon.area, abs_tol=TOL_AREA):
      raise ValueError(f"Discretization lost area in strip {key[0]}, segment {key[1]}")
    subdivision[0].is_start = not adjacency[0]
    subdivision[-1].is_terminal = not adjacency[1]
    for cell in subdivision:
      cell.floor_level = normalized_geo_spec.floor_level
      cell.name = f"GeometricCell_F{cell.floor_level}_{cell.cell_index}"
    cells.extend(subdivision)
  return cells


# C. Enumerate feasible candidate rooms.

from collections import defaultdict

from shapely.strtree import STRtree


def establish_vertical_cell_links(all_geo_cell_strips: list[list[GeoCell]]):
  """Build vertical spatial links with an STRtree. Input strips are grouped as [[F0_S0_Cells], [F0_S1_Cells], [F1_S0_Cells], ...]."""
  logger.trace("Building vertical cell links")

  # Group cells by floor; spatial searches only compare adjacent floors.
  cells_by_floor: defaultdict[int, list[GeoCell]] = defaultdict(list)
  for strip in all_geo_cell_strips:
    for cell in strip:
      cells_by_floor[cell.floor_level].append(cell)

  if len(cells_by_floor) <= 1:
    return

  # Sort the floor indices.
  for strip in all_geo_cell_strips:
    for cell in strip:
      cell.upper_cells.clear()
  sorted_floors = sorted(cells_by_floor.keys())

  # Compare consecutive floors.
  for i in range(len(sorted_floors) - 1):
    curr_f = sorted_floors[i]
    next_f = sorted_floors[i + 1]
    if next_f != curr_f + 1:
      continue

    lower_cells = cells_by_floor[curr_f]
    upper_cells = cells_by_floor[next_f]

    logger.trace("Linking floors {} -> {} ({} upper cells)", curr_f, next_f, len(upper_cells))

    # Build an STRtree for upper-floor cells.
    # Keep aligned lists of Shapely polygons and their original GeoCell objects.
    upper_shapely_polys = []
    for uc in upper_cells:
      # Convert the COMPAS Polygon to a Shapely Polygon.
      # Geometry conversion can raise an exception for invalid input.
      poly_pts = [(p[0], p[1]) for p in uc.boundary.points]
      upper_shapely_polys.append(sg.Polygon(poly_pts))

    # Build the spatial index.
    tree = STRtree(upper_shapely_polys)

    # Query the index for each lower-floor cell.
    for lc in lower_cells:
      # Get the lower-cell centroid as a Shapely Point.
      l_centroid = lc.boundary.centroid
      l_point = sg.Polygon([(p[0], p[1]) for p in lc.boundary.points])

      # Find upper-floor polygons intersecting the centroid query.
      # The query returns indices into upper_shapely_polys.
      # Containment is checked against the queried upper-floor polygons.
      # Shapely 2 returns indices rather than geometry objects.
      indices = tree.query(l_point, predicate="intersects")
      if indices.size > 0:
        # A nonempty result is an iterable one-dimensional array.
        for idx in indices:
          lc.upper_cells.append(upper_cells[idx])

  # Report the link count.
  total_links = sum(len(c.upper_cells) for strip in all_geo_cell_strips for c in strip)
  logger.trace("Vertical links: {}", total_links)


def _room_corner_angles(footprint) -> tuple[float, ...]:
  """Return interior angles of a single room outline, ignoring straight seams."""
  if not isinstance(footprint, sg.Polygon) or footprint.is_empty or not footprint.is_valid or footprint.interiors:
    return ()

  ring = footprint.exterior
  orientation = 1 if ring.is_ccw else -1
  xy = [(p[0], p[1]) for p in ring.coords[:-1]]
  angles = []
  for i, (x, y) in enumerate(xy):
    px, py = xy[i - 1]
    nx, ny = xy[(i + 1) % len(xy)]
    ax, ay = x - px, y - py
    bx, by = nx - x, ny - y
    turn = math.degrees(math.atan2(ax * by - ay * bx, ax * bx + ay * by))
    if abs(turn) > 0.01:
      angles.append(180.0 - orientation * turn)
  return tuple(angles)


def assemble_cells_into_multistory_regions(
  geo_cell_strips: list[list[GeoCell]],
  constraint_definition: ConstraintDefinition,
  access_lengths: dict[GeoCell, float] | None = None,
  window_lengths: tuple[float, ...] = (),
  window_overlaps: dict[GeoCell, list[tuple[int, float]]] | None = None,
  exterior_lengths: dict[GeoCell, float] | None = None,
) -> list[list[RegionCandidate]]:

  all_types = constraint_definition.region_type_list
  if any(t.story_count != 1 for t in all_types):
    from .vertical_candidates import assemble_duplex_candidates
    return assemble_duplex_candidates(geo_cell_strips, constraint_definition, access_lengths,
                                      window_lengths, window_overlaps, exterior_lengths)

  if not all_types:
    raise ValueError("At least one unit type is required")
  for room_type in all_types:
    if room_type.max_angle_degrees is not None and not 0 < room_type.max_angle_degrees < 360:
      raise ValueError("MaxAngle must be between 0 and 360 degrees")
    if room_type.shape not in ("none", "rectangle", "min_angle"):
      raise ValueError(f"{room_type.unit_name}: unknown shape rule {room_type.shape!r}")
    if room_type.shape == "min_angle" and not 0 < (room_type.min_angle_degrees or 0) < 180:
      raise ValueError(f"{room_type.unit_name}: MinAngle must be between 0 and 180 degrees (exclusive)")
  cell_footprints = {}
  access_lengths = access_lengths or {}
  exterior_lengths = exterior_lengths or {}
  window_overlaps = window_overlaps or {}
  max_area_limit = max(rt.area_range[1] for rt in all_types)
  min_area_limit = min(rt.area_range[0] for rt in all_types)
  region_candidates_list = []

  # ==========================================================
  # Count generated candidates for each unit type.
  # ==========================================================

  for strip_idx, geo_cell_sub_list in enumerate(geo_cell_strips):
    region_candidates_sub_list = []
    n = len(geo_cell_sub_list)
    if n == 0:
      region_candidates_list.append([])
      continue

    is_ring = not getattr(geo_cell_sub_list[-1], "is_terminal", True)

    for i in range(n):
      current_area = 0.0
      current_access = 0.0
      current_exterior = 0.0
      covered_windows = defaultdict(float)
      collected_cells = []
      max_search_range = i + n if is_ring else n

      for j in range(i, max_search_range):
        if j > i and geo_cell_sub_list[(j - 1) % n].is_terminal:
          break
        idx = j % n
        cell = geo_cell_sub_list[idx]
        current_area += cell.area
        current_access += access_lengths.get(cell, 0.0)
        current_exterior += exterior_lengths.get(cell, 0.0)
        for window_id, length in window_overlaps.get(cell, ()):
          covered_windows[window_id] += length
        collected_cells.append(cell)

        if current_area > max_area_limit + TOL_AREA:
          break
        if current_area < min_area_limit - TOL_AREA:
          continue

        if any(length < window_lengths[w] - TOL_GEOMETRY for w, length in covered_windows.items()):
          continue
        intact_window_length = sum(window_lengths[w] for w in covered_windows)
        corner_angles = None
        for r_type in all_types:
          if (
            r_type.area_range[0] - TOL_AREA <= current_area <= r_type.area_range[1] + TOL_AREA
            and current_access + TOL_GEOMETRY >= max(r_type.min_access, r_type.min_frontage)
            and intact_window_length + TOL_GEOMETRY >= r_type.min_window_length
            and current_exterior + TOL_GEOMETRY >= r_type.min_exterior_length
          ):
            if r_type.shape != "none" or r_type.convex or r_type.max_angle_degrees is not None:
              if corner_angles is None:
                for member in collected_cells:
                  if member not in cell_footprints:
                    cell_footprints[member] = cc.compas_polygon_to_shapely_round(member.boundary)
                corner_angles = _room_corner_angles(unary_union([cell_footprints[c] for c in collected_cells]))
              if not corner_angles:
                continue
              if r_type.max_angle_degrees is not None and max(corner_angles) >= r_type.max_angle_degrees - 1e-6:
                continue
              if r_type.convex and max(corner_angles) > 180 + 1e-6:
                continue
              if r_type.shape == "rectangle" and (
                len(corner_angles) != 4 or any(abs(angle - 90) > 0.1 for angle in corner_angles)
              ):
                continue
              if r_type.shape == "min_angle" and min(corner_angles) + 1e-6 < r_type.min_angle_degrees:
                continue
            if r_type.max_aspect_ratio is not None:
              # Rotation-independent bounding rectangle; exact side ratio for rectangles.
              for member in collected_cells:
                if member not in cell_footprints:
                  cell_footprints[member] = cc.compas_polygon_to_shapely_round(member.boundary)
              box = unary_union([cell_footprints[c] for c in collected_cells]).minimum_rotated_rectangle
              if box.geom_type != "Polygon":
                continue
              pts = list(box.exterior.coords)
              sides = [((b[0]-a[0])**2 + (b[1]-a[1])**2)**0.5 for a,b in zip(pts,pts[1:])]
              if min(sides) <= 1e-9 or max(sides)/min(sides) > r_type.max_aspect_ratio + 1e-6:
                continue
            # Get the candidate room's starting floor.
            current_floor = collected_cells[0].floor_level

            if r_type.story_count == 1:
              region_candidates_sub_list.append(
                RegionCandidate(
                  area=current_area,
                  region_type=r_type,
                  cell_list=list(collected_cells),
                  story_count=1,
                  floor_level=current_floor,
                )
              )

            else:
              is_valid_multistory = True
              occupied_cells_in_upper_floors = []
              cells_to_find_above = collected_cells

              for _ in range(r_type.story_count - 1):
                next_level_cells = []
                for bottom_cell in cells_to_find_above:
                  if not bottom_cell.upper_cells:
                    is_valid_multistory = False
                    break
                  next_level_cells.extend(bottom_cell.upper_cells)

                if not is_valid_multistory:
                  break
                cells_to_find_above = next_layer_deduplicate(next_level_cells)
                occupied_cells_in_upper_floors.extend(cells_to_find_above)

              if is_valid_multistory:
                region_candidates_sub_list.append(
                  RegionCandidate(
                    area=current_area,
                    region_type=r_type,
                    cell_list=list(collected_cells),
                    occupied_cells=occupied_cells_in_upper_floors,
                    story_count=r_type.story_count,
                    floor_level=current_floor,
                  )
                )

    region_candidates_list.append(region_candidates_sub_list)

  # ==========================================================
  # Report the final candidate counts.
  # ==========================================================
  return region_candidates_list


def next_layer_deduplicate(cells):
  """Deduplicate cells by object identity without relying on their names."""
  seen = set()
  unique_cells = []
  for c in cells:
    cell_id = id(c)  # Unique object identity.
    if cell_id not in seen:
      unique_cells.append(c)
      seen.add(cell_id)
  return unique_cells


def optimize_multistory_layout(
  constraint_definition: ConstraintDefinition,
  geo_cell_strips: list[list[GeoCell]],
  region_candidates_list: list[list[RegionCandidate]],
  *,
  export_csv: bool = True,
) -> dict:
  """Select a layout from candidates occupying cells on one or more floors."""
  covering = {cell: [] for strip in geo_cell_strips for cell in strip}
  by_type = defaultdict(list)
  for strip in region_candidates_list:
    for cand in strip:
      by_type[cand.region_type.unit_name].append(cand)
      for cell in dict.fromkeys([*cand.cell_list, *cand.occupied_cells]):
        covering[cell].append(cand)

  missing = [cell.name for cell, candidates in covering.items() if not candidates]
  result = {
    "selected_regions_list": [[] for _ in geo_cell_strips],
    "goal_value": None,
    "solve_s": 0.0,
    "gap": None,
  }
  if missing or not covering:
    reason = f"no_candidate_for_{missing[0]} ({len(missing)} uncovered)" if missing else "no_cells"
    return {**result, "status": "infeasible", "reason": reason}

  with gp.Env(params={"OutputFlag": 0}) as env, gp.Model("Segmented_Layout", env=env) as model:
    model.Params.TimeLimit = 60
    model.Params.MIPGap = 0 if not export_csv else 0.005
    model_started=perf_counter()
    for i, strip in enumerate(region_candidates_list):
      for j, cand in enumerate(strip):
        cand.is_selected = model.addVar(vtype=GRB.BINARY, name=f"x_{i}_{j}")
    for i, candidates in enumerate(covering.values()):
      model.addConstr(gp.quicksum(c.is_selected for c in candidates) == 1, name=f"Cover_{i}")

    candidates = [c for strip in region_candidates_list for c in strip]
    total_area = gp.quicksum(c.is_selected * c.area for c in candidates)
    total_selected = gp.quicksum(c.is_selected for c in candidates)
    from .configuration import add_count_share
    for i, r_type in enumerate(constraint_definition.region_type_list):
      typed = by_type[r_type.unit_name]
      # Eligibility is determined by the filtered candidate pool, not by selection.
      if r_type.min_per_eligible_strip:
        for strip_index, strip in enumerate(region_candidates_list):
          eligible = [c for c in strip if c.region_type.unit_name == r_type.unit_name]
          if eligible:
            model.addConstr(gp.quicksum(c.is_selected for c in eligible) >= r_type.min_per_eligible_strip,
                            name=f"StripTypeMin_{strip_index}_{i}")

      add_count_share(model, gp.quicksum(c.is_selected for c in typed), total_selected,
                      r_type.count_proportion_range, i)
      min_prop, max_prop = r_type.proportion_range
      if min_prop > 0 or max_prop < 1:
        area = gp.quicksum(c.is_selected * c.area for c in typed)
        if min_prop > 0:
          model.addConstr(area >= min_prop * total_area, name=f"PropMin_{i}")
        if max_prop < 1:
          model.addConstr(area <= max_prop * total_area, name=f"PropMax_{i}")
      if r_type.quantity_range is not None:
        minimum, maximum = r_type.quantity_range
        quantity = gp.quicksum(c.is_selected for c in typed)
        model.addConstr(quantity >= minimum, name=f"QtyMin_{i}")
        model.addConstr(quantity <= maximum, name=f"QtyMax_{i}")

    model.setObjective(gp.quicksum(c.is_selected * c.region_type.rent for c in candidates), GRB.MAXIMIZE)
    record(model_build_s=perf_counter()-model_started)
    optimize(model)
    result["solve_s"] = model.Runtime
    if model.SolCount:
      selected = [[c for c in strip if c.is_selected.X > 0.5] for strip in region_candidates_list]
      result.update(
        status="optimal" if model.Status == GRB.OPTIMAL else "feasible",
        selected_regions_list=selected,
        goal_value=model.ObjVal,
        gap=model.MIPGap,
      )
    else:
      result.update(
        status="infeasible" if model.Status == GRB.INFEASIBLE else "failed",
        reason=f"gurobi_status_{model.Status}",
      )
      if export_csv and model.Status == GRB.INFEASIBLE:
        model.computeIIS()
        model.write("SPLIT_Conflict_Report.ilp")
        result["reason"] += " (SPLIT_Conflict_Report.ilp)"

  if export_csv and result["goal_value"] is not None:
    rows = [
      dict(Unit_Name=c.region_type.unit_name, Floor_Level=c.floor_level, Story_Count=c.story_count,
           Area=round(c.area, 2), Rent=c.region_type.rent, Cell_Count=len(c.cell_list),
           Occupied_Upper_Cells=len(c.occupied_cells), Flow_Score=round(c.flow_score, 2), Strip_Index=i)
      for i, strip in enumerate(result["selected_regions_list"]) for c in strip
    ]
    try:
      pd.DataFrame(rows).to_csv("optimized_dorm_layout.csv", index=False, encoding="utf-8-sig")
    except OSError as exc:
      logger.warning("layout csv_error={}", " ".join(str(exc).splitlines()))
  return result


def optimize_social_housing_layout(
  constraint_definition: ConstraintDefinition,
  geo_cell_list: list[list[GeoCell]],
  region_candidates_list: list[list[RegionCandidate]],
) -> dict:
  print("Optimizing housing area...")
  model = gp.Model("optimize_social_housing_layout")
  is_covered = [[0] * len(geo_cell_list[i]) for i in range(len(geo_cell_list))]

  for i in range(len(geo_cell_list)):
    for region_candidate in region_candidates_list[i]:
      start_idx = geo_cell_list[i].index(region_candidate.cell_list[0])
      end_idx = geo_cell_list[i].index(region_candidate.cell_list[-1])

      region_candidate.is_selected = model.addVar(
        vtype=GRB.BINARY,
        name=f"R_{i}_{start_idx}_to_{end_idx}",
      )

  for i in range(len(geo_cell_list)):
    for k in range(len(geo_cell_list[i])):
      for region_candidate in region_candidates_list[i]:
        start_idx = geo_cell_list[i].index(region_candidate.cell_list[0])
        end_idx = geo_cell_list[i].index(region_candidate.cell_list[-1])
        if end_idx >= start_idx:
          if start_idx <= k <= end_idx:
            is_covered[i][k] += region_candidate.is_selected
        else:
          if k >= start_idx or k <= end_idx:
            is_covered[i][k] += region_candidate.is_selected
      model.addConstr(is_covered[i][k] == 1, name=f"CoverConstraint_{i}_{k}")

  goal_temp = 0
  for region_candidates_sub_list in region_candidates_list:
    for region_candidates in region_candidates_sub_list:
      goal_temp = goal_temp + region_candidates.region_type.rent * region_candidates.is_selected

  goal = model.addVar(name="goal")
  model.addConstr(goal == goal_temp)
  model.setObjective(goal, GRB.MAXIMIZE)
  model.optimize()
  if model.Status == GRB.OPTIMAL:
    print("Optimal solution found")
    selected_regions_list = []
    for i in range(len(geo_cell_list)):
      selected_region_sub_list = []
      for region_candidate in region_candidates_list[i]:
        if hasattr(region_candidate, "is_selected"):
          selection_value = round(region_candidate.is_selected.X)
          if selection_value > 0.5:
            selected_region_sub_list.append(region_candidate)
      selected_regions_list.append(selected_region_sub_list)

    result = {
      "status": "optimal",
      "selected_regions_list": selected_regions_list,
      "goal_value": goal.X,
    }
  else:
    logger.trace("No optimal solution found; selected regions cannot be extracted.")
    result = {
      "status": "optimal",
      "selected_regions_list": None,
      "goal_value": 0,
    }

  return result


NAME_TO_ID = {name: unit_id for unit_id, name in ATTRACTOR_TYPE_MAP.items()}


def get_synergy_score(type_a: str, type_b: str) -> float:
  """Look up symmetric synergy scores, mapping type names to IDs."""
  # Map incoming retail type names to IDs.
  id_a = NAME_TO_ID.get(type_a)
  id_b = NAME_TO_ID.get(type_b)

  # Return zero synergy for names outside the configured set.
  if id_a is None or id_b is None:
    return 0.0

  # Check both key orders because the ID-based matrix stores one direction only.
  if (id_a, id_b) in SYNERGY_MATRIX:
    return float(SYNERGY_MATRIX[(id_a, id_b)])
  if (id_b, id_a) in SYNERGY_MATRIX:
    return float(SYNERGY_MATRIX[(id_b, id_a)])

  return 0.0


# C. Enumerate feasible candidate rooms.


def assemble_cells_into_possible_regions(
  geo_cell_list: list[list[GeoCell]],
  constraint_definition: ConstraintDefinition,
) -> list[list[RegionCandidate]]:
  print("C. Aggregating cells using numerical attributes...")

  max_area_limit = max(rt.area_range[1] for rt in constraint_definition.region_type_list)
  region_candidates_list = []

  for strip_idx, geo_cell_sub_list in enumerate(geo_cell_list):
    region_candidates_sub_list = []
    n = len(geo_cell_sub_list)

    for i in range(n):
      current_area = 0.0
      current_flow_sum = 0.0  # Accumulate flow incrementally instead of recomputing sums.
      collected_cells = []

      for j in count(i):
        current_idx = j % n
        is_terminal = getattr(geo_cell_sub_list[-1], "is_terminal", 0)  # Default to zero when the terminal flag is absent.

        if is_terminal == 1 and j >= n:
          break

        cell = geo_cell_sub_list[current_idx]
        current_area += cell.area
        current_flow_sum += getattr(cell, "flow", 0.0)
        collected_cells.append(cell)

        if current_area > max_area_limit:
          break

        # ========================================================
        # Skip candidates below the minimum cell count.
        # Continue extending the candidate rather than breaking the loop.
        # A candidate with only one or two cells may still be extended
        # to three cells without exceeding its area limit.
        # ========================================================
        if len(collected_cells) < MIN_CELL_COUNT:
          continue

        # Find matching retail types.
        for r_type in constraint_definition.region_type_list:
          if r_type.area_range[0] <= current_area < r_type.area_range[1]:
            # Create the candidate without geometric Boolean operations.
            avg_flow = current_flow_sum / len(collected_cells)

            region_candidates_sub_list.append(
              RegionCandidate(
                area=current_area,
                region_type=r_type,
                cell_list=list(collected_cells),
                boundary=None,  # Defer geometric boundary construction.
                flow_score=avg_flow,
              )
            )
            # Do not break: an area may satisfy several RegionType ranges.

    region_candidates_list.append(region_candidates_sub_list)

  print(f"Aggregation complete: generated {sum(len(l) for l in region_candidates_list)} candidate regions.")
  return region_candidates_list


import gurobipy as gp
from gurobipy import GRB
from collections import defaultdict


def optimize_commercial_layout(
  constraint_definition,
  geo_cell_list,
  region_candidates_list,
) -> dict:
  print("D. Optimizing retail layout with coverage and adjacency constraints...")

  MIP_GAP = 0.02
  SYNERGY_WEIGHT = 1.0

  with gp.Model("Commercial_ExactCover_Synergy_Optimizer") as model:
    model.setParam("MIPGap", MIP_GAP)
    model.setParam("OutputFlag", 1)
    model.setParam("MIPFocus", 1)

    # ==========================================
    # Precompute index dictionaries.
    # ==========================================
    cell_to_idx_maps = []
    for strip in geo_cell_list:
      cell_to_idx_maps.append({id(c): i for i, c in enumerate(strip)})

    # ==========================================
    # Create candidate shop variables.
    # ==========================================
    print("   - Building partition and retail-type variables...")
    type_vars = defaultdict(list)
    total_site_area = 0
    obj_expr = gp.LinExpr()

    for i, strip_candidates in enumerate(region_candidates_list):
      total_site_area += sum(c.area for c in geo_cell_list[i])
      for cand in strip_candidates:
        t_name = cand.region_type.unit_name
        v = model.addVar(vtype=GRB.BINARY, name=f"x_{i}_{t_name}_{id(cand)}")
        cand.is_selected = v
        type_vars[t_name].append((cand.area, v))

        # Base rent and pedestrian-flow contribution.
        cand_total_flow = sum(c.flow for c in cand.cell_list)
        base_score = (cand.area * cand.region_type.rent) + (cand_total_flow * cand.region_type.flow_sensitivity)
        if base_score > 1e-4:
          obj_expr.add(v, base_score)

    # ==========================================
    # Build non-overlap constraints and soft area quotas.
    # ==========================================
    print("   - Adding cell-based coverage and area constraints...")
    for i, strip in enumerate(geo_cell_list):
      strip_candidates = region_candidates_list[i]
      cell_coverage = {id(cell): [] for cell in strip}

      for cand in strip_candidates:
        v = cand.is_selected
        for cell in cand.cell_list:
          if id(cell) in cell_coverage:
            cell_coverage[id(cell)].append(v)

      # Each cell can belong to at most one shop; uncovered cells are allowed.
      for cell_id, covering_vars in cell_coverage.items():
        if covering_vars:  # Add a non-overlap constraint only when candidates cover this cell.
          # Use <= 1 to allow uncovered cells without dummy variables.
          model.addConstr(gp.quicksum(covering_vars) == 1, name=f"cover_{cell_id}")

    # Soft area quotas.
    PENALTY_WEIGHT = 100.0
    for r_type in constraint_definition.region_type_list:
      data = type_vars.get(r_type.unit_name, [])
      if data:
        area_expr = gp.quicksum(a * v for a, v in data)
        min_area_target = total_site_area * r_type.proportion_range[0]
        max_area_target = total_site_area * r_type.proportion_range[1]

        shortage = model.addVar(vtype=GRB.CONTINUOUS, lb=0.0, name=f"shortage_{r_type.unit_name}")
        surplus = model.addVar(vtype=GRB.CONTINUOUS, lb=0.0, name=f"surplus_{r_type.unit_name}")

        model.addConstr(area_expr + shortage >= min_area_target, name=f"min_req_{r_type.unit_name}")
        model.addConstr(area_expr - surplus <= max_area_target, name=f"max_req_{r_type.unit_name}")

        obj_expr.add(shortage, -PENALTY_WEIGHT)
        obj_expr.add(surplus, -PENALTY_WEIGHT)

    # ==========================================
    # Add synergy contributions grouped by retail type.
    # Build the objective after the constraint loop.
    # ==========================================
    print("   - Building within-block and cross-block adjacency interactions...")
    types = [rt.unit_name for rt in constraint_definition.region_type_list]

    end_at = defaultdict(lambda: defaultdict(list))
    start_at = defaultdict(lambda: defaultdict(list))

    for i, strip_cands in enumerate(region_candidates_list):
      for cand in strip_cands:
        indices = [cell_to_idx_maps[i][id(c)] for c in cand.cell_list]
        if not indices:
          continue
        s_idx, e_idx = min(indices), max(indices)
        start_at[i][s_idx].append(cand)
        end_at[i][e_idx].append(cand)

    synergy_count = 0

    # 4.2. Adjacency within a block.
    for i in range(len(geo_cell_list)):
      strip_len = len(geo_cell_list[i])
      for k in range(strip_len - 1):
        left_cands = end_at[i][k]
        right_cands = start_at[i][k + 1]

        left_by_type = {t: [] for t in types}
        right_by_type = {t: [] for t in types}
        for c in left_cands:
          left_by_type[c.region_type.unit_name].append(c.is_selected)
        for c in right_cands:
          right_by_type[c.region_type.unit_name].append(c.is_selected)

        for t1 in types:
          for t2 in types:
            score = get_synergy_score(t1, t2)
            if abs(score) < 1e-4:
              continue

            vars_t1 = left_by_type[t1]
            vars_t2 = right_by_type[t2]

            if vars_t1 and vars_t2:
              sum_t1 = gp.quicksum(vars_t1)
              sum_t2 = gp.quicksum(vars_t2)

              y = model.addVar(vtype=GRB.CONTINUOUS, lb=0.0, ub=1.0, name=f"syn_micro_{i}_{k}_{t1}_{t2}")
              model.addConstr(y <= sum_t1)
              model.addConstr(y <= sum_t2)
              model.addConstr(y >= sum_t1 + sum_t2 - 1)

              obj_expr.add(y, score * SYNERGY_WEIGHT)
              synergy_count += 1

    # 4.3. Adjacency across blocks.
    if hasattr(constraint_definition, "adjacency_rule"):
      for i, rule in enumerate(constraint_definition.adjacency_rule):
        if i < len(geo_cell_list) and rule[1] == 1:
          next_i = (i + 1) % len(geo_cell_list)
          tail_idx = len(geo_cell_list[i]) - 1
          head_idx = 0

          left_cands = end_at[i][tail_idx]
          right_cands = start_at[next_i][head_idx]

          left_by_type = {t: [] for t in types}
          right_by_type = {t: [] for t in types}
          for c in left_cands:
            left_by_type[c.region_type.unit_name].append(c.is_selected)
          for c in right_cands:
            right_by_type[c.region_type.unit_name].append(c.is_selected)

          for t1 in types:
            for t2 in types:
              score = get_synergy_score(t1, t2)
              if abs(score) < 1e-4:
                continue

              vars_t1 = left_by_type[t1]
              vars_t2 = right_by_type[t2]

              if vars_t1 and vars_t2:
                sum_t1 = gp.quicksum(vars_t1)
                sum_t2 = gp.quicksum(vars_t2)

                y = model.addVar(vtype=GRB.CONTINUOUS, lb=0.0, ub=1.0, name=f"syn_macro_{i}_{next_i}_{t1}_{t2}")
                model.addConstr(y <= sum_t1)
                model.addConstr(y <= sum_t2)
                model.addConstr(y >= sum_t1 + sum_t2 - 1)

                obj_expr.add(y, score * SYNERGY_WEIGHT)
                synergy_count += 1

    print(f"   - Created {synergy_count} grouped retail synergy variables.")

    # Set the objective and run the optimizer.
    model.setObjective(obj_expr, GRB.MAXIMIZE)
    model.optimize()

    # ==========================================
    # Extract results and diagnose infeasibility with an IIS.
    # ==========================================
    if model.Status == GRB.INFEASIBLE:
      print("Warning: infeasible model. Computing conflicting constraints...")
      model.computeIIS()
      print("================ Conflicting constraints ================")
      for c in model.getConstrs():
        if c.IISConstr:
          print(f"Conflicting constraint: {c.ConstrName}")
      print("==========================================================")
      return {"status": "infeasible", "selected_regions_list": None}

    elif model.SolCount > 0:
      res = []
      for strip_cands in region_candidates_list:
        res.append([c for c in strip_cands if c.is_selected.X > 0.5])
      print(f"Optimization succeeded. Final objective: {model.ObjVal}")
      return {"status": "optimal", "selected_regions_list": res, "goal_value": model.ObjVal}

  # Report the reason when no feasible solution is available.
  print(f"Optimization terminated without a feasible solution.")
  print(f"   - Gurobi status code: {model.Status}")
  print(f"   - Solution count (SolCount): {model.SolCount}")
  return {"status": "failed", "selected_regions_list": None}


# Placeholder for a base retail-type correlation lookup.
def get_synergy_score(type1: str, type2: str) -> float:
  # Replace this placeholder with the appropriate lookup.
  return 1.0


def calculate_vertex_projection(vertex: cg.Point, generation_vector: cg.Vector) -> float:
  vertex_vector = cg.Vector(vertex.x, vertex.y, vertex.z)
  return vertex_vector.dot(generation_vector)


def get_aabb(polygon: cg.Polygon) -> tuple[float, float, float, float]:
  """Return the 2D axis-aligned bounding box (MinX, MinY, MaxX, MaxY)."""
  xs = [pt.x for pt in polygon.points]
  ys = [pt.y for pt in polygon.points]
  return min(xs), min(ys), max(xs), max(ys)


def aabb_intersects(box1: tuple, box2: tuple, tol: float = TOL_GEOMETRY) -> bool:
  """Check whether two bounding boxes intersect, allowing a boundary tolerance."""
  min_x1, min_y1, max_x1, max_y1 = box1
  min_x2, min_y2, max_x2, max_y2 = box2

  # Disjoint coordinate intervals imply that the bounding boxes do not intersect.
  if max_x1 < min_x2 - tol or min_x1 > max_x2 + tol:
    return False
  if max_y1 < min_y2 - tol or min_y1 > max_y2 + tol:
    return False

  return True


def check_overlap(edge1: cg.Line, edge2: cg.Line, tol=TOL_GEOMETRY):
  v1 = edge1.direction
  v2 = edge2.direction

  if not cg.is_parallel_line_line(edge1, edge2, tol):
    return False

  dist = cg.distance_point_line(edge2.start, edge1)
  if dist > tol:
    return False

  vec_base = edge1.vector
  len_sq = vec_base.length**2

  if len_sq < tol * tol:
    return False

  def get_t(pt):
    vec_pt = pt - edge1.start
    return vec_pt.dot(vec_base) / len_sq

  t_a = get_t(edge2.start)
  t_b = get_t(edge2.end)

  t_min = min(t_a, t_b)
  t_max = max(t_a, t_b)

  intersection_start = max(0.0, t_min)
  intersection_end = min(1.0, t_max)

  overlap_length = intersection_end - intersection_start

  if overlap_length > tol:
    return True

  return False


def quadrilateral_ratio_preserving_equipartitioning_solver(
  polygon: cg.Polygon, adjacency_rule: list[int], N: int, polygon_index: tuple
) -> list[GeoCell]:
  logger.trace(f"Discretizing polygon_{polygon_index} with proportional subdivision")
  if not isinstance(polygon, cg.Polygon) or len(polygon.points) != 4:
    raise ValueError("Parameter 'polygon' must be a quadrilateral.")
  if not isinstance(N, int) or N < 2:
    raise ValueError("Parameter 'N' must be an integer greater than or equal to 2.")
  geo_cell_list = []
  pt_a_orig, pt_b_orig, pt_c_orig, pt_d_orig = [np.array([p.x, p.y]) for p in polygon.points]

  total_area = 0.5 * abs(
    np.cross(pt_b_orig - pt_a_orig, pt_d_orig - pt_a_orig) + np.cross(pt_d_orig - pt_c_orig, pt_b_orig - pt_c_orig)
  )
  target_slice_area = total_area / N

  result_lines = []
  pt_a_current = pt_a_orig
  pt_b_current = pt_b_orig
  pt_c_current = pt_c_orig
  pt_d_current = pt_d_orig

  for i in range(N - 1):
    vec_ab_current = pt_b_current - pt_a_current
    vec_dc_current = pt_c_current - pt_d_current

    def area_function_for_solver(gamma: float) -> float:
      pt_p_new = pt_a_current + gamma * vec_ab_current
      pt_q_new = pt_d_current + gamma * vec_dc_current
      p1, p2, p3, p4 = pt_a_current, pt_p_new, pt_q_new, pt_d_current
      calculated_area = 0.5 * abs(
        p1[0] * p2[1]
        + p2[0] * p3[1]
        + p3[0] * p4[1]
        + p4[0] * p1[1]
        - (p1[1] * p2[0] + p2[1] * p3[0] + p3[1] * p4[0] + p4[1] * p1[0])
      )
      return calculated_area - target_slice_area

    try:
      # Use the numerical tolerance.
      gamma_solution = brentq(area_function_for_solver, TOL_MATH_EPSILON, 1 - TOL_MATH_EPSILON)
    except ValueError:
      print(f"Cut {i + 1}: root finding failed; the area function may not cross zero in this interval.")
      return None

    pt_p_final = pt_a_current + gamma_solution * vec_ab_current
    pt_q_final = pt_d_current + gamma_solution * vec_dc_current

    z_coord = polygon.points[0].z if hasattr(polygon.points[0], "z") else 0
    result_lines.append(
      cg.Line(cg.Point(pt_p_final[0], pt_p_final[1], z_coord), cg.Point(pt_q_final[0], pt_q_final[1], z_coord))
    )

    pt_a_current = pt_p_final
    pt_d_current = pt_q_final

  for i in range(len(result_lines)):
    if i == 0:
      boundary = cg.Polygon([polygon.points[0], result_lines[i].start, result_lines[i].end, polygon.points[3]])
      area = boundary.area
      geo_cell_list.append(
        GeoCell(
          area,
          boundary,
          cg.Line(polygon.points[3], polygon.points[0]),
          result_lines[i],
          cg.Line(polygon.points[0], result_lines[i].start),
          cg.Line(result_lines[i].end, polygon.points[3]),
          1 - adjacency_rule[0],
          0,
          (polygon_index[0], polygon_index[1], i),
        )
      )
    else:
      boundary = cg.Polygon(
        [result_lines[i - 1].start, result_lines[i].start, result_lines[i].end, result_lines[i - 1].end]
      )
      area = boundary.area
      geo_cell_list.append(
        GeoCell(
          area,
          boundary,
          result_lines[i - 1].flipped,
          result_lines[i],
          cg.Line(result_lines[i - 1].start, result_lines[i].start),
          cg.Line(result_lines[i].end, result_lines[i - 1].end),
          0,
          0,
          (polygon_index[0], polygon_index[1], i),
        )
      )
    if i == len(result_lines) - 1:
      boundary = cg.Polygon([result_lines[i].start, polygon.points[1], polygon.points[2], result_lines[i].end])
      area = boundary.area
      geo_cell_list.append(
        GeoCell(
          area,
          boundary,
          result_lines[i].flipped,
          cg.Line(polygon.points[1], polygon.points[2]),
          cg.Line(result_lines[i].start, polygon.points[1]),
          cg.Line(polygon.points[2], result_lines[i].end),
          0,
          1 - adjacency_rule[1],
          (polygon_index[0], polygon_index[1], i + 1),
        )
      )
  return geo_cell_list


def trapezoidal_partition_solver(
  polygon: cg.Polygon, direction_vector: cg.Vector, adjacency_rule: list[int], N: int, polygon_index: tuple,
  *, target_cell_area: float | None = None
) -> list[GeoCell]:
  if not isinstance(polygon, cg.Polygon) or len(polygon.points) != 4:
    raise ValueError("Parameter 'polygon' must be a quadrilateral.")
  if not isinstance(N, int):
    raise ValueError("Parameter 'N' must be an integer.")

  vertices = {
    "A": np.array((polygon.points[0].x, polygon.points[0].y)),
    "B": np.array((polygon.points[1].x, polygon.points[1].y)),
    "C": np.array((polygon.points[2].x, polygon.points[2].y)),
    "D": np.array((polygon.points[3].x, polygon.points[3].y)),
  }
  edges_lines = [
    cg.Line(polygon.points[0], polygon.points[1]),
    cg.Line(polygon.points[1], polygon.points[2]),
    cg.Line(polygon.points[2], polygon.points[3]),
    cg.Line(polygon.points[3], polygon.points[0]),
  ]

  name_to_index = {"A": 0, "B": 1, "C": 2, "D": 3}
  edges_xy_named = {
    "AB": (vertices["A"], vertices["B"]),
    "BC": (vertices["B"], vertices["C"]),
    "CD": (vertices["C"], vertices["D"]),
    "DA": (vertices["D"], vertices["A"]),
  }
  dir_vec = np.array((direction_vector.x, direction_vector.y), dtype=float)

  # Use the vector-length tolerance to avoid division by zero.
  if np.linalg.norm(dir_vec) < TOL_MATH_EPSILON:
    return []

  origin_vec = np.array([0.0, 0.0])
  u_hat = dir_vec / np.linalg.norm(dir_vec)
  n_hat = np.array([-u_hat[1], u_hat[0]])

  def to_uv(point_xy):
    rel_vec = np.array(point_xy) - origin_vec
    return np.array([np.dot(rel_vec, u_hat), np.dot(rel_vec, n_hat)])

  def to_xy(point_uv):
    return origin_vec + point_uv[0] * u_hat + point_uv[1] * n_hat

  vertices_uv = {name: to_uv(v_xy) for name, v_xy in vertices.items()}
  edges_uv_named = {name: (to_uv(p1), to_uv(p2)) for name, (p1, p2) in edges_xy_named.items()}

  if N <= 1:
    edge_roles = []
    for i, edge in enumerate(edges_lines):
      mid_pt = edge.midpoint
      mid_xy = np.array([mid_pt.x, mid_pt.y])
      mid_uv = to_uv(mid_xy)
      edge_roles.append({"edge_obj": edge, "u_avg": mid_uv[0], "v_avg": mid_uv[1], "index": i})

    edge_roles.sort(key=lambda x: x["u_avg"])
    upstream_info = edge_roles[0]
    downstream_info = edge_roles[-1]

    remaining_edges = [edge_roles[1], edge_roles[2]]
    remaining_edges.sort(key=lambda x: x["v_avg"])
    right_bank_info = remaining_edges[0]
    left_bank_info = remaining_edges[1]

    return [
      GeoCell(
        polygon.area,
        polygon,
        upstream_info["edge_obj"],
        downstream_info["edge_obj"],
        left_bank_info["edge_obj"],
        right_bank_info["edge_obj"],
        1 - adjacency_rule[0],
        1 - adjacency_rule[1],
        (polygon_index[0], polygon_index[1], 0),
      )
    ]

  sorted_vertices_by_u = sorted(vertices_uv.items(), key=lambda item: item[1][0])
  u_min_total = sorted_vertices_by_u[0][1][0]
  u_max_total = sorted_vertices_by_u[-1][1][0]
  u_start = sorted_vertices_by_u[1][1][0]
  u_end = sorted_vertices_by_u[2][1][0]

  start_tip_name = sorted_vertices_by_u[0][0]
  end_tip_name = sorted_vertices_by_u[-1][0]

  start_corner_point = polygon.points[name_to_index[start_tip_name]]
  end_corner_point = polygon.points[name_to_index[end_tip_name]]

  def get_intersections_by_edge(u_val):
    intersections = {}
    for edge_name, (p1_uv, p2_uv) in edges_uv_named.items():
      u1, v1 = p1_uv
      u2, v2 = p2_uv
      # Allow a small tolerance at UV intersection boundaries.
      if min(u1, u2) - TOL_MATH_EPSILON <= u_val <= max(u1, u2) + TOL_MATH_EPSILON:
        if np.isclose(u1, u2):
          continue
        v_intersect = v1 + (u_val - u1) * (v2 - v1) / (u2 - u1)
        intersections[edge_name] = np.array([u_val, v_intersect])
    return intersections

  def width_function(u):
    intersections = get_intersections_by_edge(u)
    if len(intersections) < 2:
      return 0
    v_coords = [point[1] for point in intersections.values()]
    return max(v_coords) - min(v_coords)

  # Between the two middle vertices the cross-section width is affine.
  # Integrating this trapezoid directly avoids repeated numerical quadrature.
  span = u_end - u_start
  w_start = width_function(u_start)
  w_end = width_function(u_end)
  core_area = 0.5 * span * (w_start + w_end)
  if core_area <= TOL_MATH_EPSILON:
    raise ValueError(f"Degenerate orthogonal partition in segment {polygon_index}")
  # End caps are retained separately: only the core consumes the slicing budget.
  # Preserve explicit N semantics for older direct callers without a target area.
  if target_cell_area is not None:
    if not math.isfinite(target_cell_area) or target_cell_area <= 0:
      raise ValueError("TargetCellArea must be positive and finite")
    N = max(1, int(core_area / target_cell_area))
  u_dividers = [u_start]
  for k in range(1, N):
    target = k * core_area / N
    fraction = brentq(
      lambda t: span * t * (w_start + 0.5 * t * (w_end - w_start)) - target,
      0,
      1,
    )
    u_dividers.append(u_start + span * fraction)
  u_dividers.append(u_end)

  result_segments = []

  def get_segment_points(intersections_map):
    pts = list(intersections_map.values())
    if not pts:
      return None, None
    pts.sort(key=lambda p: p[1])
    return to_xy(pts[0]), to_xy(pts[-1])

  for u_val in u_dividers:
    intersections_uv = get_intersections_by_edge(u_val)
    if len(intersections_uv) < 2:
      continue
    p_right_xy, p_left_xy = get_segment_points(intersections_uv)
    result_segments.append({"u": u_val, "p_right": tuple(p_right_xy.tolist()), "p_left": tuple(p_left_xy.tolist())})

  geo_cell_list = []
  is_flat_start = np.isclose(u_start, u_min_total)
  is_flat_end = np.isclose(u_end, u_max_total)
  base_z = polygon.points[0].z

  for i in range(len(result_segments)):
    current_seg = result_segments[i]

    if i == 0:
      if not is_flat_start:
        p_tip = start_corner_point
        p_exit_L = cg.Point(*current_seg["p_left"], base_z)
        p_exit_R = cg.Point(*current_seg["p_right"], base_z)
        geo_boundary = cg.Polygon([p_tip, p_exit_R, p_exit_L])

        edge_upstream = cg.Line(p_tip, p_tip)
        edge_downstream = cg.Line(p_exit_R, p_exit_L)
        edge_bank_left = cg.Line(p_tip, p_exit_L)
        edge_bank_right = cg.Line(p_tip, p_exit_R)

        geo_cell_list.append(
          GeoCell(
            geo_boundary.area,
            geo_boundary,
            edge_upstream,
            edge_downstream,
            edge_bank_left,
            edge_bank_right,
            1 - adjacency_rule[0],
            0,
            (polygon_index[0], polygon_index[1], 0),
          )
        )

    if i > 0:
      prev_seg = result_segments[i - 1]
      p_entry_L = cg.Point(*prev_seg["p_left"], base_z)
      p_entry_R = cg.Point(*prev_seg["p_right"], base_z)
      p_exit_L = cg.Point(*current_seg["p_left"], base_z)
      p_exit_R = cg.Point(*current_seg["p_right"], base_z)

      geo_boundary = cg.Polygon([p_entry_L, p_exit_L, p_exit_R, p_entry_R])
      edge_upstream = cg.Line(p_entry_R, p_entry_L)
      edge_downstream = cg.Line(p_exit_R, p_exit_L)
      edge_bank_left = cg.Line(p_entry_L, p_exit_L)
      edge_bank_right = cg.Line(p_entry_R, p_exit_R)

      current_idx = len(geo_cell_list)
      geo_cell_list.append(
        GeoCell(
          geo_boundary.area,
          geo_boundary,
          edge_upstream,
          edge_downstream,
          edge_bank_left,
          edge_bank_right,
          0,
          0,
          (polygon_index[0], polygon_index[1], current_idx),
        )
      )

    if i == len(result_segments) - 1:
      if not is_flat_end:
        p_tip = end_corner_point
        p_entry_L = cg.Point(*current_seg["p_left"], base_z)
        p_entry_R = cg.Point(*current_seg["p_right"], base_z)

        geo_boundary = cg.Polygon([p_entry_L, p_tip, p_entry_R])
        edge_upstream = cg.Line(p_entry_R, p_entry_L)
        edge_downstream = cg.Line(p_tip, p_tip)
        edge_bank_left = cg.Line(p_entry_L, p_tip)
        edge_bank_right = cg.Line(p_entry_R, p_tip)

        current_idx = len(geo_cell_list)
        geo_cell_list.append(
          GeoCell(
            geo_boundary.area,
            geo_boundary,
            edge_upstream,
            edge_downstream,
            edge_bank_left,
            edge_bank_right,
            0,
            1 - adjacency_rule[1],
            (polygon_index[0], polygon_index[1], current_idx),
          )
        )

  return geo_cell_list


def opposite_side_equal_division_solver(
  polygon: cg.Polygon, adjacency_rule: list[int], N: int, polygon_index: tuple
) -> list[GeoCell]:
  line_ab = cg.Line(polygon.points[0], polygon.points[1])
  line_dc = cg.Line(polygon.points[3], polygon.points[2])
  div_pt_ab = [line_ab.point_at(i / N) for i in range(1, N)]
  div_pt_dc = [line_dc.point_at(i / N) for i in range(1, N)]
  result_lines = [cg.Line(div_pt_ab[i], div_pt_dc[i]) for i in range(N - 1)]
  geo_cell_list = []
  for i in range(len(result_lines)):
    if i == 0:
      boundary = cg.Polygon([polygon.points[0], result_lines[i].start, result_lines[i].end, polygon.points[3]])
      area = boundary.area
      geo_cell_list.append(
        GeoCell(
          area,
          boundary,
          cg.Line(polygon.points[3], polygon.points[0]),
          result_lines[i],
          cg.Line(polygon.points[0], result_lines[i].start),
          cg.Line(result_lines[i].end, polygon.points[3]),
          1 - adjacency_rule[0],
          0,
          (polygon_index[0], polygon_index[1], i),
        )
      )
    else:
      boundary = cg.Polygon(
        [result_lines[i - 1].start, result_lines[i].start, result_lines[i].end, result_lines[i - 1].end]
      )
      area = boundary.area
      geo_cell_list.append(
        GeoCell(
          area,
          boundary,
          result_lines[i - 1].flipped,
          result_lines[i],
          cg.Line(result_lines[i - 1].start, result_lines[i].start),
          cg.Line(result_lines[i].end, result_lines[i - 1].end),
          0,
          0,
          (polygon_index[0], polygon_index[1], i),
        )
      )
    if i == len(result_lines) - 1:
      boundary = cg.Polygon([result_lines[i].start, polygon.points[1], polygon.points[2], result_lines[i].end])
      area = boundary.area
      geo_cell_list.append(
        GeoCell(
          area,
          boundary,
          result_lines[i].flipped,
          cg.Line(polygon.points[1], polygon.points[2]),
          cg.Line(result_lines[i].start, polygon.points[1]),
          cg.Line(polygon.points[2], result_lines[i].end),
          0,
          1 - adjacency_rule[1],
          (polygon_index[0], polygon_index[1], i + 1),
        )
      )
  return geo_cell_list


"""
# Inactive Gurobi-based partition implementation.
# Numerical thresholds use the shared tolerance constants.

def solve_quadrilateral_partition(polygon: cg.Polygon, N: int) -> List[cg.Line]:

  if not isinstance(polygon, cg.Polygon) or len(polygon.points) != 4:
    raise ValueError("Parameter 'polygon' must be a quadrilateral.")
  if not isinstance(N, int) or N < 2:
    raise ValueError("Parameter 'N' must be an integer greater than or equal to 2.")

  A, B, C, D = [np.array([point.x, point.y]) for point in polygon.points]

  vec_AB = B - A
  vec_DC = C - D
  len_AB = np.linalg.norm(vec_AB)
  len_DC = np.linalg.norm(vec_DC)

  if len_AB < TOL_MATH_EPSILON or len_DC < TOL_MATH_EPSILON:
    print("Error: edge AB or CD is too short to subdivide.")
    return None

  total_area = 0.5 * abs(np.cross(B - A, D - A) + np.cross(D - C, B - C))
  target_area = total_area / N

  try:
    with gp.Env(empty=True) as env:
      env.setParam("OutputFlag", 1) 
      env.start()
      with gp.Model("quad_partition", env=env) as model:
        model.setParam(GRB.Param.NonConvex, 2)

        alphas = model.addVars(N - 1, lb=0.0, ub=1.0, name="alpha")
        betas = model.addVars(N - 1, lb=0.0, ub=1.0, name="beta")

        # Boundary tolerance.
        epsilon = TOL_MATH_EPSILON
        model.addConstr(alphas[0] >= epsilon, "alpha_start_bound")
        model.addConstr(betas[0] >= epsilon, "beta_start_bound")
        for i in range(N - 2):
          model.addConstr(alphas[i + 1] >= alphas[i] + epsilon, f"alpha_order_{i}")
          model.addConstr(betas[i + 1] >= betas[i] + epsilon, f"beta_order_{i}")

        delta_alphas = {0: alphas[0]}
        delta_betas = {0: betas[0]}

        for i in range(N - 2):
          delta_alphas[i + 1] = alphas[i + 1] - alphas[i]
          delta_betas[i + 1] = betas[i + 1] - betas[i]

        delta_alphas[N - 1] = 1 - alphas[N - 2]
        delta_betas[N - 1] = 1 - betas[N - 2]

        for i in range(1, N):
          model.addConstr(delta_alphas[i] * delta_betas[0] >= delta_alphas[0] * delta_betas[i] - epsilon, f"ratio_consistency_{i}_lower")
          model.addConstr(delta_alphas[i] * delta_betas[0] <= delta_alphas[0] * delta_betas[i] + epsilon, f"ratio_consistency_{i}_upper")

        # Area tolerance.
        tolerance = TOL_AREA

        def get_area_expr(p1, p2, p3, p4):
          return 0.5 * (p1[0] * p2[1] + p2[0] * p3[1] + p3[0] * p4[1] + p4[0] * p1[1] - (p1[1] * p2[0] + p2[1] * p3[0] + p3[1] * p4[0] + p4[1] * p1[0]))

        P_exprs = {i: A + alphas[i] * vec_AB for i in range(N - 1)}
        Q_exprs = {i: D + betas[i] * vec_DC for i in range(N - 1)}

        P_prev, Q_prev = A, D

        for i in range(N - 1):
          P_curr = P_exprs[i]
          Q_curr = Q_exprs[i]

          area_expr = get_area_expr(P_prev, P_curr, Q_curr, Q_prev)
          model.addConstr(area_expr >= target_area - tolerance, f"area_{i + 1}_lower")
          model.addConstr(area_expr <= target_area + tolerance, f"area_{i + 1}_upper")

          P_prev = P_curr
          Q_prev = Q_curr

        model.setObjective(1.0, GRB.MINIMIZE)
        model.optimize()

        if model.status == GRB.OPTIMAL or model.status == GRB.SOLUTION_LIMIT:
          alpha_vals = [alphas[i].X for i in range(N - 1)]
          beta_vals = [betas[i].X for i in range(N - 1)]

          result_lines = []
          for i in range(N - 1):
            P_i = A + alpha_vals[i] * vec_AB
            Q_i = D + beta_vals[i] * vec_DC
            result_lines.append(cg.Line(cg.Point(P_i[0], P_i[1], polygon.points[0].z), cg.Point(Q_i[0], Q_i[1], polygon.points[0].z)))
          return result_lines
        else:
          if model.status == GRB.INFEASIBLE:
            model.computeIIS()
            model.write("model_iis.ilp")
          return None

  except Exception as e:
    return None
"""
