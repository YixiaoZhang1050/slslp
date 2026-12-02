import compas.geometry as cg
import gurobipy as gp
from gurobipy import GRB
import numpy as np
import compas_conversions as cc
from loguru import logger
import math
from itertools import count
from typing import NamedTuple
from dataclasses import dataclass, field

# ==============================================================================
# 1. Input geometry specification.
# ==============================================================================


class GeometricSpecification:
  """Store boundary polygons, generation vectors, adjacency rules and floor information."""

  def __init__(
    self,
    partition_area_boundary: list[cg.Polygon],
    partition_guiding_vector: list[cg.Vector],
    adjacency_rule: list[list[int]],
    geo_index: int,
    floor_level: int,  # Floor index.
  ):
    self.partition_area_boundary: list[cg.Polygon] = partition_area_boundary
    self.partition_guiding_vector: list[cg.Vector] = partition_guiding_vector
    self.adjacency_rule: list[list[int]] = adjacency_rule
    self.geo_index: int = geo_index  # Index of the strip within its floor.
    self.floor_level: int = floor_level
    self.name: str = f"GeometricSpecification_F{self.floor_level}_Strip{self.geo_index}"

  def __repr__(self) -> str:
    # Include the floor index in the representation.
    return (
      f"GeometricSpecification("
      f"name={self.name}, "
      f"floor={self.floor_level}, "
      f"polygons_count={len(self.partition_area_boundary)}"
      f")"
    )


# ==============================================================================
# 2. User requirements defining optimization constraints and objectives.
# ==============================================================================


# ==============================================================================
# 3. Data structure for a discretized geometric cell.
# ==============================================================================
import compas.geometry as cg
from dataclasses import dataclass, field


class GeometricCell:
  def __init__(
    self,
    area: float,
    boundary: cg.Polygon,
    leading_edge: cg.Line,
    trailing_edge: cg.Line,
    left_flank_edge: cg.Line,
    right_flank_edge: cg.Line,
    is_start: bool,
    is_terminal: bool,
    cell_index: tuple[int, int, int],
  ):
    self.area = area
    self.boundary = boundary
    self.leading_edge = leading_edge
    self.trailing_edge = trailing_edge
    self.left_flank_edge = left_flank_edge
    self.right_flank_edge = right_flank_edge
    self.is_start = is_start
    self.is_terminal = is_terminal
    self.cell_index = cell_index
    floor_level: int = None

    # Additional attributes.
    self.floor_level = floor_level
    self.upper_cells: list[GeometricCell] = []

    # Internal state and cell naming.
    self.name = f"GeometricCell_F{self.floor_level}_{self.cell_index}"
    self.flow = 0.0
    self.adjacent_attractor_types = set()

  def __repr__(self) -> str:
    # Include the floor index in the representation for debugging.
    return (
      f"GeometricCell(F={self.floor_level}, "
      f"index={self.cell_index}, "
      f"area={self.area:.2f}, "
      f"upper={len(self.upper_cells)})"
    )


class RegionType(NamedTuple):
  """Named tuple describing a spatial unit or retail type."""

  unit_name: str  # Type name, e.g. Standard_Room or Cafe.
  area_range: tuple[float, float]  # Area bounds (min, max).
  proportion_range: tuple[float, float]  # Proportion bounds (min, max).
  rent: float  # Rent: total per hotel room, or price per square metre for retail.
  story_count: int = 1  # Number of floors occupied by this unit type; defaults to one.
  flow_sensitivity: float = 0.0  # Pedestrian-flow sensitivity for retail; defaults to zero for hotel rooms.
  type_group: str = "General"  # Type category for the synergy matrix; unused for hotel rooms.
  min_access: float = 0.0
  min_frontage: float = 0.0
  quantity_range: tuple[int, int] | None = None
  shape: str = "none"
  min_angle_degrees: float | None = None
  min_window_length: float = 0.0
  min_exterior_length: float = 0.0
  min_inner_frontage: float = 0.0  # R1 courtyard-facing boundary, metres
  count_proportion_range: tuple[float, float] = (0.0, 1.0)
  min_vertical_overlap: float = 0.8
  max_aspect_ratio: float | None = None
  min_per_eligible_strip: int = 0
  convex: bool = False
  max_angle_degrees: float | None = None


# ==============================================================================
# Data structure for a candidate room.
# ==============================================================================
class RegionCandidate:
  def __init__(
    self,
    area: float,
    region_type: RegionType,
    cell_list: list[GeometricCell],
    boundary: cg.Polygon = None,  # Defer boundary construction by default.
    is_selected: bool = False,
    flow_score: float = 0.0,
    occupied_cells: list[GeometricCell] | None = None,
    story_count: int = 1,
    floor_level: int = 1,
  ):
    self.area = area
    self.region_type = region_type
    self.cell_list = cell_list
    self.boundary = boundary
    self.is_selected = is_selected
    self.flow_score = flow_score
    self.occupied_cells = [] if occupied_cells is None else occupied_cells
    self.story_count = story_count
    self.floor_level = floor_level

  def __repr__(self) -> str:
    return f"RegionCandidate(type={self.region_type.unit_name}, area={self.area:.2f})"


# ==============================================================================
# User requirements for spatial unit types.
# ==============================================================================


class AttractorData(NamedTuple):
  boundary: cg.Polygon
  gravity: float
  access_node: list[cg.Point] | None  # May be None.
  type_index: int | None  # May be None.


class ConstraintDefinition:
  def __init__(self, region_type_list: list[RegionType]):
    self.region_type_list = region_type_list

  def __repr__(self):
    # Represent an empty list directly.
    if not self.region_type_list:
      return "ConstraintDefinition(region_type_list=[])"

    # Join each RegionType representation with line breaks and indentation.
    regions_repr = ",\n        ".join(repr(rt) for rt in self.region_type_list)
    return f"ConstraintDefinition(\n    region_type_list=[\n        {regions_repr}\n    ]\n)"
