from math import isfinite
from loguru import logger
import compas.geometry as cg
import re


def format(geom, decimals: int = 3) -> str:
  """Recursively format COMPAS geometry objects and sequences of objects."""
  # Format atomic types.

  if isinstance(geom, cg.Point):
    return f"Point({geom.x:.{decimals}f}, {geom.y:.{decimals}f}, {geom.z:.{decimals}f})"

  if isinstance(geom, cg.Vector):
    return f"Vector({geom.x:.{decimals}f}, {geom.y:.{decimals}f}, {geom.z:.{decimals}f})"

  # Format geometry containers.

  # Format both endpoints of a Line recursively.
  if isinstance(geom, cg.Line):
    start_str = format(geom.start, decimals)  # Recursive call.
    end_str = format(geom.end, decimals)  # Recursive call.
    return f"Line({start_str}, {end_str})"

  # Format the point sequence of a Polyline recursively.
  if isinstance(geom, cg.Polyline):
    points_str = format(geom.points, decimals)  # Recursive call.
    return f"Polyline({points_str})"

  # Format general sequences.

  # Recursively format each element of a list or tuple.
  if isinstance(geom, list):
    # Apply the formatter to every item in the sequence.
    items_str = [format(item, decimals) for item in geom]
    return f"[{', '.join(items_str)}]"

  # Fallback for other types.

  # Use the default string representation for unrecognized types.
  return str(geom)


def parse_constraints_from_strings(input_constrains: list[str]) -> list[dict]:
  """Parse housing unit constraints, including story_count. Accept a list of strings and return dictionaries with unit_name, area_range, proportion_range, rent and story_count."""
  results = []

  # Optional noncapturing group for the story_count field.
  pattern = re.compile(
    r"^(.*?):\s*"  # Group 1: Unit Name
    r"Area\s*\[(\d+\.?\d*),\s*(\d+\.?\d*)\]\s*,?\s*"  # Group 2, 3: Area min/max
    r"Proportion:\s*\[(\d+\.?\d*),\s*(\d+\.?\d*)\]\s*,?\s*"  # Group 4, 5: Proportion min/max
    r"Rent:\s*(\d+\.?\d*)"  # Group 6: Rent
    r"(?:,?\s*story_count=(\d+))?",  # Optional group 7: story_count.
    re.IGNORECASE,
  )

  for line in input_constrains:
    line = line.strip()
    if not line or line.startswith("#"):
      continue  # Skip empty lines.

    from .configuration import normalize_shares
    line, count_proportion = normalize_shares(line)
    match = pattern.match(line)
    if match:
      unit_name = match.group(1).strip()
      area_min = float(match.group(2))
      area_max = float(match.group(3))
      prop_min = float(match.group(4))
      prop_max = float(match.group(5))
      rent = float(match.group(6))

      # Read story_count, defaulting to one when omitted.
      story_count_str = match.group(7)
      story_count = int(story_count_str) if story_count_str else 1
      suffix = line[match.end():]
      vertical = re.findall(r"\bVerticalOverlap\s*:\s*([^,]+)", suffix, re.IGNORECASE)
      overlap = float(vertical[0]) if vertical else 0.8
      if len(vertical) > 1 or not 0 < overlap <= 1:
        raise ValueError("VerticalOverlap must be in (0,1]")
      access = re.search(r"\bAccess:\s*(\d+(?:\.\d+)?)", suffix, re.IGNORECASE)
      frontage = re.search(r"\bFrontage:\s*(\d+(?:\.\d+)?)", suffix, re.IGNORECASE)
      quantity = re.search(r"\bQuantity:\s*\[(\d+)\s*,\s*(\d+)\]", suffix, re.IGNORECASE)
      window_fields = re.findall(r"\bWindow\b([^,]*)", suffix, re.IGNORECASE)
      window_length = 0.0
      if window_fields:
        window_match = re.fullmatch(r"\s*:\s*(\d+(?:\.\d+)?)\s*", window_fields[0])
        if len(window_fields) != 1 or not window_match:
          raise ValueError(f"{unit_name}: use Window: 1.4 to specify minimum intact window length")
        window_length = float(window_match[1])
      exterior_fields = re.findall(r"\bExterior\b([^,]*)", suffix, re.IGNORECASE)
      exterior_length = 0.0
      if exterior_fields:
        exterior_match = re.fullmatch(r"\s*:\s*(\d+(?:\.\d+)?)\s*", exterior_fields[0])
        if len(exterior_fields) != 1 or not exterior_match:
          raise ValueError(f"{unit_name}: use Exterior: 2.4 to specify a non-negative exterior wall length")
        exterior_length = float(exterior_match[1])
        if not isfinite(exterior_length):
          raise ValueError(f"{unit_name}: exterior wall length must be finite")
      strip_fields = re.findall(r"\bMinPerEligibleStrip\s*:\s*([^,]+)", suffix, re.IGNORECASE)
      if len(strip_fields) > 1 or (strip_fields and not re.fullmatch(r"\d+", strip_fields[0].strip())):
        raise ValueError(f"{unit_name}: MinPerEligibleStrip must be a non-negative integer")
      strip_min = int(strip_fields[0]) if strip_fields else 0
      max_fields = re.findall(r"\bMaxAngle\b([^,]*)", suffix, re.IGNORECASE)
      max_angle = None
      if max_fields:
        mm = re.fullmatch(r"\s*:\s*(\d+(?:\.\d+)?)\s*", max_fields[0])
        if len(max_fields) != 1 or not mm:
          raise ValueError(f"{unit_name}: use MaxAngle: 240")
        max_angle = float(mm[1])
        if not 0 < max_angle < 360:
          raise ValueError("MaxAngle must be between 0 and 360 degrees")
      convex_fields = re.findall(r"\bConvex\b([^,]*)", suffix, re.IGNORECASE)
      convex = False
      if convex_fields:
        match_convex = re.fullmatch(r"\s*:\s*(True|False)\s*", convex_fields[0], re.I)
        if len(convex_fields) != 1 or not match_convex:
          raise ValueError(f"{unit_name}: use Convex: True or Convex: False")
        convex = match_convex[1].lower() == "true"
      aspect_fields = re.findall(r"\bAspectRatio\s*:\s*([^,]+)", suffix, re.IGNORECASE)
      aspect = float(aspect_fields[0]) if aspect_fields else None
      if len(aspect_fields) > 1 or (aspect is not None and (not isfinite(aspect) or aspect < 1)):
        raise ValueError(f"{unit_name}: AspectRatio must be finite and at least 1")
      shape_fields = re.findall(r"\bShape\b([^,]*)", suffix, re.IGNORECASE)
      shape, min_angle_degrees = "none", None
      if shape_fields:
        shape_match = re.fullmatch(
          r"\s*:\s*(None|Rectangle|MinAngle\s+(\d+(?:\.\d+)?))\s*", shape_fields[0], re.IGNORECASE
        )
        if len(shape_fields) != 1 or not shape_match:
          raise ValueError(f"{unit_name}: use Shape: None, Shape: Rectangle, or Shape: MinAngle 60")
        if shape_match[2] is None:
          shape = shape_match[1].lower()
        else:
          shape = "min_angle"
          min_angle_degrees = float(shape_match[2])
          if not 0 < min_angle_degrees < 180:
            raise ValueError(f"{unit_name}: MinAngle must be between 0 and 180 degrees (exclusive)")

      results.append(
        {
          "unit_name": unit_name,
          "area_range": (area_min, area_max),
          "proportion_range": (prop_min, prop_max),
          "count_proportion_range": count_proportion,
          "rent": rent,
          "min_vertical_overlap": overlap,
          "story_count": story_count,  # Include the floor count in the parsed record.
          "min_access": float(access[1]) if access else 0.0,
          "min_frontage": float(frontage[1]) if frontage else 0.0,
          "quantity_range": (int(quantity[1]), int(quantity[2])) if quantity else None,
          "shape": shape,
          "max_aspect_ratio": aspect,
          "convex": convex,
          "max_angle_degrees": max_angle,
          "min_per_eligible_strip": strip_min,
          "min_angle_degrees": min_angle_degrees,
          "min_window_length": window_length,
          "min_exterior_length": exterior_length,
        }
      )
    else:
      print(f"Warning: could not parse: {line}")

  return results
