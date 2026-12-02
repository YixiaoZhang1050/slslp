import compas.geometry as cg
import rhino3dm as rhino
import shapely.geometry as sg

# Plane Methods


def to_compas_plane(plane: rhino.Plane):
  return cg.Plane([plane.Origin.X, plane.Origin.Y, plane.Origin.Z], [plane.ZAxis.X, plane.ZAxis.Y, plane.ZAxis.Z])


def to_rhino_plane(plane: cg.Plane):
  return rhino.Plane(
    rhino.Point3d(plane.point.x, plane.point.y, plane.point.z),
    rhino.Vector3d(plane.normal.x, plane.normal.y, plane.normal.z),
  )


# Point Methods


def to_compas_point(pt: rhino.Point3d):
  return cg.Point(pt.X, pt.Y, pt.Z)


def to_rhino_point(pt: cg.Point):
  return rhino.Point3d(pt.x, pt.y, pt.z)


# Line Methods


def to_compas_line(crv) -> cg.Line:
  if isinstance(crv, rhino.LineCurve):
    start_point = to_compas_point(crv.Line.From)
    end_point = to_compas_point(crv.Line.To)
    return cg.Line(start_point, end_point)
  elif isinstance(crv, rhino.Line):
    start_point = to_compas_point(crv.From)
    end_point = to_compas_point(crv.To)
    return cg.Line(start_point, end_point)
  elif isinstance(crv, rhino.PolylineCurve):
    if crv.PointCount < 2:
      raise ValueError("Cannot convert a PolylineCurve with fewer than 2 points to a Line.")
    start_point_rhino = crv.PointAt(0)
    end_point_rhino = crv.PointAt(crv.PointCount - 1)
    start_point = to_compas_point(start_point_rhino)
    end_point = to_compas_point(end_point_rhino)
    return cg.Line(start_point, end_point)
  else:
    raise TypeError(
      f"Unsupported type for line conversion: {type(crv)}. Expected rhino3dm.Line or rhino3dm.PolylineCurve."
    )


# Polyline Methods


def to_compas_polyline(crv) -> cg.Polyline:
  if isinstance(crv, rhino.PolylineCurve):
    ply = crv.ToPolyline()
    return cg.Polyline([cg.Point(pt.X, pt.Y, pt.Z) for pt in ply])
  elif isinstance(crv, rhino.PolyCurve):
    pt_list: list[cg.Point] = []
    crv.Explode()
    for i in range(crv.SegmentCount):
      segment = crv.SegmentCurve(i)
      pt_list.append(cg.Point(segment.PointAtStart.X, segment.PointAtStart.Y, segment.PointAtStart.Z))
      if i == crv.SegmentCount - 1:
        pt_list.append(cg.Point(segment.PointAtEnd.X, segment.PointAtEnd.Y, segment.PointAtEnd.Z))
  return cg.Polyline(cg.Polyline(pt_list))


def to_compas_polyline_from_pts(pts: rhino.Point3dList) -> cg.Polyline:
  return cg.Polyline([cg.Point(pt.X, pt.Y, pt.Z) for pt in pts])


def to_rhino_polyline(polyline: cg.Polyline) -> rhino.Polyline:
  pts = [rhino.Point3d(pt.x, pt.y, pt.z) for pt in polyline.points]
  poly = rhino.Polyline(pts)
  return poly


def to_rhino_polyline_curve(polyline: cg.Polyline) -> rhino.PolylineCurve:
  return to_rhino_polyline(polyline).ToPolylineCurve()


def compas_polygon_to_shapely_round(compas_poly: cg.Polygon, precision=7) -> sg.Polygon:
  """Convert a COMPAS Polygon to a Shapely Polygon with rounded coordinates."""

  # Round all point coordinates.
  exterior_coords = [
    (round(pt.x, precision), round(pt.y, precision), round(pt.z, precision)) for pt in compas_poly.points
  ]

  # Construct the Shapely Polygon from the rounded coordinates.
  try:
    return sg.Polygon(exterior_coords)
  except Exception as e:
    # Report failures during Shapely polygon construction.
    print(f"Failed to construct Shapely Polygon: {e}")
    return None  # Return None for an invalid object.


def shapely_polygon_to_compas(shapely_poly: sg.Polygon) -> cg.Polygon:
  """Convert a Shapely Polygon to a COMPAS Polygon, assuming no holes and Z=0."""

  # Exterior boundary.
  # shapely_poly.exterior.coords repeats the first point, e.g. [p1, p2, p3, p1].
  # Remove the repeated closing point with [:-1].
  exterior_points_2d = shapely_poly.exterior.coords[:-1]

  # Lift 2D coordinates (x, y) to (x, y, 0.0) for COMPAS.
  exterior_points_3d = [[p[0], p[1], p[2]] for p in exterior_points_2d]

  # No interior rings are included.
  # Construct the COMPAS polygon from its exterior points.
  return cg.Polygon(exterior_points_3d)
